"""Transfer the metal force constants from an MCPB fragment to the full system."""
import math
from pathlib import Path
import re


def _site_types(directory):
    """Return the metal-site types keyed by zero-based ORCA atom index."""
    # MCPB uses one-based PDB serials. Connections_old holds the corresponding
    # indices in the optimized geometry, even if ligand components reordered.
    order = [int(i) for i in (directory / 'Connections_old').read_text().split()]
    if sorted(order) != list(range(len(order))):
        raise ValueError(f'Invalid atom order in {directory}/Connections_old')
    types = {}
    for line in (directory / 'LIG_standard.fingerprint').read_text().splitlines():
        fields = line.split()
        if '->' not in fields or not fields[-1].startswith(('M', 'Y')):
            continue
        serial = int(fields[1])
        if not 1 <= serial <= len(order) or order[serial - 1] in types:
            raise ValueError(f'Invalid MCPB atom serial in {line!r}')
        types[order[serial - 1]] = fields[-1]
    if not any(t.startswith('M') for t in types.values()) or len(set(types.values())) != len(types):
        raise ValueError(f'Missing or ambiguous metal-site types in {directory}')
    return types


def _metal_terms(lines, metals):
    """Yield metal bonds and angles, allowing spaces around single-letter types."""
    count = 0
    for i, line in enumerate(lines):
        text = line.strip()
        if not text:
            count = 0
        elif text in ('BOND', 'ANGL', 'ANGLE'):
            count = 2 if text == 'BOND' else 3
        elif count:
            match = re.match(r'^\s*([^\s-]+(?:\s*-\s*[^\s-]+){1,2})\s+(.+)$', line)
            if not match:
                raise ValueError(f'Invalid MCPB bond or angle: {line!r}')
            types = tuple(re.split(r'\s*-\s*', match[1]))
            if len(types) != count:
                raise ValueError(f'Invalid MCPB bonded types: {line!r}')
            if metals.intersection(types):
                yield i, types, match[2]


def merge_fragment_frcmod(fragment_dir: Path, full_dir: Path, full_indices: list):
    """Replace only MCPB step 2b metal bonds and angles with fragment QM values.

    full_indices maps each fragment ORCA index to a full ORCA index, or None
    for a cap. Match by actual atom identity, never by order of M/Y labels.
    Validate the entire transfer before overwriting the full-system file.
    """
    fragment = _site_types(fragment_dir)
    full = _site_types(full_dir)
    translation = {}
    for idx, source in fragment.items():
        target = full.get(full_indices[idx]) if idx < len(full_indices) else None
        if not target or target[0] != source[0] or target in translation.values():
            raise ValueError(f'Cannot map fragment site {source}. Check coordination or enlarge the fragment.')
        translation[source] = target
    if set(translation.values()) != set(full.values()):
        raise ValueError('Fragment and full metal sites differ. Check coordination or enlarge the fragment.')

    source_lines = (fragment_dir / 'LIG_mcpbpy.frcmod').read_text().splitlines()
    source_metals = {t for t in translation if t.startswith('M')}
    parameters = {}
    for _, types, values in _metal_terms(source_lines, source_metals):
        key = tuple(translation.get(t, t) for t in types)
        parameters[min(key, key[::-1])] = values

    target = full_dir / 'LIG_mcpbpy.frcmod'
    lines = target.read_text().splitlines()
    metals = {translation[t] for t in source_metals}
    matched = set()
    for i, types, _ in _metal_terms(lines, metals):
        # Duplicate LINK records in MCPB may produce spurious self-angles.
        if len(types) == 3 and types[0] == types[2] and types[0] in full.values():
            lines[i] = None
            continue
        values = parameters.get(min(types, types[::-1]))
        if not values:
            raise ValueError(f'No fragment parameters for {"-".join(types)}. Enlarge the fragment.')
        numbers = values.split()[:2]
        if len(numbers) != 2 or not all(math.isfinite(float(x)) and float(x) > 0 for x in numbers):
            raise ValueError(f'Invalid fragment parameters for {"-".join(types)}: {values}')
        lines[i] = '-'.join(f'{t:<2}' for t in types) + '   ' + values
        if len(types) == 2:
            matched.update(metals.intersection(types))
    if matched != metals:
        raise ValueError('Missing metal bonds in the full MCPB force field.')
    target.write_text('\n'.join(line for line in lines if line is not None) + '\n')
    return translation
