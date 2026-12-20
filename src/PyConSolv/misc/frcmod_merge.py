"""Transfer metal force constants from independent MCPB regions to the full system."""
import math
from numbers import Integral
from pathlib import Path
import re


def _site_data(directory):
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
    return types, len(order)


def _metal_terms(lines):
    """Yield metal bonds and angles, allowing spaces around single-letter types."""
    count = 0
    for i, line in enumerate(lines):
        text = line.strip()
        if not text:
            continue
        if text in ('MASS', 'DIHE', 'DIHEDRAL', 'IMPR', 'IMPROPER', 'NONB', 'NONBON'):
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
            if any(t.startswith('M') for t in types):
                yield i, types, match[2]


def _elements(directory, size):
    """Check chemical identity when the job contains the original QM geometry."""
    xyz = directory / 'input.xyz'
    if xyz.is_file():
        lines = xyz.read_text().splitlines()
        elements = [line.split()[0].upper() for line in lines[2:] if line.strip()]
        if len(elements) != size or int(lines[0]) != size:
            raise ValueError(f'Atom count in {xyz} does not match Connections_old')
        return elements
    return None


def merge_regions_frcmod(regions, full_dir: Path):
    """Replace full-system MCPB step 2b metal bonds and angles using local QM.

    Each entry is (region MCPB directory, index map). The map gives the
    zero-based full QM index for each local QM atom, or None for a cap.
    Each region owns its own M1/Y1 namespace. Resolve these labels by atom
    identity *before* combining the parameters. Return one translation dict
    per region in input order. Validate all regions before changing the file.
    """
    full_dir = Path(full_dir)
    full, size = _site_data(full_dir)
    elements = _elements(full_dir, size)
    translations = []
    parameters = {}
    seen_atoms = set()
    covered_sites = set()
    for directory, indices in regions:
        directory = Path(directory)
        fragment, count = _site_data(directory)
        local = _elements(directory, count)
        if len(indices) != count:
            raise ValueError(f'Wrong number of mapped atoms in {directory}')
        for i, index in enumerate(indices):
            if index is None:
                if local is not None and local[i] != 'H':
                    raise ValueError(f'Only hydrogen caps can be omitted from {directory}')
                continue
            if (not isinstance(index, Integral) or isinstance(index, bool) or
                    not 0 <= index < size or index in seen_atoms):
                raise ValueError(f'Invalid or overlapping QM atom mapping in {directory}')
            if elements is not None and local is not None and local[i] != elements[index]:
                raise ValueError(f'Inconsistent element mapping in {directory} at atom {i + 1}')
            seen_atoms.add(index)

        translation = {}
        for idx, source in fragment.items():
            target = full.get(indices[idx])
            if not target or target[0] != source[0]:
                raise ValueError(f'Cannot map fragment site {source}. Check coordination or enlarge the fragment.')
            translation[source] = target
        covered_sites.update(translation.values())
        translations.append(translation)

        source_lines = (directory / 'LIG_mcpbpy.frcmod').read_text().splitlines()
        for _, types, values in _metal_terms(source_lines):
            # A stray local label could otherwise resolve to a different
            # region's global metal or donor with the same spelling.
            if any(t.startswith(('M', 'Y')) and t not in translation for t in types):
                raise ValueError(f'Unmapped MCPB site type in {directory}: {types}')
            key = tuple(translation.get(t, t) for t in types)
            key = min(key, key[::-1])
            if len(key) == 3 and key[0] == key[2] and key[0] in covered_sites:
                continue  # spurious self-angle from duplicate MCPB LINK records
            numbers = tuple(map(float, values.split()[:2]))
            if (len(numbers) != 2 or not all(math.isfinite(x) and x > 0 for x in numbers)
                    or (len(key) == 3 and numbers[1] > 180)):
                raise ValueError(f'Invalid fragment parameters for {"-".join(key)}: {values}')
            if key in parameters and tuple(map(float, parameters[key].split()[:2])) != numbers:
                raise ValueError(f'Conflicting fragment parameters for {"-".join(key)}')
            parameters[key] = values
    if covered_sites != set(full.values()):
        raise ValueError('Fragment and full metal sites differ. Check coordination or enlarge the fragment.')

    target = full_dir / 'LIG_mcpbpy.frcmod'
    lines = target.read_text().splitlines()
    matched = set()
    used = set()
    for i, types, _ in _metal_terms(lines):
        # Duplicate LINK records in MCPB may produce spurious self-angles.
        if len(types) == 3 and types[0] == types[2] and types[0] in covered_sites:
            lines[i] = None
            continue
        key = min(types, types[::-1])
        values = parameters.get(key)
        if not values:
            raise ValueError(f'No fragment parameters for {"-".join(types)}. Enlarge the fragment.')
        used.add(key)
        lines[i] = '-'.join(f'{t:<2}' for t in types) + '   ' + values
        if len(types) == 2:
            matched.update(covered_sites.intersection(types))
    if matched != covered_sites:
        raise ValueError('Missing metal or donor bonds in the full MCPB force field.')
    if parameters.keys() != used:
        raise ValueError(f'Missing metal bonds or angles in full MCPB template: {sorted(parameters.keys() - used)}')
    target.write_text('\n'.join(line for line in lines if line is not None) + '\n')
    return translations


def merge_fragment_frcmod(fragment_dir: Path, full_dir: Path, full_indices: list):
    """Transfer the bonded terms of a single capped fragment."""
    return merge_regions_frcmod([(fragment_dir, full_indices)], full_dir)[0]
