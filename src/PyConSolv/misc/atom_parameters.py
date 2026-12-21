"""Explicit AMBER parameters for isolated ligand atoms outside the normal library."""
import json
from math import isfinite
from pathlib import Path
import re


def atom_parameters(settings, isolated):
    """Validate the entire set before emitting any fragment files.

    isolated maps each eligible residue name to its actual element symbol.
    The values supplied here describe nonbonded sites, never metal bonds.
    """
    if not isinstance(settings, dict):
        raise ValueError('atom_parameters must be a mapping keyed by fragment name')
    types = {}
    parameters = {}
    for name, spec in settings.items():
        if name not in isolated:
            raise ValueError(f'{name} must identify a single nonmetal atom in atom_parameters')
        keys = {'element', 'type', 'mass', 'rmin_half', 'epsilon'}
        if not isinstance(spec, dict) or set(spec) != keys:
            raise ValueError(f'Expected {sorted(keys)} for atom_parameters.{name}')
        kind = spec['type']
        if not isinstance(kind, str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9]?', kind):
            raise ValueError(f'Invalid AMBER atom type for {name}')
        if kind.startswith(('M', 'Y')) or kind == 'X':
            raise ValueError(f'Atom type {kind} reserved for MCPB or wildcard matching')
        if spec['element'] != isolated[name]:
            raise ValueError(f'Expected element {isolated[name]} for {name}')
        values = tuple(spec[k] for k in ('mass', 'rmin_half', 'epsilon'))
        if (any(type(x) not in (int, float) or not isfinite(x) for x in values)
                or min(values[:2]) <= 0 or values[2] < 0):
            raise ValueError(f'Invalid mass, Rmin/2 or epsilon for {name}')
        if kind in types and types[kind] != spec:
            raise ValueError(f'Conflicting definitions for AMBER type {kind}')
        types[kind] = spec
        mass, radius, epsilon = values
        parameters[name] = (
            kind,
            f'Explicit parameters for {name}\nMASS\n{kind:<2}  {mass:.10g}\n\n'
            'BOND\n\nANGLE\n\nDIHE\n\nIMPROPER\n\nNONBON\n'
            f'  {kind:<2}  {radius:.10g}  {epsilon:.10g}\n\n',
        )
    inherited = {element for name, element in isolated.items() if name not in settings}
    conflicts = sorted(inherited.intersection(types))
    if conflicts:
        raise ValueError(f'Custom AMBER types conflict with unmodified sites: {conflicts}')
    return parameters


def check_atom_restart(directory, settings):
    """Never reuse a completed typing stage with different manual parameters."""
    marker = Path(directory, 'atom_parameters.json')
    saved = json.loads(marker.read_text()) if marker.exists() else {}
    if saved != settings:
        raise ValueError('atom_parameters changed on restart. Use a fresh calculation directory.')
