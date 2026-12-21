"""Plan separate, capped QM models of a metal-containing XYZ structure."""
from dataclasses import dataclass, field
from math import isfinite
from pathlib import Path

import numpy as np

from .fragmenting import Fragmentor


GEOMETRY_KEYS = {'metals', 'radius', 'include', 'exclude'}
SETTING_KEYS = {'charge', 'multiplicity', 'method', 'basis', 'dispersion', 'fragment_charges', 'atom_parameters'}


@dataclass
class Region:
    """All indices refer to the original, zero-based XYZ order.

    Retained atoms come first, followed by one cap per boundary bond in
    boundary order. Caps have no counterpart in the full structure.
    """
    xyz: str
    indices: list[int | None]
    metals: list[int]
    boundary: list[tuple[int, int]]
    group_ids: list[int] = field(default_factory=list)


@dataclass
class _Selection:
    metals: set
    atoms: set
    excluded: set
    groups: set


def _ids(values, size, key):
    if (not isinstance(values, list) or
            any(type(i) is not int or not 1 <= i <= size for i in values) or
            len(values) != len(set(values))):
        raise ValueError(f'{key} must list distinct one-based XYZ atom IDs from 1 to {size}')
    return {i - 1 for i in values}


def _radius(value):
    if type(value) not in (int, float) or not isfinite(value) or value <= 0:
        raise ValueError('Region radius must be positive and finite')
    return value


class RegionPlanner:
    """Reuse the original graph and distance matrix during interactive edits."""

    def __init__(self, path):
        path = Path(path)
        lines = path.read_text().splitlines()
        if len(lines) < 3 or int(lines[0]) != sum(bool(row.strip()) for row in lines[2:]):
            raise ValueError('XYZ atom count does not match the coordinate rows')
        try:
            graph = Fragmentor(path)
        except KeyError as exc:
            raise ValueError(f'Missing atomic radius for {exc}') from exc
        self.atoms = graph.xyz.atoms
        self.coords = graph.xyz.coords
        self.metals = graph.metal_indices
        if not self.metals:
            raise ValueError('Region planning requires at least one metal')
        if self.coords.shape != (len(self.atoms), 3) or not np.isfinite(self.coords).all():
            raise ValueError('Expected three finite Cartesian coordinates per atom')
        if len(np.unique(self.coords, axis=0)) != len(self.atoms):
            raise ValueError('Coincident XYZ atoms cannot be mapped unambiguously')
        self.distances = graph.xyz.Dmat
        self.links = [set(row) for row in graph.xyz.linkList]
        graph.findRings()
        self.rings = [set(ring) for ring in graph.rings]
        self.hydrogens = set(np.flatnonzero(self.atoms == 'H').tolist())

    def _neighbors(self, atoms):
        return {j for i in atoms for j in self.links[i]}

    def _select(self, spec, radius, group_id):
        if not isinstance(spec, dict) or not spec.get('metals'):
            raise ValueError('Each region requires a nonempty metals list')
        extra = set(spec) - GEOMETRY_KEYS - SETTING_KEYS
        if extra:
            raise ValueError(f'Unknown region options: {sorted(extra)}')
        if type(spec.get('charge', 0)) is not int:
            raise ValueError('Region charge must be an integer')
        spin = spec.get('multiplicity', 1)
        if type(spin) is not int or spin < 1:
            raise ValueError('Region multiplicity must be a positive integer')
        for key in ('method', 'basis', 'dispersion'):
            if key in spec and not isinstance(spec[key], str):
                raise ValueError(f'Region {key} must be a string')
        charges = spec.get('fragment_charges', {})
        if not isinstance(charges, dict) or any(type(q) is not int for q in charges.values()):
            raise ValueError('Region fragment_charges must map residue names to integers')
        centers = _ids(spec['metals'], len(self.atoms), 'metals')
        if not centers.issubset(self.metals):
            raise ValueError('The metals list contains a nonmetal atom')
        include = _ids(spec.get('include', []), len(self.atoms), 'include')
        exclude = _ids(spec.get('exclude', []), len(self.atoms), 'exclude')
        if include & exclude:
            raise ValueError('An atom cannot be both included and excluded')
        r = _radius(spec.get('radius', radius))
        local = np.any(self.distances[sorted(centers)] <= r, axis=0)
        # Decide by heavy atoms, then bring in their attached hydrogens.
        inside = set(np.flatnonzero(local).tolist()) - exclude - self.hydrogens
        donors = self._neighbors(centers)
        required = centers | donors | self._neighbors(donors)
        return _Selection(centers, inside | include | required, exclude,
                          {group_id} if group_id is not None else set())

    def _close(self, part):
        """Keep rings, complete hydrogens and any atom shared by two cut bonds."""
        keep = part.atoms
        while True:
            size = len(keep)
            for ring in self.rings:
                if ring & keep:
                    keep.update(ring)
            keep.update(self._neighbors(self.hydrogens & keep))
            for j in self._neighbors(keep) - keep:
                if j in self.hydrogens or len(self.links[j] & keep) > 1:
                    keep.add(j)
            if size == len(keep):
                break
        if keep & part.excluded:
            ids = sorted(i + 1 for i in keep & part.excluded)
            raise ValueError(f'Cannot exclude required or shared atoms {ids}. '
                             'Preserve coordination angles, rings and attached hydrogens.')
        return keep | self._neighbors(keep)

    def plan(self, radius=4.0, groups=None):
        """Groups are explicit couplings. Unspecified metals start as singletons."""
        radius = _radius(radius)
        if groups is not None and not isinstance(groups, list):
            raise ValueError('regions must be a list of group settings')
        parts, assigned = [], set()
        for index, spec in enumerate(groups or []):
            selection = self._select(spec, radius, index)
            if assigned & selection.metals:
                raise ValueError('A metal may belong to only one explicit group')
            assigned.update(selection.metals)
            parts.append(selection)
        for metal in self.metals:
            if metal not in assigned:
                parts.append(self._select({'metals': [metal + 1]}, radius, None))

        # Intersect extended selections so bonded models and models that
        # would cap the same linker atom are merged as well. After a merge,
        # ring closure or a new shared boundary can trigger another merge.
        shells = [self._close(part) for part in parts]
        while True:
            owners = {}
            pair = None
            for k, shell in enumerate(shells):
                common = shell.intersection(owners)
                if common:
                    pair = (min(owners[i] for i in common), k)
                    break
                owners.update(dict.fromkeys(shell, k))
            if pair is None:
                break
            a, b = pair
            part, other = parts[a], parts.pop(b)
            part.atoms.update(other.atoms)
            part.metals.update(other.metals)
            part.excluded.update(other.excluded)
            part.groups.update(other.groups)
            shells.pop(b)
            shells[a] = self._close(part)
        regions = [self._capped(part) for part in parts]
        return sorted(regions, key=lambda r: r.metals[0])

    def _capped(self, part):
        indices = sorted(part.atoms)
        boundary = [(i, j) for i in indices for j in sorted(self.links[i] - part.atoms)]
        rows = [(self.atoms[i], self.coords[i]) for i in indices]
        for inside, outside in boundary:
            origin = self.coords[inside]
            vector = self.coords[outside] - origin
            length = {'O': 0.96, 'N': 1.01, 'S': 1.34}.get(self.atoms[inside], 1.09)
            rows.append(('H', origin + vector * (length / np.linalg.norm(vector))))
            indices.append(None)
        lines = [str(len(rows)), 'PyConSolv capped QM region']
        lines.extend(f'{atom} {x:.12f} {y:.12f} {z:.12f}' for atom, (x, y, z) in rows)
        return Region('\n'.join(lines) + '\n', indices, sorted(part.metals),
                      boundary, sorted(part.groups))


def plan_regions(path, radius=4.0, groups=None):
    """Plan disjoint QM jobs, using one-based original XYZ IDs in groups."""
    return RegionPlanner(path).plan(radius, groups)
