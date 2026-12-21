from pathlib import Path

import numpy as np
from rdkit import Chem

from .inputparser import XYZ


class Fragmentor:
    """Extract the union of all metal coordination environments from an XYZ file."""

    def __init__(self, path: str, radius: float = 4.0):
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError('Fragment radius must be positive and finite.')
        self.inputpath = Path(path)
        self.xyz = self.initializeXYZ(path)
        self.radius = radius
        self.metal_indices = self.findMetalIndices()
        self.prepareXYZ()
        self.keep = []
        self.rings = []
        self.hydrogenate_list = []

    def findMetalIndices(self) -> list:
        return [i for i, atom in enumerate(self.xyz.atoms) if self.xyz.isMetal(atom)]

    def initializeXYZ(self, path: str) -> XYZ:
        db_path = Path(__file__).parent.parent / 'db'
        xyz = XYZ(db_file=str(db_path / 'atom-radius.txt'),
                  db_metal_file=str(db_path / 'metal-radius.txt'))
        xyz.readXYZ(path)
        xyz.calculateDistanceMatrix()
        xyz.generateAdjacencyMatrix()
        xyz.generateLinkList()
        return xyz

    def prepareXYZ(self):
        """Add each metal bond in both directions, including bridging ligands."""
        for bond in self.xyz.metalBonds:
            a, _, b = bond.split()
            i, j = int(a), int(b)
            for atom, neighbour in ((i, j), (j, i)):
                if neighbour not in self.xyz.linkList[atom]:
                    self.xyz.linkList[atom].append(neighbour)

    def checkRadius(self):
        self.keep = [i for i in range(len(self.xyz.atoms))
                     if any(self.xyz.Dmat[m, i] <= self.radius for m in self.metal_indices)]

    def findRings(self, maxsize: int = 10):
        # Ring perception needs only connectivity. Valence sanitization can
        # fail for coordinated ligands, leaving RDKit's ring info empty.
        mol = Chem.RWMol()
        for atom in self.xyz.atoms:
            mol.AddAtom(Chem.Atom(atom.capitalize()))
        for i, neighbours in enumerate(self.xyz.linkList):
            for j in neighbours:
                if i < j:
                    mol.AddBond(i, j, Chem.BondType.SINGLE)
        self.rings = [tuple(ring) for ring in Chem.GetSymmSSSR(mol) if len(ring) <= maxsize]

    def checkBreakPoint(self, maxringsize: int = 10):
        """Keep whole local rings and all atoms defining metal bonds/angles."""
        if not self.metal_indices:
            raise ValueError('Substructure parametrization requires at least one metal.')
        self.checkRadius()
        self.findRings(maxsize=maxringsize)
        links = self.xyz.linkList
        direct = {n for m in self.metal_indices for n in links[m]}
        keep = set(self.keep) | direct | {n for i in direct for n in links[i]}

        while True:
            previous = len(keep)
            for ring in self.rings:
                if keep.intersection(ring):
                    keep.update(ring)
            # Retain actual hydrogens, their parents and shared boundary
            # atoms. Replacing a shared atom with one H would lose a bond.
            for i, neighbours in enumerate(links):
                if i in keep and self.xyz.atoms[i] == 'H':
                    keep.update(neighbours)
                elif i not in keep:
                    parents = keep.intersection(neighbours)
                    if len(parents) > 1 or (parents and self.xyz.atoms[i] == 'H'):
                        keep.add(i)
            if previous == len(keep):
                break

        boundary = {j for i in keep for j in links[i]} - keep
        self.hydrogenate_list = sorted(boundary)
        self.keep = sorted(keep | boundary)

    def cutStructure(self) -> str:
        """Write atoms in input order, replacing only boundary atoms with H."""
        lines = [str(len(self.keep)), f'Substructure extracted by pyconsolv with radius {self.radius}']
        atoms = set(self.keep) - set(self.hydrogenate_list)
        original = [line.split() for line in self.inputpath.read_text().splitlines()[2:] if line.strip()]
        for i in self.keep:
            if i in atoms:
                lines.append(' '.join(original[i]))
                continue
            parent, = atoms.intersection(self.xyz.linkList[i])
            origin = self.xyz.coords[parent]
            vector = self.xyz.coords[i] - origin
            distance = np.linalg.norm(vector)
            if distance == 0:
                raise ValueError('A capping bond has zero length.')
            # Initial positions only. Hydrogen atoms relax before the Hessian.
            length = {'O': 0.96, 'N': 1.01, 'S': 1.34}.get(self.xyz.atoms[parent], 1.09)
            position = origin + vector * (length / distance)
            lines.append('H ' + ' '.join(f'{v:.8f}' for v in position))
        return '\n'.join(lines) + '\n'

    def writeXYZ(self, coords: str, filename: str = 'substructure.xyz'):
        (self.inputpath.parent / filename).write_text(coords)

    def run(self, maxringsize: int = 10, filename: str = 'substructure.xyz') -> bool:
        try:
            print(f'Found {len(self.metal_indices)} metal(s) at indices: {self.metal_indices}')
            self.checkBreakPoint(maxringsize=maxringsize)
            self.writeXYZ(self.cutStructure(), filename=filename)
            return True
        except (ValueError, OSError) as exc:
            print(f'Fragmentation failed: {exc}')
            return False
