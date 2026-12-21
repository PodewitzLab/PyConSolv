import math
import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from tests.helpers import REFERENCE, TESTFILES, radii_files
from PyConSolv.misc.inputparser import XYZ


class TestSetup(unittest.TestCase):
    # The input geometry and the optimized MCPB geometry are different.
    # Check parsing against the first and file generation against the second.
    atoms = ['Pt', 'N', 'H', 'H', 'H', 'N', 'H', 'H', 'H', 'Cl', 'Cl']
    coords = [
        [-2.872,  0.147,  0.175],
        [-0.890,  0.636,  0.536],
        [-0.770,  1.545,  1.010],
        [-0.312,  0.658, -0.318],
        [-0.492, -0.090,  1.158],
        [-3.192,  1.807, -1.026],
        [-3.053,  2.702, -0.532],
        [-4.175,  1.781, -1.348],
        [-2.593,  1.825, -1.866],
        [-2.481, -1.719,  1.540],
        [-5.116, -0.382, -0.253],
    ]
    neighbours = [[], [2, 3, 4], [1], [1], [1], [6, 7, 8], [5], [5], [5], [], []]
    components = [[0], [1, 2, 3, 4], [5, 6, 7, 8], [9], [10]]
    reference = Path(REFERENCE) / 'MCPB_setup'

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.xyz = self.parse(Path(TESTFILES) / 'input.xyz')

    def parse(self, path):
        xyz = XYZ(*radii_files())
        xyz.readXYZ(str(path))
        xyz.calculateDistanceMatrix()
        xyz.generateAdjacencyMatrix()
        xyz.generateLinkList()
        xyz.connectedCompponents()
        xyz.assignChain()
        xyz.createPDB()
        return xyz

    def test_readXYZ_coords(self):
        np.testing.assert_array_equal(self.xyz.coords, self.coords)

    def test_readXYZ_atoms(self):
        np.testing.assert_array_equal(self.xyz.atoms, self.atoms)

    def test_calculateDistanceMatrix_Amat(self):
        expected = [[f'{a}-{b}' for b in self.atoms] for a in self.atoms]
        np.testing.assert_array_equal(self.xyz.Amat, expected)

    def test_calculateDistanceMatrix_Dmat(self):
        expected = [[math.dist(a, b) for b in self.coords] for a in self.coords]
        np.testing.assert_allclose(self.xyz.Dmat, expected, rtol=1e-12)

    def test_generateAdjacencyMatrix(self):
        expected = [[i in row for i in range(len(self.atoms))] for row in self.neighbours]
        np.testing.assert_array_equal(self.xyz.Adjmat, expected)

    def test_generateLinkList(self):
        self.assertEqual(self.xyz.linkList, self.neighbours)

    def test_connectedComponents(self):
        self.assertEqual(self.xyz.connected, self.components)

    def test_assignChain(self):
        expected = [[atom, chain] for chain, atoms in enumerate(self.components) for atom in atoms]
        np.testing.assert_array_equal(self.xyz.chain, expected)

    def test_createPDB(self):
        expected = []
        for chain, atoms in enumerate(self.components, start=1):
            lines = []
            for serial, i in enumerate(atoms, start=1):
                x, y, z = self.coords[i]
                symbol = self.atoms[i]
                lines.append(
                    f'HETATM{serial:5} {symbol:<4}   {chr(64 + chain)} {chain}{chain:4}    '
                    f'{x:8}{y:8}{z:8}  1.00  0.00          {symbol:>2}\n'
                )
            expected.append(lines + ['TER\n'])
        self.assertEqual(self.xyz.files, expected)

    def test_writePDBFiles(self):
        xyz = self.parse(self.reference / 'input.xyz')
        xyz.writePDBFiles(str(self.work))
        # The reference run numbered atoms globally. PDB atom names now
        # count each element independently to stay within four characters.
        labels = {
            'PT': ['PT'], 'B': ['N1', 'H1', 'H2', 'H3'],
            'C': ['N2', 'H4', 'H5', 'H6'], 'D': ['CL0'], 'E': ['CL1'],
        }
        labels['Full_PDB'] = [label for group in labels.values() for label in group]
        for name, names in labels.items():
            with self.subTest(name=name):
                filename = name + '.pdb'
                lines = (self.reference / filename).read_text().splitlines(keepends=True)
                self.assertEqual(len(lines), len(names) + 1)
                for i, label in enumerate(names):
                    serial = int(lines[i][6:11]) + (name in ('B', 'C'))
                    lines[i] = f'HETATM{serial:5} {label:<4}' + lines[i][16:]
                self.assertEqual((self.work / filename).read_text(), ''.join(lines))
        self.assertEqual((self.work / 'filenames.restart').read_text(),
                         (self.reference / 'filenames.restart').read_text())

    def test_writeMol2Files(self):
        xyz = self.parse(self.reference / 'input.xyz')
        xyz.writePDBFiles(str(self.work))
        shutil.copyfile(self.reference / 'chargeMap.dat', self.work / 'chargeMap.dat')
        xyz.writeMol2Files()

        # Only the single-atom components are written here. The other
        # two must be handed to antechamber, not copied from the answer.
        self.assertEqual(xyz.molNotCreated, [['B', '0.0'], ['C', '0.0']])
        self.assertEqual({p.stem for p in self.work.glob('*.mol2')}, {'PT', 'D', 'E'})
        for filename in ('PT.mol2', 'D.mol2', 'E.mol2'):
            with self.subTest(filename=filename):
                expected = (self.reference / filename).read_text()
                expected = expected.replace('CL8', 'CL0').replace('CL9', 'CL1')
                self.assertEqual((self.work / filename).read_text(), expected)


if __name__ == '__main__':
    unittest.main()
