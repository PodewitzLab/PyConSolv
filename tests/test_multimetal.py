"""Cross-check XYZ, PDB, MCPB and RESP atom identities without external executables."""
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from PyConSolv.interfaces.amber import amberInterface
from PyConSolv.misc.inputparser import XYZ
from tests.helpers import TempDir, radii_files


# The oxygen precedes the Fe centres in the XYZ and bridges both. The
# chlorido ligand belongs to Cu. Repeated Fe atoms have different charges.
COMPLEX = """5
Fe-O-Fe and Cu-Cl
O      0.00000  0 0
FE    -1.90012  0 0
Cl     8.00000  0 0
Fe     1.90000  0 0
Cu     6.00000  0 0
"""


class TestMultipleMetals(unittest.TestCase):
    def setUp(self):
        tmp = TempDir()
        self.root = Path(tmp.__enter__())
        self.addCleanup(tmp.__exit__, None, None, None)
        self.work = self.root / 'MCPB_setup'
        self.work.mkdir()
        self.input = self.work / 'input.xyz'
        self.input.write_text(COMPLEX)
        self.xyz = XYZ(*radii_files())
        self.amber = amberInterface(str(self.work))

    def prepare(self):
        self.xyz.prepareMCPB(str(self.input))
        self.xyz.writeConnections(str(self.work))
        self.xyz.writeMetalConnections(str(self.work))
        (self.work / 'chargeMap.dat').write_text('M2 3\nCU 1\nFE 2\nD -2\nE -1\n')
        self.xyz.writeMol2Files()
        self.amber.inputFileGenerator([m[1] for m in self.xyz.metals],
                                      np.array(self.xyz.ligands)[:, 1])

    def mol2_atom(self, name):
        text = (self.work / f'{name}.mol2').read_text()
        return text.split('@<TRIPOS>ATOM\n')[1].splitlines()[0].split()

    def test_stable_qm_and_pdb_order(self):
        self.xyz.prepareInput(str(self.input))
        qm_lines = self.input.read_text().splitlines()[2:]
        self.assertEqual([line.split()[0] for line in qm_lines], ['Fe', 'Fe', 'Cu', 'O', 'Cl'])
        self.assertAlmostEqual(float(qm_lines[0].split()[1]), -1.90012)
        self.prepare()
        self.amber.checkQMOrder(self.work)
        self.assertEqual(self.xyz.filenames, ['FE.pdb', 'M2.pdb', 'CU.pdb', 'D.pdb', 'E.pdb'])
        pdb = (self.work / 'Full_PDB.pdb').read_text().splitlines()[:-1]
        self.assertEqual([line[17:20].strip() for line in pdb], ['FE', 'M2', 'CU', 'D', 'E'])
        self.assertEqual([int(line[6:11]) for line in pdb], [1, 2, 3, 4, 5])
        self.assertEqual([line[76:78].strip() for line in pdb], ['FE', 'FE', 'CU', 'O', 'Cl'])
        self.assertEqual(self.mol2_atom('FE')[1:], ['FE', '-1.9000', '0.0000', '0.0000', 'FE', '1', 'FE', '2.0000'])
        self.assertEqual(self.mol2_atom('M2')[1:], ['FE', '1.9000', '0.0000', '0.0000', 'FE', '1', 'M2', '3.0000'])
        self.assertIn('ion_ids 1 2 3\n', self.amber.inputfile)
        self.assertIn('ion_mol2files FE.mol2 M2.mol2 CU.mol2\n', self.amber.inputfile)
        self.assertIn('naa_mol2files D.mol2 E.mol2\n', self.amber.inputfile)

    def test_bridge_checked_for_each_metal(self):
        self.prepare()
        self.assertEqual(self.xyz.metalBonds, ['1 @O0 0', '3 @O0 0', '4 @Cl2 2'])
        self.assertEqual((self.work / 'metalConnections').read_text(),
                         '0 @O0 3\n1 @O0 3\n2 @CL0 4\n')
        fp = self.work / 'LIG_standard.fingerprint'
        fp.write_text('LINK 1-FE 4-O0\nLINK 5-CL0 3-CU\n')
        self.assertFalse(self.amber.checkMCPBBonds(self.work))
        self.assertEqual((self.work / 'input.in').read_text(),
                         self.amber.inputfile + 'add_bonded_pairs 2-4\n')
        with self.assertRaisesRegex(ValueError, '2-4'):
            self.amber.checkMCPBBonds(self.work)
        fp.write_text(fp.read_text() + 'LINK 2-FE 4-O0\n')
        self.assertTrue(self.amber.checkMCPBBonds(self.work))

    def test_restart_with_opt_only_resp_and_permuted_xyz(self):
        self.prepare()
        with self.assertRaisesRegex(ValueError, 'order changed'):
            self.amber.checkQMOrder(self.work)
        opt = self.root / 'orca_calculations' / 'opt'
        opt.mkdir(parents=True)
        (opt / 'orca_opt.molden.chg').write_text(
            'O 0 0 0 -0.5\nFe -1.9 0 0 0.3\nCl 8 0 0 -0.4\nFe 1.9 0 0 0.4\nCu 6 0 0 0.2\n')
        (self.work / 'LIG_standard.fingerprint').write_text(
            '1-FE-FE 1 FE -> M1\n2-M2-FE 2 FE -> M2\n3-CU-CU 3 CU -> M3\n'
            '4-D-O0 4 O -> Y1\n5-E-CL0 5 Cl -> Y2\nLINK 1-FE 4-O0\nLINK 2-FE 4-O0\n')
        restart = XYZ(*radii_files())
        restart.path = str(self.work)
        restart.hasMetal = True
        restart.createFinalMol2(str(self.root))
        for name, atomtype, charge in [('FE1', 'M1', 0.3), ('M21', 'M2', 0.4), ('CU1', 'M3', 0.2),
                                       ('D1', 'Y1', -0.5), ('E1', 'Y2', -0.4)]:
            atom = self.mol2_atom(name)
            self.assertEqual(atom[5], atomtype)
            self.assertEqual(atom[7], name)
            self.assertAlmostEqual(float(atom[8]), charge)

    def test_single_letter_metal_does_not_overwrite_ligand(self):
        # K collides with the 11th component's default residue name.
        self.input.write_text('11\nK plus separated atoms\nK 0 0 0\n' +
                              ''.join(f'Cl {i * 4} 0 0\n' for i in range(1, 11)))
        self.xyz.prepareMCPB(str(self.input))
        self.assertEqual(len(set(self.xyz.filenames)), 11)
        self.assertEqual((self.work / 'K.pdb').read_text().split()[2], 'K')
        self.assertTrue(all(len(line) == 78 for line in
                            (self.work / 'Full_PDB.pdb').read_text().splitlines()[:-1]))

    def test_pdb_labels_stay_unique_at_column_limit(self):
        for symbol, count in [('CL', 101), ('H', 1001)]:
            labels = {self.xyz._atomName(symbol, i) for i in range(count)}
            self.assertEqual(len(labels), count)
            self.assertLessEqual(max(map(len, labels)), 4)

    def test_mcpb_failure_is_reported(self):
        with patch('subprocess.run') as run:
            run.return_value.returncode = 1
            self.assertEqual(self.amber.runMCPB('1'), 0)
