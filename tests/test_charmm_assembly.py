"""Test CHARMM assembly with ParmEd, using small synthetic force-field files."""
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import parmed as pmd

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.calculate import Calculation
from PyConSolv.interfaces.charmm import CharmmInterface, DB_DIR
from PyConSolv.interfaces.fftk import parseOrcaHessian
from PyConSolv.misc.charmm_formats import xyzToCharmmPDB
from PyConSolv.misc.inputparser import XYZ
from tests.helpers import radii_files

BASE_RTF = """* Synthetic CHARMM types
*
36 1
MASS -1 CLA 35.45
MASS -1 SOD 22.99
MASS -1 OT 15.999
MASS -1 HT 1.008
MASS -1 NG 14.007
MASS -1 CG 12.011
RESI CLA -1.0
GROUP
ATOM CLA CLA -1.0
RESI SOD 1.0
GROUP
ATOM SOD SOD 1.0
RESI TIP3 0.0
GROUP
ATOM OH2 OT -0.834
ATOM H1 HT 0.417
ATOM H2 HT 0.417
BOND OH2 H1 OH2 H2
END
"""
BASE_PRM = """* Synthetic nonbonded and water parameters
*
BONDS
OT HT 450 0.957
ANGLES
HT OT HT 55 104.52
NONBONDED
OT  0 -0.15 1.78
HT  0 -0.05 0.22
CLA 0 -0.15 2.0
SOD 0 -0.12 1.3
NG  0 -0.20 1.6
CG  0 -0.10 1.5
END
"""
LIGAND = """read rtf card append
* Ligand
*
36 1
RESI LIG 0.0
GROUP
ATOM C4 CG 0.2
ATOM N3 NG -0.2
BOND C4 N3
END
read para card flex append
* Ligand
*
BONDS
CG NG 350 1.4
END
"""


class TestCharmmAssembly(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='CHARMM job ')
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.iface = CharmmInterface(temp.name)
        for name, contents in [('base.rtf', BASE_RTF), ('base.prm', BASE_PRM)]:
            path = self.directory / name
            path.write_text(contents)
            self.iface.base_files.append(str(path))

    def geometry(self, text):
        source = self.directory / 'input.xyz'
        source.write_text(text)
        self.pdb = xyzToCharmmPDB(source, self.directory / 'ligand.pdb')
        xyz = XYZ(*radii_files())
        xyz.readXYZ(source)
        xyz.calculateDistanceMatrix()
        xyz.generateAdjacencyMatrix()
        xyz.generateLinkList()
        return xyz

    def hessian(self, n):
        # Distinguishable interatomic blocks, in ORCA's five-column layout.
        dim = 3*n
        matrix = np.zeros((dim, dim))
        for i in range(n):
            for j in range(i):
                block = (i+j+1) * 0.01 * np.eye(3)
                matrix[3*i:3*i+3, 3*j:3*j+3] = matrix[3*j:3*j+3, 3*i:3*i+3] = -block
                for a in (i, j):
                    matrix[3*a:3*a+3, 3*a:3*a+3] += block
        path = self.directory / 'orca_freq.hess'
        with path.open('w') as stream:
            print('$hessian', dim, sep='\n', file=stream)
            for i in range(0, dim, 5):
                print(*range(i, min(i+5, dim)), file=stream)
                for j, row in enumerate(matrix):
                    print(j, *row[i:i+5], file=stream)
            print('$end', file=stream)
        np.testing.assert_allclose(parseOrcaHessian(path), matrix)
        return path

    def reload(self, psf, pdb):
        params = pmd.charmm.CharmmParameterSet(*self.iface.base_files,
                      str(self.directory / 'system.rtf'), str(self.directory / 'system.prm'))
        structure = pmd.charmm.CharmmPsfFile(psf)
        structure.load_parameters(params)
        coords = pmd.formats.PDBFile.parse(pdb, skip_bonds=True)
        self.assertEqual([a.name for a in coords.atoms], [a.name for a in structure.atoms])
        return structure, coords

    def test_two_metals_bridge_and_packed_box(self):
        xyz = self.geometry('3\nbridge\nFe -1.8 0 0\nFe 1.9 0 0\nCl 0 1 0\n')
        iface = self.iface
        with patch('subprocess.run', side_effect=AssertionError('No organic ligand')):
            rtf, types, bonds, metals = iface.assembleSolute(xyz, self.pdb, [(0, 2), (1, 2)], 1)
        self.assertEqual(types, ['MFE', 'MFE2', 'CLA'])
        iface.fitMetalCenters(xyz, self.hessian(3), types, bonds, metals)
        iface.applyRESPCharges(rtf, [0.8, 0.9, -0.7], target_total=1)
        iface.mergeParameters()
        dry, coords = self.reload(*iface.buildPSF(self.pdb))
        self.assertEqual([atom.type for atom in dry.atoms], types)
        self.assertEqual([atom.charge for atom in dry.atoms], [0.8, 0.9, -0.7])
        np.testing.assert_allclose(coords.coordinates, xyz.coords)
        self.assertEqual(len(dry.bonds), 2)
        self.assertNotEqual(dry.bonds[0].type.k, dry.bonds[1].type.k)
        self.assertEqual(len(dry.angles), 1)
        self.assertGreater(dry.angles[0].type.k, 0)

        packed = self.directory / 'packed.pdb'
        with packed.open('w') as stream:
            for path in (Path(iface.pdb), Path(DB_DIR, 'water_tip3p.pdb'), Path(DB_DIR, 'ion_cla.pdb')):
                for line in path.read_text().splitlines():
                    if line.startswith(('ATOM', 'HETATM')):
                        print(line, file=stream)
            print('END', file=stream)
        iface.packmol.box = [30, 31, 32, 90, 90, 90]
        with patch.object(iface.packmol, 'buildBox', return_value=str(packed)) as pack:
            wet, coords = self.reload(*iface.solvate(concentration=0))
        self.assertEqual(pack.call_args.kwargs['solute_charge'], 1)
        self.assertEqual([a.type for a in wet.atoms], types + ['OT', 'HT', 'HT', 'CLA'])
        self.assertAlmostEqual(sum(a.charge for a in wet.atoms), 0)
        self.assertEqual(len(wet.bonds), 4)
        self.assertEqual(len(wet.angles), 2)
        np.testing.assert_allclose(coords.box, iface.packmol.box)

    def test_cgenff_reordered_atoms_and_metal_torsion(self):
        xyz = self.geometry('4\nmixed metals\nFe 0 0 0\nCu 2 0 0\nN 2 2 0\nC 2 2 1.4\n')
        def convert(command, **kwargs):
            if command[0] == 'antechamber':
                source = Path(command[command.index('-i')+1])
                self.assertEqual([line[12:16].strip() for line in source.read_text().splitlines()
                                  if line.startswith('ATOM')], ['N3', 'C4'])
                Path(command[command.index('-o')+1]).touch()
            else:
                self.assertEqual(Path(command[0]).name, 'cgenff')
                Path(command[command.index('-f')+1]).write_text(LIGAND)
            return unittest.mock.Mock(returncode=0)
        iface = self.iface
        with patch('subprocess.run', side_effect=convert):
            rtf, types, bonds, metals = iface.assembleSolute(xyz, self.pdb, [(0, 1), (1, 2)], 0)
        self.assertEqual(types, ['MFE', 'MCU', 'NG', 'CG'])
        iface.fitMetalCenters(xyz, self.hessian(4), types, bonds, metals)
        iface.mergeParameters()
        dry, _ = self.reload(*iface.buildPSF(self.pdb))
        self.assertEqual([atom.type for atom in dry.atoms], types)
        self.assertEqual([atom.charge for atom in dry.atoms], [0, 0, -0.2, 0.2])
        self.assertEqual(len(dry.angles), 2)
        self.assertEqual(len(dry.bonds), 3)
        self.assertEqual(len(dry.dihedrals), 1)
        self.assertEqual(dry.dihedrals[0].type[0].phi_k, 0)

    @unittest.skipUnless(shutil.which('packmol'), 'Requires Packmol on PATH')
    def test_real_packmol_in_job_directory_with_spaces(self):
        source = self.directory / 'bridge.xyz'
        source.write_text('3\nbridge\nFe -1.8 0 0\nFe 1.9 0 0\nCl 0 1 0\n')
        job = PyConSolv(str(source), headless={}, resp_engine='internal')

        def dependencies(interface):
            interface.base_files = self.iface.base_files
            return interface.packmol.checkpath()

        def run_orca(calculation, freq, opt, resume):
            self.assertTrue(freq)
            root = Path(calculation.path)
            shutil.copyfile(root / 'opt/input.xyz', root / 'opt/orca_opt.xyz')
            shutil.copyfile(root / 'opt/input.xyz', root / 'freq/input.xyz')
            shutil.copyfile(self.hessian(3), root / 'freq/orca_freq.hess')
            return 1

        def run_resp(directory, stem, charge):
            self.assertEqual(stem, 'orca_freq')
            self.assertEqual(charge, 1)
            Path(directory, stem + '.molden.chg').write_text(
                'Fe -1.8 0 0 0.8\nFe 1.9 0 0 0.9\nCl 0 1 0 -0.7\n')

        with patch.object(CharmmInterface, 'checkDependencies', dependencies), \
                patch.object(Calculation, 'run', run_orca), \
                patch('PyConSolv.interfaces.resp.fit_orca_resp', run_resp):
            self.assertEqual(job.runCharmm(charge=1, box=5, ion_concentration=0), 1)
        self.directory = self.directory / 'charmm_setup'
        wet, coords = self.reload(str(self.directory / 'solvated.psf'),
                                  str(self.directory / 'solvated.pdb'))
        self.assertEqual([a.type for a in wet.atoms[:3]], ['MFE', 'MFE2', 'CLA'])
        self.assertEqual([a.charge for a in wet.atoms[:3]], [0.8, 0.9, -0.7])
        self.assertEqual(len(wet.atoms), 3 + 50 * 3 + 1)
        self.assertEqual(wet.atoms[-1].type, 'CLA')
        self.assertAlmostEqual(sum(atom.charge for atom in wet.atoms), 0)
        np.testing.assert_allclose(coords.box[:3], [13.7, 11., 10.])

    def test_fragment_reordered_repeated_metals_and_caps(self):
        full = self.geometry('3\nbridge\nFe -1.8 0 0\nFe 1.9 0 0\nCl 0 1 0\n')
        frag = self.geometry('4\ncapped\nFe 1.9 0 0\nFe -1.8 0 0\nCl 0 1 0\nH 0 2 0\n')
        args = full, self.hessian(4), ['MFE', 'MFE2', 'CLA'], [(0, 2), (1, 2)], [0, 1]
        with self.assertRaisesRegex(ValueError, 'Inconsistent'):
            self.iface.fitMetalCenters(*args, fragment=(frag, [0, 0, 2, None]))
        with self.assertRaisesRegex(ValueError, 'excludes'):
            self.iface.fitMetalCenters(*args, fragment=(frag, [1, 0, None, None]))
        self.iface.fitMetalCenters(*args, fragment=(frag, [1, 0, 2, None]))
        params = pmd.charmm.CharmmParameterSet(*self.iface.base_files,
                                              *self.iface.rtf_files, *self.iface.prm_files)
        self.assertAlmostEqual(params.bond_types['MFE', 'CLA'].req, np.hypot(1.8, 1), places=4)
        self.assertAlmostEqual(params.bond_types['MFE2', 'CLA'].req, np.hypot(1.9, 1), places=4)
        self.assertNotIn('H', params.atom_types_str)

    def test_bad_hessian_rows_and_columns_rejected(self):
        path = self.directory / 'bad.hess'
        for chunk in ('0 1 2\n0 0 0\n', '0 1 2\n1 1 2 3\n', '0 1 1\n', '0 1 2\n'):
            path.write_text('$hessian\n3\n' + chunk)
            with self.assertRaisesRegex(ValueError, 'Hessian'):
                parseOrcaHessian(path)

    def test_equivalent_geometry_merged_and_cis_trans_conflict_rejected(self):
        xyz = self.geometry('4\nsquare planar subset\nFe 0 0 0\nCl 2 0 0\nCl 0 2 0\nCl -2 0 0\n')
        hessian = self.hessian(4)
        args = xyz, hessian, ['MFE', 'CLA', 'CLA', 'CLA']
        self.iface.fitMetalCenters(*args, [(0, 1), (0, 2)], [0])
        params = (self.directory / 'fftk_metal.prm').read_text()
        terms = params.split('BONDS\n')[1].split('ANGLES\n')[0]
        self.assertEqual(len([s for s in terms.splitlines() if s.startswith('CLA ')]), 1)
        with self.assertRaisesRegex(ValueError, 'Incompatible geometries'):
            self.iface.fitMetalCenters(*args, [(0, 1), (0, 2), (0, 3)], [0])
