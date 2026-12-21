"""Integration checks with recorded cisplatin data and idealized copper acetate."""
from pathlib import Path
import shutil
import unittest
from unittest.mock import patch

import numpy as np
import parmed as pmd

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.amber import amberInterface
from PyConSolv.interfaces.fftk import parseOrcaHessian, seminarioBond
from PyConSolv.misc.fragmenting import Fragmentor
from PyConSolv.misc.inputparser import XYZ
from PyConSolv.misc.outgen import Faker
from tests.helpers import REFERENCE, TempDir, radii_files

REFERENCE = Path(REFERENCE)
FREQ = REFERENCE / 'orca_calculations/freq'


def copper_acetate():
    """Idealized Cu2(OAc)4 paddlewheel with four equivalent bridging acetates."""
    lines = ['30', 'Cu2(OAc)4, idealized, angstrom', 'Cu 0 0 1.31', 'Cu 0 0 -1.31']
    for x, y in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        for atom, r, t, z in [('O', 1.95, 0, 1.1), ('O', 1.95, 0, -1.1),
                              ('C', 2.56, 0, 0), ('C', 4.07, 0, 0),
                              ('H', 4.43, 1.03, 0), ('H', 4.43, -0.515, 0.892),
                              ('H', 4.43, -0.515, -0.892)]:
            lines.append(f'{atom} {x*r-y*t} {y*r+x*t} {z}')
    return '\n'.join(lines) + '\n'


class TestMolecules(unittest.TestCase):
    def test_cisplatin_orca_hessian_and_fchk(self):
        # The last 3N coordinates have a partial line. Check all of them (#64).
        coords = np.loadtxt(FREQ / 'input.xyz', skiprows=2, usecols=(1, 2, 3))
        hessian = parseOrcaHessian(FREQ / 'orca_freq.hess')
        self.assertEqual(hessian.shape, (33, 33))
        with TempDir() as d:
            for name in ('input.xyz', 'orca_freq.hess'):
                shutil.copyfile(FREQ / name, Path(d, name))
            faker = Faker(d)
            faker.fakecrds()
            faker.fakeforce()
            lines = Path(d, 'fakechk.fchk').read_text().splitlines()
            split = next(i for i, line in enumerate(lines) if line.startswith('Cartesian Force Constants'))
            for part, expected in [(lines[1:split], coords.flatten() * 1.88973),
                                   (lines[split+1:], hessian[np.tril_indices(33)])]:
                actual = np.asarray(' '.join(part).split(), dtype=float)
                np.testing.assert_allclose(actual, expected, rtol=1e-6)
        for donor, distance in ((1, 2.0701), (5, 2.0699), (9, 2.3510), (10, 2.3505)):
            force, req = seminarioBond(hessian, coords, 0, donor)
            self.assertAlmostEqual(req, distance, places=4)
            self.assertTrue(90 < force < 120)

    def test_cisplatin_amber_dry_and_solvated(self):
        ref = REFERENCE / 'MCPB_setup'
        for stage, count in [('dry', 11), ('solv', 6251)]:
            prefix = str(ref / ('LIG_' + stage))
            topology = pmd.load_file(prefix + '.prmtop', xyz=prefix + '.inpcrd')
            self.assertEqual(len(topology.atoms), count)
            self.assertEqual({a.idx for a in topology.atoms[0].bond_partners}, {1, 5, 9, 10})
            self.assertAlmostEqual(sum(a.charge for a in topology.atoms), 0, delta=1e-5)
            self.assertTrue(np.isfinite(topology.coordinates).all())

    def test_cisplatin_amber_restart_after_orca(self):
        with TempDir() as d:
            folder = Path(d)
            path = folder / 'cisplatin.xyz'
            shutil.copyfile(REFERENCE / 'input.xyz', path)
            conf = PyConSolv(path, headless={'fragment_charges': {'PT': 2, 'B': 0, 'C': 0, 'D': -1, 'E': -1}})
            self.assertEqual(conf.setup(), 1)
            freq = folder / 'orca_calculations/freq'
            for name in ('input.xyz', 'orca_freq.hess', 'orca_freq.molden.chg'):
                shutil.copyfile(FREQ / name, freq / name)
            shutil.copyfile(freq / 'input.xyz', folder / 'orca_calculations/opt/orca_opt.xyz')
            conf.restarter.write('orca')
            ref = REFERENCE / 'MCPB_setup'

            def ligand(name, charge):
                shutil.copyfile(ref / (name + '.mol2'), folder / 'MCPB_setup' / (name + '.mol2'))
                return 1

            def mcpb(step):
                if step == '1':
                    shutil.copyfile(ref / 'LIG_standard.fingerprint', folder / 'MCPB_setup/LIG_standard.fingerprint')
                elif step == '2':
                    shutil.copyfile(ref / 'LIG_mcpbpy.frcmod', folder / 'MCPB_setup/LIG_mcpbpy.frcmod')
                return 1

            conf = PyConSolv(path, headless=conf.headless)
            with patch('builtins.input', side_effect=AssertionError('unexpected prompt')), \
                    patch.object(amberInterface, 'antechamber', side_effect=ligand), \
                    patch.object(amberInterface, 'runParmchk2', return_value=1), \
                    patch.object(amberInterface, 'runMCPB', side_effect=mcpb) as steps, \
                    patch('PyConSolv.ConfGen.MultiWfnInterface.run', return_value=1), \
                    patch.object(conf, 'tleap', return_value=1), \
                    patch.object(conf, 'equilibration', return_value=1), \
                    patch.object(conf, 'prepareSimulation', return_value=1):
                self.assertEqual(conf.run(), 1)
            self.assertEqual([call.args[0] for call in steps.call_args_list], ['1', '2', '4'])
            charges = []
            for name in ('PT1', 'B1', 'C1', 'D1', 'E1'):
                data = (folder / f'MCPB_setup/{name}.mol2').read_text()
                atoms = data.split('@<TRIPOS>ATOM')[1].split('@<TRIPOS>BOND')[0]
                charges.extend(float(line.split()[-1]) for line in atoms.splitlines() if line.strip())
            expected = np.loadtxt(FREQ / 'orca_freq.molden.chg', usecols=4)
            np.testing.assert_allclose(charges, expected, atol=1e-6)

    def test_copper_acetate_two_centres_and_four_caps(self):
        with TempDir() as d:
            path = Path(d, 'cu2.xyz')
            path.write_text(copper_acetate())
            xyz = XYZ(*radii_files())
            xyz.prepareMCPB(str(path))
            self.assertEqual(xyz.filenames, ['CU.pdb', 'M2.pdb', 'C.pdb', 'D.pdb', 'E.pdb', 'F.pdb'])
            self.assertEqual(len(xyz.metalBonds), 8)
            fragment = Fragmentor(path, radius=2.2)
            fragment.checkBreakPoint()
            self.assertEqual(len(fragment.keep), 18)
            self.assertEqual(len(fragment.hydrogenate_list), 4)
            path.write_text(fragment.cutStructure())
            capped = XYZ(*radii_files())
            capped.prepareMCPB(str(path))
            self.assertEqual(len(capped.metalBonds), 8)
            self.assertEqual([len(c) for c in capped.connected], [1, 1, 4, 4, 4, 4])

    @unittest.skipUnless(shutil.which('packmol'), 'Requires Packmol on PATH')
    def test_packmol_solvates_recorded_cisplatin(self):
        from PyConSolv.interfaces.charmm import DB_DIR
        from PyConSolv.interfaces.packmol import PackmolInterface
        with TempDir() as d:
            solute = REFERENCE / 'MCPB_setup/LIG_dry.pdb'
            water = Path(DB_DIR, 'water_tip3p.pdb')
            box = PackmolInterface()
            path = box.buildBox(str(solute), [str(water)], d, padding=6)
            self.assertTrue(path)
            packed = pmd.formats.PDBFile.parse(path, skip_bonds=True)
            count = box.solventCount(np.prod(box.box[:3]), 18.015, 1)
            self.assertGreater(count, 100)
            self.assertEqual(len(packed.atoms), 11 + 3 * count)
            # Fixed packing must not distort or displace cisplatin.
            dry = pmd.formats.PDBFile.parse(str(solute), skip_bonds=True)
            np.testing.assert_allclose(packed.coordinates[:11], dry.coordinates, atol=0.001)
