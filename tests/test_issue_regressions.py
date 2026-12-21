"""Small regression cases for the public issue reports."""
import os
import numpy as np
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch, Mock

from PyConSolv.interfaces.calculate import Calculation, orca_executable
from PyConSolv.interfaces.multiWFN import MultiWfnInterface
from PyConSolv.interfaces.water_interaction import WaterInteractionCharges
from PyConSolv.misc.analysis import Analysis
from PyConSolv.misc.clustering import Cluster
from PyConSolv.misc.inputparser import XYZ
from PyConSolv.solvation import analyze, commands
from tests.helpers import radii_files


class IssueTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix='PyConSolv test ')
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_driver_override_and_companions(self):
        driver = self.root / 'orca6'
        driver.touch(mode=0o755)
        with patch.dict(os.environ, PYCONSOLV_ORCA=str(driver)):
            self.assertEqual(orca_executable(), str(driver.resolve()))
            self.assertEqual(WaterInteractionCharges(str(self.root)).orca_cmd, str(driver.resolve()))
            with self.assertRaises(FileNotFoundError):
                orca_executable('orca_vpot')
            helper = self.root / 'orca_vpot'
            helper.touch(mode=0o755)
            self.assertEqual(orca_executable('orca_vpot'), str(helper.resolve()))
        with patch.dict(os.environ, PYCONSOLV_ORCA='relative/orca'):
            with self.assertRaises(ValueError):
                orca_executable()

    def test_manual_frequency_restart_needs_current_artifacts(self):
        for folder in ('opt', 'freq'):
            (self.root / folder).mkdir()
        (self.root / 'opt/orca_opt.xyz').write_text('geometry')
        freq = self.root / 'freq'
        (freq / 'input.xyz').write_text('geometry')
        (freq / 'orca_freq.inp').write_text('! freq')
        (freq / 'orca_freq.gbw').write_text('gbw')
        hessian = freq / 'orca_freq.hess'
        hessian.write_text('hessian')
        (freq / 'orca_freq.out').write_text('ORCA TERMINATED NORMALLY')
        job = Calculation(self.root)
        job.orcapath = 'orca'
        with patch('subprocess.run', return_value=Mock(returncode=1)) as run:
            job.calculate('freq', resume=True)
            run.assert_not_called()
            self.assertEqual(job.status, 1)
            os.utime(hessian, (1, 1))
            job.calculate('freq', resume=True)
            run.assert_called_once()
            self.assertEqual(job.status, 0)

    def test_failed_converter_cannot_poison_next_restart(self):
        (self.root / 'orca_freq.out').write_text('ORCA TERMINATED NORMALLY')
        (self.root / 'orca_freq.gbw').write_text('gbw')
        molden = self.root / 'orca_freq.molden.input'

        def fail(*args, **kwargs):
            molden.write_text('truncated')
            return Mock(returncode=1)

        job = MultiWfnInterface(str(self.root))
        with patch('PyConSolv.interfaces.multiWFN.orca_executable', return_value='orca_2mkl'), \
                patch('subprocess.run', side_effect=fail) as run:
            self.assertFalse(job._ensure_molden())
            self.assertFalse(job._ensure_molden())
            self.assertEqual(run.call_count, 2)
            self.assertFalse(molden.exists())

    def test_large_ligand_and_boron_residue(self):
        xyz = XYZ(*radii_files())
        xyz.atoms = ['Pt', 'B'] + ['C'] * 112 + ['Cl', 'Cl']
        xyz.connected = [[0], list(range(1, 116))]
        names = list(xyz._residueNames())
        self.assertEqual(names, ['PT', 'M2'])
        xyz.coords = np.zeros((116, 3))
        xyz.createPDB()
        xyz.writePDBFiles(self.root.as_posix())
        records = (self.root / 'Full_PDB.pdb').read_text().splitlines()
        self.assertEqual([line[12:16].strip() for line in records[114:116]], ['Cl1', 'Cl2'])
        self.assertEqual(records[1][76:78].strip(), 'B')
        self.assertEqual(records[1][17:20].strip(), 'M2')
        labels = [xyz._atomName('Cl', i) for i in range(1, 117)]
        self.assertEqual(len(set(labels)), 116)
        self.assertTrue(all(len(name) <= 4 for name in labels))
        self.assertEqual(labels[99], 'ClA0')

    def test_multiple_single_atom_ligands_keep_distinct_charges(self):
        xyz = XYZ(*radii_files())
        source = self.root / 'input.xyz'
        source.write_text('3\nions\nPt 0 0 0\nCl -2.3 0 0\nCl 2.3 0 0\n')
        xyz.prepareMCPB(str(source))
        (self.root / 'chargeMap.dat').write_text('C -0.8\nPT 2\nB -1.2\n')
        xyz.writeMol2Files()
        rows = [(self.root / name).read_text().split('@<TRIPOS>ATOM\n')[1].splitlines()[0].split()
                for name in ('B.mol2', 'C.mol2')]
        self.assertNotEqual(rows[0][1], rows[1][1])
        self.assertEqual([float(row[-1]) for row in rows], [-1.2, -0.8])

    def test_native_trajectory_path_and_dotted_basename(self):
        self.addCleanup(os.chdir, Path.cwd())
        job = Analysis(str(self.root / 'sim.01.nc'), '1,2', options={})
        self.assertEqual(Path(job.homefolder), self.root)
        self.assertEqual(job.simname, 'sim.01')

    def test_density_peaks_selects_centers(self):
        deck = Cluster('dpeaks', options={'epsilon': 1.5}).createInput()
        self.assertIn('dpeaks epsilon 1.5 choosepoints auto', deck)

    def test_solvation_input(self):
        deck = commands(':1-4', ':WAT', snapshots=True)
        self.assertIn('watershell :1-4 out shells.dat', deck)
        self.assertIn('lie interaction :1-4 :WAT', deck)
        self.assertIn('(:1-4<:3.4)', deck)
        self.assertNotIn('maskpdb', commands(':1', ':WAT'))
        for args in [(':1', ':1'), (':1\nrun', ':WAT'), (':1', ':WAT', 5, 4),
                     (':1', ':WAT', 3, 5, float('nan'))]:
            with self.assertRaises(ValueError):
                commands(*args)

    def test_trajectory_outputs(self):
        top, traj = self.root / 'solv.prmtop', self.root / 'traj.nc'
        top.touch()
        traj.touch()
        results = self.root / 'analysis'

        def fake(cmd, cwd, **kwargs):
            self.assertEqual(cmd[1:5], ['-p', str(top.resolve()), '-y', str(traj.resolve())])
            (cwd / 'shells.dat').write_text('#Frame inner outer\n1 2 3\n')
            (cwd / 'interaction.dat').write_text('1 -50 2\n')
            return Mock(returncode=0)

        deck = commands(':1', ':WAT')
        with patch('subprocess.run', side_effect=fake):
            self.assertEqual(analyze(top, traj, results, deck), 1)
            with self.assertRaises(FileExistsError):
                analyze(top, traj, results, deck)
        with patch('subprocess.run', return_value=Mock(returncode=0)):
            with self.assertRaisesRegex(RuntimeError, 'Missing'):
                analyze(top, traj, self.root / 'empty', deck)
