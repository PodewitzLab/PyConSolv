"""Ranking dry CPPTRAJ representatives with the optional PySCF backend."""
from importlib.util import find_spec
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from PyConSolv.misc.analysis import Analysis
from PyConSolv.pyconsolv import main
from tests.helpers import TempDir


def water(index, oh_length):
    atoms = [('O', 0., 0.), ('H', oh_length, 0.), ('H', -.24, .927)]
    with Path(f'rep.c{index}.pdb').open('w') as stream:
        for i, (symbol, x, y) in enumerate(atoms, 1):
            stream.write(f'HETATM{i:5d} {symbol:<4} HOH A   1    {x:8.3f}{y:8.3f}{0:8.3f}'
                         f'  1.00  0.00          {symbol:>2}\n')


class TestPySCFAnalysis(unittest.TestCase):
    def setUp(self):
        tmp = TempDir()
        root = Path(tmp.__enter__())
        self.addCleanup(tmp.__exit__, None, None, None)
        self.job = Analysis(str(root / 'sim-01'), '1,2,3', options={'clusters': 2})
        self.job.pyscf_settings = dict(charge=0, multiplicity=1, method='HF', basis='sto-3g',
                                       memory=800, cpu=1, epsilon=None)
        Path('solvent').write_text('Water\n')
        water(1, 1.35)
        water(2, .957)
        cpptraj = patch.object(self.job.cpptraj, 'run')
        self.cpp = cpptraj.start()
        self.addCleanup(cpptraj.stop)

    def test_qmmm_requires_orca_before_clustering(self):
        with self.assertRaisesRegex(ValueError, 'ORCA'):
            self.job.run(qmmm=True)
        self.cpp.assert_not_called()

    def test_skip_energy_calculations(self):
        self.job.run(nosp=True)
        self.assertEqual(self.cpp.call_count, 4)
        self.assertFalse(Path('rep.c1').exists())
        self.assertFalse(Path('cluster_ranking.dat').exists())

    def test_cli_no_single_point_without_pyscf_installation(self):
        args = ['sim-01', '--analyze', '--headless', '--cluster', 'kmeans',
                '--mask', '1,2,3', '--qm-backend', 'pyscf', '--nosp']
        with (patch('PyConSolv.pyconsolv.pyscf_version', side_effect=AssertionError),
              patch('PyConSolv.misc.analysis.CPPtraj.run') as cpptraj):
            main(args)
        self.assertEqual(cpptraj.call_count, 4)
        self.assertFalse(Path('cluster_ranking.dat').exists())

    @unittest.skipUnless(find_spec('pyscf'), 'Install PySCF for the ranking integration test')
    def test_cli_uses_qm_options_for_ranking(self):
        Path('rep.c1.pdb').unlink()
        Path('job.json').write_text(json.dumps({'analysis': {'clusters': 1},
                                                'qm_backend': 'pyscf',
                                                'pyscf': {'basis_overrides': {'O': 'sto-3g'}}}))
        with patch('PyConSolv.misc.analysis.CPPtraj.run'):
            main(['sim-01', '--analyze', '--config', 'job.json', '--cluster', 'kmeans',
                  '--mask', '1,2,3', '--method', 'HF', '--basis', 'sto-3g',
                  '--cpu', '1', '--memory', '512'])
        record = json.loads(Path('rep.c2/pyscf.json').read_text())
        self.assertEqual(record['settings']['basis'], {'default': 'sto-3g', 'O': 'sto-3g'})
        self.assertEqual(record['settings']['memory'], 512)
        self.assertAlmostEqual(record['energy_hartree'], -74.963, delta=.002)

    @unittest.skipUnless(find_spec('pyscf'), 'Install PySCF to compare representative energies')
    def test_water_stretch_ranks_above_equilibrium(self):
        # The second representative is near equilibrium, the first has a stretched O-H bond.
        with (patch.object(self.job, 'checkORCAPath', side_effect=AssertionError),
              patch.object(self.job, 'checkORCAFile', side_effect=AssertionError)):
            self.job.run()
        first, second = self.job.rank
        self.assertEqual([first[0], second[0]], ['rep.c2', 'rep.c1'])
        self.assertAlmostEqual(first[1], -74.963, delta=.002)
        self.assertGreater(second[1] - first[1], .01)
        self.assertFalse(Path('rep.c1/orca_sp.inp').exists())
        self.assertEqual(Path('rep.c2/input.xyz').read_text().splitlines()[3], 'H 0.957 0.0 0.0')
        data = json.loads(Path('rep.c2/pyscf.json').read_text())
        self.assertEqual(data['settings'], self.job.pyscf_settings)
        self.assertEqual(data['energy_hartree'], first[1])
        table = Path('cluster_ranking.dat').read_text().splitlines()
        self.assertEqual(table[1].split()[0::3], ['rep.c2', '0.0'])
        self.assertAlmostEqual(float(table[2].split()[3]), (second[1] - first[1])*2625.5, places=2)

    def test_failed_calculation_does_not_rank(self):
        with (patch('PyConSolv.interfaces.pyscf_engine.calculate', return_value={'energy': float('nan')}),
              self.assertRaisesRegex(RuntimeError, 'Nonfinite')):
            self.job.run()
        self.assertFalse(Path('cluster_ranking.dat').exists())
        self.assertEqual(self.job.rank, [])

    def test_different_compositions_cannot_be_ranked(self):
        representative = Path('rep.c2.pdb')
        representative.write_text(representative.read_text().splitlines()[0] + '\n')
        with (patch('PyConSolv.interfaces.pyscf_engine.calculate', return_value={'energy': -74.9}) as calc,
              self.assertRaisesRegex(ValueError, 'composition')):
            self.job.run()
        calc.assert_called_once()
        self.assertFalse(Path('cluster_ranking.dat').exists())
