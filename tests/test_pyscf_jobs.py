"""Interchange and restart tests for PySCF with the production file readers."""
from importlib.util import find_spec
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from PyConSolv.interfaces.fftk import parseOrcaHessian
from PyConSolv.interfaces.openmm_engine import _reference_spectrum
from PyConSolv.interfaces.pyscf_jobs import run_pyscf, verify_pyscf
from PyConSolv.misc.outgen import Faker
from tests.helpers import REFERENCE, SAMPLE_XYZ


@unittest.skipUnless(find_spec('pyscf'), 'Optional PySCF backend tests')
class TestPySCFJobs(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory(prefix='pyscf job ')
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        qm = self.root / 'orca_calculations'
        self.opt, self.freq = qm / 'opt', qm / 'freq'
        self.opt.mkdir(parents=True)
        self.freq.mkdir()
        (self.opt / 'input.xyz').write_text(SAMPLE_XYZ)
        self.settings = dict(method='HF', basis='sto-3g', charge=0, multiplicity=1, cpu=1, memory=800)

    def test_water_optimization_and_hessian(self):
        state = run_pyscf(self.root, self.settings, opt=True, freq=True)
        self.assertEqual(state['inputs']['backend']['name'], 'pyscf')
        self.assertAlmostEqual(state['energy_hartree'], -74.9659, delta=0.001)
        self.assertEqual(state, json.loads((self.freq / 'pyscf.json').read_text()))
        self.assertEqual((self.opt / 'orca_opt.xyz').read_bytes(), (self.freq / 'input.xyz').read_bytes())
        self.assertFalse(any(self.root.rglob('*.gbw')))
        self.assertFalse(any(self.root.rglob('orca_*.out')))
        xyz = np.loadtxt(self.freq / 'input.xyz', skiprows=2, usecols=(1, 2, 3))
        np.testing.assert_allclose(np.linalg.norm(xyz[1:] - xyz[0], axis=1), 0.989, atol=0.002)
        data = np.loadtxt(self.freq / 'orca_freq.molden.chg', usecols=(1, 2, 3, 4))
        np.testing.assert_allclose(data[:, :3], xyz, atol=1e-10)
        self.assertAlmostEqual(data[:, 3].sum(), 0, places=9)
        self.assertLess(data[0, 3], 0)
        hess = self.freq / 'orca_freq.hess'
        h = parseOrcaHessian(hess)
        self.assertEqual(h.shape, (9, 9))
        np.testing.assert_allclose(h.T, h, atol=1e-8)
        # Exercise the same Hessian coordinate and unit checks used for OpenMM.
        modes = _reference_spectrum(np.array([15.999, 1.008, 1.008]), hess,
                                    ['O', 'H', 'H'], [0, 1, 2], xyz)
        self.assertEqual(len(modes), 3)
        # RHF/STO-3G reference from the analytic PySCF Hessian at this minimum.
        np.testing.assert_allclose(modes, [2169.85, 4139.64, 4390.67], atol=5)
        convert = Faker(str(self.freq))
        convert.fakecrds()
        convert.fakeforce()
        lower = (self.freq / 'fakechk.fchk').read_text().split('Cartesian Force Constants')[1]
        np.testing.assert_allclose(np.fromstring(lower.split('\n', 1)[1], sep=' '),
                                   h[np.tril_indices(9)], atol=1e-8, rtol=1e-6)
        with patch('PyConSolv.interfaces.pyscf_engine.calculate') as calculate:
            self.assertEqual(run_pyscf(self.root, self.settings, opt=True, freq=True), state)
            calculate.assert_not_called()
            self.assertEqual(verify_pyscf(self.root, self.settings, opt=True, freq=True), state)
            hess.write_text('broken')
            with self.assertRaisesRegex(ValueError, 'changed'):
                verify_pyscf(self.root, self.settings, opt=True, freq=True)
            calculate.side_effect = RuntimeError('frequency stage failed')
            with self.assertRaisesRegex(RuntimeError, 'frequency stage failed'):
                run_pyscf(self.root, self.settings, opt=True, freq=True)
            calculate.assert_called_once()
            self.assertTrue(calculate.call_args.kwargs['hessian'])
            self.assertFalse((self.freq / 'pyscf.json').exists())
            self.assertTrue((self.opt / 'pyscf.json').exists())

    def test_cisplatin_single_point(self):
        source = Path(REFERENCE, 'input.xyz')
        (self.opt / 'input.xyz').write_bytes(source.read_bytes())
        self.settings.update(basis={'default': 'sto-3g', 'Pt': 'lanl2dz'}, ecp={'Pt': 'lanl2dz'})
        state = run_pyscf(self.root, self.settings, opt=False, freq=False)
        self.assertAlmostEqual(state['energy_hartree'], -1138.60579, delta=0.001)
        data = np.loadtxt(self.opt / 'orca_opt.molden.chg', dtype=str)
        self.assertEqual(data[:, 0].tolist(), ['Pt', 'N', 'H', 'H', 'H', 'N', 'H', 'H', 'H', 'Cl', 'Cl'])
        np.testing.assert_allclose(data[:, 1:4].astype(float),
                                   np.loadtxt(source, skiprows=2, usecols=(1, 2, 3)), atol=1e-10)
        self.assertAlmostEqual(data[:, 4].astype(float).sum(), 0, places=9)
        self.assertFalse((self.freq / 'orca_freq.hess').exists())
        self.settings.update(method='PBE0')
        with self.assertRaisesRegex(ValueError, 'changed'):
            verify_pyscf(self.root, self.settings, opt=False, freq=False)

    def test_embedded_hydrogens_only_and_changed_field(self):
        field = self.opt / 'environment.pc'
        field.write_text('1\n-0.1 3.0 0 0\n')
        with patch('PyConSolv.interfaces.pyscf_engine.calculate') as calculate:
            xyz = np.loadtxt(self.opt / 'input.xyz', skiprows=2, usecols=(1, 2, 3))
            calculate.return_value = dict(energy=-74., coordinates=xyz)
            run_pyscf(self.root, self.settings, opt=True, freq=False, hydrogens_only=True,
                      fit_charges=False)
            options = calculate.call_args.kwargs
            self.assertEqual(options['optimize'], 'hydrogens')
            self.assertFalse(options['resp'])
            np.testing.assert_allclose(options['point_charges'], [[-.1, 3., 0., 0.]])
            self.assertFalse((self.opt / 'orca_opt.molden.chg').exists())
            field.write_text('1\n0.1 3.0 0 0\n')
            with self.assertRaisesRegex(ValueError, 'changed'):
                verify_pyscf(self.root, self.settings, opt=True, freq=False, hydrogens_only=True,
                             fit_charges=False)
            for bad in ['2\n0.1 3 0 0\n', '1\nnan 3 0 0\n', '1\n0.1 3 0\n']:
                field.write_text(bad)
                with self.assertRaisesRegex(ValueError, 'embedding|point count'):
                    run_pyscf(self.root, self.settings, opt=False, freq=False)
            calculate.assert_called_once()

    def test_fixed_geometry_hessian_avoids_duplicate_scf(self):
        xyz = np.loadtxt(self.opt / 'input.xyz', skiprows=2, usecols=(1, 2, 3))
        with patch('PyConSolv.interfaces.pyscf_engine.calculate') as calculate:
            calculate.return_value = dict(energy=-74., coordinates=xyz, hessian=np.eye(9))
            run_pyscf(self.root, self.settings, opt=False, freq=True, fit_charges=False)
            verify_pyscf(self.root, self.settings, opt=False, freq=True, fit_charges=False)
            calculate.assert_called_once()
            self.assertTrue(calculate.call_args.kwargs['hessian'])
            self.assertFalse(calculate.call_args.kwargs['resp'])
            self.assertEqual((self.freq / 'input.xyz').read_bytes(), (self.opt / 'input.xyz').read_bytes())
            (self.opt / 'input.xyz').write_text('modified')
            with self.assertRaisesRegex(ValueError, 'changed'):
                verify_pyscf(self.root, self.settings, opt=False, freq=True, fit_charges=False)

    def test_bad_output_has_no_completion_record(self):
        xyz = np.loadtxt(self.opt / 'input.xyz', skiprows=2, usecols=(1, 2, 3))
        with patch('PyConSolv.interfaces.pyscf_engine.calculate') as calculate:
            for charges in [[0., 0.], [0., 0., 1.], [0., 0., np.nan]]:
                calculate.return_value = dict(energy=-74., coordinates=xyz, charges=charges)
                with self.assertRaisesRegex(ValueError, 'Invalid RESP'):
                    run_pyscf(self.root, self.settings, opt=False, freq=False)
                self.assertFalse((self.opt / 'pyscf.json').exists())
                self.assertFalse((self.opt / 'orca_opt.molden.chg').exists())
