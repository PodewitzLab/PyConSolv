"""Backend selection, public examples and stage handoffs."""
from contextlib import redirect_stderr
from importlib.util import find_spec
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.fftk import parseOrcaHessian
from PyConSolv.misc.headless import load_config
from PyConSolv.pyconsolv import main
from tests.helpers import REFERENCE, src_root


DOCS = Path(__file__).resolve().parents[1] / 'docs'
requires_pyscf = unittest.skipUnless(find_spec('pyscf'), 'Install the PySCF extra')


class TestBackends(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.xyz = self.root / 'water.xyz'
        shutil.copyfile(DOCS / 'water.xyz', self.xyz)
        self.argv = [str(self.xyz), '--headless', '--qm-backend', 'pyscf',
                     '--method', 'HF', '--basis', 'sto-3g', '--cpu', '1']
        self.qm = self.root / 'orca_calculations'

    def reject(self, args, reason):
        error = StringIO()
        with redirect_stderr(error), self.assertRaises(SystemExit) as failure:
            main(args)
        self.assertIn(reason, error.getvalue())
        self.assertEqual(failure.exception.code, 1)

    def test_examples_and_selection(self):
        for name in ('cisplatin', 'pyscf-cisplatin', 'diplatinum', 'openmm-smoke'):
            with self.subTest(name=name):
                self.assertIsInstance(load_config(DOCS / (name + '.json')), dict)
        self.reject(self.argv + ['--resp-engine', 'multiwfn'], 'internal RESP')
        self.reject(self.argv + ['--dispersion', 'D4'], 'dispersion')
        self.reject(self.argv + ['--qm-only', '--openmm'], 'standalone')
        self.reject(self.argv + ['-ff', 'charmm', '--charge-method', 'water-interaction'], 'ORCA')
        self.reject(self.argv + ['--qmmm', '--analyze'], 'ORCA')
        self.reject([str(self.xyz), '--config', str(DOCS / 'pyscf-cisplatin.json'),
                     '--qm-backend', 'orca'], 'pyscf settings')
        self.assertFalse(self.qm.exists())

    @requires_pyscf
    def test_real_qm_only_resume_and_guard(self):
        args = self.argv + ['--qm-only']
        with patch.dict(os.environ, PATH=''):
            main(args)
        self.assertFalse(any(self.qm.rglob('*.inp')))
        self.assertFalse(any(self.qm.rglob('*.gbw')))
        freq = self.qm / 'freq'
        hess = parseOrcaHessian(freq / 'orca_freq.hess')
        self.assertEqual(hess.shape, (9, 9))
        q = np.loadtxt(freq / 'orca_freq.molden.chg', usecols=4)
        self.assertLess(q[0], 0)
        self.assertAlmostEqual(q.sum(), 0, places=8)
        with patch('PyConSolv.interfaces.pyscf_engine.calculate') as solve:
            main(args)
            self.reject(args + ['--basis', '6-31g'], 'changed')
            self.reject([str(self.xyz), '--headless', '--qm-only'], 'backend changed')
            self.reject(self.argv, 'Cannot mix')
            self.xyz.write_text(self.xyz.read_text().replace('0.757', '0.827'))
            self.reject(args, 'input changed')
            solve.assert_not_called()

    @requires_pyscf
    def test_pyscf_to_amber_and_openmm_dispatch(self):
        # Exercise a fresh non-metal SP and the actual PySCF charge reader.
        # Stop at the absent AMBER tools and verify the alternative MD dispatch.
        def fit(conf, cpu):
            return conf._runRESP(str(self.qm / 'opt'), 'orca_opt', cpu)

        with (patch.object(PyConSolv, 'antechamber', return_value=1),
              patch.object(PyConSolv, 'multiwfn', autospec=True, side_effect=fit),
              patch.object(PyConSolv, 'MCPB_script', return_value=1),
              patch.object(PyConSolv, 'tleap', return_value=1),
              patch.object(PyConSolv, 'equilibration') as legacy,
              patch('PyConSolv.interfaces.openmm_engine._openmm'),
              patch('PyConSolv.interfaces.openmm_engine.run_openmm', return_value={'output': 'md'}) as md):
            main(self.argv + ['--noopt', '--engine', 'openmm'])
        legacy.assert_not_called()
        md.assert_called_once_with(self.root, 'amber')
        self.assertTrue((self.qm / 'opt/orca_opt.molden.chg').is_file())
        self.assertFalse((self.qm / 'freq/orca_freq.hess').exists())

    @requires_pyscf
    def test_two_independent_lif_models_with_real_pyscf(self):
        self.xyz.write_text('4\nTwo distant lithium fluoride molecules\n'
                            'Li 0 0 0\nF 1.56 0 0\nF 10 0 0\nLi 11.56 0 0\n')
        args = self.argv + ['--independent', '-ff', 'charmm', '--regional-resp', '--workers', '2',
                            '--fragment-charge', '0', '--fragment-multiplicity', '1']
        with (patch.dict(os.environ, PYTHONPATH=src_root()),
              patch.object(PyConSolv, 'runCharmm', autospec=True, return_value=1) as run):
            main(args)
        conf = run.call_args.args[0]
        self.assertEqual(len(conf.regional_models), 2)
        q = np.loadtxt(conf.regional_charges, usecols=4)
        self.assertGreater(q[0], 0.3)
        np.testing.assert_allclose(q, [q[0], -q[0], -q[0], q[0]], atol=.01)
        for folder, ids in conf.regional_models:
            self.assertEqual(len(ids), 2)
            result = json.loads((folder / 'orca_calculations/freq/pyscf.json').read_text())
            self.assertEqual(result['inputs']['backend']['name'], 'pyscf')
            self.assertLess(result['energy_hartree'], -100)
        self.assertFalse(self.qm.exists())

    @requires_pyscf
    def test_per_element_options_in_public_api(self):
        source = self.root / 'cisplatin.xyz'
        shutil.copyfile(Path(REFERENCE) / 'input.xyz', source)
        job = load_config(DOCS / 'pyscf-cisplatin.json')
        conf = PyConSolv(str(source), headless=job)
        self.assertTrue(conf.setup(method='HF', basis='sto-3g', cpu=1, opt=False))
        self.assertEqual(conf.qm_backend, 'pyscf')
        self.assertEqual(conf.resp_engine, 'internal')
        self.assertEqual(conf.pyscf_settings['basis'], {'default': 'sto-3g', 'Pt': 'lanl2dz'})
        self.assertEqual(conf.pyscf_settings['ecp'], {'Pt': 'lanl2dz'})
