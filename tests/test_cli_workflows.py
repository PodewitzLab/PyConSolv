"""Public CLI, unattended jobs and recovery after failed runs."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest
from unittest.mock import patch

from PyConSolv import __version__
from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.amber import amberInterface
from PyConSolv.misc.Task import Task
from PyConSolv.misc.counterion import Counterion
from PyConSolv.misc.headless import load_config, write_charges
from PyConSolv.pyconsolv import main
from tests.helpers import REFERENCE, SAMPLE_XYZ, TempDir, src_root


class TestCLI(unittest.TestCase):
    def setUp(self):
        tmp = TempDir()
        self.root = Path(tmp.__enter__())
        self.addCleanup(tmp.__exit__, None, None, None)
        self.xyz = self.root / 'water.xyz'
        self.xyz.write_text(SAMPLE_XYZ)
        self.job = self.root / 'job.json'
        self.job.write_text('{}')
        prompts = patch('builtins.input', side_effect=AssertionError('unexpected prompt'))
        prompts.start()
        self.addCleanup(prompts.stop)

    def test_no_display_or_tk_and_orca_failure_exit_status(self):
        program = '''import sys
sys.modules["tkinter"] = None
from PyConSolv.pyconsolv import main
main()
'''
        env = dict(os.environ, PATH='', DISPLAY='', PYTHONPATH=os.pathsep.join(
            [src_root(), os.environ.get('PYTHONPATH', '')]))
        def invoke(*args):
            return subprocess.run([sys.executable, '-c', program, *args], env=env, cwd=self.root,
                                  stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=30)
        version = invoke('--version')
        self.assertEqual(version.returncode, 0)
        self.assertIn(__version__, version.stdout)
        self.assertIn('--resp-engine', invoke('--help').stdout)
        result = invoke('water.xyz', '--headless', '-mem', '3456', '-d', 'N')
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn('ORCA was not found', result.stdout)
        self.assertNotIn('Traceback', result.stderr)
        self.assertEqual((self.root / 'pyconsolv.restart').read_text(), 'setup')
        deck = (self.root / 'orca_calculations/opt/orca_opt.inp').read_text()
        self.assertIn('%maxcore 3456', deck)
        self.assertNotIn('D4', deck)

    def test_amber_defaults_and_job_file(self):
        argsfile = self.root / 'args'
        argsfile.write_text(f'{self.xyz}\n--config\n{self.job}\n--noopt\n')
        with patch.object(PyConSolv, 'run', autospec=True, return_value=1) as run:
            main(['@' + str(argsfile)])
        self.assertEqual(run.call_args.args[0].headless, {})
        self.assertEqual(run.call_args.args[0].resp_engine, 'multiwfn')
        self.assertEqual(run.call_args.kwargs['memory'], 2000)
        self.assertFalse(run.call_args.kwargs['opt'])

    def test_charmm_and_fragment_dispatch(self):
        common = [str(self.xyz), '-ff', 'charmm', '--headless', '--resp-engine', 'internal',
                  '--memory', '5000', '-p', '4', '-d', 'none']
        with patch.object(PyConSolv, 'runCharmm', autospec=True, return_value=1) as run:
            main(common)
        self.assertEqual(run.call_args.args[0].resp_engine, 'internal')
        self.assertEqual(run.call_args.kwargs['dsp'], '')
        self.assertEqual(run.call_args.kwargs['memory'], 5000)
        with patch.object(Task, 'fragment', autospec=True, return_value=1) as fragment:
            main(common + ['-f', '-r', '3.2', '--fragment-charge', '-1', '--fragment-multiplicity', '2'])
        self.assertEqual(fragment.call_args.args[0].headless, {})
        self.assertEqual(fragment.call_args.kwargs['forcefield'], 'charmm')
        self.assertEqual(fragment.call_args.kwargs['radius'], 3.2)
        self.assertEqual(fragment.call_args.kwargs['fragment_charge'], -1)
        self.assertEqual(fragment.call_args.kwargs['fragment_multiplicity'], 2)

    def test_invalid_options_stop_before_setup(self):
        for args in (['-mem', '0'], ['--cpu', '-1'], ['-r', 'nan'], ['-rst'],
                     ['--fragment-charge', '2'], ['-a'], ['-ff', 'charmm', '-rst'],
                     ['--charge-method', 'water-interaction']):
            with self.subTest(args=args), self.assertRaises(SystemExit) as failure:
                main([str(self.xyz), '--headless', *args])
            self.assertNotEqual(failure.exception.code, 0)
        self.assertFalse((self.root / 'input.xyz').exists())

    def test_job_validation_and_relative_paths(self):
        for invalid in ([], {'overwrit': True}, {'overwrite': 'false'},
                        {'fragment_charges': [1, 0]}, {'substructure': {'wrong': 1}}):
            self.job.write_text(json.dumps(invalid))
            with self.assertRaises(ValueError):
                load_config(self.job)
        self.job.write_text('{"solvent_xyz":"water.xyz"}')
        self.assertEqual(load_config(self.job)['solvent_xyz'], str(self.xyz))

    def test_fragment_charges_by_name(self):
        files = ['CU.pdb', 'M2.pdb', 'C.pdb']
        for values in ({}, {'CU': 1, 'M2': 2, 'C': -1},
                       {'CU': 1.5, 'M2': 1.5, 'C': -3}, {'CU': True, 'M2': 2, 'C': -3}):
            with self.assertRaises(ValueError):
                write_charges(self.root, files, values, 0)
        write_charges(self.root, files, {'C': -3, 'M2': 2, 'CU': 1}, 0)
        self.assertEqual((self.root / 'chargeMap.dat').read_text(), 'CU 1\nM2 2\nC -3\n')
        write_charges(self.root, ['A.pdb'], {}, -1)
        self.assertEqual((self.root / 'chargeMap.dat').read_text(), 'A -1\n')

    def test_native_counterion_matches_both_tleap_templates(self):
        for name in ('mol', 'LIG'):
            path = self.root / 'LIG_tleap.in'
            if name == 'mol':
                shutil.copyfile(Path(REFERENCE, 'MCPB_setup/LIG_tleap.in'), path)
            else:
                amberInterface(str(self.root)).tleapNoMetalSolv(str(self.root))
            self.assertTrue(Counterion().applyItem('Cl-', path, path, self.root, name, 2))
            text = path.read_text()
            self.assertEqual(text.count('addions '), 1)
            self.assertIn(f'addions {name} CL 2', text)
            self.assertLess(text.index('solvatebox'), text.index('addions '))
            self.assertNotIn('CL.mol2', text)

    def test_restart_keeps_counterion_and_uses_absolute_box_size(self):
        source = self.root / 'pt.xyz'
        shutil.copyfile(Path(REFERENCE, 'input.xyz'), source)
        job = PyConSolv(source, headless={'counterion': 'Cl-', 'counterion_count': 2})
        self.assertTrue(job.setup(charge=2))
        leap = Path(job.MCPB, 'LIG_tleap.in')
        shutil.copyfile(Path(REFERENCE, 'MCPB_setup/LIG_tleap.in'), leap)
        job.restarter.write('mcpb')
        for _ in range(2):
            resumed = PyConSolv(source, headless={})
            resumed.checkRestart()
            self.assertTrue(resumed.setup(charge=2))
            with patch.object(amberInterface, 'runTleap', return_value=0):
                self.assertEqual(resumed.tleap('Water', 12), 0)
            self.assertEqual(leap.read_text().count('addions mol CL 2'), 1)
            self.assertIn('solvatebox mol TIP3PBOX 12.0', leap.read_text())

    def test_custom_solvent_reusable_without_touching_installation(self):
        source = self.root / 'SLV_param'
        source.mkdir()
        for name in ('SLV.mol2', 'SLV.frcmod'):
            (source / name).write_text(name)
        destination = self.root / 'saved-solvent'
        job = PyConSolv(self.xyz, headless={'solvent_xyz': str(self.xyz), 'epsilon': 78.4,
                                            'refrac': 1.33, 'save_solvent': str(destination)})
        with patch('PyConSolv.ConfGen.solventParametrizer') as param:
            job.prepareSolvent('PBE0', 'def2-SVP', '', 3, 2500)
            saved = PyConSolv(self.xyz, headless={'load_solvent': str(destination)})
            self.assertTrue(saved.setup(cpcm='custom'))
            param.assert_called_once()
        self.assertEqual(saved.epsilon, 78.4)
        self.assertEqual(saved.refrac, 1.33)
        self.assertEqual(Path(saved.MCPB, 'SLV.mol2').read_text(), 'SLV.mol2')

    def test_headless_restraint_roundtrip_and_restart_protection(self):
        job = PyConSolv(self.xyz, headless={'restraints': [
            {'atoms': [1, 3], 'offset': -0.5, 'width': 0.1}]})
        self.assertTrue(job.setup())
        job.checkRT()
        record = json.loads((self.root / 'restraints').read_text())
        self.assertEqual(record, {'atoms': [1, 3], 'offset': -0.5, 'width': 0.1, 'force': 30})
        with self.assertRaises(FileExistsError):
            job.setup()
        with self.assertRaises(ValueError):
            job._addRestraint({'atoms': [0, 3]})

    def test_resp_wrong_order_or_total_is_rejected(self):
        job = PyConSolv(self.xyz, resp_engine='internal', headless={})
        shutil.copyfile(self.xyz, self.root / 'orca_opt.xyz')
        with patch('PyConSolv.interfaces.resp.fit_orca_resp'):
            for first in ('N 0 0 0 -0.8', 'O 0 0 0 -0.7', 'O 0 0 0 nan'):
                (self.root / 'orca_opt.molden.chg').write_text(first + '\nH 0 0 0 0.4\nH 0 0 0 0.4\n')
                with self.assertRaises(ValueError):
                    job._runRESP(self.root, 'orca_opt', 2)
