"""Integration checks with local subprocesses and a private, simulated Slurm queue."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.cgenff import CGenFFInterface
from PyConSolv.misc import regional_jobs
from PyConSolv.misc.regional_jobs import (
    executable_key, restore_artifacts, run_jobs, store_artifacts, write_job_inputs,
)

REFERENCE = Path(__file__).resolve().parent / 'TestReference'

_CALC = """from pathlib import Path
import sys
p = Path('regional')
p.mkdir()
(p/'parameters').write_text(Path('model.xyz').read_text() + sys.argv[1])
(p/'empty.log').touch()
with open('runs', 'a') as f:
    f.write('x')
"""


class TestJobs(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory(prefix='PyConSolv queue ')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cache = self.root / 'cache'
        self.inputs = {'model.xyz': (REFERENCE / 'input.xyz').read_text(), 'job.json': '{"charge": 0}'}

    def job(self, name='region 1'):
        directory = self.root / name
        inputs = write_job_inputs(directory, self.inputs)
        return dict(directory=str(directory), command=[sys.executable, '-c', _CALC, "test ' $VAR; echo t"],
                    inputs=inputs, outputs=['regional'], cpu=4, memory=3456,
                    key={'method': 'PBE0', 'basis': 'def2-SVP'})

    def test_local_parallelism_and_order(self):
        first, second = self.job(), self.job('region 2')
        # Both processes must enter their workdirs before either can finish.
        for job, other in [(first, second), (second, first)]:
            job['command'][2] = _CALC + """
import time
Path('ready').touch()
deadline = time.monotonic() + 10
while not Path(sys.argv[2], 'ready').exists():
    if time.monotonic() > deadline:
        sys.exit(4)
    time.sleep(0.01)
"""
            job['command'].append(other['directory'])
        self.assertEqual(run_jobs([first, second], workers=2), ['ran', 'ran'])
        self.assertEqual(run_jobs([first, self.job('region 3')], workers=2), ['resumed', 'ran'])
        for job in (first, second):
            result = Path(job['directory'], 'regional/parameters')
            self.assertEqual(result.read_text(), self.inputs['model.xyz'] + job['command'][3])

    def test_concurrent_controllers_serialize_identical_jobs(self):
        job = self.job()
        with ThreadPoolExecutor(max_workers=2) as pool:
            statuses = list(pool.map(run_jobs, ([job], [job])))
        self.assertCountEqual(statuses, [['ran'], ['resumed']])
        self.assertEqual(Path(job['directory'], 'runs').read_text(), 'x')

    def test_portable_cache_and_changed_chemistry(self):
        first, second = self.job(), self.job('region 2')
        self.assertEqual(run_jobs([first], cache=self.cache), ['ran'])
        self.assertEqual(run_jobs([second], cache=self.cache), ['cached'])
        root = Path(second['directory'])
        self.assertFalse((root / 'runs').exists())
        # The local copy is neither a symlink nor a hard link to cached data.
        result = root / 'regional/parameters'
        result.write_text('broken')
        self.assertEqual(run_jobs([second], cache=self.cache), ['cached'])
        self.assertEqual(result.read_text(), self.inputs['model.xyz'] + second['command'][3])
        second['key']['basis'] = 'def2-TZVP'
        self.assertEqual(run_jobs([second], cache=self.cache), ['ran'])
        self.assertEqual(run_jobs([second], cache=self.cache), ['resumed'])
        (root / 'model.xyz').write_text(self.inputs['model.xyz'].replace('Pt ', 'Pd '))
        self.assertEqual(run_jobs([second], cache=self.cache), ['ran'])
        self.assertIn('Pd ', result.read_text())
        self.assertEqual((root / 'runs').read_text(), 'xx')

    def test_incomplete_or_corrupt_cache_is_not_reused(self):
        self.assertEqual(run_jobs([self.job()], cache=self.cache), ['ran'])
        entry = next(p for p in self.cache.iterdir() if p.is_dir())
        (entry / 'files/regional/parameters').write_text('corrupt')
        self.assertEqual(run_jobs([self.job('region 2')], cache=self.cache), ['ran'])
        (entry / 'manifest.json').write_text('invalid')
        self.assertEqual(run_jobs([self.job('region 3')], cache=self.cache), ['ran'])
        self.assertEqual(run_jobs([self.job('region 4')], cache=self.cache), ['cached'])

    def test_ligand_artifacts(self):
        job = self.job()
        root = Path(job['directory'])
        outputs = ['lig.mol2', 'lig.frcmod']
        for name in outputs:
            (root / name).write_text('fixture' + name)
        store_artifacts(self.cache, root, outputs, job['key'])
        dest = self.root / 'other'
        self.assertFalse(restore_artifacts(self.cache, dest, outputs, {'method': 'other'}))
        self.assertTrue(restore_artifacts(self.cache, dest, outputs, job['key']))
        for name in outputs:
            self.assertEqual((dest / name).read_bytes(), (root / name).read_bytes())

    def test_reject_unsafe_paths_and_settings_before_launch(self):
        job = self.job()
        root = Path(job['directory'])
        for changes in (dict(outputs=['../other']), dict(outputs=['model.xyz']),
                        dict(outputs=['regional', 'regional/file']), dict(outputs=['regional.log']),
                        dict(cpu=False), dict(memory=0), dict(command=[])):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                run_jobs([{**job, **changes}])
        for settings in (dict(workers=0), dict(scheduler='unknown'), dict(slurm={'unknown': 1}),
                         dict(slurm={'time': '00:05:00\nextra'}), dict(slurm={'poll_seconds': -1})):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                run_jobs([job], **settings)
        with self.assertRaises(ValueError):
            run_jobs([job, job])
        with self.assertRaises(ValueError):
            run_jobs([job], cache=root / 'regional/cache')
        (root / 'regional').symlink_to(self.root)
        with self.assertRaises(ValueError):
            run_jobs([job])
        self.assertFalse((root / 'runs').exists())

    def test_reject_failed_stale_missing_or_changed_artifacts(self):
        job = self.job()
        root = Path(job['directory'])
        self.assertEqual(run_jobs([job]), ['ran'])
        for program, exception in [('raise SystemExit(2)', RuntimeError),
                                   ('pass', FileNotFoundError),
                                   ('import os; os.mkdir("regional")', ValueError),
                                   (_CALC + 'Path("model.xyz").write_text("unexpected")', RuntimeError)]:
            job['command'][2] = program
            with self.subTest(program=program), self.assertRaises(exception):
                run_jobs([job], cache=self.cache)
            self.assertFalse((root / '.pyconsolv-done.json').exists())
        self.assertTrue(list((root / '.pyconsolv-history').glob('*/regional/parameters')))

    def simulate(self, name, program):
        file = self.root / name
        file.write_text('#!/bin/sh\n' + program)
        file.chmod(0o700)

    def test_amber_ligand_cache_on_cisplatin(self):
        # Replay recorded Antechamber and Parmchk2 outputs with genuine XYZ parsing,
        # fragment and ion generation, residue mapping and MCPB input generation.
        self.addCleanup(os.chdir, os.getcwd())
        self.simulate('antechamber', """echo "$6" >> ran
/bin/cp "$REFERENCE/$8" "$8"
""")
        self.simulate('parmchk2', """echo "$4" >> ran
/bin/cp "$REFERENCE/$4" "$4"
""")
        charges = {'PT': 2, 'B': 0, 'C': 0, 'D': -1, 'E': -1}
        def replay(name):
            root = self.root / name
            work = root / 'MCPB_setup'
            opt = root / 'orca_calculations/opt'
            work.mkdir(parents=True)
            opt.mkdir(parents=True)
            shutil.copyfile(REFERENCE / 'orca_calculations/opt/orca_opt.xyz', opt / 'orca_opt.xyz')
            shutil.copyfile(REFERENCE / 'input.xyz', root / 'input.xyz')
            job = PyConSolv(root / 'input.xyz', headless={'fragment_charges': charges, 'cache': self.cache})
            job.restarter = Mock()
            self.assertEqual(job.antechamber(), 1)
            self.assertIn('naa_mol2files B.mol2 C.mol2 D.mol2 E.mol2', (work / 'input.in').read_text())
            for output in ('B.mol2', 'C.mol2', 'B.frcmod', 'C.frcmod', 'D.frcmod', 'E.frcmod'):
                self.assertEqual((work / output).read_bytes(), (REFERENCE / 'MCPB_setup' / output).read_bytes())
            return (work / 'ran').read_text().splitlines() if (work / 'ran').exists() else []

        with patch.dict(os.environ, PATH=str(self.root), REFERENCE=str(REFERENCE / 'MCPB_setup')):
            self.assertCountEqual(replay('first'), ['B.pdb', 'C.pdb', 'B.frcmod', 'C.frcmod', 'D.frcmod', 'E.frcmod'])
            self.assertEqual(replay('repeat'), [])
            charges.update(B=1, PT=1)
            self.assertEqual(replay('changed charge'), ['B.pdb', 'B.frcmod'])

    def test_cgenff_cache_and_executable_fingerprint(self):
        mol2 = self.root / 'B.mol2'
        shutil.copyfile(REFERENCE / 'MCPB_setup/B.mol2', mol2)
        program = """echo x >> ran
echo 'read rtf card append
RESI B 0
ATOM N1 NG3 -1.02
ATOM H2 HGP1 0.34
ATOM H3 HGP1 0.34
ATOM H4 HGP1 0.34
END' > "$2"
"""
        self.simulate('cgenff', program)
        exe = self.root / 'cgenff'
        key = executable_key([exe, self.root / 'missing'])
        self.assertIsNone(json.loads(json.dumps(key))[str(self.root / 'missing')])
        engine = CGenFFInterface(str(exe))
        engine.cache = self.cache
        out = Path(engine.parametrize(mol2))
        stream = out.read_bytes()
        out.unlink()
        self.assertEqual(engine.parametrize(mol2), str(out))
        self.assertEqual(out.read_bytes(), stream)
        self.assertEqual(engine.last_str, str(out))
        self.assertEqual(engine.status, 1)
        self.assertEqual((self.root / 'ran').read_text().splitlines(), ['x'])
        self.simulate('cgenff', program + '# revised tool\n')
        self.assertNotEqual(executable_key([exe])[str(exe)], key[str(exe)])
        engine.parametrize(mol2)
        mol2.write_text(mol2.read_text().replace('-0.9030', '-0.9050'))
        engine.parametrize(mol2)
        self.assertEqual((self.root / 'ran').read_text().splitlines(), ['x'] * 3)
        self.simulate('cgenff', ': > "$2"\n')
        self.assertEqual(engine.parametrize(mol2), '')
        self.assertIsNone(engine.last_str)
        self.assertEqual(engine.status, 0)

    def simulated_queue(self):
        # No process launched by a test can invoke a real scheduler.
        env = patch.dict(os.environ, PATH=str(self.root))
        env.start()
        self.addCleanup(env.stop)
        (self.root / 'mv').symlink_to('/bin/mv')
        self.simulate('sbatch', """printf '%s\\n' "$@" >> submissions
for script in "$@"; do :; done
/bin/cp "$script" queued.sh
echo '173;test-cluster'
""")
        self.simulate('squeue', 'echo RUNNING\n')
        self.simulate('sacct', 'exit 1\n')
        return dict(scheduler='slurm', slurm={'partition': 'chem', 'time': '1-12:00:00',
                                            'qos': 'test', 'poll_seconds': .01})

    def test_slurm_submit_and_poll(self):
        settings = self.simulated_queue()
        job = self.job()
        root = Path(job['directory'])
        self.simulate('squeue', '/bin/sh queued.sh > regional.log\necho RUNNING\n')
        self.assertEqual(run_jobs([job], **settings), ['ran'])
        args = (root / 'submissions').read_text().splitlines()
        for arg in ('--ntasks=4', '--cpus-per-task=1', '--mem-per-cpu=3456M',
                    '--partition=chem', '--time=1-12:00:00', '--qos=test', '--parsable'):
            self.assertIn(arg, args)
        self.assertEqual((root / 'regional/parameters').read_text(),
                         self.inputs['model.xyz'] + job['command'][3])
        self.assertEqual(run_jobs([job], **settings), ['resumed'])
        self.assertFalse((root / '.pyconsolv-pending.json').exists())

    def test_pyscf_slurm_allocation_uses_threads(self):
        settings = self.simulated_queue()
        job = dict(self.job(), threaded=True)
        self.simulate('squeue', '/bin/sh queued.sh > regional.log\necho RUNNING\n')
        self.assertEqual(run_jobs([job], **settings), ['ran'])
        args = (Path(job['directory']) / 'submissions').read_text().splitlines()
        for arg in ('--ntasks=1', '--cpus-per-task=4', '--mem-per-cpu=3456M'):
            self.assertIn(arg, args)

    def test_slurm_interruption_recovery_and_pending_inputs(self):
        settings = self.simulated_queue()
        job = self.job()
        root = Path(job['directory'])
        self.simulate('squeue', 'exit 3\n')
        with self.assertRaisesRegex(RuntimeError, 'Cannot verify SLURM job 173'):
            run_jobs([job], **settings)
        pending = root / '.pyconsolv-pending.json'
        self.assertEqual(json.loads(pending.read_text())['id'], '173')
        # Repeated input staging is safe but cannot change a queued calculation.
        write_job_inputs(root, self.inputs)
        for files in ({**self.inputs, 'model.xyz': 'changed'}, {'model.xyz': self.inputs['model.xyz']}):
            with self.assertRaisesRegex(RuntimeError, 'pending SLURM'):
                write_job_inputs(root, files)
        self.assertEqual((root / 'model.xyz').read_text(), self.inputs['model.xyz'])
        with self.assertRaisesRegex(RuntimeError, 'Inputs changed'):
            run_jobs([{**job, 'memory': 7654}], **settings)
        # Simulate the original queued job finishing while the controller is offline.
        subprocess.run(['/bin/sh', 'queued.sh'], cwd=root, check=True)
        self.assertEqual(run_jobs([job], **settings), ['ran'])
        self.assertEqual((root / 'submissions').read_text().count('--parsable'), 1)
        self.assertFalse(pending.exists())

    def test_slurm_rejected_killed_and_uncertain_submission(self):
        settings = self.simulated_queue()
        job = self.job()
        pending = Path(job['directory'], '.pyconsolv-pending.json')
        self.simulate('squeue', 'exit 1\n')
        self.simulate('sacct', 'echo "173|TIMEOUT"\n')
        with self.assertRaisesRegex(RuntimeError, 'TIMEOUT'):
            run_jobs([job], **settings)
        self.assertFalse(pending.exists())
        self.simulate('sbatch', 'exit 1\n')
        with self.assertRaisesRegex(RuntimeError, 'sbatch rejected'):
            run_jobs([job], **settings)
        self.assertFalse(pending.exists())
        self.simulate('sbatch', 'echo unexpected\n')
        with self.assertRaisesRegex(RuntimeError, 'Unknown sbatch'):
            run_jobs([job], **settings)
        self.assertTrue(pending.exists())
        self.simulate('sbatch', 'exit 1\n')
        with self.assertRaisesRegex(RuntimeError, 'Check job pyconsolv-'):
            run_jobs([job], **settings)

    def test_slurm_interrupted_publication_and_failed_command(self):
        settings = self.simulated_queue()
        job = self.job()
        root = Path(job['directory'])
        self.simulate('squeue', '/bin/sh queued.sh > regional.log\necho RUNNING\n')
        write = regional_jobs._write

        def interrupt(path, data):
            if path.name == '.pyconsolv-done.json':
                raise KeyboardInterrupt
            write(path, data)

        with patch.object(regional_jobs, '_write', interrupt), self.assertRaises(KeyboardInterrupt):
            run_jobs([job], **settings)
        self.assertEqual(run_jobs([job], **settings), ['ran'])
        self.assertEqual((root / 'runs').read_text(), 'x')
        job['command'][2] = 'raise SystemExit(29)'
        with self.assertRaisesRegex(RuntimeError, 'exit code 29'):
            run_jobs([job], **settings)
        self.assertFalse((root / '.pyconsolv-pending.json').exists())
        self.assertFalse((root / '.pyconsolv-done.json').exists())
