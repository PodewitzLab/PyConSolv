"""Regression tests at the ORCA / Multiwfn process boundary, without proprietary binaries."""
import os
from pathlib import Path
import shutil
import unittest
from unittest.mock import patch

from PyConSolv.interfaces.calculate import Calculation, orca_executable
from PyConSolv.interfaces.multiWFN import MultiWfnInterface
from PyConSolv.misc.analysis import Analysis
from PyConSolv.misc.clustering import Cluster
from PyConSolv.misc.counterionGen import counterionParametrizer
from PyConSolv.misc.filestructure import Setup
from PyConSolv.misc.solvenGen import solventParametrizer
from tests.helpers import REFERENCE, SAMPLE_XYZ, TempDir


ORCA = """case "$1" in
  orca_opt.inp) cp input.xyz orca_opt.xyz; echo opt > orca_opt.gbw ;;
  orca_freq.inp) echo hess > orca_freq.hess; echo freq > orca_freq.gbw ;;
  orca_sp.inp) echo "FINAL SINGLE POINT ENERGY    -100.500" ;;
  *) exit 2 ;;
esac
echo "ORCA TERMINATED NORMALLY"
"""


class TestOrcaWorkflow(unittest.TestCase):
    def setUp(self):
        tmp = TempDir()
        self.root = Path(tmp.__enter__())
        self.addCleanup(tmp.__exit__, None, None, None)
        self.binary = self.root / 'ORCA 6.1' / 'bin'
        self.binary.mkdir(parents=True)
        self.aliases = self.root / 'commands'
        self.aliases.mkdir()
        self.program('orca', ORCA)
        (self.aliases / 'orca').symlink_to(self.binary / 'orca')
        env = patch.dict(os.environ, PATH=str(self.aliases) + os.pathsep + os.environ['PATH'])
        env.start()
        self.addCleanup(env.stop)
        self.input = self.root / 'input.xyz'
        self.input.write_text(SAMPLE_XYZ)
        self.work = self.root / 'orca_calculations'
        self.freq = self.work / 'freq'
        self.opt = self.work / 'opt'

    def program(self, name, script):
        executable = (self.aliases if name == 'Multiwfn' else self.binary) / name
        executable.write_text('#!/bin/sh\nset -e\n' + script + '\n')
        executable.chmod(0o700)

    def setup_job(self):
        setup = Setup(self.input, memory=4321, overwrite=False, resp_engine='internal')
        setup.Method(method='r2SCAN-3c', basis='', DSP='N', CPU=7)
        self.assertEqual(setup.run(), 1)
        return Calculation(self.work)

    def test_orca6_absolute_path_and_decks_without_dispersion(self):
        previous = Path.cwd()
        job = self.setup_job()
        self.assertEqual(job.run(), 1)
        self.assertEqual(Path.cwd(), previous)
        self.assertEqual(orca_executable(), str(self.binary / 'orca'))
        self.assertEqual((self.freq / 'input.xyz').read_text(), SAMPLE_XYZ)
        for deck in [self.opt / 'orca_opt.inp', self.freq / 'orca_freq.inp',
                     self.root / 'simulation/orca_sp.inp']:
            lines = deck.read_text().splitlines()
            self.assertIn('! KeepDens', lines)
            self.assertEqual(lines[1].split(), ['!', 'r2SCAN-3c'])
            self.assertIn('%maxcore 4321', lines)
            self.assertIn('%PAL NPROCS 7 END', lines)
        self.assertIn(f"'{self.binary / 'orca'}'", (self.freq / 'run_calc.sh').read_text())

    def test_nonzero_exit_cannot_resume_as_success(self):
        job = self.setup_job()
        self.program('orca', ORCA + 'exit 1')
        self.assertEqual(job.run(), 0)
        self.assertFalse((self.freq / 'orca_freq.out').exists())
        self.program('orca', ORCA)
        self.assertEqual(job.run(resume=True), 1)
        self.assertTrue((self.freq / 'orca_freq.hess').exists())

    def test_frequency_failure_even_on_zero_exit_and_manual_restart(self):
        job = self.setup_job()
        self.program('orca', 'if [ "$1" = orca_freq.inp ]; then echo "Out of memory"; exit 0; fi\n' + ORCA)
        self.assertEqual(job.run(), 0)
        self.assertEqual(MultiWfnInterface(self.freq).run(), 0)
        (self.freq / 'orca_freq.gbw').write_text('freq')
        (self.freq / 'orca_freq.hess').write_text('hess')
        (self.freq / 'orca_freq.out').write_text('ORCA TERMINATED NORMALLY\n')
        with patch('subprocess.run', side_effect=AssertionError('unexpected ORCA rerun')):
            self.assertEqual(job.run(resume=True), 1)

    def test_missing_or_unchanged_hessian_is_failure(self):
        job = self.setup_job()
        self.assertEqual(job.run(), 1)
        self.program('orca', 'echo "ORCA TERMINATED NORMALLY"')
        job.calculate('freq')
        self.assertEqual(job.status, 0)
        (self.freq / 'orca_freq.hess').unlink()
        job.calculate('freq', resume=True)
        self.assertEqual(job.status, 0)

    def test_single_point_retains_input_geometry(self):
        job = self.setup_job()
        self.program('orca', 'echo opt > orca_opt.gbw\necho "ORCA TERMINATED NORMALLY"')
        self.assertEqual(job.run(opt=False, freq=False), 1)
        self.assertEqual((self.opt / 'orca_opt.xyz').read_text(), SAMPLE_XYZ)
        self.assertFalse((self.freq / 'orca_freq.out').exists())

    def test_missing_molden_is_recovered_and_alternate_chg_name_normalized(self):
        self.assertEqual(self.setup_job().run(), 1)
        self.program('orca_2mkl', 'test "$2" = "-molden"\necho molden > "$1.molden.input"')
        self.program('Multiwfn', '''test "$2" = 7
read source
test "$source" = ./orca_freq.molden.input
test -s "$source"
echo "O 0 0 0 -0.8" > orca_freq.chg
echo "H 0 0 0 0.4" >> orca_freq.chg
echo "H 0 0 0 0.4" >> orca_freq.chg''')
        interface = MultiWfnInterface(self.freq)
        self.assertEqual(interface.run(7), 1)
        self.assertEqual((self.freq / 'orca_freq.molden.chg').read_bytes(),
                         (self.freq / 'orca_freq.chg').read_bytes())
        self.program('Multiwfn', 'exit 0')
        self.assertEqual(interface.run(7), 0)
        self.assertFalse((self.freq / 'orca_freq.molden.chg').exists())

    def test_stale_molden_and_missing_converter_output_are_rejected(self):
        self.assertEqual(self.setup_job().run(), 1)
        molden = self.freq / 'orca_freq.molden.input'
        molden.write_text('stale')
        os.utime(molden, (1, 1))
        self.program('orca_2mkl', 'exit 0')
        self.assertEqual(MultiWfnInterface(self.freq).run(), 0)
        self.assertFalse(molden.exists())

    def test_setup_overwrite_scoped_to_job_directories(self):
        self.setup_job()
        (self.root / 'keep').mkdir()
        note = self.root / 'keep' / 'notes.txt'
        note.write_text('keep')
        setup = Setup(self.input, overwrite=False)
        setup.Method()
        with self.assertRaises(FileExistsError):
            setup.run()
        setup.overwrite = True
        self.assertEqual(setup.run(), 1)
        self.assertEqual(note.read_text(), 'keep')
        self.assertEqual(self.input.read_text(), SAMPLE_XYZ)

    def test_solvent_and_counterion_cache_isolated_and_validated(self):
        def fake_amber(job, charge):
            folder = Path(job.outpath)
            (folder / 'A.mol2').write_text('''@<TRIPOS>MOLECULE
A
3 2 1 0 0
SMALL
bcc
@<TRIPOS>ATOM
1 O1 0 0 0 o 1 A 0.0
2 H1 1 0 0 h 1 A 0.0
3 H2 0 1 0 h 1 A 0.0
@<TRIPOS>BOND
1 1 2 1
2 1 3 1
''')
            (folder / 'A.frcmod').write_text('parameters')

        def fit(folder, stem, charge):
            (folder / f'{stem}.molden.chg').write_text(f'O 0 0 0 {charge-0.8}\nH 1 0 0 0.4\nH 0 1 0 0.4\n')

        options = dict(memory=4001, CPU=6, DSP='none', resp_engine='internal', cpcm='Water')
        (self.root / 'done').touch()  # legacy shared sentinel must not suppress both jobs
        with patch('PyConSolv.interfaces.resp.fit_orca_resp', side_effect=fit) as fit_mock, \
                patch('PyConSolv.misc.parametrizerInterface.Parametrizer.runAntechamber', fake_amber):
            solventParametrizer(self.input).run(**options)
            counterionParametrizer(self.input).run(charge=-1, **options)
            self.assertEqual(fit_mock.call_count, 2)
            for name in ('SLV', 'CTI'):
                folder = self.root / (name + '_param')
                self.assertTrue((folder / 'done').exists())
                deck = (folder / (name + 'opt') / 'orca_opt.inp').read_text()
                self.assertIn('%maxcore 4001', deck)
                self.assertIn('%PAL NPROCS 6 END', deck)
                self.assertIn('! KeepDens', deck)
                self.assertNotIn('D4', deck)
            solventParametrizer(self.input).run(**options)
            self.assertEqual(fit_mock.call_count, 2)
            (self.root / 'SLV_param/SLV.frcmod').unlink()
            solventParametrizer(self.input).run(**options)
            self.assertEqual(fit_mock.call_count, 3)
            solventParametrizer(self.input).run(method='BP86', **options)
            self.assertEqual(fit_mock.call_count, 4)

    def test_headless_clustering_and_ranking(self):
        (self.root / 'solvent').write_text('Water\n')
        (self.root / 'orca_sp.inp').write_text('! SP\n%MAXCORE 1111\n')
        for n in (1, 2):
            shutil.copyfile(Path(REFERENCE) / 'MCPB_setup/Full_PDB.pdb', self.root / f'rep.c{n}.pdb')
        analysis = Analysis(str(self.root / 'sim-01'), '1,2', memory=4567,
                            options={'clusters': 2, 'sieve': 5})
        with patch('builtins.input', side_effect=AssertionError('unexpected prompt')), \
                patch.object(analysis.cpptraj, 'run') as cpp:
            analysis.run()
        self.assertEqual(cpp.call_count, 4)
        self.assertIn('kmeans clusters 2', Path('cluster_kmeans.in').read_text())
        self.assertIn('sieve 5', Path('cluster_kmeans.in').read_text())
        self.assertIn('strip :WAT', Path('dry_sim.in').read_text())
        self.assertIn('align @1,2 first', Path('align_dry.in').read_text())
        self.assertEqual(Path('rep.c1/orca_sp.inp').read_text(), '! SP\n%maxcore 4567\n')
        self.assertEqual(Path('rep.c1/input.xyz').read_text().splitlines()[2], 'Pt -2.88 0.137 0.18')
        self.assertEqual(Path('cluster_ranking.dat').read_text().splitlines(),
                         ['Cluster Energy', 'rep.c1 -100.5 Ha 0.0 kJ/mol', 'rep.c2 -100.5 Ha 0.0 kJ/mol'])

    def test_headless_clustering_methods_and_validation(self):
        self.assertIn('hieragglo clusters 10 averagelinkage', Cluster('hierarchical', options={}).createInput())
        self.assertIn('dpeaks epsilon 1.5', Cluster('dpeaks', options={'epsilon': 1.5}).createInput())
        config = {'minpoints': 5, 'epsilon': 1.5, 'kdist': 3}
        deck = Cluster('dbscan', 'gromacs', options=config).createInput()
        self.assertIn('dbscan minpoints 5 epsilon 1.5 kdist 3', deck)
        self.assertIn('LIG_dry.top', deck)
        self.assertIn('dry_aligned.xtc', deck)
        with self.assertRaisesRegex(ValueError, 'minpoints'):
            Cluster('dbscan', options={}).createInput()
        with self.assertRaisesRegex(ValueError, 'positive'):
            Cluster('kmeans', options={'sieve': 0}).createInput()

    def test_bad_custom_charges_are_not_cached(self):
        for records in ('H 1 0 0 0.4\nH 0 1 0 0.4\nO 0 0 0 -0.8\n',
                        'O 0 0 0 -0.8\nH 1 0 0 0.4\nH 0 1 0 nan\n',
                        'O 0 0 0 0.2\nH 1 0 0 0.4\nH 0 1 0 0.4\n'):
            def fit(folder, stem, charge):
                (folder / f'{stem}.molden.chg').write_text(records)
            with self.subTest(records=records), patch('PyConSolv.interfaces.resp.fit_orca_resp', side_effect=fit):
                job = solventParametrizer(self.input)
                with self.assertRaisesRegex(ValueError, 'RESP'):
                    job.run(resp_engine='internal')
                self.assertFalse((self.root / 'SLV_param/done').exists())

    def test_ecp_molden_correction_uses_effective_nuclear_charge(self):
        reference = Path(REFERENCE) / 'orca_calculations/freq'
        shutil.copyfile(reference / 'orca_freq.out', self.root / 'orca_freq.out')
        molden = self.root / 'orca_freq.molden.input'
        shutil.copyfile(reference / 'orca_freq.molden.input_no_ECP', molden)
        MultiWfnInterface(self.root).ECPcheck()
        rows = molden.read_text().split('[Atoms] AU')[1].split('[GTO]')[0].strip().splitlines()
        self.assertEqual([int(row.split()[2]) for row in rows],
                         [18, 7, 1, 1, 1, 7, 1, 1, 1, 17, 17])

    def test_failed_analysis_does_not_rank_incomplete_energy(self):
        shutil.copyfile(Path(REFERENCE) / 'MCPB_setup/Full_PDB.pdb', self.root / 'rep.c1.pdb')
        self.program('orca', 'echo "FINAL SINGLE POINT ENERGY    -100.500"')
        analysis = Analysis(str(self.root / 'sim-01'), '1,2', options={})
        Path('orca_sp.inp').write_text('! SP\n')
        with patch.object(analysis.cpptraj, 'run'), self.assertRaisesRegex(RuntimeError, 'ORCA failed'):
            analysis.run()
        self.assertFalse(Path('cluster_ranking.dat').exists())
        self.assertEqual(analysis.rank, [])

    def test_qmmm_memory_and_multiplicity(self):
        analysis = Analysis(str(self.root / 'sim-01'), '1,2', memory=4112, options={})
        with patch.object(analysis, 'extractSolvatedFrames'), patch.object(analysis, 'convertFF'):
            analysis.setupQMMM(atoms='0:3', cpu=6, multiplicity=3, opt=True, iterations=400)
        deck = Path('orca_qmmm.inp').read_text()
        self.assertIn('%maxcore 4112', deck)
        self.assertIn('%PAL NPROCS 6 END', deck)
        self.assertIn('maxIter 400', deck)
        self.assertIn('* xyzfile 0 3 input.xyz', deck)
        self.assertIn('QMATOMS {0:3} END', deck)
