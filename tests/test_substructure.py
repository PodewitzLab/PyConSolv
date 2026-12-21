"""Fragment workflow regressions using recorded ORCA/MCPB files and mock executables."""
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.amber import amberInterface
from PyConSolv.interfaces.calculate import Calculation
from PyConSolv.misc.Task import Task
from PyConSolv.misc.fragmenting import Fragmentor
from PyConSolv.misc.frcmod_merge import merge_fragment_frcmod


REFERENCE = Path(__file__).resolve().parent / 'TestReference'
TWO_METALS = '''7
Two platinum sites with a truncated carbon chain
N 2 0 0
Pt 0 0 0
C 3.4 0 0
C 4.9 0 0
C 6.4 0 0
N 14 0 0
Pt 16 0 0
'''


class TestSubstructure(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / 'substructure.xyz'
        self.source.write_text(TWO_METALS)

    def test_extract_both_centres_and_cap_beyond_coordination_angles(self):
        frag = Fragmentor(self.source, radius=1)
        frag.checkBreakPoint()
        self.assertEqual(frag.keep, [0, 1, 2, 3, 5, 6])
        self.assertEqual(frag.hydrogenate_list, [3])
        self.assertIn('H 4.49000000', frag.cutStructure())
        self.assertEqual(frag.cutStructure().count('Pt '), 2)

    def test_reject_empty_radius_and_metal_free_fragments(self):
        for radius in (0, -1, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                Fragmentor(self.source, radius=radius)
        self.source.write_text('2\nH2\nH 0 0 0\nH 0.74 0 0\n')
        with self.assertRaisesRegex(ValueError, 'metal'):
            Fragmentor(self.source).checkBreakPoint()

    def test_charmm_hessian_mapping_and_independent_fragment_charge(self):
        def orca(job, freq, opt, resume):
            self.assertTrue(freq and opt)
            folder = Path(job.path)
            shutil.copyfile(folder / 'opt/input.xyz', folder / 'opt/orca_opt.xyz')
            (folder / 'freq/orca_freq.hess').touch()
            return 1

        task = Task(str(self.source), resp_engine='internal', headless={})
        with patch.object(Calculation, 'run', orca), \
                patch.object(task.conf, 'runCharmmFromFragment', return_value=1) as charmm:
            status = task.fragment(forcefield='charmm', radius=1, memory=4321,
                                   charge=0, fragment_charge=1, fragment_multiplicity=3)
        self.assertEqual(status, 1)
        self.assertEqual(self.source.read_text(), TWO_METALS)
        self.assertEqual(charmm.call_args.kwargs['full_indices'], [1, 6, 0, 2, None, 5])
        self.assertEqual(charmm.call_args.kwargs['charge'], 0)
        qm = self.root / 'substructure/orca_calculations'
        opt = (qm / 'opt/orca_opt.inp').read_text()
        freq = (qm / 'freq/orca_freq.inp').read_text()
        for deck in (opt, freq):
            self.assertIn('%maxcore 4321', deck)
            self.assertIn('* xyzfile 1 3 input.xyz', deck)
        self.assertIn('optimizehydrogens true', opt)
        self.assertNotIn('FREQ', opt)
        self.assertIn('! FREQ', freq)
        self.assertNotIn('optimizehydrogens', freq)

    def test_site_type_transfer_reordered_sites_and_fail_closed(self):
        fragment = self.root / 'fragment'
        fragment.mkdir()
        (fragment / 'Connections_old').write_text('0 1 2 3')
        (self.root / 'Connections_old').write_text('0 1 3 2 4')
        fingerprint = ('1-FE-FE 1 FE -> M1\n2-M2-FE 2 FE -> M2\n'
                       '3-C-N1 3 n3 -> Y1\n4-D-N2 4 n3 -> Y2\n')
        for d in (fragment, self.root):
            (d / 'LIG_standard.fingerprint').write_text(fingerprint)
        (fragment / 'LIG_mcpbpy.frcmod').write_text(
            'BOND\nM1-Y1 120 2.0\nY2-M2 150 1.9\n\nANGL\nM1-Y1-c  45 100\n')
        output = self.root / 'LIG_mcpbpy.frcmod'
        blank = 'BOND\nM1-Y1 0 0\nY2-M2 0 0\nY2-c  350 1.3\n\nANGL\nc -Y2-M2 0 0\n'
        output.write_text(blank)
        with self.assertRaises(ValueError):
            merge_fragment_frcmod(fragment, self.root, [1, 0, None, 3])
        self.assertEqual(output.read_text(), blank)
        mapping = merge_fragment_frcmod(fragment, self.root, [1, 0, 2, 3])
        self.assertEqual(mapping, {'M1': 'M2', 'M2': 'M1', 'Y1': 'Y2', 'Y2': 'Y1'})
        self.assertIn('M1-Y1   150 1.9', output.read_text())
        self.assertIn('Y2-M2   120 2.0', output.read_text())
        self.assertIn('Y2-c  350 1.3', output.read_text())
        self.assertIn('c -Y2-M2   45 100', output.read_text())
        for wrong in ('M2-Y2', 'M1-Y1'):
            output.write_text(blank + f'{wrong}-h1 0 0\n')
            with self.assertRaisesRegex(ValueError, 'No fragment parameters'):
                merge_fragment_frcmod(fragment, self.root, [1, 0, 2, 3])
            self.assertEqual(output.read_text(), blank + f'{wrong}-h1 0 0\n')

    def test_amber_uses_fragment_hessian_full_charges_and_step_2b(self):
        shutil.copyfile(REFERENCE / 'input.xyz', self.source)
        reference = REFERENCE / 'MCPB_setup'
        qm = REFERENCE / 'orca_calculations'
        calls = []

        def orca(job, freq, opt, resume):
            folder = Path(job.path)
            calls.append(('orca', freq))
            shutil.copyfile(qm / 'opt/orca_opt.xyz', folder / 'opt/orca_opt.xyz')
            if freq:
                for name in ('input.xyz', 'orca_freq.hess'):
                    shutil.copyfile(qm / 'freq' / name, folder / 'freq' / name)
            return 1

        def antechamber(job, name, charge):
            shutil.copyfile(reference / f'{name}.mol2', Path(job.path) / f'{name}.mol2')
            return 1

        def resp(job, directory, stem, cores):
            calls.append(('resp', stem))
            shutil.copyfile(qm / 'freq/orca_freq.molden.chg', Path(directory) / f'{stem}.molden.chg')
            return 1

        def mcpb(job, step):
            calls.append(('mcpb', step))
            d = Path(job.path)
            if step == '1':
                shutil.copyfile(reference / 'LIG_standard.fingerprint', d / 'LIG_standard.fingerprint')
            if step in ('2', '2b'):
                text = (reference / 'LIG_mcpbpy.frcmod').read_text()
                if step == '2b':
                    text = text.replace('107.7    2.0701', '0.0    0.0')
                (d / 'LIG_mcpbpy.frcmod').write_text(text)
            return 1

        charges = {'PT': 2, 'B': 0, 'C': 0, 'D': -1, 'E': -1}
        settings = {'fragment_charges': charges,
                    'substructure': {'fragment_charges': dict(charges, B=1)}}
        with patch.object(Calculation, 'run', orca), \
                patch.object(amberInterface, 'antechamber', antechamber), \
                patch.object(amberInterface, 'runParmchk2', return_value=1), \
                patch.object(amberInterface, 'runMCPB', mcpb), \
                patch.object(amberInterface, 'checkMCPBBonds', return_value=True), \
                patch.object(PyConSolv, '_runRESP', resp), \
                patch.object(PyConSolv, 'tleap', return_value=1), \
                patch.object(PyConSolv, 'equilibration', return_value=1), \
                patch.object(PyConSolv, 'prepareSimulation', return_value=1):
            task = Task(str(self.source), headless=settings)
            self.assertEqual(task.fragment(fragment_charge=1), 1)
        self.assertEqual(calls, [('orca', True), ('mcpb', '1'), ('mcpb', '2'), ('orca', False),
                                 ('resp', 'orca_opt'), ('mcpb', '1'), ('mcpb', '2b'), ('mcpb', '4')])
        self.assertIn('107.7', (self.root / 'MCPB_setup/LIG_mcpbpy.frcmod').read_text())
        self.assertIn('B 1', (self.root / 'substructure/MCPB_setup/chargeMap.dat').read_text())
        self.assertIn('B 0', (self.root / 'MCPB_setup/chargeMap.dat').read_text())
        self.assertTrue((self.root / 'MCPB_setup/PT1.mol2').is_file())
