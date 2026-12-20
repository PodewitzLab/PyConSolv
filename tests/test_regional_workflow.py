"""Public CLI and independent worker processes, with external programs stubbed."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from PyConSolv.ConfGen import PyConSolv
from PyConSolv.interfaces.charmm import CharmmInterface
from PyConSolv.interfaces.fftk import metalTypes
from PyConSolv.misc.regions import RegionPlanner
from PyConSolv.pyconsolv import main
from tests.helpers import TESTFILES, src_root


# The workers run in fresh Python processes. Supply a spring network Hessian
# and neutral PtCl2 test charges, without relying on any vendor installation.
_ORCA = """
import sys
from pathlib import Path
stem = Path(sys.argv[1]).stem
xyz = Path('input.xyz').read_text()
n = int(xyz.splitlines()[0])
Path(stem + '.gbw').write_text('test')
if stem == 'orca_opt':
    Path('orca_opt.xyz').write_text(xyz)
else:
    assert n == 14
    with open('orca_freq.hess', 'w') as stream:
        print('$hessian', 3*n, sep='\\n', file=stream)
        print(*range(3*n), file=stream)
        for i in range(3*n):
            print(i, *[0.26 if i == j else -0.02 if i%3 == j%3 else 0
                       for j in range(3*n)], file=stream)
print('ORCA TERMINATED NORMALLY')
"""
_MULTIWFN = """
from pathlib import Path
stem = input().split('.molden')[0]
rows = Path('input.xyz').read_text().splitlines()[2:]
with open(stem + '.molden.chg', 'w') as out:
    for row in rows:
        print(row, {'Pt': 1., 'Cl': -0.5}.get(row.split()[0], 0.), file=out)
"""


def _ligand(xyz, pdb, bonds, charge):
    graph = RegionPlanner(Path(pdb).parent.parent / 'input.xyz')
    typed = metalTypes(xyz.atoms, graph.metals)
    types = [typed.get(i, atom.upper()) for i, atom in enumerate(xyz.atoms)]
    bonds = [(i, j) for i, row in enumerate(graph.links) for j in row if i < j]
    return 'LIG.rtf', types, bonds, graph.metals


class TestIndependent(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / 'input.xyz'
        shutil.copyfile(Path(TESTFILES, 'diplatinum.xyz'), self.source)
        self.job = self.root / 'job.json'
        self.config = json.loads((Path(__file__).parents[1] / 'docs/diplatinum.json').read_text())
        self.job.write_text(json.dumps(self.config))
        self.base = [str(self.source), '--config', str(self.job)]
        self.run_args = self.base + ['--independent', '--workers', '2', '-p', '1', '-mem', '3171']
        self.regions = self.root / 'regions'

    def fail_with(self, args, expected):
        err = StringIO()
        with redirect_stderr(err), self.assertRaises(SystemExit) as failure:
            main(args)
        self.assertEqual(failure.exception.code, 1)
        self.assertIn(expected, err.getvalue())

    def test_preview_and_coupling(self):
        original = self.source.read_bytes()
        plan = self.regions / 'preview/plan.json'
        main(self.base + ['--plan-regions'])
        result = json.loads(plan.read_text())
        self.assertEqual(result['mm_ids'], list(range(7, 31)))
        self.assertEqual(result['residues'], list(self.config['fragment_charges']))
        self.assertEqual([r['cuts'] for r in result['regions']], [[[4, 7]], [[31, 28]]])
        main(self.base + ['--plan-regions', '-r', '8'])
        coupled = json.loads(plan.read_text())
        self.assertEqual(coupled['mm_ids'], [])
        self.assertEqual(coupled['regions'][0]['metals'], [37, 44])
        self.assertEqual(self.source.read_bytes(), original)
        self.assertFalse((self.root / 'pyconsolv.restart').exists())

    def test_preflight(self):
        with patch('PyConSolv.misc.regional_workflow.run_jobs') as launch:
            self.fail_with(self.run_args + ['--regional-resp'], 'Provide mm_charges')
            self.fail_with(self.run_args + ['--embedding'], '50 finite numbers')
            self.fail_with(self.run_args + ['-r', '8'], 'Merged sites')
            self.fail_with(self.base, '--independent')
            self.fail_with([str(self.source), '--independent'], 'charge and multiplicity')
            self.config['regions'][1].pop('fragment_charges')
            self.job.write_text(json.dumps(self.config))
            self.fail_with(self.run_args, 'Site 2')
            launch.assert_not_called()

    def test_parallel_workers_and_full_assembly(self):
        for name, script in [('orca', _ORCA), ('Multiwfn', _MULTIWFN),
                             ('orca_2mkl', 'import sys\nopen(sys.argv[1]+".molden.input","w").write("test")')]:
            exe = self.root / name
            exe.write_text(f'#!{sys.executable}\n' + script)
            exe.chmod(0o700)
        self.config['regions'][1].update(method='BP86', basis='def2-TZVP', dispersion='none')
        charges = [0.] * 50
        charges[6:30] = [-.12, .06, .06] * 8
        self.config.update(mm_charges=charges, cache='cache')
        self.job.write_text(json.dumps(self.config))
        args = self.run_args + ['-ff', 'charmm', '--embedding', '--regional-resp']
        with (patch.dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ['PATH'],
                         PYTHONPATH=src_root()),
              patch.object(CharmmInterface, 'checkDependencies', return_value=True),
              patch.object(CharmmInterface, 'assembleSolute', side_effect=_ligand),
              patch.object(CharmmInterface, 'applyRESPCharges') as apply,
              patch.object(CharmmInterface, 'mergeParameters'),
              patch.object(CharmmInterface, 'buildPSF'),
              patch.object(CharmmInterface, 'solvate', return_value=('psf', 'pdb'))):
            main(args)
            self.assertTrue((self.root / 'charmm_setup/fftk_metal.prm').is_file())
            full = self.root / 'orca_calculations'
            self.assertFalse((full / 'opt/orca_opt.gbw').exists())
            self.assertFalse((full / 'freq/orca_freq.hess').exists())
            assembled = np.loadtxt(self.regions / 'assembled.molden.chg', usecols=4)
            np.testing.assert_array_equal(assembled[6:30], charges[6:30])
            self.assertEqual(assembled[[36, 43]].tolist(), [1., 1.])
            self.assertEqual(apply.call_args.args[1][:2], [1., 1.])
            for i, method in enumerate(['PBE0 def2-SVP D4', 'BP86 def2-TZVP'], 1):
                site = self.regions / f'site-{i:03d}/regional/orca_calculations'
                for step in ('opt', 'freq'):
                    deck = (site / step / f'orca_{step}.inp').read_text()
                    self.assertIn(method, deck)
                    self.assertIn('%maxcore 3171', deck)
                    self.assertIn('%pointcharges "environment.pc"', deck)
                    self.assertEqual(step == 'opt', 'optimizehydrogens' in deck)
                    self.assertEqual(int((site / step / 'environment.pc').read_text().splitlines()[0]), 36)

            # A local tamper triggers verified cache recovery for just that job.
            (self.regions / 'site-001/regional/order.json').write_text('[]')
            stream = StringIO()
            with redirect_stdout(stream):
                main(args)
            self.assertIn('site-001: cached', stream.getvalue())
            self.assertIn('site-002: resumed', stream.getvalue())
            self.fail_with(args + ['--method', 'B3LYP'], 'Changed or unrelated')
            self.fail_with(self.base[:1] + ['--headless'], 'independent')
            self.source.write_text(self.source.read_text().replace('Modified XYZ', 'Edited XYZ'))
            self.fail_with(args, 'Full structure changed')

            # Without regional RESP, a separate full SP is still needed for charges.
            other = self.root / 'full'
            other.mkdir()
            shutil.copyfile(self.root / 'input.xyz.original', other / 'full.xyz')
            main([str(other / 'full.xyz'), *args[1:-1], '--noopt'])
            self.assertTrue((other / 'orca_calculations/opt/orca_opt.gbw').is_file())
            self.assertFalse((other / 'orca_calculations/freq/orca_freq.hess').exists())
            self.assertFalse((other / 'regions/assembled.molden.chg').exists())

    def test_amber_merge_uses_full_reordering(self):
        conf = PyConSolv(str(self.source), headless={})
        self.assertTrue(conf.setup())
        conf.regional_models = [(self.root / 'left', [36, None, 0]), (self.root / 'right', [43, 30])]
        with (patch.object(conf, 'MCPB_setup_step', return_value=1) as setup,
              patch.object(conf, 'MCPB_finalize', return_value=1),
              patch('PyConSolv.misc.frcmod_merge.merge_regions_frcmod') as merge):
            self.assertTrue(conf.MCPB_script())
        setup.assert_called_once_with(use_qm=False)
        sites, destination = merge.call_args.args
        self.assertEqual(destination, self.root / 'MCPB_setup')
        self.assertEqual(sites[0][1][:2], [0, None])
        self.assertEqual(sites[1][1][0], 1)

    def test_amber_workers_to_final_mol2(self):
        # Supply vendor-shaped outputs, retaining the actual PyConSolv map,
        # MCPB command routing, FCHK conversion and charge transfer.
        tools = {'orca': _ORCA, 'Multiwfn': _MULTIWFN,
                 'orca_2mkl': 'open(sys.argv[1]+".molden.input","w").write("test")',
                 'parmchk2': 'Path(sys.argv[sys.argv.index("-o")+1]).write_text("remark")',
                 'antechamber': """
pdb = Path(sys.argv[sys.argv.index('-i')+1])
mol2 = Path(sys.argv[sys.argv.index('-o')+1])
with mol2.open('w') as stream:
    print('@<TRIPOS>ATOM', file=stream)
    for i,line in enumerate(pdb.read_text().splitlines(),1):
        if line.startswith('HETATM'):
            print(i, line[12:16].strip(), line[30:54], 'c3 1 LIG 0.0000', file=stream)
    print('@<TRIPOS>BOND', file=stream)
""", 'MCPB.py': """
step = sys.argv[-1]
n = int(Path('input.xyz').read_text().splitlines()[0])
links = [tuple(int(v)+1 for v in row.split()[::2])
         for row in Path('metalConnections').read_text().splitlines()]
metals = sorted(set(i for i,j in links))
types = {i:f'M{k}' for k,i in enumerate(metals,1)}
types.update({j:f'Y{k}' for k,(i,j) in enumerate(links,1)})
if step == '1':
    with Path('LIG_standard.fingerprint').open('w') as out:
        for i in range(1,n+1):
            print('1-B-X',i,'X ->',types.get(i,'c3'),file=out)
        for i,j in links:
            print('LINK',i,j,file=out)
elif step in ('2','2b'):
    assert (step == '2') == (n == 14)
    if n == 14:
        assert 'Cartesian Force Constants' in Path('LIG_small_opt.fchk').read_text()
    with Path('LIG_mcpbpy.frcmod').open('w') as out:
        print('BOND',file=out)
        for i,j in links:
            print(types[i]+'-'+types[j], 187.5 if n == 14 else 0, '2.0', file=out)
        print('ANGL',file=out)
else:
    assert step == '4' and n == 50
    assert Path('LIG_mcpbpy.frcmod').read_text().count('187.5') == 8
"""}
        for name, script in tools.items():
            exe = self.root / name
            exe.write_text(f'#!{sys.executable}\nimport sys\nfrom pathlib import Path\n' + script)
            exe.chmod(0o700)
        charges = [0.] * 50
        charges[6:30] = [-.12, .06, .06] * 8
        self.config.update(mm_charges=charges)
        self.job.write_text(json.dumps(self.config))
        with (patch.dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ['PATH'],
                         PYTHONPATH=src_root()),
              patch.object(PyConSolv, 'tleap', return_value=1) as tleap,
              patch.object(PyConSolv, 'equilibration') as equil,
              patch('PyConSolv.pyconsolv.postprocess') as post):
            try:
                main(self.run_args + ['--regional-resp', '--engine', 'openmm'])
            except SystemExit:
                for log in self.regions.glob('site-*/regional.log'):
                    print(log.read_text()[-1000:])
                raise
            tleap.assert_called_once()
            equil.assert_not_called()
            self.assertEqual(post.call_count, 2)
            self.assertTrue(post.call_args_list[0].kwargs['preflight'])
        folder = self.root / 'MCPB_setup'
        self.assertIn('ion_ids 1 2', (folder / 'input.in').read_text())
        self.assertEqual((folder / 'C1.mol2').read_text().count('-0.120000'), 8)
        self.assertIn('1.000000', (folder / 'M21.mol2').read_text())
