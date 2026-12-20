"""Regression tests for the optional OpenMM backend using real molecular geometries."""
from importlib.util import find_spec
import json
from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np
import parmed as pmd

from PyConSolv.interfaces.charmm_builder import CharmmBuilder
from PyConSolv.interfaces.openmm_engine import (
    _frequencies, _geometry, load_structure, run_openmm, validate_parameters,
)
from tests.helpers import REFERENCE, TESTFILES, db_dir
from tests.test_charmm_assembly import BASE_PRM, BASE_RTF


class TestProjections(unittest.TestCase):
    def test_two_platinum_sites_with_a_diamine_bridge(self):
        rows = (Path(TESTFILES) / 'diplatinum.xyz').read_text().splitlines()[2:]
        elements = [r.split()[0] for r in rows]
        coords = np.array([r.split()[1:] for r in rows], dtype=float)
        topology = pmd.Structure()
        for name in elements:
            topology.add_atom(pmd.Atom(name=name), 'LIG', 1)
        # Supply only the two first-shell bond lists for the geometry report.
        for center, neighbors in [(37, [1, 38, 39, 40]), (44, [34, 45, 46, 47])]:
            for partner in neighbors:
                topology.bonds.append(pmd.Bond(topology.atoms[center-1], topology.atoms[partner-1]))
        moved = coords.copy()
        moved[44, 2] -= 0.1
        left, right = _geometry(topology, coords, moved, elements)['metal_sites']
        self.assertEqual([left['atom'], right['atom']], [37, 44])
        for site in [left, right]:
            self.assertEqual(len(site['angles']), 6)
            self.assertEqual(len(site['bonds']), 4)
        self.assertAlmostEqual(left['bonds'][1]['minimized_angstrom'], 2.32)
        self.assertAlmostEqual(right['bonds'][1]['minimized_angstrom'], 2.42)

    def test_linear_diatomic_sign_and_units(self):
        # One spring, two 1 Da masses. Only the axial stretch survives projection.
        xyz = np.array([[-1., 0, 0], [1., 0, 0]])
        stretch = np.array([1., 0, 0, -1., 0, 0])
        hessian = 5000 * np.outer(stretch, stretch)
        for sign in (-1, 1):
            values = _frequencies(sign*hessian, xyz, np.ones(2))
            np.testing.assert_allclose(values, [sign*530.8837], atol=0.001)


@unittest.skipUnless(find_spec('openmm'), 'Optional OpenMM integration tests')
class TestOpenMM(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='openmm test ')
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name).resolve()

    def test_cisplatin_dynamics_and_overwrite_guard(self):
        result = run_openmm(Path(REFERENCE) / 'MCPB_setup', dry=True, platform='Reference',
                            steps=4, report_interval=2, seed=7, output=self.directory)
        self.assertEqual(result['atoms'], 11)
        self.assertLess(result['minimized_kj_mol'], result['initial_kj_mol'])
        self.assertTrue(np.isfinite(result['final_kj_mol']))
        self.assertEqual(json.loads((self.directory / 'report.json').read_text()), result)
        for file in ('minimized.pdb', 'final.pdb', 'system.xml', 'integrator.xml', 'state.xml',
                     'state.chk', 'trajectory.dcd'):
            self.assertGreater((self.directory / file).stat().st_size, 0)
        lines = (self.directory / 'log.csv').read_text().splitlines()
        self.assertEqual([line.split(',')[0] for line in lines[1:]], ['2', '4'])
        with self.assertRaises(FileExistsError):
            run_openmm(REFERENCE, dry=True, platform='Reference', output=self.directory)

    def test_cisplatin_against_orca(self):
        result = validate_parameters(REFERENCE, output=self.directory)
        self.assertEqual(json.loads((self.directory / 'report.json').read_text()), result)
        self.assertTrue(result['converged'])
        geometry = result['geometry']
        self.assertAlmostEqual(geometry['rmsd_angstrom'], 0.0955, places=3)
        self.assertAlmostEqual(geometry['bond_rmse_angstrom'], 0.0531, places=3)
        site, = geometry['metal_sites']
        self.assertEqual(site['element'], 'Pt')
        self.assertEqual([b['partner'] for b in site['bonds']], [2, 6, 10, 11])
        self.assertEqual(len(site['angles']), 6)
        freq = result['frequencies']
        self.assertEqual(len(freq['mm_cm1']), 27)
        self.assertTrue(all(x > 0 for x in freq['mm_cm1']))
        self.assertAlmostEqual(freq['rmse_cm1'], 180.32, delta=0.1)
        source = Path(REFERENCE) / 'orca_calculations/freq/orca_freq.hess'
        lines = source.read_text().split('$vibrational_frequencies')[1].strip().splitlines()
        # The topology and ORCA use slightly different atomic masses.
        recorded = [float(line.split()[1]) for line in lines[7:34]]
        np.testing.assert_allclose(freq['reference_cm1'], recorded, atol=0.1)

    def test_reordered_reference_and_geometry_only(self):
        # Mimic MCPB grouping ligands in a different order than ORCA.
        setup = self.directory / 'MCPB_setup'
        setup.mkdir()
        for file in ('LIG_dry.prmtop', 'LIG_dry.inpcrd'):
            shutil.copyfile(Path(REFERENCE) / 'MCPB_setup' / file, setup / file)
        source = self.directory / 'reordered.xyz'
        ref = Path(REFERENCE) / 'orca_calculations/opt/orca_opt.xyz'
        lines = ref.read_text().splitlines()
        source.write_text('\n'.join(lines[:2] + lines[3:] + lines[2:3]))
        mapping = setup / 'Connections_old'
        mapping.write_text('10 0 1 2 3 4 5 6 7 8 9')
        report = validate_parameters(setup, xyz=source, frequencies=False, max_atoms=1)
        self.assertIsNone(report['frequencies'])
        self.assertAlmostEqual(report['geometry']['rmsd_angstrom'], 0.0955, places=3)
        mapping.write_text('10 0 1 2 3 4 5 6 7 8 8')
        with self.assertRaisesRegex(ValueError, 'permutation'):
            validate_parameters(setup, xyz=source, frequencies=False)

    def test_directory_cli(self):
        from PyConSolv.pyconsolv import main
        config = self.directory / 'job.json'
        config.write_text(json.dumps({
            'openmm': dict(output='md', dry=True, platform='Reference'),
            'validation': dict(output='checks', frequencies=False),
        }))
        main([REFERENCE, '--validate', '--openmm', '--config', str(config)])
        md = json.loads((self.directory / 'md/report.json').read_text())
        self.assertEqual(md['steps'], 0)
        self.assertEqual(md['atoms'], 11)
        self.assertFalse((self.directory / 'md/trajectory.dcd').exists())
        checks = json.loads((self.directory / 'checks/report.json').read_text())
        self.assertIsNone(checks['frequencies'])
        self.assertTrue(checks['converged'])

    def test_invalid_settings_and_reference(self):
        for options in [dict(steps=-1), dict(temperature=float('nan')), dict(timestep_fs=0),
                        dict(dry='false'), dict(seed=True), dict(report_interval=0),
                        dict(cutoff_nm=4)]:
            with self.subTest(options=options), self.assertRaises(ValueError):
                run_openmm(REFERENCE, output=self.directory, **options)
        with self.assertRaisesRegex(RuntimeError, 'OpenMM job failed'):
            run_openmm(REFERENCE, platform='bad_platform', dry=True, output=self.directory)
        with self.assertRaisesRegex(ValueError, 'max_atoms'):
            validate_parameters(REFERENCE, max_atoms=10, output=self.directory)
        source = self.directory / 'bad.xyz'
        ref = Path(REFERENCE) / 'orca_calculations/opt/orca_opt.xyz'
        source.write_text(ref.read_text().replace('Pt', 'Pd'))
        with self.assertRaisesRegex(ValueError, 'XYZ'):
            validate_parameters(REFERENCE, xyz=source, output=self.directory / 'bad')
        source = self.directory / 'fragment.hess'
        source.write_text('$hessian\n9\n')
        with self.assertRaisesRegex(ValueError, 'entire dry topology'):
            validate_parameters(REFERENCE, hessian=source, output=self.directory / 'bad')

    def test_charmm_water(self):
        # Build, serialize and reload a water PSF with the test CHARMM parameter tables.
        folder = self.directory / 'charmm_setup'
        folder.mkdir()
        (folder / 'base.rtf').write_text(BASE_RTF)
        (folder / 'base.prm').write_text(BASE_PRM)
        (folder / 'system.rtf').write_text(
            '* Water\n*\n36 1\nRESI LIG 0.0\nGROUP\nATOM OH2 OT -0.834\n'
            'ATOM H1 HT 0.417\nATOM H2 HT 0.417\nBOND OH2 H1 OH2 H2\nEND\n')
        (folder / 'system.prm').write_text('* Water\n*\nEND\n')
        params = [str(folder / 'base.rtf'), str(folder / 'base.prm')]
        builder = CharmmBuilder(str(folder))
        builder.loadParameters([params[0], str(folder / 'system.rtf')], [params[1]])
        builder.loadStructure(Path(db_dir()) / 'water_tip3p.pdb', [])
        builder.applyParameters()
        builder.writePSF('system')
        builder.structure.box = [30, 30, 30, 90, 90, 90]
        builder.writePSF('solvated')
        dry = validate_parameters(folder, 'charmm', params=params)
        self.assertEqual(len(dry['frequencies']['mm_cm1']), 3)
        self.assertIsNone(dry['frequencies']['reference_cm1'])
        self.assertLess(dry['geometry']['rmsd_angstrom'], 0.001)
        self.assertEqual(dry['geometry']['metal_sites'], [])
        wet = run_openmm(folder, 'charmm', params=params, platform='Reference', steps=1)
        self.assertEqual(wet['atoms'], 3)
        self.assertTrue(np.isfinite(wet['final_kj_mol']))
        pdb = folder / 'solvated.pdb'
        pdb.write_text(pdb.read_text().replace('OH2', 'OX2'))
        with self.assertRaisesRegex(ValueError, 'atom names'):
            load_structure(folder, 'charmm', dry=False, params=params)
