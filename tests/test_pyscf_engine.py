"""Small molecular tests of the PySCF backend, including derivatives and embedding."""
from importlib.util import find_spec
from pathlib import Path
import tempfile
import unittest

import numpy as np

from PyConSolv.interfaces.pyscf_engine import calculate, validate_options
from PyConSolv.interfaces.resp import BOHR_ANGSTROM


_H2 = np.array([[0., 0., 0.], [0.74, 0., 0.]])


def _hydrogen(geometry=_H2, **settings):
    return calculate(['H', 'H'], geometry, method='HF', basis='sto-3g', **settings)


class TestInputs(unittest.TestCase):
    def test_incompatible_options(self):
        for bad in [dict(cpu=0), dict(memory=-1), dict(max_iterations=0),
                    dict(charge=True), dict(multiplicity=0), dict(epsilon=1), dict(epsilon=np.nan),
                    dict(optimize=1), dict(method='PBE0-D3BJ'),
                    dict(basis={'Pt': ''}), dict(ecp=['bad']), dict(grid_level=10),
                    dict(point_charges=[[1., 0., 0., np.inf]]), dict(point_charges=[1, 2, 3]),
                    dict(dihedral=[1, 2, 3, 4]), dict(optimize=True, dihedral=(0, 0, 1, 2))]:
            with self.subTest(settings=bad), self.assertRaises(ValueError):
                validate_options(**bad)


@unittest.skipUnless(find_spec('pyscf'), 'Install PySCF for molecular engine tests')
class TestPySCF(unittest.TestCase):
    def test_hydrogen_energy_units_and_hessian(self):
        result = _hydrogen(hessian=True)
        self.assertAlmostEqual(result['energy'], -1.116759307, places=7)
        np.testing.assert_allclose(result['coordinates'], _H2, atol=1e-12)
        h = result['hessian']
        self.assertEqual(h.shape, (6, 6))
        self.assertAlmostEqual(h[0, 0], 0.484468, places=5)
        np.testing.assert_allclose(h[:3, :3], -h[:3, 3:], atol=1e-7)
        self.assertIsNone(result['charges'])

    def test_embedded_hessian_vs_energy_curvature(self):
        # The external point breaks translational symmetry. A gas-phase
        # Hessian evaluated on the polarized density misses this curvature.
        field = [[.2, 0., 0., 2.2]]
        for dielectric in [None, 78.4]:
            with self.subTest(epsilon=dielectric):
                opts = dict(point_charges=field, epsilon=dielectric)
                result = _hydrogen(hessian=True, **opts)
                step = .002  # bohr
                dx = np.zeros_like(_H2)
                dx[0, 0] = step * BOHR_ANGSTROM
                shifted = [_hydrogen(_H2 + sign * dx, **opts)['energy'] for sign in (-1, 1)]
                curvature = (sum(shifted) - 2*result['energy']) / step**2
                self.assertAlmostEqual(curvature, result['hessian'][0, 0], delta=1e-5)
                self.assertGreater(abs(result['hessian'][0, 0] + result['hessian'][0, 3]), 1e-5)

    def test_hydrogen_only_relaxation_in_water(self):
        water = [[0., 0., 0.], [0.88, 0., .62], [-0.88, 0., .62]]
        original = np.array(water)
        with tempfile.TemporaryDirectory() as work:
            log = Path(work) / 'water.log'
            result = calculate(['O', 'H', 'H'], water, method='RHF', basis='sto-3g',
                               optimize='hydrogens', resp=True, hessian=True, log=log)
            self.assertIn('converged SCF energy', log.read_text())
        xyz = result['coordinates']
        np.testing.assert_array_equal(water, original)
        np.testing.assert_array_equal(xyz[0], original[0])
        self.assertLess(np.linalg.norm(xyz[1]), 1.0)
        self.assertEqual(result['hessian'].shape, (9, 9))
        self.assertLess(result['charges'][0], -0.5)
        self.assertAlmostEqual(sum(result['charges']), 0., places=9)

    def test_open_shell_dft_density_and_charge(self):
        result = calculate(['O', 'H'], [[0, 0, 0], [.98, 0, 0]], method='PBE0',
                           basis='sto-3g', multiplicity=2, grid_level=0, resp=True)
        self.assertAlmostEqual(result['energy'], -74.608, delta=.01)
        np.testing.assert_allclose(result['charges'], [-.257, .257], atol=.02)

    def test_fully_polarized_hydrogen_cation(self):
        # A single occupied alpha orbital and no occupied beta orbitals.
        result = _hydrogen(charge=1, multiplicity=2, hessian=True, resp=True)
        self.assertAlmostEqual(result['energy'], -.538205448, places=7)
        self.assertAlmostEqual(result['hessian'][0, 0], .60712, places=4)
        np.testing.assert_allclose(result['charges'], [.5, .5], atol=.002)

    def test_element_maps_for_independent_regions(self):
        for basis in ({'Fe': 'def2-svp', 'FE': 'sto-3g'}, {'Platinum': 'def2-svp'}):
            with self.assertRaisesRegex(ValueError, 'element'):
                validate_options(basis=basis)
        # Pt occurs elsewhere in this job. Do not require its presence here.
        xyz = _H2 + 0.123456789
        result = calculate(['H', 'H'], xyz, method='HF', basis={'default': 'sto-3g', 'Pt': 'lanl2dz'},
                           ecp={'PT': 'lanl2dz'})
        np.testing.assert_array_equal(result['coordinates'], xyz)

    def test_default_dft_and_automatic_core(self):
        from pyscf import gto
        from PyConSolv.interfaces.pyscf_engine import _atom_options
        _, ecp = _atom_options(gto, ['Pt', 'H'], 'def2-SVP', None)
        self.assertEqual(set(ecp), {'Pt'})
        self.assertEqual(ecp['Pt'][0], 60)
        result = calculate(['H', 'H'], _H2, hessian=True)
        self.assertTrue(np.isfinite(result['hessian']).all())
        self.assertLess(result['energy'], -1.1)

    def test_failures_are_reported(self):
        with self.assertRaisesRegex(ValueError, 'coincides'):
            _hydrogen(point_charges=[[.2, 0., 0., 0.]])
        with self.assertRaisesRegex(ValueError, 'RHF'):
            validate_options(method='RHF', multiplicity=2)
        with self.assertRaisesRegex(ValueError, 'method'):
            validate_options(method='MP2')
        with self.assertRaisesRegex(RuntimeError, 'converge'):
            calculate(['O', 'H', 'H'], [[0, 0, 0], [.8, 0, .6], [-.8, 0, .6]],
                      basis='sto-3g', method='HF', max_iterations=1, resp=True)
