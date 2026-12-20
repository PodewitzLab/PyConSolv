"""Fresh molecular ESP calculations for the internal RESP fitter.

Install PySCF to exercise these regressions. The small, idealized geometries
are fixed in angstroms. The reference potentials are evaluated from RHF
electron densities and nuclei, independently of any point-charge model.
"""
from importlib.util import find_spec
import unittest

import numpy as np
from scipy.spatial.distance import cdist

from PyConSolv.interfaces.resp import BOHR_ANGSTROM, _surface, fit_resp


@unittest.skipUnless(find_spec('pyscf'), 'Install PySCF for molecular ESP calculations')
class TestMolecularRESP(unittest.TestCase):
    def fit_molecule(self, elements, geometry):
        from pyscf import gto, lib, scf

        xyz = np.asarray(geometry, dtype=float)
        mol = gto.M(atom=list(zip(elements, xyz)), unit='Angstrom',
                    basis='6-31g*', charge=0, spin=0, verbose=0)
        coords = mol.atom_coords()  # bohr
        with lib.with_omp_threads(1):
            hf = scf.RHF(mol).run()
            self.assertTrue(hf.converged)
            density = hf.make_rdm1()

            def potential(points):
                nuclear = (1 / cdist(points, coords)) @ mol.atom_charges()
                integrals = mol.intor('int1e_grids', grids=points)
                return nuclear - np.einsum('gij,ij->g', integrals, density)

            grid = _surface(elements, xyz) / BOHR_ANGSTROM
            charges = fit_resp(elements, coords, grid, potential(grid), mol.charge)
            self.assertAlmostEqual(charges.sum(), mol.charge, places=9)

            # Evaluate the model on the faces of an independent 6 Å cube.
            cube = np.indices((7, 7, 7)).reshape(3, -1).T - 3
            points = cube[np.max(np.abs(cube), axis=1) == 3] / BOHR_ANGSTROM
            reference = potential(points)
            fitted = (1 / cdist(points, coords)) @ charges
            relative_error = np.linalg.norm(fitted - reference) / np.linalg.norm(reference)
            self.assertLess(relative_error, 0.13)
        return charges

    def test_water(self):
        q = self.fit_molecule(['O', 'H', 'H'],
                              [(0, 0, 0), (0.757, 0, 0.586), (-0.757, 0, 0.586)])
        # The finite surface grid is not perfectly symmetric.
        np.testing.assert_allclose(q, [-0.804, 0.402, 0.402], atol=0.02)
        self.assertAlmostEqual(q[1], q[2], delta=0.005)

    def test_lithium_fluoride_dimer(self):
        q = self.fit_molecule(['Li', 'Li', 'F', 'F'],
                              [(1.14, 0, 0), (-1.14, 0, 0), (0, 1.35, 0), (0, -1.35, 0)])
        np.testing.assert_allclose(q, [0.788, 0.788, -0.788, -0.788], atol=0.02)
        self.assertAlmostEqual(q[0], q[1], delta=0.005)
        self.assertAlmostEqual(q[2], q[3], delta=0.005)
