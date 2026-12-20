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

    def test_platinum_sites_with_an_mm_linker(self):
        """Two independent ECP densities on equivalent, differently ordered sites."""
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from pyscf import gto, lib, scf
        from PyConSolv.misc.regions import plan_regions
        from PyConSolv.misc.regional_charges import assemble_charges

        source = Path(__file__).parent / 'Testfiles/diplatinum.xyz'
        regions = plan_regions(source, radius=4)
        fits, energies = [], []
        with TemporaryDirectory() as work, lib.with_omp_threads(1):
            for i, site in enumerate(regions):
                path = Path(work, f'{i}.xyz')
                path.write_text(site.xyz)
                mol = gto.M(atom=str(path), basis={'default': '6-31g*', 'Pt': 'lanl2dz'},
                            ecp={'Pt': 'lanl2dz'}, verbose=0, max_memory=900)
                hf = scf.RHF(mol).density_fit().run()
                self.assertTrue(hf.converged)
                energies.append(hf.e_tot)
                coords = mol.atom_coords()
                elements = [mol.atom_symbol(j) for j in range(mol.natm)]
                grid = _surface(elements, coords * BOHR_ANGSTROM) / BOHR_ANGSTROM
                density = hf.make_rdm1()
                esp = (1 / cdist(grid, coords)) @ mol.atom_charges()
                for start in range(0, len(grid), 128):
                    chunk = slice(start, start + 128)
                    integrals = mol.intor('int1e_grids', grids=grid[chunk])
                    esp[chunk] -= np.einsum('gij,ij->g', integrals, density)
                q = fit_resp(elements, coords, grid, esp, 0)
                output = path.with_suffix('.chg')
                output.write_text(''.join(f'{row} {charge:.12f}\n'
                                          for row, charge in zip(site.xyz.splitlines()[2:], q)))
                fits.append((site, range(mol.natm), output, 0))
            self.assertAlmostEqual(energies[0], energies[1], places=7)
            # Known neutral CH2 test charges make accidental global rescaling visible.
            mm = [0.] * 50
            mm[6:30] = [-0.12, 0.06, 0.06] * 8
            result = assemble_charges(source, 0, mm, fits, Path(work, 'assembled.chg'))
            charges = np.loadtxt(result, usecols=4)
            self.assertAlmostEqual(sum(charges), 0, places=8)
            np.testing.assert_array_equal(charges[6:30], mm[6:30])
            self.assertTrue(np.all(charges[[37, 38, 44, 45]] < -0.3))
            self.assertAlmostEqual(charges[36], charges[43], delta=0.05)
