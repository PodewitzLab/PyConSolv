"""Numerical and file-contract tests for the optional internal RESP backend."""

import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial.distance import cdist

from PyConSolv.interfaces.resp import BOHR_ANGSTROM, _surface, fit_orca_resp, fit_resp


class TestRESP(unittest.TestCase):
    def setUp(self):
        self.elements = ["O", "H", "H"]
        xyz = np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]])
        self.xyz = xyz / BOHR_ANGSTROM
        self.grid = _surface(self.elements, xyz) / BOHR_ANGSTROM
        self.design = 1 / cdist(self.grid, self.xyz)
        self.reference = np.array([-0.8, 0.4, 0.4])
        self.esp = self.design @ self.reference

    def test_exact_unrestrained_fit(self):
        result = fit_resp(self.elements, self.xyz, self.grid, self.esp, 0, restraint=0)
        np.testing.assert_allclose(result, self.reference, atol=1e-10)

    def test_restrained_solution_satisfies_stationarity_and_charge(self):
        q = fit_resp(self.elements, self.xyz, self.grid, self.esp, 0)
        self.assertAlmostEqual(q.sum(), 0, places=12)
        self.assertLess(abs(q[0]), abs(self.reference[0]))
        gradient = self.design.T @ (self.design @ q - self.esp)
        gradient[0] += 0.0005 * q[0] / np.hypot(q[0], 0.1)
        # Equality constraint gives the same Lagrange multiplier for all atoms.
        np.testing.assert_allclose(gradient, gradient[0], atol=1e-10)

    def test_multiple_metals_and_grid_blocks(self):
        elements = ["Fe", "Fe", "Cl"]
        xyz = np.array([[-2., 0, 0], [2., 0, 0], [0, 1, 0]])
        grid = np.tile(_surface(elements, xyz), (5, 1)) / BOHR_ANGSTROM
        self.assertGreater(len(grid), 4096)
        xyz /= BOHR_ANGSTROM
        reference = [0.85, 0.9, -0.75]
        esp = (1 / cdist(grid, xyz)) @ reference
        result = fit_resp(elements, xyz, grid, esp, 1)
        self.assertAlmostEqual(result.sum(), 1, places=12)
        np.testing.assert_allclose(result, reference, atol=0.005)

    def test_invalid_fits(self):
        with self.assertRaisesRegex(ValueError, "finite potential"):
            fit_resp(self.elements, self.xyz, self.grid, self.esp * np.nan, 0)
        with self.assertRaisesRegex(ValueError, "coincides"):
            fit_resp(self.elements, self.xyz, self.xyz, np.zeros(3), 0)
        with self.assertRaisesRegex(ValueError, "Coincident"):
            fit_resp(["Fe", "Fe"], np.zeros((2, 3)), self.grid, self.esp, 0)
        with self.assertRaisesRegex(RuntimeError, "converge"):
            fit_resp(self.elements, self.xyz, self.grid, self.esp, 0, max_iterations=1)


class TestOrcaRESP(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory(prefix="resp work ")
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        env = patch.dict(os.environ, PATH=str(self.folder))
        env.start()
        self.addCleanup(env.stop)
        self.executable = self.folder / "orca_vpot"
        self.executable.write_text(f"#!{sys.executable}\n" + """
import math
from pathlib import Path
import sys

_, wave, density, grid, out = sys.argv
assert Path(wave).exists()
assert density == Path(wave).stem + ".scfp"
with open(grid) as src, open(out, "w") as dst:
    dst.write(src.readline())
    for line in src:
        point = tuple(map(float, line.split()))
        # Synthetic H-Cl dipole with H at the origin and Cl at 1.27 Å.
        v = 0.3 / math.dist(point, (0, 0, 0))
        v -= 0.3 / math.dist(point, (1.27 / 0.529177210544, 0, 0))
        dst.write(line.strip() + " " + str(v) + "\\n")
""")
        self.executable.chmod(0o755)
        for job, geometry, density in (("orca_freq", "input.xyz", "densities"),
                                       ("orca_opt", "orca_opt.xyz", "scfp")):
            (self.folder / geometry).write_text("2\nHCl\nH 0 0 0\nCL 1.27 0 0\n")
            (self.folder / f"{job}.out").write_text("****ORCA TERMINATED NORMALLY****")
            (self.folder / f"{job}.gbw").write_bytes(b"wave")
            (self.folder / f"{job}.{density}").write_bytes(b"matrix")

    def test_file_round_trip_and_units(self):
        cwd = Path.cwd()
        for job in ("orca_freq", "orca_opt"):
            with self.subTest(job=job):
                output = fit_orca_resp(self.folder, job, 0)
                self.assertEqual(Path.cwd(), cwd)
                self.assertEqual(output, self.folder / f"{job}.molden.chg")
                rows = [line.split() for line in output.read_text().splitlines()]
                self.assertEqual([row[0] for row in rows], ["H", "Cl"])
                self.assertEqual(float(rows[1][1]), 1.27)
                q = [float(row[4]) for row in rows]
                np.testing.assert_allclose(q, [0.3, -0.3], atol=0.002)
                self.assertAlmostEqual(sum(q), 0, places=10)

    def test_failed_or_invalid_vpot_cannot_reuse_stale_files(self):
        output = self.folder / "orca_opt.molden.chg"
        output.write_text("original\n")
        (self.folder / "orca_opt.vpot.out").write_text("stale\n")
        self.executable.write_text("#!/bin/sh\nexit 0\n")
        with self.assertRaisesRegex(RuntimeError, "orca_vpot failed"):
            fit_orca_resp(self.folder, "orca_opt", 0)
        self.executable.write_text('#!/bin/sh\necho 1 > "$4"\n')
        with self.assertRaisesRegex(ValueError, "point count"):
            fit_orca_resp(self.folder, "orca_opt", 0)
        self.assertEqual(output.read_text(), "original\n")

    def test_amber_restart_writes_fitted_charges_to_mol2(self):
        from PyConSolv.ConfGen import PyConSolv

        opt = self.folder / "orca_calculations" / "opt"
        opt.mkdir(parents=True)
        for file in self.folder.glob("orca_opt.*"):
            file.rename(opt / file.name)
        mcpb = self.folder / "MCPB_setup"
        mcpb.mkdir()
        (mcpb / "filenames.restart").write_text("A.pdb\n")
        (mcpb / "A.mol2").write_text("""@<TRIPOS>MOLECULE
A
2 1 1 0 0
SMALL
bcc

@<TRIPOS>ATOM
1 H1 0 0 0 h1 1 A 0.000000
2 Cl2 1.27 0 0 cl 1 A 0.000000
@<TRIPOS>BOND
1 1 2 1
""")
        (self.folder / "pyconsolv.restart").write_text("frcmod")
        conf = PyConSolv(str(self.folder / "input.xyz"), resp_engine="internal", headless={})
        conf.checkRestart()
        self.assertEqual(conf.multiwfn(1), 1)
        self.assertEqual(conf.restarter.getstate(), 5)
        mol2 = (mcpb / "LIG.mol2").read_text()
        atoms = mol2.split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>BOND")[0]
        q = [float(row.split()[-1]) for row in atoms.strip().splitlines()]
        np.testing.assert_allclose(q, [0.3, -0.3], atol=0.002)

    def test_incomplete_restart(self):
        (self.folder / "orca_freq.out").write_text("not enough memory")
        with self.assertRaisesRegex(RuntimeError, "terminate normally"):
            fit_orca_resp(self.folder, "orca_freq", 0)

    def test_missing_density(self):
        (self.folder / "orca_freq.densities").unlink()
        with self.assertRaisesRegex(FileNotFoundError, "KeepDens"):
            fit_orca_resp(self.folder, "orca_freq", 0)
