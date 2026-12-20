"""Charge transfer and electrostatic embedding on a separated Pt(II) dimer."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.spatial.distance import cdist

from PyConSolv.interfaces.resp import BOHR_ANGSTROM, _surface, fit_resp
from PyConSolv.misc.regional_charges import (assemble_charges, validate_charge_budget,
                                              validate_mm_charges, write_embedding)
from PyConSolv.misc.regions import Region, plan_regions
from tests.helpers import TESTFILES


class TestRegionalCharges(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.path = Path(TESTFILES, 'diplatinum.xyz')
        self.regions = plan_regions(self.path)
        self.out = self.root / 'full.chg'
        self.mm = [0.] * 50
        self.mm[6], self.mm[27] = -0.3, 0.3

    def fit(self, region, cap_charge):
        # Synthetic zero-sum fitted values. The charge file includes caps,
        # has a different order than model.xyz, and shifts relaxed hydrogens.
        model = [row.split() for row in region.xyz.splitlines()[2:]]
        order = list(reversed(range(len(model))))
        lines = []
        for i in order:
            el, x, y, z = model[i]
            if el == 'H':
                x = float(x) + 0.04
            if region.indices[i] is None:
                q = cap_charge
            elif el == 'Pt':
                q = -cap_charge
            else:
                q = 0
            lines.append(f'{el} {x} {y} {z} {q}')
        filename = self.root / f'fit_{region.metals[0]}.chg'
        filename.write_text('\n'.join(lines))
        return region, order, filename, 0

    def test_correct_link_anchors_and_unchanged_mm_linker(self):
        jobs = [self.fit(self.regions[0], 0.15), self.fit(self.regions[1], 0.25)]
        self.assertEqual(assemble_charges(self.path, 0, self.mm, jobs[::-1], self.out), self.out)
        rows = np.loadtxt(self.out, usecols=(1, 2, 3, 4))
        np.testing.assert_allclose(rows[:, :3], np.loadtxt(self.path, usecols=(1, 2, 3), skiprows=2))
        expected = list(self.mm)
        expected[3], expected[30], expected[36], expected[43] = 0.15, 0.25, -0.15, -0.25
        np.testing.assert_allclose(rows[:, 3], expected)
        self.assertAlmostEqual(rows[:, 3].sum(), 0.)

    def test_embedding_shifts_cut_charge_and_retains_remote_site(self):
        self.mm[36], self.mm[43] = 0.5, 0.75
        region = self.regions[0]
        self.assertEqual(write_embedding(self.root, region, self.path, self.mm),
                         '%pointcharges "environment.pc"')
        pc = self.root / 'environment.pc'
        rows = np.loadtxt(pc, skiprows=1)
        self.assertEqual(int(pc.read_text().splitlines()[0]), 36)
        self.assertEqual(rows.shape, (36, 4))
        self.assertAlmostEqual(rows[:, 0].sum(), 0.75)
        # Exclude first Pt, the capped model, and the cut-site carbon.
        # Distribute its -0.3 e over two H atoms and the adjacent MM carbon.
        ids = sorted(set(range(50)) - set(region.indices) - {6})
        coords = np.loadtxt(self.path, usecols=(1, 2, 3), skiprows=2)
        np.testing.assert_allclose(rows[:, 1:], coords[ids])
        np.testing.assert_allclose(rows[:3, 0], [-0.1] * 3)
        self.assertEqual(rows[ids.index(43), 0], 0.75)
        self.assertEqual(self.mm[7], 0.)

    def test_fully_covered_system_needs_no_mm_charges(self):
        region, = plan_regions(self.path, radius=20)
        self.assertEqual(write_embedding(self.root, region, self.path, None), '')
        self.assertFalse((self.root / 'environment.pc').exists())
        assemble_charges(self.path, 0, None, [self.fit(region, 0)], self.out)
        self.assertEqual(len(self.out.read_text().splitlines()), 50)

    def test_multiple_caps_on_one_anchor_and_nonzero_total(self):
        source = self.root / 'ether.xyz'
        source.write_text('3\nDimethyl ether heavy atoms\nO 0 0 0\nC 1.4 0 0\nC -0.5 1.3 0\n')
        region = Region('3\nCapped O\nO 0 0 0\nH 0.96 0 0\nH -0.35 0.9 0\n',
                        [0, None, None], [], [(0, 1), (0, 2)])
        fit = self.root / 'caps.chg'
        fit.write_text('H -0.35 0.9 0 0.4\nO 0 0 0 -0.7\nH 0.96 0 0 0.3\n')
        jobs = [(region, np.array([2, 0, 1]), fit, 0)]
        charges = [-0.5, 0.4, 0.6]
        assemble_charges(source, 1, charges, jobs, self.out)
        np.testing.assert_allclose(np.loadtxt(self.out, usecols=4), [0., 0.4, 0.6], atol=1e-12)
        with self.assertRaisesRegex(ValueError, 'No MM neighbors'):
            write_embedding(self.root, region, source, charges)
        self.assertFalse((self.root / 'environment.pc').exists())

    def test_internal_resp_on_two_separated_cisplatin_molecules(self):
        # Two copies of the repository geometry, with an analytic test ESP.
        original = Path(TESTFILES, 'input.xyz')
        xyz = np.loadtxt(original, usecols=(1, 2, 3), skiprows=2)
        elements = np.loadtxt(original, usecols=0, skiprows=2, dtype=str)
        pair = self.root / 'cisplatin_pair.xyz'
        pair.write_text('22\nTwo copies of cisplatin\n' + ''.join(
            f'{el} {x + offset} {y} {z}\n'
            for offset in (0, 12) for el, (x, y, z) in zip(elements, xyz)))
        regions = plan_regions(pair)
        self.assertEqual([r.metals for r in regions], [[0], [11]])
        reference = np.array([0.6, -0.6, 0.2, 0.2, 0.2, -0.6, 0.2, 0.2, 0.2, -0.3, -0.3])
        jobs = []
        for r in regions:
            coords = xyz + [12 if r.metals[0] else 0, 0, 0]
            grid = _surface(elements, coords) / BOHR_ANGSTROM
            matrix = 1. / cdist(grid, coords / BOHR_ANGSTROM)
            potential = matrix @ reference
            fitted = fit_resp(elements, coords / BOHR_ANGSTROM, grid, potential, 0)
            self.assertLess(np.linalg.norm(matrix @ fitted - potential), 0.1 * np.linalg.norm(potential))
            file = self.root / f'pt_{r.metals[0]}.chg'
            file.write_text(''.join(f'{row} {q:.12f}\n'
                                    for row, q in zip(r.xyz.splitlines()[2:], fitted)))
            jobs.append((r, range(11), file, 0))
        assemble_charges(pair, 0, None, jobs, self.out)
        charges = np.loadtxt(self.out, usecols=4).reshape(2, 11)
        np.testing.assert_allclose(charges[0], charges[1], atol=1e-8)
        np.testing.assert_allclose(charges.sum(axis=1), 0., atol=1e-8)

    def test_preflight_bad_charge_inputs(self):
        for bad in (None, [], [True]*50, [0.]*49 + [float('nan')], [0.]*49 + [float('inf')]):
            with self.assertRaises(ValueError):
                validate_mm_charges(self.path, bad)
        with self.assertRaisesRegex(ValueError, 'mm_charges'):
            validate_charge_budget(self.path, 0, None, self.regions, [0, 0])
        with self.assertRaisesRegex(ValueError, 'sum'):
            validate_charge_budget(self.path, 1, self.mm, self.regions, [0, 0])
        with self.assertRaisesRegex(ValueError, 'Overlapping'):
            validate_charge_budget(self.path, 0, self.mm, self.regions[:1]*2, [0, 0])

    def test_refuse_bad_local_results_before_replacing_output(self):
        self.out.write_text('prior run')
        a, b = [self.fit(r, 0.1) for r in self.regions]
        region, order, path, charge = a
        with self.assertRaisesRegex(ValueError, 'mapping'):
            assemble_charges(self.path, 0, self.mm, [(region, [0]*len(order), path, charge), b], self.out)
        data = path.read_text().splitlines()
        for row, text, error in [(0, 'H 0 0 0 nan', 'Nonfinite'), (0, 'H 0 0 0 0.3', 'sum'),
                                 (0, 'C 0 0 0 0.1', 'order'), (-1, 'N 12 0 0 0', 'Heavy atom')]:
            copy = data.copy()
            copy[row] = text
            path.write_text('\n'.join(copy))
            with self.assertRaisesRegex(ValueError, error):
                assemble_charges(self.path, 0, self.mm, [a, b], self.out)
        self.assertEqual(self.out.read_text(), 'prior run')
