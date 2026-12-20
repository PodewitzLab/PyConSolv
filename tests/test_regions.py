"""Regression tests for the independent QM planner and its 3D editor."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from PyConSolv.misc.fragmenting import Fragmentor
from PyConSolv.misc.region_editor import RegionEditor, edit_regions
from PyConSolv.misc.regions import RegionPlanner, plan_regions
from tests.helpers import REFERENCE, TESTFILES
from tests.test_molecules import copper_acetate


DIMER = Path(TESTFILES, 'diplatinum.xyz')


class TestRegionPlanner(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.model = Path(temp.name, 'model.xyz')

    def test_separated_platinum_sites_keep_angles_and_cap_the_linker(self):
        graph = RegionPlanner(DIMER)
        left, right = graph.plan()
        self.assertEqual([left.metals, right.metals], [[36], [43]])
        self.assertEqual(left.indices, [*range(6), *range(36, 43), None])
        self.assertEqual(right.indices, [*range(30, 36), *range(43, 50), None])
        self.assertEqual([left.boundary, right.boundary], [[(3, 6)], [(30, 27)]])
        for site in left, right:
            self.model.write_text(site.xyz)
            local = Fragmentor(self.model)
            self.assertEqual(len(local.xyz.metalBonds), 4)
            self.assertEqual(local.xyz.atoms[-1], 'H')
            # Reconstruct the original metal and donor neighborhoods from
            # the serialized model, including each donor's angle partners.
            metal, = site.metals
            for i in {metal} | graph.links[metal]:
                neighbors = local.xyz.linkList[site.indices.index(i)]
                self.assertEqual({site.indices[j] for j in neighbors}, graph.links[i])
            (anchor, outside), = site.boundary
            direction = graph.coords[outside] - graph.coords[anchor]
            expected_cap = graph.coords[anchor] + 1.09 * direction / np.linalg.norm(direction)
            np.testing.assert_allclose(local.xyz.coords[-1], expected_cap)

    def test_overlapping_and_explicitly_coupled_sites(self):
        merged, = plan_regions(DIMER, 8, [{'metals': [44]}, {'metals': [37]}])
        self.assertEqual(merged.indices, list(range(50)))
        self.assertEqual(merged.group_ids, [0, 1])
        self.assertEqual(merged.boundary, [])
        coupled, = plan_regions(DIMER, groups=[{'metals': [44, 37]}])
        self.assertEqual(coupled.metals, [36, 43])
        self.assertEqual(coupled.boundary, [(3, 6), (30, 27)])
        self.assertEqual(coupled.indices[-2:], [None, None])
        self.assertEqual(len(coupled.indices), 28)

    def test_per_site_edits_preserve_original_group_mapping(self):
        groups = [{'metals': [44], 'radius': 5, 'exclude': [28]},
                  {'metals': [37], 'include': [7]}]
        left, right = plan_regions(DIMER, groups=groups)
        self.assertEqual(left.group_ids, [1])
        self.assertEqual(right.group_ids, [0])
        self.assertEqual(left.boundary, [(6, 9)])
        self.assertEqual(right.boundary, [(30, 27)])
        self.assertTrue({6, 7, 8}.issubset(left.indices))
        self.assertNotIn(27, right.indices)

    def test_cisplatin_and_bridged_copper_acetate(self):
        cisplatin, = plan_regions(Path(REFERENCE, 'input.xyz'), 1)
        self.assertEqual(cisplatin.indices, list(range(11)))
        self.model.write_text(copper_acetate())
        paddlewheel, = plan_regions(self.model, 2.2)
        self.assertEqual(paddlewheel.metals, [0, 1])
        self.assertEqual(paddlewheel.boundary, [(4, 5), (11, 12), (18, 19), (25, 26)])
        self.assertEqual(len(paddlewheel.indices), 18)
        self.model.write_text(paddlewheel.xyz)
        self.assertEqual(len(Fragmentor(self.model).xyz.metalBonds), 8)

    def test_oxo_bridge_forces_merge_even_at_small_radius(self):
        self.model.write_text('3\noxo bridge\nFe -1.9 0 0\nO 0 0 0\nFe 1.9 0 0\n')
        region, = plan_regions(self.model, 0.1)
        self.assertEqual(region.metals, [0, 2])
        self.assertEqual(region.indices, [0, 1, 2])

    def test_coordinated_pyridine_ring_stays_whole(self):
        # Idealized planar ligand. Only N and two ortho carbons are
        # required by metal-angle preservation alone.
        rows = ['Pt -3.4 0 0']
        for k in range(6):
            angle = k * np.pi / 3
            atom = 'C' if k else 'N'
            rows.append(f'{atom} {-1.39*np.cos(angle)} {1.39*np.sin(angle)} 0')
        self.model.write_text('7\nPt and pyridine heavy atoms\n' + '\n'.join(rows))
        region, = plan_regions(self.model, 0.1)
        self.assertEqual(region.indices, list(range(7)))
        self.assertEqual(region.boundary, [])

    def test_invalid_edits_are_rejected(self):
        planner = RegionPlanner(DIMER)
        for spec in ({'metals': []}, {'metals': [1]}, {'metals': [37, 37]},
                     {'include': [0]}, {'include': [51]}, {'include': [True]},
                     {'exclude': [1]}, {'exclude': [2]}, {'exclude': [4]},
                     {'exclude': [37]}, {'include': [7], 'exclude': [7]}, {'radius': 6, 'exclude': [7]},
                     {'charge': True}, {'multiplicity': 0}, {'fragment_charges': {'PT': 1.5}},
                     {'radius': -1}, {'radius': float('nan')}, {'unknown': 1}):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                planner.plan(groups=[{'metals': [37], **spec}])
        with self.assertRaisesRegex(ValueError, 'only one'):
            planner.plan(groups=[{'metals': [37]}] * 2)

    def test_bad_geometry(self):
        for xyz in ('1\nwrong count\nPt 0 0 0\nPt 3 0 0', '1\nno metal\nO 0 0 0',
                    '2\ncoincident\nPt 0 0 0\nN 0 0 0', '1\nnonfinite\nPt nan 0 0'):
            self.model.write_text(xyz)
            with self.subTest(xyz=xyz), self.assertRaises(ValueError):
                plan_regions(self.model)


class TestRegionEditor(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.output = Path(temp.name, 'job.json')

    def editor(self, groups=None, config=None):
        import matplotlib.pyplot as plt
        editor = RegionEditor(DIMER, 4, groups, self.output, config)
        self.addCleanup(plt.close, editor.fig)
        return editor

    def test_click_rotate_edit_and_save(self):
        from mpl_toolkits.mplot3d import proj3d

        config = {'regions': [{'metals': [37], 'charge': 0}], 'counterion': 'Na'}
        editor = self.editor(config['regions'], config)
        editor.fig.canvas.draw()
        x, y, _ = proj3d.proj_transform(*editor.planner.coords[43], editor.ax.get_proj())
        px, py = editor.ax.transData.transform((x, y))
        click = SimpleNamespace(x=px, y=py, button=1, inaxes=editor.ax)
        editor._on_press(click)
        editor._on_release(SimpleNamespace(x=px + 10, y=py, inaxes=editor.ax))
        self.assertEqual(editor.selected, 0)
        editor._on_press(click)
        editor._on_release(click)
        self.assertEqual(editor.selected, 1)
        editor.pick(36, 'Group')
        self.assertEqual(len(editor.groups), 2)  # Cannot discard charge settings.
        editor._radius('5')
        editor.pick(27, 'Exclude')
        self.assertEqual(editor._active().boundary, [(30, 27)])
        editor.pick(27, 'Clear edit')
        self.assertEqual(editor._active().boundary, [(27, 24)])
        editor.pick(24, 'Include')
        self.assertEqual(editor._active().boundary, [(24, 21)])
        editor._save(None)
        self.assertTrue(editor.saved)
        data = json.loads(self.output.read_text())
        self.assertEqual(data['counterion'], 'Na')
        self.assertEqual(data['regions'][0]['charge'], 0)
        self.assertEqual(config['regions'], [{'metals': [37], 'charge': 0}])
        self.assertEqual(plan_regions(DIMER, groups=data['regions']), editor.regions)

    def test_invalid_edit_group_and_undo(self):
        editor = self.editor()
        editor.box.set_val('nan')
        self.assertEqual(editor.box.text, '4')
        editor.pick(0, 'Exclude')
        self.assertIn('Cannot exclude', editor.status.get_text())
        self.assertFalse(editor.history)
        editor.pick(43, 'Inspect')
        editor.pick(36, 'Group')
        self.assertEqual(len(editor.regions), 1)
        self.assertEqual(editor.groups[0]['metals'], [37, 44])
        editor._undo(None)
        self.assertEqual(len(editor.regions), 2)
        self.assertEqual(editor.selected, 1)
        self.assertFalse(self.output.exists())

    def test_overlap_with_chemistry_settings_cannot_overwrite_saved_file(self):
        self.output.write_text('prior settings')
        editor = self.editor([{'metals': [37], 'charge': 0}])
        editor._radius('12')
        self.assertEqual(len(editor.regions), 1)
        editor._save(None)
        self.assertFalse(editor.saved)
        self.assertIn('Overlapping groups', editor.status.get_text())
        self.assertEqual(self.output.read_text(), 'prior settings')

    def test_refuse_input_overwrite_and_noninteractive_backend(self):
        with self.assertRaisesRegex(ValueError, 'separate JSON'):
            RegionEditor(DIMER, 4, None, DIMER)
        with patch('matplotlib.pyplot.get_backend', return_value='Agg'):
            with self.assertRaisesRegex(RuntimeError, 'interactive'):
                edit_regions(DIMER, 4, None, self.output)
        self.assertFalse(self.output.exists())
