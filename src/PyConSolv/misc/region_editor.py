"""Interactive, optional Matplotlib view of the same regions used by headless jobs."""
from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from .regions import RegionPlanner, SETTING_KEYS


class RegionEditor:
    """Click atoms in a rotatable XYZ model to adjust and save QM selections."""

    def __init__(self, path, radius, groups, output, config=None):
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Button, RadioButtons, TextBox

        self.output = Path(output)
        if self.output.resolve() == Path(path).resolve():
            raise ValueError('Use a separate JSON output file for the edited groups')
        self.config = deepcopy(config or {})
        self.planner = RegionPlanner(path)
        self.radius = radius
        self.groups = deepcopy(groups or [])
        self.planner.plan(radius, self.groups)
        assigned = {i for group in self.groups for i in group['metals']}
        self.groups.extend({'metals': [i + 1]} for i in self.planner.metals if i + 1 not in assigned)
        for group in self.groups:
            group.setdefault('radius', radius)
        self.selected = 0
        self.history = []
        self.saved = False
        self.press = None
        self.labels = False
        self.zoom = False
        self.regions = self.planner.plan(radius, self.groups)
        self.fig = plt.figure(figsize=(11, 7), facecolor='#fafafa')
        self.fig.canvas.manager.set_window_title('PyConSolv • QM regions')
        self.ax = self.fig.add_axes([0, .13, .70, .83], projection='3d', facecolor='#fafafa',
                                    computed_zorder=False)
        self.ax.set_axis_off()
        self.ax.set_proj_type('ortho')
        self.ax.set_box_aspect((1, 1, 1))
        self.fig.text(.035, .95, 'QM region editor', size=17, weight='bold')
        self.info = self.fig.text(.69, .94, '', va='top', size=12, weight='bold')
        self.status = self.fig.text(.035, .03, '', size=10, wrap=True)
        self.fig.text(.035, .12, 'Drag to rotate. Click a metal to select it. Use Group to couple two sites.', size=10)
        for i, (name, color) in enumerate([('Selected QM', '#056490'), ('Other QM', '#2a9475'),
                                           ('MM', '#747b89'), ('Metal', '#b56800'), ('H cap', '#ca3059')]):
            self.fig.text(.035 + .129*i, .08, '● ' + name, color=color, size=10)
        self.mode = RadioButtons(self.fig.add_axes([.69, .49, .275, .25]),
                                 ['Inspect', 'Include', 'Exclude', 'Clear edit', 'Group'])
        self.box = TextBox(self.fig.add_axes([.80, .765, .165, .055]), 'Radius (Å)  ',
                           initial=str(self.groups[0]['radius']))
        self.box.on_submit(self._radius)
        self.buttons = []
        for i, (text, action) in enumerate([('Atom labels', self._labels), ('Focus', self._focus),
                                             ('Undo', self._undo), ('Save JSON', self._save)]):
            ax = self.fig.add_axes([.69 + (i % 2)*.145, .39 - (i // 2)*.09, .13, .065])
            button = Button(ax, text, color='#e5edf1', hovercolor='#c7e5ef')
            button.on_clicked(action)
            self.buttons.append(button)
        self.fig.text(.69, .255, 'Press Enter to apply the radius.\n'
                      'Include or exclude an atom by\nclicking it in the chosen mode.\n'
                      'Pink crosses are hydrogen caps.', va='top', size=10, linespacing=1.5)
        self.fig.canvas.mpl_connect('button_press_event', self._on_press)
        self.fig.canvas.mpl_connect('button_release_event', self._on_release)
        self._draw(reset=True)

    def _active(self):
        return next(r for r in self.regions if self.selected in r.group_ids)

    def _message(self, text):
        self.status.set_text(text)
        self.fig.canvas.draw_idle()

    def _draw(self, reset=False):
        from mpl_toolkits.mplot3d.art3d import Line3DCollection

        graph = self.planner
        coords = graph.coords
        active = self._active()
        for artist in [*self.ax.collections, *self.ax.texts]:
            artist.remove()
        colors = np.full(len(coords), '#b5bcc6', dtype='<U7')
        for region in self.regions:
            ids = [i for i in region.indices if i is not None]
            colors[ids] = '#056490' if region is active else '#2a9475'
        colors[graph.metals] = '#df9417'
        sizes = np.where(graph.atoms == 'H', 25, 82)
        sizes[graph.metals] = 190
        self.ax.scatter(*coords.T, s=sizes, c=colors, depthshade=False, zorder=2)
        bonds = [[coords[i], coords[j]] for i, links in enumerate(graph.links) for j in links if j > i]
        if bonds:
            self.ax.add_collection3d(Line3DCollection(bonds, colors='#8a929b', linewidths=1.4))
        for region in self.regions:
            if region.boundary:
                cap_rows = region.xyz.splitlines()[-len(region.boundary):]
                caps = np.array([line.split()[1:] for line in cap_rows], dtype=float)
                self.ax.scatter(*caps.T, s=68, c='#ca3059', marker='X', depthshade=False, zorder=3)
        for i, atom in enumerate(graph.atoms):
            if self.labels or i in graph.metals:
                self.ax.text(*coords[i], f'  {atom}{i + 1}', fontsize=9)
        if reset:
            view = coords[[i for i in active.indices if i is not None]] if self.zoom else coords
            center = (view.max(axis=0) + view.min(axis=0)) / 2
            # Bound all rotations while using the available canvas at equal XYZ scale.
            span = max(2.0, np.linalg.norm(view - center, axis=1).max() * 0.68)
            for x, limits in zip(center, (self.ax.set_xlim, self.ax.set_ylim, self.ax.set_zlim)):
                limits(x - span, x + span)
        spec = self.groups[self.selected]
        self._reset_radius()
        self.info.set_text(f"Metal IDs  {', '.join(map(str, spec['metals']))}\n"
                           f"Atoms  {len(active.indices)}     Caps  {len(active.boundary)}\n"
                           f"QM jobs  {len(self.regions)}")
        ids = ', '.join(str(i + 1) for i in active.metals)
        self._message(f'Active QM model includes metal IDs {ids}.')

    def _reset_radius(self):
        self.box.eventson = False
        self.box.set_val(str(self.groups[self.selected]['radius']))
        self.box.eventson = True

    def _apply(self, groups, selected):
        try:
            regions = self.planner.plan(self.radius, groups)
        except ValueError as exc:
            self._reset_radius()
            self._message(str(exc))
            return
        self.history.append((self.groups, self.selected))
        self.regions, self.groups, self.selected = regions, groups, selected
        self._draw(reset=self.zoom)

    def _radius(self, text):
        groups = deepcopy(self.groups)
        try:
            groups[self.selected]['radius'] = float(text)
        except ValueError:
            self._reset_radius()
            self._message('Enter a positive radius in angstroms.')
            return
        self._apply(groups, self.selected)

    def _labels(self, event):
        self.labels = not self.labels
        self._draw()

    def _focus(self, event):
        self.zoom = not self.zoom
        self._draw(reset=True)

    def _undo(self, event):
        if self.history:
            self.groups, self.selected = self.history.pop()
            self.regions = self.planner.plan(self.radius, self.groups)
            self._draw(reset=self.zoom)

    def _on_press(self, event):
        self.press = (event.x, event.y) if event.inaxes is self.ax and event.button == 1 else None

    def _on_release(self, event):
        from mpl_toolkits.mplot3d import proj3d

        start, self.press = self.press, None
        if start is None or event.inaxes is not self.ax or np.linalg.norm(np.subtract(start, (event.x, event.y))) > 4:
            return
        x, y, _ = proj3d.proj_transform(*self.planner.coords.T, self.ax.get_proj())
        pixels = self.ax.transData.transform(np.column_stack((x, y)))
        distances = np.linalg.norm(pixels - [event.x, event.y], axis=1)
        if distances.min() <= 12:
            self.pick(int(distances.argmin()), self.mode.value_selected)

    def pick(self, index, mode):
        """Apply one click on an original atom. Cap markers cannot become original atoms."""
        atom_id = index + 1
        groups = deepcopy(self.groups)
        spec = groups[self.selected]
        if index in self.planner.metals:
            other = next(k for k, group in enumerate(groups) if atom_id in group['metals'])
            if mode != 'Group' or other == self.selected:
                self.selected = other
                self._draw(reset=self.zoom)
                return
            partner = groups[other]
            if SETTING_KEYS.intersection(spec) or SETTING_KEYS.intersection(partner):
                self._message('Group these metals in JSON and specify one combined charge, spin and method.')
                return
            if spec['radius'] != partner['radius']:
                self._message('Use the same radius for both groups before coupling.')
                return
            for key in ('metals', 'include', 'exclude'):
                spec[key] = sorted(set(spec.get(key, [])) | set(partner.get(key, [])))
            groups.pop(other)
            self._apply(groups, self.selected - int(other < self.selected))
            return
        if mode in ('Inspect', 'Group'):
            self._message(f'{self.planner.atoms[index]} atom {atom_id}. Click a metal to select its group.')
            return
        for key in ('include', 'exclude'):
            values = set(spec.get(key, []))
            values.discard(atom_id)
            if mode.lower() == key:
                values.add(atom_id)
            spec[key] = sorted(values)
        self._apply(groups, self.selected)

    def _save(self, event):
        import matplotlib.pyplot as plt

        for region in self.regions:
            if len(region.group_ids) > 1 and any(
                    SETTING_KEYS.intersection(self.groups[i]) for i in region.group_ids):
                self._message('Overlapping groups have chemistry settings. Combine their metals and settings in JSON.')
                return
        try:
            data = {**self.config, 'regions': self.groups}
            self.output.write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
        except OSError as exc:
            self._message(f'Could not save settings. {exc}')
            return
        self.saved = True
        plt.close(self.fig)


def edit_regions(path, radius, groups, output, config=None):
    """Show the editor. Closing the window without saving leaves the output untouched."""
    import matplotlib.pyplot as plt

    if plt.get_backend().lower() in ('agg', 'pdf', 'svg', 'ps', 'cairo', 'pgf', 'template') or \
            'inline' in plt.get_backend().lower():
        raise RuntimeError('The region editor needs an interactive Matplotlib backend and display.')
    editor = RegionEditor(path, radius, groups, output, config)
    plt.show(block=True)
    return int(editor.saved)
