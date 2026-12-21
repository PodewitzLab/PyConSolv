"""Regression cases for issues 12 and 14. No external Amber installation required."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from PyConSolv.misc.atom_parameters import check_atom_restart
from PyConSolv.misc.frcmod import frcmodParser
from PyConSolv.misc.headless import load_config, write_charges
from PyConSolv.misc.inputparser import XYZ
from PyConSolv.misc.mol2 import mol2Parser
from PyConSolv.utils.charge import ChargeChanger
from tests.helpers import radii_files


class FragmentIdentity(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.xyz = XYZ(*radii_files())

    def prepare(self, rows):
        source = self.root / 'input.xyz'
        source.write_text(f'{len(rows)}\nfixture\n' + '\n'.join(rows) + '\n')
        self.xyz.prepareMCPB(str(source))
        return self.xyz

    def test_boron_connectivity_and_name_from_xyz(self):
        xyz = self.prepare(['Pt 0 0 0', 'B 2 0 0', 'H 3.19 0 0', 'H 2 1.19 0'])
        self.assertEqual(xyz.connected, [[0], [1, 2, 3]])
        self.assertEqual(xyz.filenames, ['PT.pdb', 'M2.pdb'])
        self.assertIn('0 @B1 1', xyz.metalBonds)
        self.assertEqual(xyz.linkList[1], [2, 3])
        self.assertFalse(xyz.isMetal('B'))
        self.assertEqual((self.root / 'M2.pdb').read_text().splitlines()[0][76:78].strip(), 'B')

    def test_reserve_singletons_before_allocating_any_names(self):
        xyz = self.prepare([f'Cl {4*i} 0 0' for i in range(6)] + ['F 30 0 0', 'F 34 0 0'])
        self.assertNotIn('F.pdb', xyz.filenames)
        self.assertEqual(len(set(xyz.filenames)), 8)
        self.assertEqual(xyz.atomtypes[-2:], ['F0', 'F1'])
        self.assertEqual((self.root / 'filenames.restart').read_text().splitlines(), xyz.filenames)

    def test_repeated_single_letter_metal_and_many_fragments(self):
        xyz = self.prepare(['K 0 0 0', 'K 6 0 0'] + [f'Cl {10+4*i} 0 0' for i in range(28)])
        self.assertEqual(xyz.filenames[:2], ['K.pdb', 'M2.pdb'])
        self.assertEqual(len(set(xyz.filenames)), 30)
        self.assertEqual(xyz.filenames.count('K.pdb'), 1)
        self.assertTrue(all(len(Path(name).stem) <= 2 for name in xyz.filenames))

    def test_zero_bond_fragments_and_restarted_bond_ids(self):
        xyz = self.prepare(['Cl 0 0 0', 'H 5 0 0', 'H 5.75 0 0', 'Cl 10 0 0',
                            'H 15 0 0', 'H 15.75 0 0'])
        (self.root / 'chargeMap.dat').write_text('D 0\nC -1\nB 0\nA -1\n')
        xyz.writeMol2Files()
        for name in ('B', 'D'):
            (self.root / f'{name}.mol2').write_text(
                f'@<TRIPOS>MOLECULE\n{name}\n2 1 1 0 0\nSMALL\nbcc\n@<TRIPOS>ATOM\n'
                f'7 H1 0 0 0 h1 1 {name} 0\n9 H2 1 0 0 h1 1 {name} 0\n'
                '@<TRIPOS>BOND\n1 7 9 1\n')
        changer = ChargeChanger()
        charges = [[q] for q in (-.9, .1, -.1, -1.1, .2, -.2)]
        for name in 'ABCD':
            changer.change(self.root / f'{name}.mol2', self.root / f'{name}x.mol2', name, charges)
        parser = mol2Parser(str(self.root), [name+'x' for name in 'ABCD'])
        parser.writeCombinedMol2()
        path = self.root / 'LIG.mol2'
        first = path.read_text()
        atoms, tail = first.split('@<TRIPOS>ATOM\n')[1].split('@<TRIPOS>BOND\n')
        bonds, residues = tail.split('@<TRIPOS>SUBSTRUCTURE\n')
        self.assertEqual([row.split()[:3] for row in bonds.splitlines() if row.strip()],
                         [['1', '2', '3'], ['2', '5', '6']])
        rows = [line.split() for line in atoms.splitlines() if line.strip()]
        self.assertEqual([r[6] for r in rows], list('122344'))
        self.assertEqual([float(r[8]) for r in rows], [q[0] for q in charges])
        self.assertEqual([r.split()[2] for r in residues.splitlines() if r.strip()], list('1245'))
        parser.writeCombinedMol2()
        self.assertEqual(path.read_text(), first)

    def test_complete_parameter_rows(self):
        for name, kind in [('A', 'Cl'), ('B', 'C'), ('C', 'Cl')]:
            (self.root / f'{name}.frcmod').write_text(
                f'Remark\nMASS\n{kind} 12.0\n\nBOND\n\nANGLE\n\nDIHE\n'
                'X -c3-c3-X  1 0.1 0 -3\nX -c3-c3-X  1 0.2 0 2\n'
                f'\nIMPROPER\n\nNONBON\n  {kind}  1.0  0.1\n')
        parser = frcmodParser(str(self.root), list('ABC'))
        parser.writeCombinedFrcmod()
        text = (self.root / 'LIG.frcmod').read_text()
        self.assertEqual(text.count('Cl 12.0'), 1)
        self.assertIn('\nC 12.0\n', text)
        self.assertEqual(text.count('X -c3-c3-X'), 2)
        self.assertIn('  C  1.0  0.1', text)
        self.assertEqual(text.count('  Cl  1.0  0.1'), 1)

    def test_multiple_custom_sites_and_resp_restart(self):
        # Synthetic parameters exercise serialization only.
        xyz = self.prepare(['Cl 0 0 0', 'Cl 6 0 0', 'F 12 0 0'])
        spec = dict(element='Cl', type='Z1', mass=35.45, rmin_half=2., epsilon=.1)
        custom = {'B': dict(spec, type='Z2', epsilon=.2), 'A': spec,
                  'C': dict(spec, element='F', type='Z3', mass=19.)}
        path = self.root / 'job.json'
        path.write_text(json.dumps(dict(fragment_charges={'B': -1, 'C': -1, 'A': -1},
                                        atom_parameters=custom)))
        job = load_config(path)
        write_charges(self.root, xyz.filenames, job['fragment_charges'], -3)
        xyz.writeMol2Files(job['atom_parameters'])
        xyz.writeConnections(str(self.root))
        restart = XYZ(*radii_files())
        restart.readFilenames(str(self.root))
        restart.charges = [['Cl', -.8], ['Cl', -1.2], ['F', -1.]]
        restart.orderRESP(self.root)
        changer = ChargeChanger()
        names = [Path(f).stem for f in restart.filenames]
        for name in names:
            changer.change(self.root / f'{name}.mol2', self.root / f'{name}x.mol2',
                           name, restart.charges)
        mol2Parser(str(self.root), [name+'x' for name in names]).writeCombinedMol2()
        frcmodParser(str(self.root), names).writeCombinedFrcmod()
        combined = (self.root / 'LIG.mol2').read_text()
        self.assertIn('3 0 3 0 0', combined)
        rows = [r.split() for r in combined.split('@<TRIPOS>ATOM\n')[1].split('@<TRIPOS>BOND')[0].splitlines()]
        self.assertEqual([r[5] for r in rows], ['Z1', 'Z2', 'Z3'])
        self.assertEqual([float(r[-1]) for r in rows], [-.8, -1.2, -1.])
        params = (self.root / 'LIG.frcmod').read_text()
        for kind in ('Z1', 'Z2', 'Z3'):
            self.assertEqual(params.count(kind), 2)
        self.assertIn('Z2  2  0.2', params)

    def test_bad_sites_rejected_before_outputs(self):
        xyz = self.prepare(['Cl 0 0 0', 'Cl 6 0 0', 'H 12 0 0', 'H 12.75 0 0'])
        write_charges(self.root, xyz.filenames, dict(A=-1, B=-1, C=0), -2)
        spec = dict(element='Cl', type='Z1', mass=35.45, rmin_half=2., epsilon=.1)
        for settings in ({'A': spec, 'B': dict(spec, epsilon=.5)}, {'A': dict(spec, type='Cl')},
                         {'A': dict(spec, mass=-1)}, {'B': dict(spec, element='Br')},
                         {'C': spec}, {'D': spec}, {'A': dict(spec, type='M1')},
                         {'A': dict(spec, rmin_half=float('nan'))}):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                xyz.writeMol2Files(settings)
            self.assertFalse(list(self.root.glob('*.mol2')))
            self.assertFalse(list(self.root.glob('*.frcmod')))

    def test_interleaved_atoms_reorder_charges(self):
        xyz = self.prepare(['H 0 0 0', 'Cl 9 0 0', 'H 0.75 0 0', 'Cl 15 0 0'])
        xyz.writeConnections(str(self.root))
        xyz.charges = [[q] for q in (.2, -.8, -.2, -1.2)]
        xyz.orderRESP(self.root)
        self.assertEqual(xyz.charges, [[.2], [-.2], [-.8], [-1.2]])
        (self.root / 'Connections_old').write_text('0 1 1 3')
        with self.assertRaisesRegex(ValueError, 'Connections_old'):
            xyz.orderRESP(self.root)

    def test_no_bond_may_refer_to_another_fragment(self):
        parser = mol2Parser(str(self.root), [])
        parser.files = [['@<TRIPOS>ATOM', '1 Cl0 0 0 0 Cl 1 A -1'],
                        ['@<TRIPOS>ATOM', '2 Cl1 2 0 0 Cl 1 B -1', '@<TRIPOS>BOND', '1 1 2 1']]
        with self.assertRaisesRegex(ValueError, 'fragment 2'):
            parser.joinMol2()

    def test_restart_requires_unchanged_atom_parameters(self):
        spec = {'A': dict(element='Cl', type='Z1', mass=35.45, rmin_half=2., epsilon=.1)}
        check_atom_restart(self.root, {})
        with self.assertRaisesRegex(ValueError, 'changed'):
            check_atom_restart(self.root, spec)
        (self.root / 'atom_parameters.json').write_text(json.dumps(spec))
        check_atom_restart(self.root, spec)
        with self.assertRaisesRegex(ValueError, 'changed'):
            check_atom_restart(self.root, {})
        spec['A']['epsilon'] = .2
        with self.assertRaisesRegex(ValueError, 'changed'):
            check_atom_restart(self.root, spec)
