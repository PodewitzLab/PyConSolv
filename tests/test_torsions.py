"""Constrained molecular scans, MM subtraction and replacement torsion tests."""
from importlib.util import find_spec
from itertools import combinations, product
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import parmed as pmd
from rdkit import Chem
from rdkit.Chem import AllChem

from PyConSolv.misc import torsions as t


def _molecule(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=73):
        raise RuntimeError('RDKit embedding failed')
    return mol


def _log(energy):
    return ('FINAL SINGLE POINT ENERGY    -1.0\nTHE OPTIMIZATION HAS CONVERGED\n'
            f'FINAL SINGLE POINT ENERGY    {energy:.14f}\nORCA TERMINATED NORMALLY\n')


class TestTorsions(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.job = Path(tmp.name)
        self.scan = self.job / 'scan'
        self.ligand = self.job / 'butane.sdf'
        self.butane = _molecule('CCCC')
        Chem.MolToMolFile(self.butane, str(self.ligand))

    def test_prepare(self):
        self.assertEqual(t.rotors(_molecule('CC(=O)NC')), [])
        self.assertEqual(t.rotors(_molecule('C1CCCCC1')), [])
        self.assertEqual(t.rotors(_molecule('CCCCC')), [(1, 2, 3, 4), (2, 3, 4, 5)])
        t.main(['prepare', str(self.ligand), str(self.scan), '--step', '45',
                '--cpu', '3', '--memory', '1234'])
        spec = json.loads((self.scan / 'scan.json').read_text())
        self.assertEqual(spec['dihedrals'], [[1, 2, 3, 4]])
        points = list(t._points(self.scan, spec))
        self.assertEqual(len(points), 8)
        for _, _, angle, folder in points:
            deck = (folder / 'scan.inp').read_text()
            self.assertIn('{ D 0 1 2 3 C }', deck)
            self.assertIn('%pal nprocs 3 end', deck)
            self.assertIn('%maxcore 1234', deck)
            xyz = t._coordinates(folder / 'input.xyz', spec['elements'])
            phi = np.degrees(t._dihedral(xyz, (0, 1, 2, 3)))
            self.assertAlmostEqual((phi-angle+180) % 360 - 180, 0, places=6)
        with self.assertRaises(FileExistsError):
            t.prepare(self.ligand, self.scan)

    def test_bad_settings(self):
        for kwargs in (dict(dihedrals=[[1, 2, 3, 4], [4, 3, 2, 1]]),
                       dict(dihedrals=[[1, 3, 2, 4]]), dict(dihedrals=[[0, 1, 2, 3]]),
                       dict(charge=1), dict(step=17), dict(memory=0), dict(cpu=0),
                       dict(qm_backend='unknown'), dict(basis='sto-3g'),
                       dict(qm_backend='pyscf', basis='')):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                t.prepare(self.ligand, self.scan, **kwargs)
        self.assertFalse(self.scan.exists())
        with self.assertRaisesRegex(ValueError, 'wildcard'):
            t.write_terms(self.job / 'bad.prm', {('X','CT','CT','CT'): [1]}, 'charmm')

    def test_execute_and_resume(self):
        ligand = self.ligand.with_suffix('.xyz')
        Chem.MolToXYZFile(self.butane, str(ligand))
        spec = t.prepare(ligand, self.scan, step=45)
        # Older scan directories have no backend key.
        del spec['qm_backend']
        (self.scan / 'scan.json').write_text(json.dumps(spec))
        script = self.job / 'orca'
        script.write_text("#!/bin/sh\ncp input.xyz scan.xyz\necho '" + _log(-157.3) + "'\n")
        script.chmod(0o755)
        folders = [folder for _, _, _, folder in t._points(self.scan, spec)]
        first = folders[0] / 'scan.out'
        xyz = folders[0] / 'scan.xyz'
        with patch.object(t, 'orca_executable', return_value=str(script)):
            t.run(self.scan)
            _, qm, _ = t._scan_data(self.scan, spec)
            np.testing.assert_allclose(qm, -157.3 * t.HARTREE_TO_KCAL)
            with patch.object(t.subprocess, 'run', side_effect=AssertionError('unexpected rerun')):
                t.run(self.scan)
            xyz.write_bytes((folders[1] / 'scan.xyz').read_bytes())
            with self.assertRaisesRegex(ValueError, 'Constraint missed'):
                t._scan_data(self.scan, spec)
            t.run(self.scan)
            first.write_text('ORCA TERMINATED NORMALLY')
            with self.assertRaisesRegex(ValueError, 'unconverged'):
                t._scan_data(self.scan, spec)
            script.write_text('#!/bin/sh\nexit 1\n')
            with self.assertRaisesRegex(RuntimeError, 'ORCA failed'):
                t.run(self.scan)
            self.assertFalse(xyz.exists())

    def test_prepare_pyscf(self):
        spec = t.prepare(self.ligand, self.scan, step=45, qm_backend='pyscf')
        self.assertEqual((spec['method'], spec['basis']), ('PBE0', 'def2-SVP'))
        self.assertEqual(len(list(self.scan.rglob('input.xyz'))), 8)
        self.assertFalse(list(self.scan.rglob('scan.inp')))

    @unittest.skipUnless(find_spec('pyscf'), 'Install PySCF for relaxed torsion scans')
    def test_pyscf_relaxed_peroxide_and_restart(self):
        from PyConSolv.interfaces import pyscf_engine

        source = self.job / 'peroxide.xyz'
        source.write_text('4\nHydrogen peroxide\n'
                          'O 0 0 0\nO 1.47 0 0\nH -0.084 0.957 0\nH 1.554 0 0.957\n')
        with patch.object(t, 'orca_executable', side_effect=AssertionError('unexpected ORCA lookup')):
            t.main(['prepare', str(source), str(self.scan), '--qm-backend', 'pyscf', '--step', '45',
                    '--method', 'HF', '--basis', 'sto-3g', '--dihedral', '3', '1', '2', '4'])
            t.main(['run', str(self.scan)])
        spec = json.loads((self.scan / 'scan.json').read_text())
        xyz, qm, scans = t._scan_data(self.scan, spec)
        self.assertEqual(xyz.shape, (8, 4, 3))
        # Compare with this specific relaxed HF/STO-3G grid. The corresponding
        # rigid scan below has a larger (12.26 kcal/mol) range.
        self.assertAlmostEqual(np.ptp(qm), 9.125, delta=0.01)
        self.assertEqual(np.argmax(qm), 4)
        np.testing.assert_allclose(qm[1:4], qm[:4:-1], atol=0.01, rtol=0)
        self.assertAlmostEqual(np.linalg.norm(xyz[0, 0] - xyz[0, 1]), 1.402, delta=0.001)
        _, error = t.fit_periodic(xyz, qm, np.zeros(8), scans,
                                  {('HO', 'O', 'O', 'HO'): {(2, 0, 1, 3)}}, 3)
        self.assertLess(np.sqrt(np.mean(error**2)), 0.04)
        if find_spec('openmm'):
            _test_topology(self.job, t._ligand(source, 0))
            t.main(['fit', str(self.scan), str(self.job)])
            self.assertTrue((self.scan / 'amber_fit/torsions.frcmod').is_file())
        folder = self.scan / 'scan_001/point_000'
        self.assertFalse((folder / 'scan.out').exists())
        with patch.object(pyscf_engine, 'calculate', wraps=pyscf_engine.calculate) as optimize:
            t.run(self.scan)
            optimize.assert_not_called()
            (folder / 'scan.xyz').write_bytes((folder / 'input.xyz').read_bytes())
            with self.assertRaisesRegex(ValueError, 'Stale'):
                t._scan_data(self.scan, spec)
            t.run(self.scan)
            optimize.assert_called_once()
            np.testing.assert_allclose(t._scan_data(self.scan, spec)[1], qm, rtol=0, atol=1e-5)
        with self.assertRaisesRegex(ValueError, 'Stale'):
            t._scan_data(self.scan, dict(spec, basis='6-31G*'))
        (folder / 'pyscf.json').write_text('{')
        with patch.object(pyscf_engine, 'calculate', side_effect=RuntimeError('nonconvergence')):
            with self.assertRaisesRegex(RuntimeError, 'nonconvergence'):
                t.run(self.scan)
        self.assertFalse((folder / 'pyscf.json').exists())

    def test_shared_terms_and_scan_offsets(self):
        ligand = self.job / 'pentane.mol'
        Chem.MolToMolFile(_molecule('CCCCC'), str(ligand))
        spec = t.prepare(ligand, self.scan, step=45)
        xyz, scans = [], []
        for scan, _, _, folder in t._points(self.scan, spec):
            xyz.append(t._coordinates(folder / 'input.xyz', spec['elements']))
            scans.append(scan)
        # One transferable C-C-C-C parameter applies to both rotors.
        ids = {(0, 1, 2, 3), (1, 2, 3, 4)}
        types = ('CT',) * 4
        groups = {types: ids}
        qm = [1000 * s + sum(0.9 * np.cos(t._dihedral(frame, q)) for q in ids)
              for frame, s in zip(xyz, scans)]
        zero = np.zeros(len(xyz))
        terms, error = t.fit_periodic(xyz, qm, zero, scans, groups, 3)
        np.testing.assert_allclose(terms[types], [0.9, 0, 0], atol=1e-8)
        np.testing.assert_allclose(error, 0, atol=1e-8)
        with self.assertRaisesRegex(ValueError, 'points per scan'):
            t.fit_periodic(xyz, qm, zero, scans, groups, 4)
        with self.assertRaisesRegex(ValueError, 'ill-conditioned'):
            t.fit_periodic([xyz[0]] * len(xyz), qm, zero, scans, groups, 3)

    @unittest.skipUnless(find_spec('openmm'), 'Install OpenMM for MM energy validation')
    def test_fit_and_export(self):
        from PyConSolv.interfaces.openmm_engine import load_structure
        import openmm as mm
        from openmm import unit

        _test_topology(self.job, self.butane)
        spec = t.prepare(self.ligand, self.scan, step=45)
        folders = [f for _, _, _, f in t._points(self.scan, spec)]
        xyz = np.array([t._coordinates(f / 'input.xyz', spec['elements']) for f in folders])
        angles = np.radians(np.arange(-180, 180, 45))
        for forcefield, ext, parser in [('charmm', 'prm', pmd.charmm.CharmmParameterSet),
                                        ('amber', 'frcmod', pmd.amber.AmberParameterSet)]:
            structure = load_structure(self.job, forcefield, params=[])
            with self.assertRaisesRegex(ValueError, 'topology'):
                t._baseline(structure, dict(spec, charge=1), xyz)
            baseline, groups = t._baseline(structure, spec, xyz)
            self.assertEqual(groups, {('CT',)*4: {(0, 1, 2, 3)}})
            # Compare with an unmodified topology so missing 1-4s or other terms are visible.
            system = structure.createSystem()
            integrator = mm.VerletIntegrator(0.001)
            context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
            full = []
            for frame in xyz:
                context.setPositions(frame * unit.angstrom)
                energy = context.getState(getEnergy=True).getPotentialEnergy()
                full.append(energy.value_in_unit(unit.kilocalories_per_mole))
            del context, integrator
            np.testing.assert_allclose(full-baseline, 0.6*(1+np.cos(3*angles)), atol=1e-6)
            # Known correction in kcal/mol plus an arbitrary absolute electronic energy.
            target = baseline - np.cos(angles) + 0.5*np.cos(2*angles) - 0.1*np.cos(3*angles)
            for folder, energy in zip(folders, target):
                (folder / 'scan.xyz').write_bytes((folder / 'input.xyz').read_bytes())
                (folder / 'scan.out').write_text(_log(-157 + energy/t.HARTREE_TO_KCAL))
            output = self.scan / f'{forcefield}_fit'
            with self.assertRaisesRegex(ValueError, 'max-rmse'):
                t.fit(self.scan, self.job, forcefield=forcefield, params=[], order=1, max_rmse=0.1)
            self.assertFalse(output.exists())
            t.fit(self.scan, self.job, forcefield=forcefield, params=[])
            self.assertEqual(len((output/'profile.csv').read_text().splitlines()), 9)
            parsed = parser(str(output/f'torsions.{ext}')).dihedral_types[('CT',)*4]
            if forcefield == 'amber':
                self.assertEqual([(v.scee, v.scnb) for v in parsed], [(1.0, 1.0)]*3)
            np.testing.assert_allclose([(v.per, v.phi_k, v.phase) for v in parsed],
                                       [(1, 1, 180), (2, 0.5, 0), (3, 0.1, 180)], atol=1e-7)

    @unittest.skipUnless(find_spec('pyscf'), 'Install PySCF for molecular QM validation')
    def test_peroxide_qm(self):
        from pyscf import gto, lib, scf

        source = self.job / 'peroxide.xyz'
        source.write_text('4\nIdealized hydrogen peroxide in angstroms\n'
                          'O 0 0 0\nO 1.47 0 0\nH -0.084 0.957 0\nH 1.554 0 0.957\n')
        spec = t.prepare(source, self.scan, step=45, dihedrals=[(3, 1, 2, 4)])
        xyz, qm = [], []
        with lib.with_omp_threads(1):
            for _, _, _, folder in t._points(self.scan, spec):
                frame = t._coordinates(folder / 'input.xyz', spec['elements'])
                xyz.append(frame)
                mol = gto.M(atom=list(zip(spec['elements'], frame)), unit='Angstrom',
                            basis='sto-3g', verbose=0)
                hf = scf.RHF(mol).run()
                self.assertTrue(hf.converged)
                qm.append(hf.e_tot * t.HARTREE_TO_KCAL)
        groups = {('HO', 'O', 'O', 'HO'): {(2, 0, 1, 3)}}
        terms, error = t.fit_periodic(xyz, qm, np.zeros(8), np.zeros(8), groups, 3)
        self.assertAlmostEqual(np.ptp(qm), 12.26, delta=0.01)
        np.testing.assert_allclose(terms[('HO', 'O', 'O', 'HO')], [5.519, 1.824, 0.611], atol=0.005)
        self.assertLess(np.sqrt(np.mean(error**2)), 0.12)


def _test_topology(job, ligand):
    """Test-only force field on n-butane or peroxide with explicit hydrogens."""
    psf = pmd.charmm.CharmmPsfFile()
    for a in ligand.GetAtoms():
        atom = pmd.Atom(name=f'{a.GetSymbol()}{a.GetIdx()+1}', type=a.GetSymbol()+'T',
                        atomic_number=a.GetAtomicNum(), mass=a.GetMass(), charge=0.0)
        psf.add_atom(atom, 'LIG', 1, segid='LIG')
    psf.coordinates = ligand.GetConformer().GetPositions()
    for bond in ligand.GetBonds():
        psf.bonds.append(pmd.Bond(psf.atoms[bond.GetBeginAtomIdx()], psf.atoms[bond.GetEndAtomIdx()]))
    for atom in psf.atoms:
        for i, j in combinations(atom.bond_partners, 2):
            psf.angles.append(pmd.Angle(i, atom, j))
    for bond in psf.bonds:
        b, c = bond.atom1, bond.atom2
        for a, d in product(b.bond_partners, c.bond_partners):
            if a is not c and d is not b:
                psf.dihedrals.append(pmd.Dihedral(a, b, c, d))
    folder = job / 'charmm_setup'
    folder.mkdir()
    psf.save(str(folder / 'system.psf'))
    psf.save(str(folder / 'system.pdb'))
    rtf = folder / 'system.rtf'
    prm = folder / 'system.prm'
    rtf.write_text('* Test\n*\n36 1\nMASS -1 CT 12.011\nMASS -1 HT 1.008\nMASS -1 OT 15.999\nEND\n')
    prm.write_text("""* Test
*
BONDS
CT CT 300 1.52
CT HT 350 1.09
OT OT 300 1.4
OT HT 350 1.0
ANGLES
CT CT CT 55 110
HT CT CT 35 109
HT CT HT 35 109
HT OT OT 35 100
DIHEDRALS
CT CT CT CT 0.60 3 0.0
HT CT CT CT 0.1 3 180
HT CT CT HT 0.2 3 180
HT OT OT HT 0.2 3 180
NONBONDED
CT 0 -0.07 1.8
HT 0 -0.02 1.0
OT 0 -0.08 1.5
END
""")
    psf.load_parameters(pmd.charmm.CharmmParameterSet(str(rtf), str(prm)))
    amber = pmd.amber.AmberParm.from_structure(psf)
    folder = job / 'MCPB_setup'
    folder.mkdir()
    amber.save(str(folder / 'LIG_dry.prmtop'))
    amber.save(str(folder / 'LIG_dry.inpcrd'))
