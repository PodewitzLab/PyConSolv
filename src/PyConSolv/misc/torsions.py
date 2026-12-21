"""Ligand torsion scans and simultaneous periodic force-field fitting.

All stored atom IDs are one-based. Distances are in angstroms. The periodic
terms replace matching proper torsions, retaining all other MM interactions.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from rdkit import Chem
from rdkit.Chem import Lipinski, rdDetermineBonds, rdMolTransforms

from .. import __version__
from ..interfaces.calculate import orca_executable, terminated_normally
from ..interfaces.fftk import HARTREE_TO_KCAL


def _canonical(items):
    return min(items, items[::-1])


def _ligand(source, charge):
    if source.suffix.lower() == '.xyz':
        mol = Chem.MolFromXYZFile(str(source))
        if mol is not None:
            rdDetermineBonds.DetermineBonds(mol, charge=charge)
    elif source.suffix.lower() in ('.mol', '.sdf'):
        mol = Chem.MolFromMolFile(str(source), removeHs=False)
    else:
        raise ValueError('Provide a 3D MOL, SDF or XYZ ligand with explicit hydrogens')
    if mol is None or not mol.GetConformer().Is3D() or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError('Expected one connected 3D ligand')
    if any(atom.GetTotalNumHs() for atom in mol.GetAtoms()):
        raise ValueError('Include explicit hydrogen coordinates on the ligand')
    if Chem.GetFormalCharge(mol) != charge:
        raise ValueError('Molecular charge does not match --charge')
    return mol


def rotors(mol):
    """Choose one heavy-atom quartet per acyclic rotor, skipping amides."""
    amides = {frozenset(pair) for pair in mol.GetSubstructMatches(
        Chem.MolFromSmarts('[NX3]-[CX3;$(C=[O,S])]'))}
    result = []
    for j, k in mol.GetSubstructMatches(Lipinski.RotatableBondSmarts):
        if frozenset([j, k]) in amides:
            continue
        def end(i, other):
            candidates = [(a.GetAtomicNum(), -a.GetIdx()) for a in mol.GetAtomWithIdx(i).GetNeighbors()
                          if a.GetIdx() != other and a.GetAtomicNum() > 1]
            return -max(candidates)[1] if candidates else None
        a, b = end(j, k), end(k, j)
        if a is not None and b is not None:
            result.append(tuple(i+1 for i in (a, j, k, b)))
    return result


def _validate_rotors(mol, selected):
    if not selected:
        raise ValueError('No rotatable ligand bonds found. Select a torsion with --dihedral.')
    seen = set()
    for quartet in selected:
        if len(quartet) != 4 or len(set(quartet)) != 4 or min(quartet) < 1 or max(quartet) > mol.GetNumAtoms():
            raise ValueError(f'Expected four distinct one-based atom IDs in {quartet}')
        bonds = [mol.GetBondBetweenAtoms(i-1, j-1) for i, j in zip(quartet, quartet[1:])]
        pair = _canonical(tuple(quartet[1:3]))
        if (not all(bonds) or bonds[1].IsInRing() or
                bonds[1].GetBondType() != Chem.BondType.SINGLE or pair in seen):
            raise ValueError(f'Expected a unique acyclic single bond in {quartet}')
        seen.add(pair)


def _deck(settings, quartet):
    keywords = settings['method']
    cpu = settings['cpu']
    pal = f'%pal nprocs {cpu} end\n' if cpu > 1 else ''
    indices = ' '.join(str(i-1) for i in quartet)
    return (f'! {keywords} Opt TightSCF\n{pal}%maxcore {settings["memory"]}\n'
            f'%geom\n  Constraints\n    {{ D {indices} C }}\n  end\nend\n'
            f'* xyzfile {settings["charge"]} {settings["multiplicity"]} input.xyz\n')


def _points(directory, spec):
    for scan, quartet in enumerate(spec['dihedrals']):
        for angle in range(-180, 180, spec['step']):
            folder = directory / f'scan_{scan+1:03d}' / f'point_{angle+180:03d}'
            yield scan, quartet, angle, folder


def _backend(backend):
    # Earlier scan directories contain only ORCA jobs.
    if backend not in ('orca', 'pyscf'):
        raise ValueError(f'Unsupported torsion QM backend: {backend}')
    return backend


def prepare(source, directory, *, dihedrals=None, step=15, method=None,
            charge=0, multiplicity=1, cpu=1, memory=2000, qm_backend='orca', basis=None):
    """Prepare independent optimizations starting at uniformly rotated geometries."""
    if step <= 0 or 360 % step or step > 45:
        raise ValueError('Step must be a positive divisor of 360 up to 45 degrees')
    _backend(qm_backend)
    if method is None:
        method = 'PBE0 def2-SVP D4' if qm_backend == 'orca' else 'PBE0'
    if min(multiplicity, cpu, memory) < 1 or not method.strip() or len(method.splitlines()) != 1:
        raise ValueError('Provide positive memory, CPU, multiplicity and one method line')
    if qm_backend == 'pyscf':
        if basis is None:
            basis = 'def2-SVP'
        if not basis.strip() or len(basis.splitlines()) != 1:
            raise ValueError('Provide a PySCF basis name')
    elif basis is not None:
        raise ValueError('For ORCA, include the basis in --method')
    mol = _ligand(source, charge)
    selected = dihedrals or rotors(mol)
    _validate_rotors(mol, selected)
    spec = dict(dihedrals=selected, step=step, charge=charge, multiplicity=multiplicity,
                qm_backend=qm_backend, method=method, cpu=cpu, memory=memory,
                elements=[a.GetSymbol() for a in mol.GetAtoms()],
                bonds=[[b.GetBeginAtomIdx()+1, b.GetEndAtomIdx()+1] for b in mol.GetBonds()])
    if qm_backend == 'pyscf':
        spec['basis'] = basis
    directory.mkdir(parents=True, exist_ok=False)
    for scan, quartet, angle, folder in _points(directory, spec):
        rotated = Chem.Mol(mol)
        conf = rotated.GetConformer()
        rdMolTransforms.SetDihedralDeg(conf, *(i-1 for i in quartet), angle)
        if not np.isfinite(conf.GetPositions()).all():
            raise ValueError(f'Degenerate torsion at {quartet}')
        folder.mkdir(parents=True)
        (folder / 'input.xyz').write_text(Chem.MolToXYZBlock(rotated, precision=10))
        if qm_backend == 'orca':
            (folder / 'scan.inp').write_text(_deck(spec, quartet))
    (directory / 'scan.json').write_text(json.dumps(spec, indent=2))
    print(f'Prepared {len(selected)} torsions with {360//step} points each in {directory}')
    return spec


def _coordinates(path, elements):
    mol = Chem.MolFromXYZFile(str(path))
    if mol is None or [a.GetSymbol() for a in mol.GetAtoms()] != elements:
        raise ValueError(f'Wrong atom count or order in {path}')
    coords = mol.GetConformer().GetPositions()
    if not np.isfinite(coords).all():
        raise ValueError(f'Non-finite geometry in {path}')
    return coords


def _energy(log):
    text = log.read_text(errors='replace')
    if not terminated_normally(log) or 'THE OPTIMIZATION HAS CONVERGED' not in text:
        raise ValueError(f'Optimization failed or unconverged in {log}')
    energies = re.findall(r'FINAL SINGLE POINT ENERGY\s+([-+.0-9Ee]+)', text)
    if not energies or not np.isfinite(float(energies[-1])):
        raise ValueError(f'Missing final energy in {log}')
    return float(energies[-1])


def _pyscf_signature(folder, spec, quartet, target):
    settings = json.dumps([spec, quartet, target], sort_keys=True, allow_nan=False)
    return hashlib.sha256(settings.encode() + (folder / 'input.xyz').read_bytes()).hexdigest()


def _pyscf_result(folder, spec, quartet, target):
    """Return one verified PySCF point without importing a QM package at fit time."""
    data = json.loads((folder / 'pyscf.json').read_text())
    xyz = folder / 'scan.xyz'
    if (not isinstance(data, dict)
            or not isinstance(data.get('backend'), dict)
            or data['backend'].get('name') != 'pyscf'
            or data.get('input_sha256') != _pyscf_signature(folder, spec, quartet, target)
            or data.get('xyz_sha256') != hashlib.sha256(xyz.read_bytes()).hexdigest()
            or type(data.get('energy_hartree')) not in (int, float)
            or not np.isfinite(data['energy_hartree'])):
        raise ValueError(f'Stale or invalid PySCF result in {folder}')
    return (_checked_geometry(xyz, spec['elements'], quartet, target),
            data['energy_hartree'], data['backend'])


def _run_pyscf(directory, spec):
    try:
        import pyscf
    except ImportError as exc:
        raise RuntimeError('Install the PyConSolv pyscf extra to run PySCF scans') from exc
    from ..interfaces.pyscf_engine import calculate

    backend = dict(name='pyscf', version=pyscf.__version__, pyconsolv=__version__)
    settings = {key: spec[key] for key in ('charge', 'multiplicity', 'method', 'basis', 'cpu', 'memory')}
    for _, quartet, target, folder in _points(directory, spec):
        try:
            if _pyscf_result(folder, spec, quartet, target)[2] == backend:
                continue
        except (FileNotFoundError, ValueError):
            pass
        # Publish a receipt last. Interrupted or failed jobs must never be fitted.
        receipt = folder / 'pyscf.json'
        receipt.unlink(missing_ok=True)
        signature = _pyscf_signature(folder, spec, quartet, target)
        initial = _checked_geometry(folder / 'input.xyz', spec['elements'], quartet, target)
        print(f'Running PySCF in {folder}')
        result = calculate(spec['elements'], initial, **settings, optimize=True,
                           dihedral=tuple(i-1 for i in quartet), log=str(folder / 'pyscf.log'))
        energy = float(result['energy'])
        if not np.isfinite(energy):
            raise ValueError(f'Non-finite PySCF energy in {folder}')
        if signature != _pyscf_signature(folder, spec, quartet, target):
            raise RuntimeError(f'Input geometry changed during PySCF calculation in {folder}')
        with TemporaryDirectory(dir=folder) as temp:
            xyz = Path(temp, 'scan.xyz')
            with xyz.open('w') as stream:
                print(len(initial), 'PySCF constrained optimization', sep='\n', file=stream)
                for element, row in zip(spec['elements'], result['coordinates'], strict=True):
                    print(element, *(f'{x:.12f}' for x in row), file=stream)
            _checked_geometry(xyz, spec['elements'], quartet, target)
            data = dict(backend=backend, input_sha256=signature, xyz_sha256=hashlib.sha256(xyz.read_bytes()).hexdigest(),
                        energy_hartree=energy)
            staged = Path(temp, 'pyscf.json')
            staged.write_text(json.dumps(data, indent=2))
            xyz.replace(folder / xyz.name)
            staged.replace(receipt)


def run(directory):
    """Run the prepared backend, reusing only successfully completed points."""
    spec = json.loads((directory / 'scan.json').read_text())
    if _backend(spec.get('qm_backend', 'orca')) == 'pyscf':
        return _run_pyscf(directory, spec)
    executable = orca_executable()
    if not executable:
        raise FileNotFoundError('Put orca on PATH to run the prepared torsion jobs')
    for _, quartet, target, folder in _points(directory, spec):
        log = folder / 'scan.out'
        xyz = folder / 'scan.xyz'
        if (folder / 'scan.inp').read_text() != _deck(spec, quartet):
            raise ValueError(f'Inconsistent ORCA settings in {folder}')
        inputs = max((folder / f).stat().st_mtime_ns for f in ('scan.inp', 'input.xyz'))
        if log.exists() and xyz.exists() and min(log.stat().st_mtime_ns, xyz.stat().st_mtime_ns) >= inputs:
            try:
                _energy(log)
                _checked_geometry(xyz, spec['elements'], quartet, target)
                continue
            except ValueError:
                pass
        xyz.unlink(missing_ok=True)
        print(f'Running {folder}')
        with log.open('w') as stream:
            proc = subprocess.run([executable, 'scan.inp'], cwd=folder, stdin=subprocess.DEVNULL,
                                  stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            xyz.unlink(missing_ok=True)
            raise RuntimeError(f'ORCA failed in {folder}')
        _energy(log)
        _checked_geometry(xyz, spec['elements'], quartet, target)


def _dihedral(xyz, indices):
    """Signed proper angle in radians, using the trans = pi convention."""
    a, b, c, d = xyz[list(indices)]
    axis = (c-b).astype(float)
    if np.linalg.norm(axis) < 1e-8:
        raise ValueError('Zero length central bond')
    axis /= np.linalg.norm(axis)
    v = (a-b) - axis * np.dot(a-b, axis)
    w = (d-c) - axis * np.dot(d-c, axis)
    if min(np.linalg.norm(v), np.linalg.norm(w)) < 1e-8:
        raise ValueError('Linear bond angle makes a torsion undefined')
    return np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))


def _checked_geometry(path, elements, quartet, target):
    xyz = _coordinates(path, elements)
    measured = np.degrees(_dihedral(xyz, [i-1 for i in quartet]))
    if abs((measured-target+180) % 360 - 180) > 1:
        raise ValueError(f'Constraint missed in {path}: {measured:.2f} vs {target} degrees')
    return xyz


def _scan_data(directory, spec):
    geometries, qm, scans = [], [], []
    backend = _backend(spec.get('qm_backend', 'orca'))
    previous = None
    for scan, quartet, target, folder in _points(directory, spec):
        if backend == 'pyscf':
            coords, energy, version = _pyscf_result(folder, spec, quartet, target)
            if previous is not None and version != previous:
                raise ValueError('Different PySCF or PyConSolv versions in scan. Repeat torsions run.')
            previous = version
        else:
            if (folder / 'scan.inp').read_text() != _deck(spec, quartet):
                raise ValueError(f'Inconsistent ORCA settings in {folder}')
            newest = max((folder / f).stat().st_mtime_ns for f in ('scan.inp', 'input.xyz'))
            if min((folder / f).stat().st_mtime_ns for f in ('scan.xyz', 'scan.out')) < newest:
                raise ValueError(f'Stale scan results in {folder}')
            coords = _checked_geometry(folder / 'scan.xyz', spec['elements'], quartet, target)
            energy = _energy(folder / 'scan.out')
        geometries.append(coords)
        qm.append(energy)
        scans.append(scan)
    return np.array(geometries), np.array(qm)*HARTREE_TO_KCAL, np.array(scans)


def _baseline(structure, spec, geometries):
    """Remove only matching proper terms. Preserve 1-4 exceptions and impropers."""
    try:
        import openmm as mm
        from openmm import app, unit
    except ImportError as exc:
        raise RuntimeError('Install openmm to compute MM scan energies') from exc
    table = Chem.GetPeriodicTable()
    elements = [table.GetElementSymbol(a.atomic_number) for a in structure.atoms]
    bonds = {_canonical((b.atom1.idx+1, b.atom2.idx+1)) for b in structure.bonds}
    if (elements != spec['elements'] or bonds != {_canonical(tuple(b)) for b in spec['bonds']}
            or abs(sum(a.charge for a in structure.atoms)-spec['charge']) > 0.01):
        raise ValueError('Dry MM topology must match ligand atom order, bonds and total charge')

    def atom_types(ids):
        return _canonical(tuple(structure.atoms[i].type for i in ids))

    selected = {_canonical(tuple(i-1 for i in row)) for row in spec['dihedrals']}
    groups = {atom_types(ids): set() for ids in selected}
    system = structure.createSystem(nonbondedMethod=app.NoCutoff, constraints=None,
                                    rigidWater=False, removeCMMotion=False, splitDihedrals=True)
    for force in system.getForces():
        if not isinstance(force, mm.PeriodicTorsionForce) or force.getForceGroup() != structure.DIHEDRAL_FORCE_GROUP:
            continue
        for index in range(force.getNumTorsions()):
            a, b, c, d, n, phase, _ = force.getTorsionParameters(index)
            ids = _canonical((a, b, c, d))
            types = atom_types(ids)
            if types in groups:
                force.setTorsionParameters(index, a, b, c, d, n, phase, 0)
                groups[types].add(ids)
    if not selected.issubset(set().union(*groups.values())):
        raise ValueError('A selected proper torsion is missing in the MM topology')
    energies = []
    integrator = mm.VerletIntegrator(0.001)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    for xyz in geometries:
        context.setPositions(xyz * unit.angstrom)
        energy = context.getState(getEnergy=True).getPotentialEnergy()
        energies.append(energy.value_in_unit(unit.kilocalories_per_mole))
    del context, integrator
    if not np.isfinite(energies).all():
        raise ValueError('Non-finite MM energies')
    return np.array(energies), groups


def fit_periodic(geometries, qm, baseline, scans, groups, order):
    """Fit signed cosine coefficients with an independent offset per scan."""
    scans = np.asarray(scans)
    if (not groups or not len(geometries) or
            any(np.shape(x) != (len(geometries),) for x in (qm, baseline, scans))):
        raise ValueError('Expected torsion groups and one QM energy, MM energy and scan ID per geometry')
    if not 1 <= order <= 6 or min(np.unique(scans, return_counts=True)[1]) <= 2*order:
        raise ValueError('Choose order 1 to 6 and at least 2*order + 1 points per scan')
    columns = []
    for instances in groups.values():
        angles = np.array([[_dihedral(xyz, ids) for ids in sorted(instances)] for xyz in geometries])
        columns.extend(np.cos(n * angles).sum(axis=1) for n in range(1, order+1))
    columns.extend((scans == i).astype(float) for i in np.unique(scans))
    matrix = np.column_stack(columns)
    target = np.asarray(qm) - np.asarray(baseline)
    if not np.isfinite(target).all():
        raise ValueError('Non-finite scan energy')
    values, _, rank, singular = np.linalg.lstsq(matrix, target, rcond=None)
    if rank != matrix.shape[1] or singular[0] / singular[-1] > 1e7:
        raise ValueError('Underdetermined or ill-conditioned fit. Reduce order or change scanned bonds.')
    error = matrix @ values - target
    terms = {types: values[i*order:(i+1)*order] for i, types in enumerate(groups)}
    return terms, error


def _amber_scaling(structure, groups):
    """Preserve the topology's 1-4 scaling when rebuilding from an frcmod."""
    scaling = {types: set() for types in groups}
    for tor in structure.dihedrals:
        if tor.improper:
            continue
        types = _canonical(tuple(a.type for a in (tor.atom1, tor.atom2, tor.atom3, tor.atom4)))
        if types in groups:
            values = tor.type if isinstance(tor.type, list) else [tor.type]
            scaling[types].update((v.scee, v.scnb) for v in values)
    for types, choices in scaling.items():
        if len(choices) != 1:
            raise ValueError(f'Inconsistent 1-4 scaling for {types}')
    return {types: next(iter(choices)) for types, choices in scaling.items()}


def write_terms(path, terms, forcefield, scaling=None):
    """Write replacement parameters and read them back to check conventions."""
    import parmed as pmd
    if forcefield not in ('amber', 'charmm'):
        raise ValueError('Expected amber or charmm force field')
    amber = forcefield == 'amber'
    lines = ['PyConSolv fitted proper torsions', 'DIHE'] if amber else [
        '* PyConSolv fitted proper torsions', '*', 'DIHEDRALS']
    for types, values in terms.items():
        if len(types) != 4 or any(not t or t.upper() == 'X' or len(t) > (2 if amber else 6)
               or any(c.isspace() for c in t) for t in types):
            raise ValueError(f'Unsupported or wildcard atom type in {types}')
        for n, value in enumerate(values, 1):
            phase = 180 if value < 0 else 0
            if amber:
                names = '-'.join(f'{t:2}' for t in types)
                periodicity = -n if n < len(values) else n
                scee, scnb = scaling[types] if scaling is not None else (1.2, 2.0)
                lines.append(f'{names}    1 {abs(value):14.8f} {phase:8.2f} {periodicity:5.1f}'
                             f'    SCEE={scee} SCNB={scnb}')
            else:
                lines.append(f'{" ".join(types)} {abs(value):14.8f} {n} {phase:.2f}')
    lines.append('' if amber else 'END')
    path.write_text('\n'.join(lines)+'\n')
    parser = pmd.amber.AmberParameterSet if amber else pmd.charmm.CharmmParameterSet
    loaded = parser(str(path))
    for types, values in terms.items():
        observed = loaded.dihedral_types.get(types)
        if observed is None or len(observed) != len(values):
            raise ValueError(f'Missing parameter after round-trip for {types}')
        if amber and scaling is not None and any((t.scee, t.scnb) != scaling[types] for t in observed):
            raise ValueError(f'Changed 1-4 scaling after round-trip for {types}')
        expected = [(n, round(abs(v), 8), 180 if v < 0 else 0) for n, v in enumerate(values, 1)]
        if not np.allclose([(t.per, t.phi_k, t.phase) for t in observed], expected, atol=1e-7, rtol=0):
            raise ValueError(f'Parameter round-trip failed for {types}')


def fit(directory, job, *, forcefield='amber', params=None, order=3, max_rmse=2.0):
    from ..interfaces.openmm_engine import load_structure
    spec = json.loads((directory / 'scan.json').read_text())
    xyz, qm, scans = _scan_data(directory, spec)
    structure = load_structure(job, forcefield=forcefield, dry=True, params=params)
    mm, groups = _baseline(structure, spec, xyz)
    terms, error = fit_periodic(xyz, qm, mm, scans, groups, order)
    rmse = float(np.sqrt(np.mean(error**2)))
    print(f'Fit RMSE: {rmse:.5f} kcal/mol, maximum error: {np.max(np.abs(error)):.5f} kcal/mol')
    if not np.isfinite(max_rmse) or max_rmse <= 0 or rmse > max_rmse:
        raise ValueError('Fit exceeds requested --max-rmse or invalid threshold. No parameters exported.')
    output = directory / f'{forcefield}_fit'
    if output.exists():
        raise FileExistsError(f'Output directory already exists: {output}')
    with TemporaryDirectory(dir=directory) as staging:
        filename = 'torsions.frcmod' if forcefield == 'amber' else 'torsions.prm'
        scaling = _amber_scaling(structure, groups) if forcefield == 'amber' else None
        write_terms(Path(staging) / filename, terms, forcefield, scaling)
        _profile(Path(staging) / 'profile.csv', directory, spec, qm, mm, scans, error)
        Path(staging).rename(output)
    for types, instances in groups.items():
        print(' '.join(types), 'applies to', [[i+1 for i in ids] for ids in sorted(instances)])
    print(f'Wrote {output / filename}. Replace the original proper terms for these types before rebuilding the topology.')


def _profile(path, directory, spec, qm, mm, scans, error):
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['scan', 'target_deg', 'qm_relative_kcal', 'baseline_relative_kcal',
                         'predicted_relative_kcal', 'error_kcal'])
        for i, (scan, _, target, _) in enumerate(_points(directory, spec)):
            first = np.flatnonzero(scans == scan)[0]
            writer.writerow([scan+1, target, qm[i]-qm[first], mm[i]-mm[first],
                             qm[i]+error[i]-qm[first]-error[first], error[i]])


def main(argv=None):
    parser = argparse.ArgumentParser(prog='pyconsolv torsions', description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    prep = commands.add_parser('prepare', help='identify ligand rotors and prepare constrained QM jobs')
    prep.add_argument('source', type=Path, help='3D MOL, SDF or XYZ with explicit H, in topology order')
    prep.add_argument('directory', type=Path, help='new scan directory')
    prep.add_argument('--dihedral', action='append', dest='dihedrals', type=int, nargs=4,
                      help='four one-based atom IDs, repeat to select multiple rotors')
    prep.add_argument('--step', type=int, default=15, help='angular grid spacing in degrees')
    prep.add_argument('--qm-backend', choices=['orca', 'pyscf'], default='orca')
    prep.add_argument('--method', help='ORCA keywords (default PBE0 def2-SVP D4) or PySCF method (default PBE0)')
    prep.add_argument('--basis', help='PySCF basis name (default def2-SVP)')
    prep.add_argument('--charge', type=int, default=0)
    prep.add_argument('--multiplicity', type=int, default=1)
    prep.add_argument('--cpu', type=int, default=1)
    prep.add_argument('--memory', type=int, default=2000, help='MB per core')
    commands.add_parser('run', help='run or resume prepared QM jobs').add_argument('directory', type=Path)
    fitting = commands.add_parser('fit', help='subtract matching MM energies and fit periodic terms')
    fitting.add_argument('directory', type=Path)
    fitting.add_argument('job', type=Path, help='PyConSolv job containing the matching dry ligand topology')
    fitting.add_argument('--forcefield', choices=['amber', 'charmm'], default='amber')
    fitting.add_argument('--params', nargs='+', help='CHARMM base RTF, PRM and STR paths')
    fitting.add_argument('--order', type=int, default=3, help='highest periodicity, 1 through 6')
    fitting.add_argument('--max-rmse', type=float, default=2.0, help='reject fits above this RMSE in kcal/mol')
    options = vars(parser.parse_args(argv))
    action = options.pop('action')
    try:
        {'prepare': prepare, 'run': run, 'fit': fit}[action](**options)
    except (ValueError, RuntimeError, OSError, ImportError) as exc:
        parser.exit(1, f'Torsion {action} failed: {exc}\n')
