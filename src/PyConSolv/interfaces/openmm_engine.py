"""OpenMM dynamics and validation for PyConSolv output directories."""
from functools import wraps
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
import parmed as pmd


def _openmm():
    try:
        import openmm
        from openmm import app, unit
    except ImportError as exc:
        raise RuntimeError("Install the OpenMM backend with pip install 'pyconsolv[openmm]'.") from exc
    return openmm, app, unit


def _backend_errors(function):
    """Expose optional backend failures as ordinary PyConSolv job errors."""
    @wraps(function)
    def checked(*args, **kwargs):
        mm, _, _ = _openmm()
        try:
            return function(*args, **kwargs)
        except (mm.OpenMMException, pmd.exceptions.ParmedError) as exc:
            raise RuntimeError(f'OpenMM job failed: {exc}') from exc
    return checked


def _directories(path, forcefield):
    if forcefield not in ('amber', 'charmm'):
        raise ValueError('Expected amber or charmm force field')
    root = Path(path).resolve()
    if root.is_file():
        root = root.parent
    subdir = 'MCPB_setup' if forcefield == 'amber' else 'charmm_setup'
    if root.name == subdir:
        return root.parent, root
    return root, root / subdir


def load_structure(path, forcefield='amber', dry=True, params=None):
    """Return a ParmEd structure with coordinates, parameters and box if present."""
    _, folder = _directories(path, forcefield)
    if type(dry) is not bool:
        raise ValueError('dry must be a boolean')
    if forcefield == 'amber':
        base = folder / ('LIG_dry' if dry else 'LIG_solv')
        structure = pmd.load_file(str(base.with_suffix('.prmtop')), xyz=str(base.with_suffix('.inpcrd')))
    else:
        if params is None:
            base = os.environ.get('CHARMM_TOPPAR')
            if not base:
                raise ValueError('Set CHARMM_TOPPAR or supply a params list of CHARMM base files')
            params = [Path(base) / f for f in ('top_all36_cgenff.rtf', 'par_all36_cgenff.prm',
                                               'toppar_water_ions.str')]
        if not isinstance(params, (list, tuple)):
            raise ValueError('params must list CHARMM base parameter files')
        files = [*params, folder / 'system.rtf', folder / 'system.prm']
        stem = folder / ('system' if dry else 'solvated')
        structure = pmd.charmm.CharmmPsfFile(str(stem.with_suffix('.psf')))
        structure.load_parameters(pmd.charmm.CharmmParameterSet(*map(str, files)))
        coords = pmd.formats.PDBFile.parse(str(stem.with_suffix('.pdb')), skip_bonds=True)
        if [a.name for a in structure.atoms] != [a.name for a in coords.atoms]:
            raise ValueError('CHARMM PSF and PDB atom names or order disagree')
        structure.coordinates = coords.coordinates
        structure.box = coords.box

    if (structure.coordinates is None or structure.coordinates.shape != (len(structure.atoms), 3)
            or not np.isfinite(structure.coordinates).all()):
        raise ValueError('Missing or invalid OpenMM input coordinates')
    if dry:
        structure.box = None
    elif (structure.box is None or not np.isfinite(structure.box).all()
          or np.any(structure.box[:3] <= 0)):
        raise ValueError('Solvated dynamics require periodic box dimensions')
    return structure


def _integer(name, number, minimum=1):
    if type(number) is not int or number < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def _positive(name, number):
    if type(number) not in (int, float) or not np.isfinite(number) or number <= 0:
        raise ValueError(f'{name} must be finite and positive')


def _target(root, output, name):
    """Keep earlier trajectories and reports intact on a repeated run."""
    folder = Path(output).resolve() if output is not None else root / name
    folder.mkdir(parents=True, exist_ok=True)
    if any(folder.iterdir()):
        raise FileExistsError(f'Choose a new or empty output directory. {folder} already contains files.')
    return folder


def _simulation(structure, platform, integrator, cutoff=None, validation=False):
    mm, app, unit = _openmm()
    options = dict(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=not validation)
    if cutoff is not None:
        # Minimum perpendicular box width, including for non-orthogonal cells.
        vectors = np.array(structure.box_vectors.value_in_unit(unit.nanometer))
        widths = 1 / np.linalg.norm(np.linalg.inv(vectors), axis=0)
        if 2 * cutoff >= min(widths):
            raise ValueError('cutoff_nm must be smaller than half the narrowest periodic box dimension')
        options.update(nonbondedMethod=app.PME, nonbondedCutoff=cutoff * unit.nanometer)
    system = structure.createSystem(**options)
    if validation and system.getNumConstraints():
        raise ValueError('Harmonic validation requires an unconstrained solute')
    if platform is not None and (not isinstance(platform, str) or not platform.strip()):
        raise ValueError('platform must be an OpenMM platform name')
    backend = mm.Platform.getPlatformByName(platform) if platform else None
    simulation = app.Simulation(structure.topology, system, integrator, backend)
    simulation.context.setPositions(structure.positions)
    return simulation


def _minimize(simulation, iterations, tolerance):
    _, _, unit = _openmm()
    energy = unit.kilojoule_per_mole
    initial = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(energy)
    if not np.isfinite(initial):
        raise ValueError('Nonfinite initial OpenMM energy. Check parameters and atom overlaps.')
    simulation.minimizeEnergy(maxIterations=iterations, tolerance=tolerance*energy/unit.nanometer)
    state = simulation.context.getState(getPositions=True, getEnergy=True, getForces=True)
    final = state.getPotentialEnergy().value_in_unit(energy)
    forces = state.getForces(asNumpy=True).value_in_unit(energy/unit.nanometer)
    residual = float(np.sqrt(np.mean(forces**2)))
    if not np.isfinite([final, residual]).all():
        raise ValueError('Nonfinite minimized OpenMM energy or forces')
    return state, dict(initial_kj_mol=initial, minimized_kj_mol=final, rms_force_kj_mol_nm=residual,
                       platform=simulation.context.getPlatform().getName())


def _save_report(folder, report):
    report['output'] = str(folder)
    destination = folder / 'report.json'
    destination.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    return report


def _topology_digest(structure):
    """Include atom identity and order, which the OpenMM System omits."""
    digest = sha256()
    for atom in structure.atoms:
        identity = (atom.residue.idx, atom.residue.name, atom.name, atom.type, atom.atomic_number)
        digest.update((repr(identity) + '\n').encode())
    digest.update(np.asarray(structure.coordinates, dtype='<f8').tobytes())
    return digest.hexdigest()


def _restore(sim, folder, settings):
    """Only restore completed dynamics from the same model and integrator."""
    _, _, unit = _openmm()
    previous = json.loads((folder / 'report.json').read_text())
    if not isinstance(previous, dict) or type(previous.get('end_step')) is not int or previous['end_step'] <= 0:
        raise ValueError('resume_from requires a completed OpenMM dynamics segment with checkpoint metadata')
    for key, expected in settings.items():
        if key not in previous or previous[key] != expected:
            raise ValueError(f'Incompatible OpenMM restart setting or input: {key}')
    checkpoint = (folder / 'state.chk').read_bytes()
    if not checkpoint or sha256(checkpoint).hexdigest() != previous.get('checkpoint_sha256'):
        raise ValueError('OpenMM checkpoint is corrupt or does not match report.json')
    sim.context.loadCheckpoint(checkpoint)
    state = sim.context.getState(getEnergy=True)
    time = state.getTime().value_in_unit(unit.picosecond)
    if sim.currentStep != previous['end_step'] or time != previous.get('end_time_ps'):
        raise ValueError('OpenMM checkpoint step or time differs from report.json')
    return dict(resume_from=str(folder),
                initial_kj_mol=state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))


@_backend_errors
def run_openmm(path, forcefield='amber', *, dry=False, steps=0, timestep_fs=1.0,
               temperature=300., report_interval=100, seed=2026, platform=None, params=None,
               cutoff_nm=1.0, output=None, max_iterations=500, resume_from=None):
    """Minimize or restore an OpenMM checkpoint, then run additional NVT steps."""
    mm, app, unit = _openmm()
    _integer('steps', steps, 0)
    _integer('report_interval', report_interval)
    _integer('max_iterations', max_iterations)
    _integer('seed', seed)
    if seed > 2**31 - 1:
        raise ValueError('seed must be <= 2147483647')
    _positive('temperature', temperature)
    _positive('timestep_fs', timestep_fs)
    _positive('cutoff_nm', cutoff_nm)
    if resume_from is not None and (not steps or not isinstance(resume_from, (str, os.PathLike))
                                    or not str(resume_from).strip()):
        raise ValueError('OpenMM resume_from needs a previous output directory and positive steps')
    root, _ = _directories(path, forcefield)
    structure = load_structure(path, forcefield, dry, params)
    integrator = mm.LangevinMiddleIntegrator(temperature*unit.kelvin, 1/unit.picosecond,
                                            timestep_fs*unit.femtosecond)
    integrator.setRandomNumberSeed(seed)
    sim = _simulation(structure, platform, integrator, None if dry else cutoff_nm)
    system_xml = mm.XmlSerializer.serialize(sim.system)
    integrator_xml = mm.XmlSerializer.serialize(integrator)
    settings = dict(
        forcefield=forcefield, dry=dry, atoms=len(structure.atoms), timestep_fs=timestep_fs,
        seed=seed, temperature_k=temperature, cutoff_nm=None if dry else cutoff_nm,
        platform=sim.context.getPlatform().getName(), openmm_version=mm.version.full_version,
        topology_sha256=_topology_digest(structure), system_sha256=sha256(system_xml.encode()).hexdigest(),
        integrator_sha256=sha256(integrator_xml.encode()).hexdigest())
    if resume_from is not None:
        report = _restore(sim, Path(resume_from).resolve(), settings)
    folder = _target(root, output, 'openmm')
    if resume_from is None:
        state, report = _minimize(sim, max_iterations, 10.0)
        with (folder / 'minimized.pdb').open('w') as stream:
            app.PDBFile.writeFile(sim.topology, state.getPositions(), stream)
        if steps:
            sim.context.setVelocitiesToTemperature(temperature*unit.kelvin, seed)
    report.update(settings)
    report['job_directory'] = str(root)
    report.update(start_step=sim.currentStep,
                  start_time_ps=sim.context.getState().getTime().value_in_unit(unit.picosecond))
    (folder / 'system.xml').write_text(system_xml)
    (folder / 'integrator.xml').write_text(integrator_xml)
    if steps:
        interval = min(steps, report_interval)
        sim.reporters.append(app.DCDReporter(str(folder / 'trajectory.dcd'), interval))
        with (folder / 'log.csv').open('w') as log:
            sim.reporters.append(app.StateDataReporter(log, interval, step=True,
                                                        potentialEnergy=True, temperature=True))
            sim.step(steps)
        sim.reporters.clear()
    final = sim.context.getState(getEnergy=True, getPositions=True)
    potential = final.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    if not np.isfinite(potential):
        raise ValueError('Nonfinite final OpenMM potential energy')
    with (folder / 'final.pdb').open('w') as stream:
        app.PDBFile.writeFile(sim.topology, final.getPositions(), stream)
    sim.saveState(str(folder / 'state.xml'))
    checkpoint = sim.context.createCheckpoint()
    (folder / 'state.chk').write_bytes(checkpoint)
    report.update(steps=steps, end_step=sim.currentStep,
                  end_time_ps=final.getTime().value_in_unit(unit.picosecond),
                  checkpoint_sha256=sha256(checkpoint).hexdigest(), final_kj_mol=potential)
    return _save_report(folder, report)


def _reference_coordinates(source, expected):
    lines = Path(source).read_text().splitlines()
    rows = [line.split() for line in lines[2:] if line.strip()]
    if (not lines or int(lines[0]) != len(expected) or any(len(row) != 4 for row in rows)
            or [row[0].capitalize() for row in rows] != expected):
        raise ValueError(f'XYZ atom count or order disagrees with topology in {source}')
    xyz = np.array([row[1:] for row in rows], dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError(f'Nonfinite reference coordinates in {source}')
    return xyz


def _geometry(structure, reference, minimized, elements):
    from itertools import combinations
    from ..misc.inputparser import XYZ

    # Proper Kabsch rotation. A reflection would conceal a change in chirality.
    x = minimized - minimized.mean(axis=0)
    y = reference - reference.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    u[:, -1] *= np.linalg.det(u @ vt)
    rmsd = np.sqrt(np.mean(np.sum((x @ u @ vt - y)**2, axis=1)))
    db = Path(__file__).resolve().parents[1] / 'db'
    parser = XYZ(db / 'atom-radius.txt', db / 'metal-radius.txt')

    def distance(coords, i, j):
        return np.linalg.norm(coords[i] - coords[j])

    def angle(coords, i, j, k):
        a, b = coords[i] - coords[j], coords[k] - coords[j]
        size = np.linalg.norm(a) * np.linalg.norm(b)
        if not size:
            raise ValueError('Coincident atoms in metal coordination sphere')
        return np.degrees(np.arccos(np.clip(a @ b / size, -1, 1)))

    bonds = [(b.atom1.idx, b.atom2.idx) for b in structure.bonds]
    errors = [distance(minimized, i, j) - distance(reference, i, j) for i, j in bonds]
    sites = []
    for atom, element in zip(structure.atoms, elements):
        if not parser.isMetal(element):
            continue
        i = atom.idx
        neighbors = [other.idx for other in atom.bond_partners]
        sites.append(dict(
            atom=i+1, element=element,
            bonds=[dict(partner=j+1, element=elements[j],
                        reference_angstrom=distance(reference, i, j),
                        minimized_angstrom=distance(minimized, i, j)) for j in neighbors],
            angles=[dict(partners=[j+1, k+1], reference_deg=angle(reference, j, i, k),
                         minimized_deg=angle(minimized, j, i, k))
                    for j, k in combinations(neighbors, 2)]))
    return dict(rmsd_angstrom=rmsd, metal_sites=sites,
                bond_rmse_angstrom=np.sqrt(np.mean(np.square(errors))) if errors else None)


def _frequencies(hessian, coords, masses):
    """Signed harmonic wavenumbers in cm^-1 from kJ/mol/nm² and daltons."""
    relative = coords - np.average(coords, axis=0, weights=masses)
    weight = np.sqrt(masses)[:, None]
    rigid = [np.broadcast_to(axis, relative.shape) for axis in np.eye(3)]
    rigid.extend(np.cross(axis, relative) for axis in np.eye(3))
    # Project out mass-weighted translations and rotations (five for linear molecules).
    u, s, _ = np.linalg.svd(np.column_stack([(v * weight).ravel() for v in rigid]))
    basis = u[:, np.count_nonzero(s > s[0]*1.e-9):] / np.repeat(weight, 3)[:, None]
    projected = basis.T @ hessian @ basis
    eig = np.linalg.eigvalsh((projected + projected.T) / 2)
    return np.sign(eig) * np.sqrt(abs(eig)) * 1.e12 / (2*np.pi*299792458*100)


def _force_hessian(context, positions):
    """Central differences in nm, restoring the minimized geometry afterwards."""
    _, _, unit = _openmm()
    h = 1.e-5
    hessian = np.empty((positions.size, positions.size))

    def forces(coords):
        context.setPositions(coords * unit.nanometer)
        state = context.getState(getForces=True)
        return state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole/unit.nanometer).ravel()

    shift = np.zeros_like(positions)
    try:
        for i in range(positions.size):
            shift.flat[i] = h
            hessian[:, i] = (forces(positions - shift) - forces(positions + shift)) / (2*h)
            shift.flat[i] = 0.
    finally:
        context.setPositions(positions * unit.nanometer)
    if not np.isfinite(hessian).all():
        raise ValueError('Nonfinite numerical OpenMM Hessian')
    return hessian


def _reference_spectrum(masses, source, expected, order, reference):
    from .fftk import parseOrcaHessian, HA_BOHR2_TO_KCAL_ANG2, BOHR_TO_ANG

    # Reject fragment Hessians before allocating a potentially large dense matrix.
    with source.open() as stream:
        for line in stream:
            if line.strip() == '$hessian':
                if int(stream.readline()) != reference.size:
                    raise ValueError('ORCA Hessian must cover the entire dry topology')
            if line.strip() == '$atoms':
                if int(stream.readline()) != len(expected):
                    raise ValueError('ORCA atom count disagrees with topology')
                rows = [stream.readline().split() for _ in expected]
                if (any(len(row) != 5 for row in rows)
                        or [row[0].capitalize() for row in rows] != expected):
                    raise ValueError('ORCA Hessian atom order disagrees with topology')
                coords = np.array([row[2:] for row in rows], dtype=float)[order] * BOHR_TO_ANG
                if not np.allclose(coords, reference, atol=0.002, rtol=0):
                    raise ValueError('ORCA Hessian geometry disagrees with reference XYZ')
    hessian = parseOrcaHessian(str(source)) * HA_BOHR2_TO_KCAL_ANG2 * 4.184 * 100
    idx = (3*np.asarray(order)[:, None] + np.arange(3)).ravel()
    return _frequencies(hessian[np.ix_(idx, idx)], reference, masses)


@_backend_errors
def validate_parameters(path, forcefield='amber', *, xyz=None, hessian=None, frequencies=True,
                        platform='Reference', params=None, output=None, max_iterations=500,
                        max_atoms=150):
    """Compare a dry MM minimum and optional harmonic spectrum with a QM reference."""
    mm, app, unit = _openmm()
    _integer('max_iterations', max_iterations)
    _integer('max_atoms', max_atoms)
    if type(frequencies) is not bool:
        raise ValueError('frequencies must be a boolean')
    if hessian is not None and not frequencies:
        raise ValueError('An explicit hessian requires frequencies=true')
    root, setup = _directories(path, forcefield)
    structure = load_structure(path, forcefield, dry=True, params=params)
    n = len(structure.atoms)
    if frequencies and n > max_atoms:
        raise ValueError('Harmonic calculation exceeds max_atoms. Set frequencies=false for geometry only.')
    masses = np.array([a.mass for a in structure.atoms])
    if not np.isfinite(masses).all() or np.any(masses <= 0):
        raise ValueError('Validation requires positive atomic masses')
    elements = [pmd.periodic_table.Element[a.atomic_number] for a in structure.atoms]
    order = list(range(n))
    mapping = setup / 'Connections_old'
    if forcefield == 'amber' and mapping.is_file():
        order = [int(i) for i in mapping.read_text().split()]
        if sorted(order) != list(range(n)):
            raise ValueError('Invalid atom permutation in Connections_old')
    expected = [elements[i] for i in np.argsort(order)]
    orca = root / 'orca_calculations'
    if xyz is None:
        xyz = next((p for p in (orca / 'opt/orca_opt.xyz', orca / 'freq/input.xyz')
                    if p.is_file()), None)
    if frequencies and hessian is None and (orca / 'freq/orca_freq.hess').is_file():
        hessian = orca / 'freq/orca_freq.hess'
    if hessian is not None and xyz is None:
        raise ValueError('Supply the corresponding reference XYZ for Hessian comparison')
    reference = (structure.coordinates.copy() if xyz is None
                 else _reference_coordinates(xyz, expected)[order])
    qm = None if hessian is None else _reference_spectrum(
        masses, Path(hessian), expected, order, reference)
    sim = _simulation(structure, platform, mm.VerletIntegrator(0.001), validation=True)
    folder = _target(root, output, 'validation')
    state, report = _minimize(sim, max_iterations, 0.01)
    positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    report.update(forcefield=forcefield, atoms=n, reference=str(xyz) if xyz else 'input topology',
                  converged=report['rms_force_kj_mol_nm'] <= 0.01,
                  geometry=_geometry(structure, reference, positions*10, elements), frequencies=None)
    if frequencies:
        modes = _frequencies(_force_hessian(sim.context, positions), positions, masses)
        spectra = dict(mm_cm1=modes.tolist(), reference_cm1=None, rmse_cm1=None)
        if qm is not None:
            spectra.update(reference_cm1=qm.tolist(), source=str(hessian))
            if len(qm) == len(modes) and len(modes):
                spectra['rmse_cm1'] = np.sqrt(np.mean((modes - qm)**2))
        report['frequencies'] = spectra
    with (folder / 'minimized.pdb').open('w') as stream:
        app.PDBFile.writeFile(sim.topology, state.getPositions(), stream)
    return _save_report(folder, report)
