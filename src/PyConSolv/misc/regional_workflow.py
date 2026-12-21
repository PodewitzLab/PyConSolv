"""Orchestrate independent capped QM models and one full-system assembly."""
import fcntl
import json
from math import dist, isfinite
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from .. import __version__
from ..ConfGen import PyConSolv
from ..interfaces.fftk import parseOrcaHessian
from .headless import write_charges
from .qm_backend import dispersion, pyscf_settings, pyscf_version
from .inputparser import XYZ
from .regional_charges import assemble_charges, validate_charge_budget, write_embedding
from .regional_jobs import executable_key, file_digest, run_jobs, write_job_inputs
from .regions import plan_regions, SETTING_KEYS
from .Task import _HYDROGEN_OPT


def original_geometry(path):
    if path.name == 'input.xyz' and (path.parent / 'pyconsolv.restart').is_file():
        return path.parent / 'input.xyz.original'
    return path


def _residues(path):
    """Report the same names that AMBER will see after input reordering."""
    db = Path(__file__).resolve().parents[1] / 'db'
    with TemporaryDirectory() as work:
        model = Path(work, 'input.xyz')
        shutil.copyfile(path, model)
        radii = str(db / 'atom-radius.txt'), str(db / 'metal-radius.txt')
        XYZ(*radii).prepareInput(str(model))
        xyz = XYZ(*radii)
        xyz.prepareMCPB(str(model))
        return [Path(pdb).stem for pdb in xyz.filenames], file_digest(model)


def _preview(source, regions, folder):
    folder.mkdir(parents=True, exist_ok=True)
    remaining = set(range(int(source.read_text().splitlines()[0])))
    names, digest = _residues(source)
    plan = dict(residues=names, reordered_sha256=digest, regions=[])
    for number, region in enumerate(regions, 1):
        model = folder / f'site-{number:03d}.xyz'
        model.write_text(region.xyz)
        remaining.difference_update(region.indices)
        site = dict(model=model.name, metals=[i + 1 for i in region.metals],
                    original_ids=[None if i is None else i + 1 for i in region.indices],
                    cuts=[[i + 1, j + 1] for i, j in region.boundary],
                    residues=_residues(model)[0])
        plan['regions'].append(site)
        print(f"Site {number}: metals {site['metals']}, {len(region.indices)} atoms including "
              f"{len(region.boundary)} cap(s), cuts {site['cuts']}, residues {site['residues']}")
    plan['mm_ids'] = [i + 1 for i in sorted(remaining)]
    output = folder / 'plan.json'
    output.write_text(json.dumps(plan, indent=2) + '\n')
    print(f"{len(remaining)} MM-only atoms. Full residues {plan['residues']}. Plan saved in {output}")
    return plan


def _settings(region, groups, args, options):
    configured = [groups[i] for i in region.group_ids if SETTING_KEYS.intersection(groups[i])]
    if configured and (len(configured) != 1 or len(configured[0]['metals']) != len(region.metals)):
        raise ValueError(f'Merged sites require one group with combined settings for metals '
                         f'{[i + 1 for i in region.metals]}')
    spec = configured[0] if configured else {}
    charge = spec.get('charge', args.fragment_charge)
    spin = spec.get('multiplicity', args.fragment_multiplicity)
    if charge is None or spin is None:
        raise ValueError('Specify charge and multiplicity for every capped region or set '
                         '--fragment-charge and --fragment-multiplicity')
    dsp = spec.get('dispersion', options['dsp'])
    qm = dict(charge=charge, multiplicity=spin, method=spec.get('method', options['method']),
              basis=spec.get('basis', options['basis']), dsp=dispersion(args.qm_backend, dsp),
              cpcm=options['solvent'], cpu=options['cpu'], memory=options['memory'])
    for key in ('method', 'basis', 'dsp'):
        value = qm[key]
        if (key != 'dsp' and not value.strip()) or len(value.splitlines()) > 1:
            raise ValueError(f'Invalid QM keyword string for {key}')
    result = dict(qm=qm, qm_backend=args.qm_backend, fragment_charges=spec.get('fragment_charges', {}),
                  resp_engine=args.resp_engine, forcefield=args.forcefield)
    if 'atom_parameters' in spec:
        result['atom_parameters'] = spec['atom_parameters']
    return result


def _check_residues(names, charges, total, label):
    with TemporaryDirectory() as temp:
        try:
            write_charges(temp, names, charges, total)
        except ValueError as exc:
            raise ValueError(f'{label}: {exc}') from exc


def _worker(cache=None):
    """One local or scheduler process. Legacy AmberTools helpers change cwd."""
    base = Path.cwd()
    folder = base / 'regional'
    folder.mkdir()
    data = json.loads((base / 'job.json').read_text())
    model = folder / 'model.xyz'
    shutil.copyfile(base / 'model.xyz', model)
    lines = model.read_text().splitlines()
    count = int(lines[0])
    relax = any(row.split()[0].upper() == 'H' for row in lines[2:] if row.strip())
    conf = PyConSolv(str(model), resp_engine=data['resp_engine'], qm_backend=data['qm_backend'],
                     headless=dict(fragment_charges=data['fragment_charges'], cache=cache,
                                   atom_parameters=data.get('atom_parameters', {}),
                                   pyscf=data.get('pyscf', {})))
    conf.qm_fit_charges = data['regional_resp']
    conf.qm_hydrogens_only = True
    if not conf.setup(**data['qm'], opt=relax, prepare_ions=False,
                      customOrcaInput=_HYDROGEN_OPT if relax else None):
        raise RuntimeError('Regional setup failed')
    order = [conf.map.mapAtom(i + 1) - 1 for i in range(count)]
    if sorted(order) != list(range(count)):
        raise ValueError('Regional atom mapping is not one-to-one')
    qm = folder / 'orca_calculations'
    if data['directive']:
        for stage in ('opt', 'freq'):
            inp = qm / stage / f'orca_{stage}.inp'
            shutil.copyfile(base / 'environment.pc', inp.parent / 'environment.pc')
            if conf.qm_backend == 'orca':
                inp.write_text(data['directive'] + '\n' + inp.read_text())
    if not conf.run_qm(opt=relax, freq=True):
        raise RuntimeError('Regional QM calculation failed')
    freq = qm / 'freq'
    start = (folder / 'input.xyz').read_text().splitlines()[2:]
    end = (freq / 'input.xyz').read_text().splitlines()[2:]
    for first, last in zip(start, end, strict=True):
        before, after = first.split(), last.split()
        if len(after) != 4 or after[0].upper() != before[0].upper():
            raise ValueError('Regional QM optimization changed the atom order')
        coords = list(map(float, after[1:]))
        if not all(map(isfinite, coords)) or (before[0].upper() != 'H'
                                              and dist(coords, map(float, before[1:])) > 1e-3):
            raise ValueError('Invalid regional geometry. Only hydrogens may relax.')
    if parseOrcaHessian(freq / 'orca_freq.hess').shape != (3 * count, 3 * count):
        raise ValueError('Regional Hessian size does not match the model')
    if data['regional_resp']:
        conf._runRESP(str(freq), 'orca_freq', data['qm']['cpu'])
    if data['forcefield'] == 'amber':
        if not conf.antechamber() or not conf.MCPB_setup_step(use_qm=True):
            raise RuntimeError('Regional MCPB calculation failed')
        if not (folder / 'MCPB_setup/LIG_mcpbpy.frcmod').is_file():
            raise RuntimeError('Regional MCPB parameters are missing')
    (folder / 'order.json').write_text(json.dumps(order))


def run_independent(path, job, args, options, md):
    root = path.parent / 'regions'
    root.mkdir(exist_ok=True)
    # A second controller must not restage sites during assembly or resubmit
    # a different selection into a directory containing pending jobs.
    with (root / '.controller.lock').open('a') as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f'A regional workflow is already running in {root}') from exc
        return _assemble(path, root, job, args, options, md)


def _assemble(path, root, job, args, options, md):
    source = original_geometry(path)
    original_hash = file_digest(source)
    groups = job.get('regions', [])
    regions = plan_regions(source, args.radius, groups)
    plan = _preview(source, regions, root / 'preview')
    if args.plan_regions:
        return 1
    conf = PyConSolv(str(path), resp_engine=args.resp_engine, headless=job, qm_backend=args.qm_backend)
    if options['solvent'] not in conf.solventsImplemented:
        raise ValueError(f"Unknown solvent {options['solvent']}")
    if options['solvent'] == 'custom' or (args.forcefield == 'charmm' and options['solvent'] != 'Water'):
        raise ValueError('Independent jobs require a built-in solvent (Water for CHARMM)')
    if 'substructure' in job:
        raise ValueError('Use regions instead of substructure for independent calculations')
    if job.get('slurm') and job.get('scheduler') != 'slurm':
        raise ValueError('Specify --scheduler slurm to use SLURM settings')
    settings = [_settings(region, groups, args, options) for region in regions]
    charges = job.get('mm_charges')
    regional_resp = job.get('regional_resp', False)
    if regional_resp:
        validate_charge_budget(source, options['charge'], charges, regions,
                               [spec['qm']['charge'] for spec in settings])
    tools = []
    if args.qm_backend == 'pyscf':
        from ..interfaces.pyscf_engine import validate_options
        for spec in settings:
            spec['pyscf'] = job.get('pyscf', {})
            params = {k: v for k, v in spec['qm'].items() if k not in ('cpcm', 'dsp')}
            validate_options(**pyscf_settings(spec['pyscf'], **params))
    else:
        tools.append('orca')
    if regional_resp and args.qm_backend == 'orca':
        tools.extend(['orca_vpot'] if args.resp_engine == 'internal' else ['Multiwfn', 'orca_2mkl'])
    if args.forcefield == 'amber':
        tools.extend(['MCPB.py', 'antechamber', 'parmchk2', 'sqm'])
        _check_residues(plan['residues'], job.get('fragment_charges', {}), options['charge'], 'Full structure')
        for n, (site, spec) in enumerate(zip(plan['regions'], settings), 1):
            _check_residues(site['residues'], spec['fragment_charges'], spec['qm']['charge'], f'Site {n}')

    # Freeze chemistry on full-system restart. Concurrency and scheduler settings may change.
    key = dict(version=__version__, executables=executable_key(tools), amberhome=os.getenv('AMBERHOME'))
    if args.qm_backend == 'pyscf':
        key['pyscf'] = pyscf_version()
    signature = dict(key=key, source=original_hash, radius=args.radius, options=options,
                     md=md, forcefield=args.forcefield, charge_method=args.charge_method,
                     sites=settings, config={k: v for k, v in job.items() if k not in
                                             ('cache', 'workers', 'scheduler', 'slurm', 'validation', 'openmm')})
    marker = root / 'assembly.json'
    encoded = json.dumps(signature, sort_keys=True, indent=2, allow_nan=False)
    if (path.parent / 'pyconsolv.restart').exists():
        if not marker.is_file() or marker.read_text() != encoded:
            raise ValueError('Changed or unrelated regional restart. Use a fresh calculation directory.')
        if (file_digest(path.parent / 'input.xyz.original') != original_hash
                or file_digest(path.parent / 'input.xyz') != plan['reordered_sha256']):
            raise ValueError('Full structure changed after setup. Use a fresh calculation directory.')
    directories = {root / f'site-{i:03d}' for i in range(1, len(regions) + 1)}
    for pending in root.glob('site-*/.pyconsolv-pending.json'):
        if pending.parent not in directories:
            raise ValueError(f'Resolve outstanding SLURM job before changing selection: {pending}')
    jobs = []
    for n, (region, spec) in enumerate(zip(regions, settings), 1):
        directory = root / f'site-{n:03d}'
        files = {'model.xyz': region.xyz}
        directive = ''
        if job.get('embedding'):
            with TemporaryDirectory() as temp:
                directive = write_embedding(temp, region, source, charges)
                if directive:
                    files['environment.pc'] = Path(temp, 'environment.pc').read_text()
        files['job.json'] = json.dumps(dict(spec, directive=directive, regional_resp=regional_resp),
                                       sort_keys=True, allow_nan=False)
        command = [sys.executable, '-m', 'PyConSolv.misc.regional_workflow']
        if job.get('cache'):
            command.append(job['cache'])
        jobs.append(dict(directory=directory, inputs=write_job_inputs(directory, files),
                         command=command, outputs=['regional'], key=key, threaded=args.qm_backend == 'pyscf',
                         cpu=options['cpu'], memory=options['memory']))
    outcomes = run_jobs(jobs, workers=job.get('workers', 1), scheduler=job.get('scheduler', 'local'),
                        slurm=job.get('slurm'), cache=job.get('cache'))
    if file_digest(source) != original_hash:
        raise ValueError('The source XYZ changed while regional jobs were running')
    conf.fragment_full = True
    fitted = []
    for task, region, spec, outcome in zip(jobs, regions, settings, outcomes):
        folder = task['directory'] / 'regional'
        print(f'{folder.parent.name}: {outcome}')
        order = json.loads((folder / 'order.json').read_text())
        if sorted(order) != list(range(len(region.indices))):
            raise ValueError('Invalid regional atom order')
        conf.regional_models.append((folder, [region.indices[i] for i in order]))
        fitted.append((region, order, folder / 'orca_calculations/freq/orca_freq.molden.chg',
                       spec['qm']['charge']))
    if regional_resp:
        conf.regional_charges = assemble_charges(source, options['charge'], charges, fitted,
                                                 root / 'assembled.molden.chg')
    if not marker.exists() or marker.read_text() != encoded:
        staged = marker.with_suffix('.tmp')
        staged.write_text(encoded)
        staged.replace(marker)
    if args.forcefield == 'charmm':
        return conf.runCharmm(**options, charge_method=args.charge_method)
    return conf.run(**options, **md)


if __name__ == '__main__':
    _worker(*sys.argv[1:])
