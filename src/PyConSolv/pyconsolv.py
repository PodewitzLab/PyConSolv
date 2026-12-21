#!/usr/bin/env python3
import argparse
import math
import os
import sys
from pathlib import Path

from PyConSolv import __version__
from PyConSolv.misc.headless import load_config
from PyConSolv.misc.qm_backend import dispersion, pyscf_settings, pyscf_version, select_engines


def positive(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError('expected a positive integer')
    return number


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == 'torsions':
        from PyConSolv.misc.torsions import main as torsions_main
        return torsions_main(argv[1:])
    parser = argparse.ArgumentParser(prog='PyConSolv', fromfile_prefix_chars='@',
                                     description='Parametrize an XYZ structure or analyze a trajectory.',
                                     epilog='Use pyconsolv torsions --help for QM scans and torsion fitting.')
    parser.add_argument('input', help='XYZ file, prepared job directory, trajectory basename or OpenMM trajectory.dcd')
    parser.add_argument('--headless', action='store_true', help='disable GUI and terminal prompts')
    parser.add_argument('--config', metavar='JOB.json', help='headless job settings, including fragment_charges')
    parser.add_argument('--qm-backend', choices=['orca', 'pyscf'], help='QM engine (default orca)')
    parser.add_argument('--qm-only', action='store_true',
                        help='stop after geometry, Hessian and RESP without building an MM topology')
    parser.add_argument('--resp-engine', choices=['multiwfn', 'internal'],
                        help='ORCA defaults to Multiwfn. PySCF uses internal RESP.')
    parser.add_argument('--fragment-charge', type=int, help='charge of the capped substructure')
    parser.add_argument('--fragment-multiplicity', type=positive, help='multiplicity of the capped substructure')
    # parametrization
    parser.add_argument('-c', '--charge', default=0, type=int, help='charge of the system, default 0')
    parser.add_argument('-s', '--solvent', default='Water', type=str,
                        help='solvent to be used for MD simulations and QM calculations, default Water')
    parser.add_argument('-noopt', '--noopt', action='store_false',
                        help='do not perform geometry optimization for parametrization')
    parser.add_argument('-box', '--box', default=10, type=positive,
                        help='set the box size to use with ambertools, for solvating the system')
    parser.add_argument('-e', '--engine', default='amber', choices=['amber', 'gromacs', 'openmm'],
                        help='MD engine to be used for equilibration and simulation')
    parser.add_argument('-ff', '--forcefield', default='amber', type=str,
                        choices=['amber', 'charmm'],
                        help='force field family for parametrization (amber=GAFF/MCPB, charmm=CGenFF/Seminario)')
    parser.add_argument('--charge-method', default='resp', type=str,
                        choices=['resp', 'water-interaction'],
                        help='CHARMM-path only: charge derivation method. '
                             'resp = selected RESP engine (default). '
                             'water-interaction = FFTK-style probe-water QM fit.')
    parser.add_argument('-rst', '--restraint', action='store_true',
                        help='set up system for a restrained simulation')
    parser.add_argument('-cart', '--cartesianrst', default=None, type=str,
                        help='set up system for a simulation with cartesian restraints')
    parser.add_argument('-cartstr', '--cartesianrststr', default=100, type=positive,
                        help='strength of cartesian restraints in kcal/mol')
    parser.add_argument('-f', '--fragment', action='store_true',
                        help='enable substructure/fragment parametrization mode')
    parser.add_argument('-r', '--radius', default=4.0, type=float,
                        help='radius around metal for substructure extraction (Angstroms), default 4.0')

    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--independent', action='store_true', help='run a capped QM job per independent region')
    modes.add_argument('--plan-regions', action='store_true', help='preview region selections without running QM')
    modes.add_argument('--edit-regions', metavar='SAVE.json', help='edit a region configuration in 3D')
    parser.add_argument('--regional-resp', action='store_true', help='fit RESP on regions only, using mm_charges elsewhere')
    parser.add_argument('--embedding', action='store_true', help='embed regions in fixed external mm_charges')
    parser.add_argument('--workers', type=positive, help='maximum concurrent region jobs (default 1)')
    parser.add_argument('--scheduler', choices=['local', 'slurm'], help='region job scheduler')
    parser.add_argument('--cache', metavar='DIR', help='reuse matching ligand and region results')
    parser.add_argument('--openmm', action='store_true', help='minimize or simulate with OpenMM, accepts a job directory')
    parser.add_argument('--validate', action='store_true', help='check dry MM parameters against QM, accepts a job directory')

    # ORCA settings
    parser.add_argument('-m', '--method', default='PBE0', type=str,
                        help='QM method of choice, default PBE0')
    parser.add_argument('-d', '--dispersion', default=None, type=str,
                        help='ORCA dispersion (default D4). PySCF uses no dispersion correction.')
    parser.add_argument('-b', '--basis', default='def2-SVP', type=str,
                        help='basis set to be used for calculations, default def2-SVP')
    parser.add_argument('-p', '--cpu', default=12, type=positive,
                        help='number of cpu cores to be used for calculations, default 12')
    parser.add_argument('-mem', '--memory', default=None, type=positive,
                        help='QM memory in MB per core, default 2000 for new jobs')
    parser.add_argument('-mult', '--multiplicity', default=1, type=positive,
                        help='multiplicity of the system, default 1')
    # analysis
    parser.add_argument('-a', '--analyze', action='store_true', help='analyze a simulation')
    parser.add_argument('-nosp', '--nosp', action='store_true', help='do not run single point calculations')
    parser.add_argument('-mask', '--mask', default=0, type=str, help='atomid mask for clustering')
    parser.add_argument('-cluster', '--cluster', default=0, type=str, help='clustering method')
    parser.add_argument('-qmmm', '--qmmm', action='store_true',
                        help='use a qmmm approach to determine cluster energy ranking')
    parser.add_argument('-v', '--version', action='version', version='%(prog)s {}'.format(__version__))

    args = parser.parse_args(argv)
    original_dir = os.getcwd()
    try:
        job = load_config(args.config) if args.config else ({} if args.headless else None)
        if args.cache:
            job = dict(job or {}, cache=str(Path(args.cache).resolve()))
        if args.openmm:
            if args.engine == 'gromacs':
                raise ValueError('Choose one MD engine')
            args.engine = 'openmm'
        regional = args.independent or args.plan_regions or args.edit_regions
        if regional:
            job = dict(job or {})
            if args.embedding:
                job['embedding'] = True
            if args.regional_resp:
                job['regional_resp'] = True
            if args.scheduler:
                job['scheduler'] = args.scheduler
            if args.workers:
                job['workers'] = args.workers
        post = (args.engine == 'openmm' and not args.analyze) or args.validate
        if args.qm_only and (post or regional or args.analyze or args.fragment or args.restraint
                             or args.cartesianrst or args.charge_method != 'resp' or args.engine != 'amber'):
            raise ValueError('--qm-only requires a standalone full-structure calculation with RESP')
        if args.analyze and (regional or post or args.openmm):
            raise ValueError('Region setup, validation and OpenMM require parametrization or a job directory')
        path = Path(args.input).resolve()
        if args.engine == 'openmm' and (args.restraint or args.cartesianrst):
            raise ValueError('Restraints are unavailable for OpenMM')
        if path.is_dir() and post:
            if regional or args.fragment or args.regional_resp or args.embedding:
                raise ValueError('Region selection requires an XYZ file')
            return postprocess(path, args, job)
        args.qm_backend = args.qm_backend or (job or {}).get('qm_backend', 'orca')
        args.resp_engine = select_engines(args.qm_backend, args.resp_engine)
        args.dispersion = dispersion(args.qm_backend, args.dispersion)
        if args.qm_backend == 'pyscf':
            if args.qmmm or args.charge_method != 'resp':
                raise ValueError('QM/MM ranking and water-interaction charges require ORCA')
            if not (args.plan_regions or args.edit_regions or args.nosp and args.analyze):
                pyscf_version()
        elif 'pyscf' in (job or {}) and not (args.plan_regions or args.edit_regions):
            raise ValueError('The pyscf settings require --qm-backend pyscf')
        if not regional and (args.embedding or args.regional_resp or args.workers or args.scheduler
                             or set(job or {}) & {'regions', 'workers', 'scheduler', 'slurm',
                                                 'regional_resp', 'embedding', 'mm_charges'}):
            raise ValueError('Region settings require --independent, --edit-regions or --plan-regions')
        if post and (args.plan_regions or args.edit_regions):
            raise ValueError('Preview and editing cannot run OpenMM or validation')
        if post:
            postprocess(path.parent, args, job, preflight=True)
        status = dispatch(args, job)
        if status and post:
            postprocess(path.parent, args, job)
    except (ValueError, RuntimeError, OSError, EOFError, ImportError) as exc:
        parser.exit(1, f'PyConSolv: {exc}\n')
    finally:
        os.chdir(original_dir)
    if status == 0:
        parser.exit(1, 'PyConSolv: calculation failed. Check the preceding output.\n')


def postprocess(path, args, job, *, preflight=False):
    from inspect import signature
    from PyConSolv.interfaces.openmm_engine import run_openmm, validate_parameters
    actions = []
    if args.validate:
        actions.append(('validation', validate_parameters))
    if args.engine == 'openmm':
        actions.append(('openmm', run_openmm))
    for section, action in actions:
        try:
            signature(action).bind(path, args.forcefield, **(job or {}).get(section, {}))
        except TypeError as exc:
            raise ValueError(f'Invalid {section} options: {exc}') from exc
    if preflight:
        from PyConSolv.interfaces.openmm_engine import _openmm
        _openmm()
        return
    for section, action in actions:
        result = action(path, args.forcefield, **(job or {}).get(section, {}))
        print(f"{section} report in {result['output']}")


def dispatch(args, job):
    if job and args.forcefield != 'amber':
        sections = [job, job.get('substructure', {}), *job.get('regions', [])]
        if any(isinstance(section, dict) and 'atom_parameters' in section for section in sections):
            raise ValueError('atom_parameters requires the AMBER force field')
    path = Path(args.input).resolve()
    if args.analyze:
        from PyConSolv.misc.analysis import Analysis
        if job is not None and not (args.mask and args.cluster):
            raise ValueError('Headless analysis requires --mask and --cluster')
        mask = args.mask or input('Atom IDs for alignment (e.g. 1,2,3-10): ')
        cluster = args.cluster or input('Clustering method (kmeans, dbscan, dpeaks, hierarchical): ')
        analysis = Analysis(path=str(path), alignMask=mask, memory=args.memory,
                            options=job.get('analysis', {}) if job is not None else None)
        analysis.forcefield = args.forcefield
        analysis.openmm_params = (job or {}).get('openmm', {}).get('params')
        if args.qm_backend == 'pyscf':
            analysis.pyscf_settings = pyscf_settings(
                (job or {}).get('pyscf', {}), method=args.method, basis=args.basis,
                charge=args.charge, multiplicity=args.multiplicity, cpu=args.cpu, memory=args.memory or 2000)
        return analysis.run(clustering=cluster, nosp=args.nosp, engine=args.engine, qmmm=args.qmmm)

    if path.suffix.lower() != '.xyz' or not path.is_file():
        raise ValueError(f'Expected an existing XYZ file: {path}')
    if (not (args.independent or args.edit_regions or args.plan_regions)
            and (path.parent / 'pyconsolv.restart').exists()
            and (path.parent / 'regions/assembly.json').exists()):
        raise ValueError('Resume this regional job with --independent and the original settings')
    if args.charge_method != 'resp' and (args.forcefield != 'charmm' or args.resp_engine != 'multiwfn'):
        raise ValueError('Water-interaction charges require CHARMM and cannot be combined with internal RESP')
    if args.forcefield == 'charmm' and (args.engine == 'gromacs' or args.restraint or args.cartesianrst):
        raise ValueError('CHARMM does not support GROMACS or restraint setup')
    if not (args.fragment or args.independent or args.plan_regions) and (args.fragment_charge is not None or args.fragment_multiplicity is not None):
        raise ValueError('Fragment charge and multiplicity require --fragment')
    if not math.isfinite(args.radius) or args.radius <= 0:
        raise ValueError('Fragment radius must be positive and finite')
    if args.restraint and job is not None and not job.get('restraints'):
        raise ValueError('Headless --restraint requires restraints in the job file')

    options = dict(charge=args.charge, method=args.method, basis=args.basis,
                   dsp=args.dispersion,
                   cpu=args.cpu, memory=args.memory or 2000, solvent=args.solvent,
                   multiplicity=args.multiplicity, opt=args.noopt, box=args.box)
    md = dict(engine=args.engine, rst=args.restraint, cart=args.cartesianrst, cartstr=args.cartesianrststr)
    if args.edit_regions or args.independent or args.plan_regions:
        from PyConSolv.misc.regional_workflow import run_independent, original_geometry
        if args.edit_regions:
            from PyConSolv.misc.region_editor import edit_regions
            edit_regions(original_geometry(path), args.radius, job.get('regions'), args.edit_regions, config=job)
            return 1
        if args.charge_method != 'resp' and job.get('regional_resp'):
            raise ValueError('Regional RESP cannot be combined with water-interaction charges')
        return run_independent(path, job, args, options, md)
    if args.fragment:
        from PyConSolv.misc.Task import Task
        task = Task(str(path), resp_engine=args.resp_engine, headless=job, qm_backend=args.qm_backend)
        return task.fragment(**options, **md, radius=args.radius, forcefield=args.forcefield,
                             fragment_charge=args.fragment_charge, fragment_multiplicity=args.fragment_multiplicity,
                             charge_method=args.charge_method)

    from PyConSolv.ConfGen import PyConSolv
    conf = PyConSolv(str(path), resp_engine=args.resp_engine, headless=job, qm_backend=args.qm_backend)
    if args.qm_only:
        options.pop('box')
        options['cpcm'] = options.pop('solvent')
        return conf.qm_only(**options)
    if args.forcefield == 'charmm':
        return conf.runCharmm(**options, charge_method=args.charge_method)
    return conf.run(**options, **md)


if __name__ == '__main__':
    main()
