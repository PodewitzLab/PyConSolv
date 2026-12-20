#!/usr/bin/env python3
import argparse
import math
import os
from pathlib import Path

from PyConSolv import __version__
from PyConSolv.misc.headless import load_config


def positive(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError('expected a positive integer')
    return number


def main(argv=None):
    parser = argparse.ArgumentParser(prog='PyConSolv', fromfile_prefix_chars='@',
                                     description='Parametrize an XYZ structure or analyze a trajectory.')
    parser.add_argument('input', help='XYZ input file or trajectory basename for analysis')
    parser.add_argument('--headless', action='store_true', help='disable GUI and terminal prompts')
    parser.add_argument('--config', metavar='JOB.json', help='headless job settings, including fragment_charges')
    parser.add_argument('--resp-engine', choices=['multiwfn', 'internal'], default='multiwfn',
                        help='RESP fitter (default multiwfn, experimental internal engine uses orca_vpot)')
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
    parser.add_argument('-e', '--engine', default='amber', choices=['amber', 'gromacs'],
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

    # ORCA settings
    parser.add_argument('-m', '--method', default='PBE0', type=str,
                        help='ORCA optimization/frequency calculations method of choice, default PBE0')
    parser.add_argument('-d', '--dispersion', default='D4', type=str,
                        help='ORCA optimization/frequency calculations dispersion correction, default D4, N for no dispersion')
    parser.add_argument('-b', '--basis', default='def2-SVP', type=str,
                        help='basis set to be used for calculations, default def2-SVP')
    parser.add_argument('-p', '--cpu', default=12, type=positive,
                        help='number of cpu cores to be used for calculations, default 12')
    parser.add_argument('-mem', '--memory', default=None, type=positive,
                        help='ORCA %%maxcore in MB per core, default 2000 for new jobs')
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
        status = dispatch(args, job)
    except (ValueError, RuntimeError, OSError, EOFError) as exc:
        parser.exit(1, f'PyConSolv: {exc}\n')
    finally:
        os.chdir(original_dir)
    if status == 0:
        parser.exit(1, 'PyConSolv: calculation failed. Check the preceding output.\n')


def dispatch(args, job):
    path = Path(args.input).resolve()
    if args.analyze:
        from PyConSolv.misc.analysis import Analysis
        if job is not None and not (args.mask and args.cluster):
            raise ValueError('Headless analysis requires --mask and --cluster')
        mask = args.mask or input('Atom IDs for alignment (e.g. 1,2,3-10): ')
        cluster = args.cluster or input('Clustering method (kmeans, dbscan, dpeaks, hierarchical): ')
        analysis = Analysis(path=str(path), alignMask=mask, memory=args.memory,
                            options=job.get('analysis', {}) if job is not None else None)
        return analysis.run(clustering=cluster, nosp=args.nosp, engine=args.engine, qmmm=args.qmmm)

    if path.suffix.lower() != '.xyz' or not path.is_file():
        raise ValueError(f'Expected an existing XYZ file: {path}')
    if args.charge_method != 'resp' and (args.forcefield != 'charmm' or args.resp_engine != 'multiwfn'):
        raise ValueError('Water-interaction charges require CHARMM and cannot be combined with internal RESP')
    if args.forcefield == 'charmm' and (args.engine != 'amber' or args.restraint or args.cartesianrst):
        raise ValueError('CHARMM generates parameters and PSF/PDB files, without MD engine or restraint setup')
    if not args.fragment and (args.fragment_charge is not None or args.fragment_multiplicity is not None):
        raise ValueError('Fragment charge and multiplicity require --fragment')
    if not math.isfinite(args.radius) or args.radius <= 0:
        raise ValueError('Fragment radius must be positive and finite')
    if args.restraint and job is not None and not job.get('restraints'):
        raise ValueError('Headless --restraint requires restraints in the job file')

    options = dict(charge=args.charge, method=args.method, basis=args.basis,
                   dsp='' if args.dispersion.lower() in ('n', 'none') else args.dispersion,
                   cpu=args.cpu, memory=args.memory or 2000, solvent=args.solvent,
                   multiplicity=args.multiplicity, opt=args.noopt, box=args.box)
    md = dict(engine=args.engine, rst=args.restraint, cart=args.cartesianrst, cartstr=args.cartesianrststr)
    if args.fragment:
        from PyConSolv.misc.Task import Task
        task = Task(str(path), resp_engine=args.resp_engine, headless=job)
        return task.fragment(**options, **md, radius=args.radius, forcefield=args.forcefield,
                             fragment_charge=args.fragment_charge, fragment_multiplicity=args.fragment_multiplicity,
                             charge_method=args.charge_method)

    from PyConSolv.ConfGen import PyConSolv
    conf = PyConSolv(str(path), resp_engine=args.resp_engine, headless=job)
    if args.forcefield == 'charmm':
        return conf.runCharmm(**options, charge_method=args.charge_method)
    return conf.run(**options, **md)


if __name__ == '__main__':
    main()
