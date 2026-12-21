import shutil
import os
import json
from functools import wraps
from pathlib import Path

from . import __version__
from .misc.headless import ask, write_charges
from .misc.qm_backend import dispersion, pyscf_settings, pyscf_version, select_engines
import numpy as np

from .interfaces.cpptraj import CPPtraj
from .interfaces.mdengines import MDEngine
from .interfaces.parmed import Parmed
from .misc.coordinateCheck import XYZMapper
from .misc.counterion import Counterion
from .misc.counterionGen import counterionParametrizer
from .misc.frcmod import frcmodParser
from .misc.ions import ionlib
from .misc.mol2 import mol2Parser
from .misc.parameterChecker import ParameterChecker
from .utils.charge import ChargeChanger
from .misc.solvenGen import solventParametrizer
from .misc.solvent import Solvent
from .utils.colorgen import Color
from .interfaces.amber import amberInterface
from .interfaces.charmm import CharmmInterface
from .misc.charmm_formats import xyzToCharmmPDB
from .interfaces.calculate import Calculation
from .misc.filestructure import Setup
from .misc.inputparser import XYZ
from .interfaces.multiWFN import MultiWfnInterface
from .misc.outgen import Faker
from .misc.restart import RestartFile


def restore_directory(function):
    """Legacy AMBER wrappers change cwd. Restore the caller's directory on all exits."""
    @wraps(function)
    def wrapped(*args, **kwargs):
        original = os.getcwd()
        try:
            return function(*args, **kwargs)
        finally:
            os.chdir(original)
    return wrapped


def error(step):
    """
    Print out an error message

    Parameters:
        - step: step at which the error happened

    Class variables:
    """

    print(Color.RED + 'Something went wrong, please check your input/output' + Color.END)
    print(Color.RED + '''
    ############################################
    ######             WARNING            ######
    ######      Calculation failed at:    ######
    ######{:^32}######
    ############################################
    '''.format(step) + Color.END)


class PyConSolv:
    """
    Run conformer generation in explicit solvent via MD simulations. This package relies on
    Ambertools(MCPB.py/antechamber/tleap), ORCA 5 and Multiwfn 3.8

    Parameters:
        - path: location of XYZ file

    Class variables:
        - self.engine - MD engine to be used for the equilibration and simulation
        - self.MDEngine - MD engine instance
        - self.parameterChecker - instance of frcmod parameter error checker
        - self.version - program version
        - self.hasMetal - True when a metal is part of the structure, False otherwise
        - self.restarter - object for reading restart files (see restart.py)
        - self.inputpath - full path to the folder where the input.xyz file is located
        - self.path - full path to the input.xyz file is located
        - self.status - variable used for error checking. 0 means error, 1 means all is well
        - self.restart - variable used to check the restart point
        - self.db_file - location of the atom-radius.txt file which contains ionic radius information
        - self.db_metal_file - location of the atom-radius.txt file which contains ionic radius information for metals
        - self.amber - Object containing an amberInterface (see amber.py)
        - self.MCPB - full path to the MCPB_setup folder
        - self.xyz - Object containing an XYZ (see inputparser.py)
        - self.solventsImplemented - list of supported solvents
        - self.refrac - refractive index of custom solvent
        - self.epsilon - permittivity of custom solvent
        - self.solventParamPath - path to location of solvent XYZ file
        - self.solventPath - path to pre-parametrized solvents
        - self.counterIon - counterion to be used
        - self.counterIonsImplemented - list of supported counterions
        - self.bondsRT - list of bonds to be added for the restrained simulation
        - self.strengthRT - list of harmonic potential offsets
        - self.forceConstants - list of harmonic potential force constants
        - self.restraintWidth - list of restraint widths
        - self.map - map of atom id mapping to original file
    """

    def __init__(self, path, resp_engine=None, headless=None, qm_backend=None):
        self.qm_backend = qm_backend or (headless or {}).get('qm_backend', 'orca')
        self.resp_engine = select_engines(self.qm_backend, resp_engine)
        self.qm_hydrogens_only = False
        self.qm_fit_charges = True
        self.qm_standalone = False
        self.pyscf_settings = None
        self.headless = headless
        self.charge = 0
        self.fragment_full = False
        self.regional_models = []
        self.regional_charges = None
        self.engine = None
        self.MDEngine = None
        self.parameterChecker = None
        path = os.path.abspath(path)
        self.counterIon = ''
        self.refrac = None
        self.epsilon = None
        self.solventParamPath = None
        self.version = __version__
        self.hasMetal = False
        self.restarter = None
        self.path = path
        self.inputpath = str(Path(path).parent)
        if not path.lower().endswith('.xyz'):
            raise ValueError('Expected an XYZ file')
        self.inputFile = 'input.xyz'
        self.status = 0
        self.restart = 0
        self.db_file = os.path.split(__file__)[0] + '/db/atom-radius.txt'
        self.db_metal_file = os.path.split(__file__)[0] + '/db/metal-radius.txt'
        self.solventPath = os.path.split(__file__)[0] + '/solvents/'
        self.ionPath = os.path.split(__file__)[0] + '/counterions/'
        self.amber = None
        self.MCPB = self.inputpath + '/MCPB_setup'
        self.xyz = None
        ions = ionlib()
        amberions = list(ions.ionsinAmber.keys())
        self.counterIonsImplemented = amberions +['OTf-','BF4-', 'BARF-', 'PFC-', 'ScF6-', 'ClO4-', 'BPh4-', 'custom']
        self.solventsImplemented = ['Water', 'WaterOPC', 'WaterTIP4PEW','Acetonitrile', 'Acetone', 'Benzene', 'Cyclohexane', 'Chloroform', 'CCl4',
                                    'CH2Cl2', 'DMF', 'DMSO', 'Ethanol', 'Hexane', 'Methanol', 'Ammonia', 'Octanol',
                                    'THF', 'Toluene', 'custom']
        self.watermodels = ['Water', 'WaterOPC', 'WaterTIP4PEW']
        self.metalCheck()
        self.boxsize = 20
        self.bondsRT = []
        self.strenghtRT = []
        self.forceConstants = []
        self.restraintWidth = []
        self.map = None

    def startInfo(self):
        print(Color.BLUE + r'''

                  _____        _____             _____       _       
                 |  __ \      / ____|           / ____|     | |      
                 | |__) |   _| |     ___  _ __ | (___   ___ | |_   __
                 |  ___/ | | | |    / _ \| '_ \ \___ \ / _ \| \ \ / /
                 | |   | |_| | |___| (_) | | | |____) | (_) | |\ V / 
                 |_|    \__, |\_____\___/|_| |_|_____/ \___/|_| \_/  
                         __/ |                                       
                        |___/                                        
                                        Ver {}

        Welcome to PyConSolv, your friendly neighbourhood conformer generator

        Calculations will be set up in:

        {}

                '''.format(self.version, self.inputpath) + Color.END)
    def checkRestart(self):
        """
        Check for the existence of a restart file (pyconsolv.restart) and get last completed step

        Parameters:

        Class variables:
            - self.restarter - RestartFile object used for checking and writing restart file (see restart.py)
        """
        if os.path.exists(self.inputpath + '/pyconsolv.restart'):
            folder = Path(self.inputpath, 'orca_calculations')
            if (folder / 'pyscf-job.json').exists() != (self.qm_backend == 'pyscf'):
                raise ValueError('QM backend changed on restart. Use a fresh calculation directory.')
            if (folder / 'qm-only').exists() != self.qm_standalone:
                raise ValueError('Cannot mix --qm-only and topology jobs. Use a fresh calculation directory.')
            self.restarter = RestartFile(self.inputpath)
            self.restart = self.restarter.getstate()
            if self.restart >= 3:
                from .misc.atom_parameters import check_atom_restart
                check_atom_restart(self.MCPB, (self.headless or {}).get('atom_parameters', {}))
            print(Color.PURPLE + 'Restart file found!\n' + Color.END)
            if not self.restart:
                raise ValueError('Invalid pyconsolv.restart, check the last completed step')

    def prepareSolvent(self, method, basis, dsp, cpu, memory):
        settings = self.headless
        saved = (settings or {}).get('load_solvent')
        if saved:
            directory = Path(saved)
            info = json.loads((directory / 'solvent.json').read_text())
            self.epsilon, self.refrac = info['epsilon'], info['refrac']
        else:
            self.solventParamPath = os.path.abspath(ask(settings, 'solvent_xyz', 'Custom solvent XYZ path: '))
            self.epsilon = ask(settings, 'epsilon', 'Solvent dielectric constant: ')
            self.refrac = ask(settings, 'refrac', 'Solvent refractive index: ')
            directory = Path(self.solventParamPath).parent / 'SLV_param'
        self.epsilon, self.refrac = float(self.epsilon), float(self.refrac)
        if not all(np.isfinite(v) and v > 0 for v in (self.epsilon, self.refrac)):
            raise ValueError('Solvent dielectric constant and refractive index must be positive')
        self.solventCPCM = f'%CPCM EPSILON {self.epsilon}\n REFRAC {self.refrac}\nEND'
        if not saved:
            self.solventParam = solventParametrizer(self.solventParamPath)
            self.solventParam.run(method, basis, dsp, cpu, self.solventCPCM, 0,
                                  memory=memory, resp_engine=self.resp_engine)
            destination = ask(settings, 'save_solvent',
                              'Save reusable solvent parameters in a new directory (blank to skip): ', '')
            if destination and not self.restart:
                output = Path(destination)
                output.mkdir(parents=True, exist_ok=False)
                for name in ('SLV.mol2', 'SLV.frcmod'):
                    shutil.copyfile(directory / name, output / name)
                (output / 'solvent.json').write_text(json.dumps(
                    {'epsilon': self.epsilon, 'refrac': self.refrac}))
        self.solvent_dir = directory

    def prepareCounterion(self, method, basis, dsp, cpu, charge, cpcm, memory):
        settings = self.headless
        filename = Path(self.inputpath) / 'counterion'
        if self.restart and filename.exists():
            ion, count = filename.read_text().split()
            amount = int(count)
        elif settings is not None:
            ion = settings.get('counterion')
            if not ion:
                return
            amount = settings.get('counterion_count')
        else:
            if input('Select a counterion? [y/N] ').lower() != 'y':
                return
            print(', '.join(self.counterIonsImplemented))
            ion = input('Counterion: ')
            amount = int(input('Number of counterions: '))
        if ion not in self.counterIonsImplemented or type(amount) is not int or amount <= 0:
            raise ValueError('Provide a supported counterion and positive integer counterion_count')
        if ion not in ionlib().ionsinAmber:
            print('Warning: tleap may greatly overestimate the space needed for a '
                  'polyatomic counterion. Check box dimensions and solvent count '
                  'before MD. The requested box padding is added on top of this space.')
        if ion == 'custom' and self.qm_backend == 'pyscf':
            raise ValueError('Custom ion generation requires ORCA')
        if ion == 'custom':
            self.ionParamPath = os.path.abspath(ask(settings, 'ion_xyz', 'Custom counterion XYZ path: '))
            chargeIon = int(ask(settings, 'ion_charge', 'Counterion charge: '))
            cIon = counterionParametrizer(self.ionParamPath)
            cIon.run(method, basis, dsp, cpu, self.solventCPCM if cpcm == 'custom' else cpcm,
                     chargeIon, memory=memory, resp_engine=self.resp_engine)
        self.counterIon = ion
        self.counterion_count = amount
        filename.write_text(f'{ion} {amount}\n')

    def setup(self, charge: int = 0, method: str = 'PBE0', basis: str = 'def2-SVP', dsp: str = None,
              cpcm: str = 'Water', cpu: int = 12, multiplicity: int = 1, memory: int = 2000,
              opt: bool = True, customOrcaInput: str = None, prepare_ions: bool = True) -> int:
        """
        Run setup for creating the appropriate folders and parse XYZ file

        Parameters:
            :param int charge: charge of the complete system
            :param string method: ORCA 5 method line
            :param string basis: Basis set for ORCA calculations
            :param string dsp: Dispersion corrections
            :param string cpcm: CPCM solvation model solvent
            :param int cpu: number of CPU cores to be used
            :param int multiplicity: multiplicity for the system
            :param int memory: memory to used for ORCA calculations
            :param bool opt: whether to perform geometry optimization
            :param string customOrcaInput: custom ORCA input template (optional)

        Class variables:
        """
        self.charge = charge
        dsp = dispersion(self.qm_backend, dsp)
        if self.qm_backend == 'pyscf':
            pyscf_version()
            if cpcm == 'custom' or (self.headless or {}).get('counterion') == 'custom':
                raise ValueError('Custom solvent or ion generation requires ORCA')
            if customOrcaInput and not self.qm_hydrogens_only:
                raise ValueError('Custom ORCA templates cannot run with PySCF')
            self.pyscf_settings = pyscf_settings((self.headless or {}).get('pyscf', {}),
                                                charge=charge, multiplicity=multiplicity,
                                                method=method, basis=basis, cpu=cpu, memory=memory)
            from .interfaces.pyscf_engine import validate_options
            validate_options(**self.pyscf_settings)
            if self.restart:
                root = Path(self.inputpath)
                initial = root / 'input.xyz.original'
                if ((Path(self.path) != root / 'input.xyz' and Path(self.path).read_bytes() != initial.read_bytes())
                        or (root / 'input.xyz').read_bytes() != (root / 'orca_calculations/opt/input.xyz').read_bytes()):
                    raise ValueError('PySCF input changed on restart. Use a fresh calculation directory.')
        overwrite = None if self.headless is None else self.headless.get('overwrite', False)
        if not self.restart and overwrite is False:
            for folder in ('orca_calculations', 'MCPB_setup', 'equilibration', 'simulation'):
                if (Path(self.inputpath) / folder).exists():
                    raise FileExistsError(f'{folder} already exists. Use a clean job directory or restart.')
        if cpcm == 'custom':
            self.prepareSolvent(method, basis, dsp, cpu, memory)
        if cpcm not in self.solventsImplemented:
            print(Color.RED + 'Selected solvent is not yet implemented\n' + Color.END)
            return 0
        if cpcm in self.watermodels:
            cpcmname = 'Water'
        else:
            cpcmname = cpcm

        if charge != 0 and prepare_ions:
            self.prepareCounterion(method, basis, dsp, cpu, charge, cpcmname, memory)

        if self.restart == 0:
            target = Path(self.inputpath) / 'input.xyz'
            if Path(self.path) != target:
                if target.exists() and overwrite is False and target.read_bytes() != Path(self.path).read_bytes():
                    raise FileExistsError('Refusing to overwrite an unrelated input.xyz')
                shutil.copyfile(self.path, target)
            self.xyz = XYZ(self.db_file, self.db_metal_file)
            self.xyz.prepareInput(self.inputpath + '/input.xyz')
            self.xyz = None
            setup = Setup(self.inputpath + '/' + self.inputFile, charge=charge, multi=multiplicity, memory=memory, opt=opt,
                          overwrite=overwrite, resp_engine=self.resp_engine, qm_backend=self.qm_backend)
            if customOrcaInput and self.qm_backend == 'orca':
                setup.orca_inp = customOrcaInput
            setup.Method(method, basis, dsp, cpcmname, cpu, self.epsilon, self.refrac)
            self.status = setup.run()
            if self.status == 0:
                error('Setup')
                return 0

            qm_root = Path(self.inputpath, 'orca_calculations')
            if self.qm_standalone:
                (qm_root / 'qm-only').touch()
            if self.pyscf_settings is not None:
                (qm_root / 'pyscf-job.json').write_text(json.dumps(self.pyscf_settings, indent=2) + '\n')

        if cpcmname == 'custom':
            for name in ('SLV.mol2', 'SLV.frcmod'):
                shutil.copyfile(self.solvent_dir / name, Path(self.MCPB) / name)
        else:
            solvent = Solvent()
            solvname = solvent.solventDict[cpcmname]
            if cpcmname != 'Water':
                shutil.copyfile(self.solventPath + '/{}.frcmod'.format(solvname),
                                self.MCPB + '/{}.frcmod'.format(solvname))
                shutil.copyfile(self.solventPath + '{}.mol2'.format(solvname),
                                self.MCPB + '/{}.mol2'.format(solvname))

        if self.counterIon == 'custom':
            shutil.copyfile(str(Path(self.ionParamPath).parent) + '/CTI_param/CTI.frcmod',
                            self.MCPB + '/CTI.frcmod')
            shutil.copyfile(str(Path(self.ionParamPath).parent) + '/CTI_param/CTI.mol2',
                            self.MCPB + '/CTI.mol2')
        elif self.counterIon == '':
            pass

        else:
            cIon = Counterion()
            ions = ionlib()
            if self.counterIon in list(ions.ionsinAmber.keys()):
                ionname = ions.ionsinAmber[self.counterIon]
            else:
                ionname = cIon.counterionDict[self.counterIon]
                shutil.copyfile(self.ionPath + '/{}.frcmod'.format(ionname),
                                self.MCPB + '/{}.frcmod'.format(ionname))
                shutil.copyfile(self.ionPath + '{}.mol2'.format(ionname),
                                self.MCPB + '/{}.mol2'.format(ionname))

        f = open(self.inputpath + '/simulation/solvent', 'w')
        f.write(cpcmname)
        f.close()

        print(f'Setup complete. QM backend: {self.qm_backend}')
        if self.pyscf_settings is not None:
            epsilon = self.pyscf_settings.get('epsilon')
            print('PySCF gas phase' if epsilon is None else f'PySCF C-PCM dielectric: {epsilon}')

        self.map = self.mapper()

        self.restarter = RestartFile(self.inputpath)

        return 1

    @restore_directory
    def qm_only(self, **options):
        """Run geometry, a Cartesian Hessian and RESP without any topology tools."""
        self.qm_standalone = True
        self.checkRestart()
        if not self.setup(prepare_ions=False, **options):
            return 0
        if not self.run_qm(opt=options.get('opt', True), freq=True):
            return 0
        folder = Path(self.inputpath, 'orca_calculations/freq')
        self._runRESP(str(folder), 'orca_freq', options.get('cpu', 12))
        print(f'QM results in {folder}')
        return 1

    def run_qm(self, opt=True, freq=None):
        """Dispatch the selected backend and verify a completed PySCF stage before reuse."""
        if self.regional_charges is not None:
            if self.restart < 2:
                # The MM framework stays fixed. No full-system wavefunction is produced.
                source = Path(self.inputpath, 'input.xyz')
                shutil.copyfile(source, Path(self.inputpath, 'orca_calculations/opt/orca_opt.xyz'))
                shutil.copyfile(source, Path(self.MCPB, 'input.xyz'))
                self.restarter.write('orca')
            return 1
        if self.qm_backend == 'orca':
            return 1 if self.restart >= 2 else self.orca(opt=opt, freq=freq)
        from .interfaces.pyscf_jobs import run_pyscf, verify_pyscf
        do_freq = self.hasMetal if freq is None else freq
        verify = self.restart >= 2
        if not verify:
            self.restarter.write('setup')
        execute = verify_pyscf if verify else run_pyscf
        result = execute(self.inputpath, self.pyscf_settings, opt=opt, freq=do_freq,
                         hydrogens_only=self.qm_hydrogens_only, fit_charges=self.qm_fit_charges)
        if not verify:
            if not do_freq:
                shutil.copyfile(Path(self.inputpath, 'orca_calculations/opt/orca_opt.xyz'),
                                Path(self.MCPB, 'input.xyz'))
            self.restarter.write('orca')
        print(f"PySCF energy: {result['energy_hartree']:.12f} Ha")
        return 1

    def orca(self, opt: bool = True, freq: bool = None):
        """
        Run ORCA optimization and frequency calculations

        Parameters:
            :param opt bool: if set to False, a single point calculation will be performed
            :param freq bool: explicit FREQ override. None (default) → run FREQ iff hasMetal.
                              False → skip FREQ even when hasMetal (fragment-mode full structure).
                              True → always run FREQ.
        Class variables:
        """
        if self.qm_backend != 'orca':
            raise ValueError('This job uses PySCF. Call run_qm() to dispatch its QM backend.')
        try:
            self.restarter.write('setup')
        except AttributeError:
            return 0

        do_freq = self.hasMetal if freq is None else freq

        calculation = Calculation(self.inputpath + '/orca_calculations')
        self.status = calculation.run(freq=do_freq, opt=opt, resume=self.restart == 1)
        if self.status == 0:
            error('ORCA Calculations')
            return 0
        if not do_freq:
            shutil.copyfile(self.inputpath + '/orca_calculations/opt/orca_opt.xyz', self.MCPB + '/input.xyz')

        print(Color.GREEN + 'ORCA Calculations complete, moving on to MCPB setup...' + Color.END)
        self.restarter.write('orca')
        return 1

    def antechamber(self):
        """
        Run antechamber for each generated fragment

        Parameters:

        Class variables:
        """
        from .misc.regional_jobs import (archive_artifacts, executable_key, file_digest,
                                         restore_artifacts, store_artifacts)

        self.restarter.write('orca')
        shutil.copyfile(self.inputpath + '/orca_calculations/opt/orca_opt.xyz', self.inputpath + '/MCPB_setup/input.xyz')
        self.xyz = XYZ(self.db_file, self.db_metal_file)
        self.xyz.prepareMCPB(self.inputpath + '/MCPB_setup/input.xyz')
        pdbs = self.xyz.filenames

        print('The following pdb files were created: \n {}\n'.format(' '.join(pdbs)))
        if self.headless is not None:
            write_charges(self.MCPB, pdbs, self.headless.get('fragment_charges', {}), self.charge)
        else:
            from tkinter import Tk
            from .misc.ui import GUI
            window = Tk()
            window.title('Fragment charge assignment')
            GUI(window, self.MCPB, pdbs)
            window.mainloop()
            window.destroy()

        # create mol2 files and run antechamber
        custom = (self.headless or {}).get('atom_parameters', {})
        self.xyz.writeMol2Files(custom)
        marker = Path(self.MCPB, 'atom_parameters.json')
        if custom or marker.exists():
            marker.write_text(json.dumps(custom, sort_keys=True, allow_nan=False))
        self.xyz.writeConnections(self.MCPB)
        charges = dict(self.xyz.molNotCreated)
        ligands = self.xyz.ligands
        cache = (self.headless or {}).get('cache')
        if cache:
            cache = Path(cache).resolve()
            tools = executable_key(['antechamber', 'sqm', 'parmchk2'])
        self.amber = amberInterface(self.MCPB)
        print('Generating frcmod files for ligands:\n')
        for filename in ligands:
            pdb, name = filename
            if name in custom:
                # The user supplied both files. Never overwrite with parmchk2
                # or restore generated parameters from a previous run.
                continue
            if cache:
                # Single-atom ligands already have a generated, charged MOL2.
                source = pdb if name in charges else name + '.mol2'
                outputs = [name + '.frcmod']
                if name in charges:
                    outputs.append(name + '.mol2')
                key = dict(stage='amber-ligand', tools=tools, amberhome=os.getenv('AMBERHOME'),
                           source=file_digest(Path(self.MCPB) / source), charge=charges.get(name))
                if restore_artifacts(cache, self.MCPB, outputs, key):
                    print(f'Restored AMBER ligand {name} from cache')
                    self.status = 1
                    continue
                archive_artifacts(self.MCPB, outputs)
            if name in charges:
                self.status = self.amber.antechamber(name, charges[name])
                if self.status == 0:
                    error('antechamber for {}'.format(filename))
                    return 0
            self.status = self.amber.runParmchk2(filename)
            if self.status == 0:
                error('parmchk2 for {}'.format(filename))
                return 0
            if cache:
                store_artifacts(cache, self.MCPB, outputs, key)
        self.hasMetal = self.xyz.hasMetal

        if self.hasMetal:  # if metal is detected, proceed with MCPB.py
            metals = self.xyz.metals
            self.xyz.writeMetalConnections(self.MCPB)  # write out metal connections file
            # Pass all metal names to support multi-metal complexes
            metal_names = [m[1] for m in metals]
            self.amber.inputFileGenerator(metal_names, [lig[1] for lig in ligands])
            self.restarter.write('frcmod')
            return 1

        else:  # RESP assembles disconnected solutes after this checkpoint
            if not ligands:
                raise ValueError('No ligand found for AMBER parametrization')
            if len(ligands) == 1:
                for ext in ('.mol2', '.frcmod'):
                    shutil.copyfile(self.MCPB + '/' + ligands[0][1] + ext, self.MCPB + '/LIG' + ext)
            self.amber.tleapNoMetalSolv(self.MCPB)
            self.restarter.write('frcmod')
            return 1

    def _runRESP(self, directory, orcaname, cores):
        if self.regional_charges is not None:
            rows = self.regional_charges.read_text().splitlines()
            ordered = [rows[self.map.mapAtom(i + 1) - 1] for i in range(len(rows))]
            Path(directory, orcaname + '.molden.chg').write_text('\n'.join(ordered) + '\n')
        elif self.qm_backend == 'pyscf':
            # The PySCF solver fits the converged density before releasing it.
            if not Path(directory, orcaname + '.molden.chg').is_file():
                raise ValueError('Missing PySCF RESP charges. Check the calculation log.')
        elif self.resp_engine == 'internal':
            from .interfaces.resp import fit_orca_resp
            fit_orca_resp(directory, orcaname, self.charge)
        elif not MultiWfnInterface(directory, orcaname=orcaname).run(cores):
            raise RuntimeError(f'Multiwfn RESP calculation failed for {orcaname}')
        folder = Path(directory)
        geometry = folder / ('input.xyz' if orcaname == 'orca_freq' else 'orca_opt.xyz')
        expected = [line.split()[0].upper() for line in geometry.read_text().splitlines()[2:] if line.strip()]
        charges = (folder / (orcaname + '.molden.chg')).read_text().splitlines()
        records = [line.split() for line in charges if line.strip()]
        if not records or any(len(row) < 5 for row in records) or [r[0].upper() for r in records] != expected:
            raise ValueError('RESP atom order does not match the QM geometry')
        values = [float(row[-1]) for row in records]
        if not np.isfinite(values).all() or abs(sum(values) - self.charge) > 0.01:
            raise ValueError('RESP charges do not match the requested molecular charge')
        return 1

    def multiwfn(self, cores: int) -> int:
        """Fit charges using the selected engine, retaining the legacy restart key."""
        self.restarter.write('frcmod')
        print(f'Running RESP with {self.resp_engine}...')
        if self.xyz is None:
            self.xyz = XYZ(self.db_file, self.db_metal_file)
            self.xyz.hasMetal = self.hasMetal
            self.xyz.readFilenames(self.MCPB)
        if not self.hasMetal:
            residues = []
            for elem in self.xyz.filenames:
                residues.append(elem.replace('.pdb','').replace('\n',''))

            self.status = self._runRESP(self.inputpath + '/orca_calculations/opt/', 'orca_opt', cores)
            self.xyz.hasMetal = False
            self.xyz.readRESP(self.inputpath + '/orca_calculations/')
            self.xyz.orderRESP(self.MCPB)
            chargeChanger = ChargeChanger()

            if len(residues) > 1:
                for residue in residues:
                    chargeChanger.change(self.MCPB + '/{}.mol2'.format(residue),
                                         self.MCPB + '/{}x.mol2'.format(residue), residue, self.xyz.charges)
                mol2parser = mol2Parser(self.MCPB,['{}x'.format(x) for x in residues])
                mol2parser.writeCombinedMol2()
                frcmodparser = frcmodParser(self.MCPB, residues)
                frcmodparser.writeCombinedFrcmod()
            else:
                chargeChanger.change(self.MCPB + '/' + residues[0] + '.mol2',
                                     self.MCPB + '/LIG.mol2', residues[0], self.xyz.charges)
        else:
            # A previous frequency calculation may still be on disk.
            # Fragment mode must use the full system's OPT wavefunction.
            freq_dir = self.inputpath + '/orca_calculations/freq/'
            if not self.fragment_full:
                self.status = self._runRESP(freq_dir, 'orca_freq', cores)
            else:
                self.status = self._runRESP(self.inputpath + '/orca_calculations/opt/', 'orca_opt', cores)
        self.restarter.write('multiwfn')
        return 1

    def _mapped_regions(self):
        """Map each site's ORCA row to the reordered full model. Caps have no index."""
        for folder, indices in self.regional_models:
            yield folder, [self.map.mapReference(i + 1) - 1 if i is not None else None
                           for i in indices]

    def MCPB_script(self):
        """Populate the metal terms from a full Hessian or mapped site fits."""
        if self.MCPB_setup_step(use_qm=not self.regional_models) == 0:
            return 0
        if self.regional_models:
            from .misc.frcmod_merge import merge_regions_frcmod
            sites = [(folder / 'MCPB_setup', ids) for folder, ids in self._mapped_regions()]
            merge_regions_frcmod(sites, Path(self.MCPB))
        return self.MCPB_finalize()

    def MCPB_setup_step(self, use_qm: bool = True):
        """
        Run MCPB.py steps 1 + 2 (or 1 + 2b for fragment mode).

        Parameters:
            :param use_qm bool: True → step 2 (Seminario, needs ORCA freq Hessian
                                via Faker conversion). False → step 2b (blank
                                placeholder frcmod, no QM input needed).

        Returns 1 on success, 0 on failure.
        """
        if not self.hasMetal:
            self.restarter.write('mcpb')
            return 1

        self.restarter.write('multiwfn')

        if use_qm:
            amberInterface.checkQMOrder(self.MCPB)
            print(Color.GREEN + 'Converting the QM Hessian to MCPB.py compatible input...\n' + Color.END)
            faker = Faker(self.inputpath + '/orca_calculations/freq/')
            faker.fakecrds()
            faker.fakeforce()
            shutil.copyfile(self.inputpath + '/orca_calculations/freq/fakechk.fchk',
                            self.inputpath + '/MCPB_setup/LIG_small_opt.fchk')
            shutil.copyfile(self.inputpath + '/orca_calculations/freq/fakelog.log',
                            self.inputpath + '/MCPB_setup/LIG_small_fc.log')

        print(Color.GREEN + 'Proceeding with MCPB steps...\n' + Color.END)

        if self.amber is None:
            self.amber = amberInterface(self.MCPB)

        self.status = self.amber.runMCPB('1')
        if self.status == 0:
            error('MCPB step 1')
            return 0

        if not self.amber.checkMCPBBonds(self.MCPB):
            self.status = self.amber.runMCPB('1')
            if self.status == 0:
                error('MCPB step 1')
                return 0

            if not self.amber.checkMCPBBonds(self.MCPB):
                raise ValueError('MCPB did not generate all required metal bonds')

        step = '2' if use_qm else '2b'
        self.status = self.amber.runMCPB(step)
        if self.status == 0:
            error('MCPB step {}'.format(step))
            return 0

        return 1

    def MCPB_finalize(self):
        """
        Run MCPB.py step 4 (final topology + LIG_tleap.in generation) plus
        the ParameterChecker pass. Called after MCPB_setup_step (and, in
        fragment mode, after the frcmod_merge step).
        """
        if not self.hasMetal:
            return 1

        if self.amber is None:
            self.amber = amberInterface(self.MCPB)

        if self.xyz is None:
            self.xyz = XYZ(self.db_file, self.db_metal_file)
            self.xyz.path = self.inputpath + '/MCPB_setup/'
            self.xyz.hasMetal = self.hasMetal
        if self.xyz.path is None:
            self.xyz.path = self.inputpath + '/MCPB_setup/'
            self.xyz.hasMetal = self.hasMetal
        self.xyz.createFinalMol2(self.inputpath, resp_stage='opt' if self.fragment_full else 'freq')

        self.status = self.amber.runMCPB('4')
        if self.status == 0:
            error('MCPB step 4')
            return 0

        self.parameterChecker = ParameterChecker(self.MCPB)
        self.parameterChecker.run()

        self.restarter.write('mcpb')
        return 1

    def tleap(self, solvent: str, boxsize: int = 10) -> int:
        """
        Run tleap

        Parameters:
            :param string solvent: solvent for your box.

        Class variables:
        """
        self.restarter.write('mcpb')
        self.boxsize = boxsize

        os.chdir(self.MCPB)
        print('Solvent of choice is: {}'.format(solvent))
        if solvent not in self.solventsImplemented:
            print(Color.RED + 'Selected solvent is not yet implemented\n' + Color.END)
            return 0

        if self.amber is None:
            self.amber = amberInterface(self.MCPB)

        if self.hasMetal:
            solutename = 'mol'
        else:
            solutename = 'LIG'
        solv = Solvent()
        leap = self.MCPB + '/LIG_tleap.in'
        if not solv.applyItem(solvent, leap, leap, self.MCPB, solutename):
            return 0
        if self.counterIon:
            if not Counterion().applyItem(self.counterIon, leap, leap, self.MCPB,
                                          solutename, self.counterion_count):
                return 0
        self.amber.tleapChecker(self.MCPB)
        # MCPB may use a different starting padding than the metal-free template.
        # Apply the requested padding once, including on a tleap restart.
        box_line = next((line for line in Path(leap).read_text().splitlines()
                         if line.strip().lower().startswith('solvatebox ')), None)
        if not box_line:
            raise ValueError('Missing solvatebox in LIG_tleap.in')
        self.amber.changeBoxSize(leap, self.boxsize - float(box_line.split()[3]))
        self.status = self.amber.runTleap()

        if self.status == 0:
            error('Tleap')
            return 0

        self.restarter.write('tleap')

        print('Checking topology files for inconsistencies...')
        self.checkTop()
        print('Done!\n')

        print('Parametrization complete!\n')
        print('Solvent of choice is: {}\n'.format(solvent))
        return 1

    def checkTop(self):
        parmed = Parmed(self.MCPB)
        parmed.checkTop('LIG_solv')
        parmed.checkTop('LIG_dry')

    def equilibration(self, cpu: int = 12, engine = 'amber', cart: str = None, cartstr: int = 100):
        """
        Run system equilibration

        Parameters:
            :param int cpu = number of cpus to be used for the equilibration
            :param string engine = MD engine to be used for equilibration
            :param str cart: labels of cartesian restraints
            :param int cartstr: strength of cartesian restrains

        Class variables:
        """
        self.engine = engine
        self.restarter.write('tleap')

        print(Color.GREEN + 'Setting up system equilibration...\n' + Color.END)
        print('Writing input files in the equilibration folder...\n')


        if self.xyz is None:
            self.xyz = XYZ(self.db_file, self.db_metal_file)
            self.xyz.readFilenames(self.MCPB)
        self.checkTop()
        shutil.copyfile(self.MCPB + '/LIG_solv.inpcrd', self.inputpath + '/equilibration/00.rst7')
        shutil.copyfile(self.MCPB + '/LIG_solv.inpcrd', self.inputpath + '/equilibration/LIG_solv.inpcrd')
        shutil.copyfile(self.MCPB + '/LIG_solv.prmtop', self.inputpath + '/equilibration/LIG_solv.prmtop')

        restrain = None
        if not self.bondsRT:
            if os.path.exists(self.inputpath + '/restraints'):
                with open(self.inputpath + '/restraints', 'r') as f:
                    for line in f:
                        if line.startswith('{'):
                            self._addRestraint(json.loads(line), mapped=True)
                        elif line.strip():
                            # Legacy three-column format, with implicit zero width.
                            atoms, offset, force = line.strip().rsplit('-', 2)
                            self._addRestraint(dict(atoms=list(map(int, atoms.split('-'))),
                                                    offset=float(offset), force=float(force)), mapped=True)

        if self.bondsRT != []:
            restrain = self.setupRestraint()

        if cart is not None:
            print('Restraining ids {} to cartesian coordinates with the strength of {}'.format(cart,cartstr))
            if cart == 'all':
                cart = '1-{}'.format(len(self.xyz.filenames))
        self.MDEngine = MDEngine(self.MCPB, engine = self.engine)
        print('Done!\n')
        print(Color.GREEN + 'Starting equilibration...' + Color.END)
        self.status = self.MDEngine.run(self.inputpath, cpus = cpu, restrain=restrain, cart = cart, cartstr = cartstr)


        if self.status == 0:
            error('Equilibration')
            print('If error stems from grid changes, you can modify the input file for the offending step and restart '
                  'the equilibration with the provided restart script in\n {}\n'.format(self.inputpath + '/equilibration'))
            return 0
        self.restarter.write('equilibration')
        return 1

    def setupRestraint(self):
        '''
        Create the restraint files needed for a simulation with amber #TODO modify to work with GROMACS
        :return: restraint string to be added to simulation
        '''

        restrain = '\n&wt TYPE=\'END\' /\nDISANG=disang.r\n'

        print('Generating restraints file\n')
        restraintTemplate = '''parm LIG_dry.prmtop
        reference LIG_dry.pdb
        rst {} reference offset {} rk2 {} rk3 {} out disang.{} width {}
        run
        quit'''
        restraintFile = []
        cpptraj = CPPtraj()
        counter = 0

        for restraint in self.bondsRT:
            atoms = ''

            for unit in restraint:
                atoms = atoms + '@{} '.format(unit)
            with open(self.MCPB + '/restraint.in', 'w') as f:
                f.write(restraintTemplate.format(atoms, self.strenghtRT[counter],self.forceConstants[counter],self.forceConstants[counter],counter, self.restraintWidth[counter]))
            os.chdir(self.MCPB)
            cpptraj.run('restraint')
            with open(self.MCPB + '/disang.{}'.format(counter), 'r') as f:
                for line in f:
                    restraintFile.append(line)
            counter += 1

        with open(self.MCPB + '/disang.r', 'w') as f:
            for line in restraintFile:
                f.write(line)
        shutil.copyfile(self.MCPB + '/disang.r', self.inputpath + '/equilibration/disang.r')
        shutil.copyfile(self.MCPB + '/disang.r', self.inputpath + '/simulation/disang.r')
        return restrain

    def prepareSimulation(self, solvent: str, engine: str = 'amber', cart: str = None, cartstr: int = 100 ):
        """
        Function to copy scripts and inputs needed for running and analysing the simulation

        Parameters:
            :param string solvent = 3 letter keyword for the solvent used for the simulation
            :param string cart: id of the residues/atoms that should be restrained
            :param int cartstr: strength of the cartesian restraints in kcal/mol


        """
        self.restarter.write('equilibration')
        print('Preparing simulation...\n')

        sourceloc = os.path.split(__file__)[0]
        try:
            # PyConSolv / scripts_and_inputs
            shutil.copyfile(self.MCPB + '/LIG_dry.prmtop', self.inputpath + '/simulation/LIG_dry.prmtop')
            shutil.copyfile(self.MCPB + '/LIG_solv.prmtop', self.inputpath + '/simulation/LIG_solv.prmtop')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/align_dry.in', self.inputpath + '/simulation/align_dry.in')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/dry_sim.in', self.inputpath + '/simulation/dry_sim.in')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/align.in', self.inputpath + '/simulation/align.in')
            # shutil.copyfile(sourceloc + '/scripts_and_inputs/cluster_kmeans.in', self.inputpath + '/simulation/cluster_kmeans.in')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/dry.vmd', self.inputpath + '/simulation/dry.vmd')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/solv.vmd', self.inputpath + '/simulation/solv.vmd')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/dry_aligned.vmd', self.inputpath + '/simulation/dry_aligned.vmd')
            # shutil.copyfile(sourceloc + '/scripts_and_inputs/strip.sh', self.inputpath + '/simulation/strip.sh')
        except OSError as exc:
            print(f'Failed to copy files into simulation folder: {exc}')
            return 0

        if engine == 'gromacs':
            if self.MDEngine == None:
                self.MDEngine = self.MDEngine = MDEngine(self.MCPB, engine = engine)
                self.MDEngine.MD.checkpath()

            executable = self.MDEngine.MD.executable

            shutil.copyfile(self.MCPB + '/LIG_dry.top', self.inputpath + '/simulation/LIG_dry.top')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/simulation_gro.mdp', self.inputpath + '/simulation/simulation_gro.mdp')
            shutil.copyfile(self.inputpath + '/equilibration/LIG_solv.top', self.inputpath + '/simulation/LIG_solv.top')
            shutil.copyfile(self.inputpath + '/equilibration/index.ndx', self.inputpath + '/simulation/index.ndx')
            shutil.copyfile(self.inputpath + '/equilibration/npt.gro', self.inputpath + '/simulation/npt.gro')
            shutil.copyfile(self.inputpath + '/equilibration/npt.cpt', self.inputpath + '/simulation/npt.cpt')

            f = open(self.inputpath + '/simulation/run_simulation_gro.sh', 'w')
            f.write('{} grompp -f simulation_gro.mdp -n index.ndx -c npt.gro -t npt.cpt -p LIG_solv.top -o sim-01.tpr\n'.format(executable))
            f.write('{} mdrun -deffnm sim-01 -nb gpu\n'.format(executable))
            f.close()

        else:
            shutil.copyfile(self.inputpath + '/equilibration/21.rst7', self.inputpath + '/simulation/eq.rst7')
            shutil.copyfile(sourceloc + '/scripts_and_inputs/run_simulation.sh', self.inputpath + '/simulation/run-simulation.sh')
            if self.bondsRT != []:
                shutil.copyfile(sourceloc + '/scripts_and_inputs/simulation_restraint.in',
                                self.inputpath + '/simulation/simulation.in')
            elif cart is not None:
                if self.xyz is None:
                    self.xyz = XYZ(self.db_file, self.db_metal_file)
                    self.xyz.readFilenames(self.MCPB)
                if cart == 'all':
                    cart = '1-{}'.format(len(self.xyz.filenames))
                shutil.copyfile(sourceloc + '/scripts_and_inputs/simulation_cart.in',
                                self.inputpath + '/simulation/simulation.in')
                tmp = []
                with open(self.inputpath + '/simulation/simulation.in', 'r') as f:
                    ln = '   restraint_wt = {}, restraintmask = "!@H=&:{}",\n'.format(cartstr, cart)
                    for line in f:
                        if 'here' in line:
                            tmp.append(ln)
                        else:
                            tmp.append(line)
                with open(self.inputpath + '/simulation/simulation.in', 'w') as f:
                    for line in tmp:
                        f.write(line)
            else:
                shutil.copyfile(sourceloc + '/scripts_and_inputs/simulation.in', self.inputpath + '/simulation/simulation.in')

        solv = Solvent()
        if solvent in self.watermodels:
            solvent = 'Water'
        solvID = solv.solventDict[solvent]
        self.modifyDryScript(self.inputpath + '/simulation/dry_sim.in', solvID)
        self.modifyDryScript(self.inputpath + '/simulation/solv.vmd', solvID)
        self.restarter.write('DONE')
        print('Simulation setup complete, please execute the run_simulation.sh script in:\n {}\n to '
              'begin a 100ns cmd production run.\n'.format(self.inputpath + '/simulation'))
        print('A quick analysis of the simulation run can be performed using the \"pyconsolv sim-01 -a\" command, in your simulation folder\n\n')

        print(Color.GREEN + 'My job here is done!' + Color.END)
        return 1

    def modifyDryScript(self, path, solvent):
        """
                Modify the dry script to account for the correct solvent.

                Parameters:
                    :param str path: location of dry_sim.in cpptraj script
                    :param str solvent: new solvent label
        """
        f = open(path, 'r')
        tmp = []
        for line in f:
            if 'SLV' in line:
                line = line.replace('SLV', solvent)
            tmp.append(line)
        f.close()

        f = open(path, 'w')
        for line in tmp:
            f.write(line)
        f.close()

    def metalCheck(self):
        """
        Function to check whether a metal is present in the input structure

        """
        xyz = XYZ(self.db_file, self.db_metal_file)
        xyz.readXYZ(self.path)
        self.hasMetal = any(xyz.isMetal(atom) for atom in xyz.atoms)

    def _addRestraint(self, entry, mapped=False):
        if not isinstance(entry, dict):
            raise ValueError('Each restraint must be a JSON object')
        atoms = entry.get('atoms')
        if (not isinstance(atoms, list) or not 2 <= len(atoms) <= 4 or
                any(type(i) is not int or i not in self.map.map for i in atoms)
                or len(set(atoms)) != len(atoms)):
            raise ValueError('Restraints require 2 to 4 distinct one-based atom IDs')
        if not mapped:
            atoms = [self.map.mapReference(i) for i in atoms]
        offset = float(entry.get('offset', 0))
        force = float(entry.get('force', 30))
        width = float(entry.get('width', 0))
        if not np.isfinite([offset, force, width]).all() or force < 0 or width < 0:
            raise ValueError('Invalid restraint offset, force or width')
        self.bondsRT.append(list(map(str, atoms)))
        self.strenghtRT.append(offset)
        self.forceConstants.append(force)
        self.restraintWidth.append(width)

    def checkRT(self):
        """Map original one-based atom IDs and save all values, including negative offsets."""
        self.bondsRT, self.strenghtRT, self.forceConstants, self.restraintWidth = [], [], [], []
        if self.headless is not None:
            entries = self.headless.get('restraints')
            if not isinstance(entries, list) or not entries:
                raise ValueError('Headless restraints require a nonempty restraints list')
            for entry in entries:
                self._addRestraint(entry)
        else:
            while True:
                answer = input('Restrained atom IDs, e.g. 1-2 or 1-2-3, or n to finish: ')
                if answer.lower() == 'n':
                    break
                try:
                    self._addRestraint(dict(atoms=list(map(int, answer.split('-'))),
                                            offset=input('Reference offset [0]: ') or 0,
                                            force=input('Force constant [30]: ') or 30,
                                            width=input('Width [0]: ') or 0))
                except ValueError as exc:
                    print(exc)
        with open(self.inputpath + '/restraints', 'w') as stream:
            for atoms, offset, force, width in zip(self.bondsRT, self.strenghtRT,
                                                    self.forceConstants, self.restraintWidth):
                entry = dict(atoms=list(map(int, atoms)), offset=offset, force=force, width=width)
                stream.write(json.dumps(entry) + '\n')

    def mapper(self) -> XYZMapper:
        '''
        Map optimized XYZ file back to the original XYZ file
        :return: XYZMapper object to help remap the MCPB.py optimized structure back to original input XYZ file atom ordering
        '''
        Mapper = XYZMapper(self.inputpath + '/input.xyz.original')
        Mapper.mapXYZ(self.inputpath + '/input.xyz')
        return Mapper




    def runCharmmFromFragment(self, fragment_hess_file: str,
                              fragment_xyz_file: str, *args, full_indices=None, **kwargs):
        """Use a capped fragment Hessian and full-system geometry and charges."""
        if full_indices is None:
            raise ValueError('CHARMM fragment parametrization requires an atom mapping')
        return self.runCharmm(*args, **kwargs,
                              _fragment=(fragment_hess_file, fragment_xyz_file, full_indices))

    @restore_directory
    def runCharmm(self, charge: int = 0, method: str = 'PBE0', basis: str = 'def2-SVP',
                  dsp: str = None, cpu: int = 12, memory: int = 2000,
                  solvent: str = 'Water', multiplicity: int = 1, opt: bool = True,
                  box: int = 20, ion_concentration: float = 0.15,
                  charge_method: str = 'resp', _fragment=None):
        """Generate CHARMM36 solute and solvated PSF/PDB files and parameters."""
        self.startInfo()
        if solvent.lower() != 'water':
            raise ValueError('CHARMM setup currently supports --solvent Water (TIP3P)')
        if self.qm_backend == 'pyscf' and charge_method != 'resp':
            raise ValueError('Water-interaction charges require ORCA')
        if charge_method not in ('resp', 'water-interaction'):
            raise ValueError('Unknown CHARMM charge method')
        charmm = CharmmInterface(os.path.join(self.inputpath, 'charmm_setup'))
        if self.headless and self.headless.get('cache'):
            charmm.cgenff.cache = self.headless['cache']
        if not charmm.checkDependencies():
            return 0
        self.checkRestart()
        if not self.setup(charge=charge, method=method, basis=basis, dsp=dsp, cpcm='Water',
                          cpu=cpu, memory=memory, multiplicity=multiplicity, opt=opt,
                          prepare_ions=False):
            return 0
        use_freq = bool(self.hasMetal) and _fragment is None and not self.regional_models
        if not self.run_qm(opt=opt, freq=use_freq):
            return 0

        root = Path(self.inputpath, 'orca_calculations')
        opt_xyz = root / 'opt' / 'orca_opt.xyz'
        self.xyz = XYZ(self.db_file, self.db_metal_file)
        self.xyz.readXYZ(opt_xyz)
        self.xyz.calculateDistanceMatrix()
        self.xyz.generateAdjacencyMatrix()
        self.xyz.generateLinkList()
        ligand_pdb = os.path.join(charmm.path, 'LIG.pdb')
        xyzToCharmmPDB(opt_xyz, ligand_pdb)
        rtf, types, bonds, metals = charmm.assembleSolute(
            self.xyz, ligand_pdb, self._charmmMetalBondsAsIndices(), charge)
        if self.regional_models:
            sites = []
            for folder, ids in self._mapped_regions():
                qm = folder / 'orca_calculations'
                geom = XYZ(self.db_file, self.db_metal_file)
                geom.readXYZ(qm / 'opt/orca_opt.xyz')
                sites.append((qm / 'freq/orca_freq.hess', geom, ids))
            charmm.fitMetalRegions(self.xyz, types, bonds, metals, sites)
        elif metals:
            hess = root / 'freq' / 'orca_freq.hess'
            fragment = None
            if _fragment is not None:
                hess, frag_xyz, indices = _fragment
                geom = XYZ(self.db_file, self.db_metal_file)
                geom.readXYZ(frag_xyz)
                mapped = [self.map.mapReference(i+1)-1 if i is not None else None
                          for i in indices]
                fragment = geom, mapped
            charmm.fitMetalCenters(self.xyz, hess, types, bonds, metals, fragment)

        if charge_method == 'water-interaction':
            self._charmmApplyWaterInteractionCharges(
                charmm, rtf, bonds, charge, cpu, memory, multiplicity)
        else:
            self._charmmApplyRESP(charmm, rtf, cpu, charge, use_freq)
        charmm.mergeParameters(out_base='system')
        charmm.buildPSF(ligand_pdb)
        psf, pdb = charmm.solvate(padding=float(box), solvent_name='water',
                                  concentration=ion_concentration)
        if not psf:
            error('Packmol solvate')
            return 0
        print(Color.GREEN + f'CHARMM parametrization complete in {charmm.path}' + Color.END)
        self.status = 1
        return 1

    def _charmmApplyRESP(self, charmm, lig_rtf_path, cpu, target_charge, use_freq):
        """Apply every full-system charge, including distinct metal centers."""
        step = 'freq' if use_freq else 'opt'
        directory = Path(self.inputpath, 'orca_calculations', step)
        stem = 'orca_' + step
        self._runRESP(str(directory), stem, cpu)
        with (directory / (stem + '.molden.chg')).open() as f:
            records = [line.split() for line in f if line.strip()]
        if any(len(row) < 5 for row in records) or (
                [row[0].upper() for row in records] != [el.upper() for el in self.xyz.atoms]):
            raise ValueError('CHARMM RESP atom order does not match the optimized geometry')
        charges = [float(row[-1]) for row in records]
        if not np.isfinite(charges).all() or abs(sum(charges) - target_charge) > 0.01:
            raise ValueError('CHARMM RESP charges do not match the requested molecular charge')
        # assembleSolute emits a single RESI in full-system XYZ order.
        charmm.applyRESPCharges(lig_rtf_path, charges, target_total=float(target_charge))

    def _charmmApplyWaterInteractionCharges(self, charmm, lig_rtf_path, bonds,
                                            target_charge, cpu, memory, multiplicity):
        """Fit probe interactions with base and generated nonbonded parameters."""
        from .interfaces.water_interaction import WaterInteractionCharges
        from .misc.polar_sites import detectPolarSites, placeWaters
        from .misc.charge_fitter import fitCharges
        from .misc.charmm_formats import readRTFAtoms

        coords = np.asarray(self.xyz.coords, dtype=float)
        elements = list(self.xyz.atoms)
        rtf_atoms = readRTFAtoms(lig_rtf_path)
        atom_types = [a[1] for a in rtf_atoms]
        initial_q = np.array([a[2] for a in rtf_atoms])
        params = charmm.builder.loadParameters(charmm.base_files + charmm.rtf_files,
                                               charmm.prm_files)
        lj = [params.atom_types_str[t] for t in atom_types]
        ligand_lj = np.array([(atom.epsilon, atom.rmin) for atom in lj])
        metal_bonded = {b for _, b in self._charmmMetalBondsAsIndices()}
        sites = detectPolarSites(coords, elements, bonds, atom_types=atom_types)
        sites = [s for s in sites if s.heavy_idx not in metal_bonded]
        if not sites:
            raise ValueError('No suitable water probe sites. Select --charge-method resp')
        probes = placeWaters(sites, coords)
        wi_dir = os.path.join(self.inputpath, 'water_interaction')
        wic = WaterInteractionCharges(wi_dir, cpu=cpu, memory=memory)
        if not wic.checkpath():
            raise RuntimeError('ORCA not found for the water-interaction fit')
        results = wic.runBatch(probes, coords, elements, charge=int(target_charge),
                               multiplicity=multiplicity)
        if not results or len(results) != len(probes):
            raise RuntimeError('One or more water-interaction calculations failed')
        fit = fitCharges(qm_results=results, ligand_coords=coords, ligand_elements=elements,
                         initial_charges=initial_q, ligand_lj=ligand_lj,
                         total_charge=float(target_charge))
        if not fit.success:
            raise RuntimeError(f'Charge fit did not converge ({fit.message})')
        charmm.applyRESPCharges(lig_rtf_path, list(fit.charges),
                               target_total=float(target_charge))

    def _charmmMetalBondsAsIndices(self):
        """Return metal-ligand bonds as [(i, j), ...] 0-based index tuples."""
        out = []
        if not hasattr(self.xyz, 'metalBonds') or not self.xyz.metalBonds:
            return out
        for entry in self.xyz.metalBonds:
            parts = entry.split()
            out.append((int(parts[0]), int(parts[2])))
        return out

    @restore_directory
    def run(self, charge: int = 0, method: str = 'PBE0', basis: str = 'def2-SVP', dsp: str = None, cpu: int = 12,
            memory: int = 2000,
            solvent: str = 'Water', multiplicity: int = 1, engine: str = 'amber', opt: bool = True, box: int = 20, rst: bool = False,
            cart: str = None, cartstr: int = 100):
        """
        Run the conformer generation

        Parameters:
            :param str solvent: solvent to be used for MD simulation, check solvent list for available options
            :param int charge: charge of the complete system
            :param string method: ORCA 5 method line
            :param string basis: Basis set for ORCA calculations
            :param string dsp: Dispersion corrections
            :param int cpu: number of CPU cores to be used
            :param str solvent: solvent to be used
            :param int multiplicity: multiplicity of the system
            :param str engine: MD engine to be used for equilibration/simulation
            :param bool opt : if set to False, no geometry optimization will be performed
            :param int box : set box size for amber tleap
            :param bool rst : set if the simulation is of a transition state
            :param str cart : which coordinates should be restrained at a cartesian level
            :param int cartstr : strength of the cartesian coordinate restraints
            :param int memory: memory for ORCA calculations

        Class variables:
        """
        self.startInfo()
        print(Color.GREEN + 'Entering initial setup...\n\n' + Color.END)

        self.checkRestart()
        if self.restart == 9:
            print('This structure has already completed parametrization.')
            return 1
        if not self.setup(charge=charge, method=method, basis=basis, dsp=dsp, cpcm=solvent, cpu=cpu, memory=memory,
                          multiplicity=multiplicity, opt=opt):
            return 0
        if rst:
            self.checkRT()

        if not self.run_qm(opt=opt, freq=False if self.fragment_full else None):
            return 0

        if self.restart < 3:
            if self.antechamber() == 0:
                return 0
        if self.restart < 5:
            if self.multiwfn(cpu) == 0:
                return 0

        if self.restart < 6:
            if self.MCPB_script() == 0:
                return 0

        if self.restart < 7:
            if self.tleap(solvent, box) == 0:
                return 0

        if engine == 'openmm':
            return 1
        if self.restart < 8:
            if self.equilibration(cpu, engine, cart=cart, cartstr = cartstr) == 0:
                return 0

        if self.restart < 9:
            if self.prepareSimulation(solvent, engine, cart = cart, cartstr=cartstr) == 0:
                return 0
        return 1
