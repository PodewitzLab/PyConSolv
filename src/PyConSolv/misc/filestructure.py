import shutil
import os
from pathlib import Path

from ..utils.colorgen import Color


class Setup:
    def __init__(self, path: str, charge: int = 0, multi: int = 1, opt: bool = True, memory: int = 2000,
                 overwrite: bool = None, resp_engine: str = 'multiwfn', qm_backend='orca'):
        """
        Class for setting up all the necessary input files and folders for the generation of the parameters

        Parameters:
            - path = path to the input file in XMOL format
            - charge = charge of the structure, default is 0
            - multi = multiplicity, default is 1
            - opt = perform geometry optimization, default is true
            - memory = amount of memory for ORCA calculation, default is 2000

        Class variables:
            - self.db_file = path to database file which contains atom radius information
            - self.path = folder containing the input file given as an argument
            - self.inputfile = name of the input file
            - self.charge = system charge
            - self.multi = system multiplicity
            - self.orca_inp = ORCA calculation input file template
            - self.check = if there are other files in the folder, warning will be displayed and operations stopped
            - self.calculation_folder = folder where all orca calculations will be performed
            - self.frequency_folder = folder where orca frequency calculations will be performed
            - self.optimization_folder = folder where orca geometry optimization calculations will be performed
            - self.MCPB_folder = folder where MCPB setup calculations will be performed
            - self.equilibration_folder = folder where system equilibration will be performed
            - self.simulation_folder = folder where a CMD will be performed
            - self.opt = perform geometry optimization whent true
            - self.memory = amount of memory for ORCA calculation
        """
        self.db_file = os.path.split(__file__)[0] + '/db/atom-radius.txt'
        self.path, self.inputFile = os.path.split(os.path.abspath(path))
        self.charge = charge
        self.multi = multi
        self.check = 1
        self.calculation_folder = self.path + '/' + 'orca_calculations'
        self.equilibration_folder = self.path + '/' + 'equilibration'
        self.simulation_folder = self.path + '/' + 'simulation'
        self.frequency_folder = self.calculation_folder + '/' + 'freq'
        self.optimization_folder = self.calculation_folder + '/' + 'opt'
        self.MCPB_folder = self.path + '/' + 'MCPB_setup'
        self.opt = opt
        if not isinstance(memory, int) or memory <= 0:
            raise ValueError('ORCA memory must be a positive number of MB per core')
        self.memory = memory
        self.overwrite = overwrite
        self.resp_engine = resp_engine
        self.qm_backend = qm_backend
        self.output_dirs = [Path(folder) for folder in (
            self.calculation_folder, self.equilibration_folder, self.simulation_folder, self.MCPB_folder)]
        # ORCA input file template
        self.orca_inp = '''{}
{}
{}

%PAL NPROCS {} END
%maxcore {}

%scf
maxiter 350
end

* xyzfile {} {} input.xyz
'''

        self.default_template = self.orca_inp

    def createFolders(self):
        """
        Create folder structure for calculations

        Parameters:

        Class variables:

        """

        print('Creating folders...')
        os.mkdir(self.calculation_folder)
        os.mkdir(self.equilibration_folder)
        os.mkdir(self.simulation_folder)
        os.mkdir(self.frequency_folder)
        os.mkdir(self.optimization_folder)
        os.mkdir(self.MCPB_folder)

    def removeFolderContents(self):
        """Remove only managed calculation directories, never unrelated user files."""
        for directory in self.output_dirs:
            if directory.is_symlink() or (directory.exists() and not directory.is_dir()):
                raise FileExistsError(f'Refusing to overwrite {directory}')
        for directory in self.output_dirs:
            if directory.exists():
                shutil.rmtree(directory)

    def createFiles(self):
        shutil.copyfile(Path(self.path, self.inputFile), Path(self.optimization_folder, 'input.xyz'))
        if self.qm_backend == 'pyscf':
            return
        # A custom optimization template (e.g. H-only optimization of a capped
        # fragment) must not override the separate FREQ or simulation SP inputs.
        inputs = (
            (self.optimization_folder, 'orca_opt.inp', self.orca_inp, '! OPT' if self.opt else '! SP'),
            (self.frequency_folder, 'orca_freq.inp', self.default_template, '! FREQ'),
            (self.simulation_folder, 'orca_sp.inp', self.default_template, '! SP'),
        )
        for directory, name, template, keyword in inputs:
            content = template.format(self.method, keyword, self.solvent, self.cores,
                                      self.memory, self.charge, self.multi)
            if self.resp_engine == 'internal':
                content = '! KeepDens\n' + content
            Path(directory, name).write_text(content)

    def Method(self, method: str = 'PBE0', basis: str = 'def2-SVP', DSP: str = 'D4', CPCM: str = 'Water',
               CPU: int = 12, epsilon: str = None, refrac: str = None):
        """
        Create folder structure for calculations

        Parameters:
            :param epsilon: permittivity for custom solvent
            :param refrac: refraction index for custom solvent
            :param int CPU: number of CPU cores, default is 12
            :param string CPCM: implicit solvent for orca calculations, default is Water
            :param string DSP: dispersion corrections, default is D4
            :param string basis:  ORCA basis set, default is def2-SVP
            :param string method: chosen QM method in ORCA input file format e.g. BP86 or MP2, default is PBE0

        Class variables:
            - self.method = ORCA method
            - self.solvent = solvent to be used for calculations, default is water
            - self.cores = number of CPU cores
        """
        if not isinstance(CPU, int) or CPU <= 0:
            raise ValueError('ORCA CPU count must be a positive integer')
        if not DSP or DSP.lower() in ('n', 'none'):
            DSP = ''
        self.method = '! {} {} {} '.format(method, basis, DSP)
        self.method_settings = (method, basis, DSP or 'none')
        if CPCM == 'custom':
            self.solvent = '''
%CPCM       EPSILON      {}
            REFRAC       {}
END\n'''.format(epsilon, refrac)
        else:
            self.solvent = '! CPCM({})'.format(CPCM)
        self.cores = str(CPU)

    def run(self):
        if any(d.exists() or d.is_symlink() for d in self.output_dirs):
            self.check = 0
            if self.overwrite is False:
                raise FileExistsError(f'Previous calculation directories exist in {self.path}')
            if self.overwrite is None:
                print(Color.RED + 'Previous calculation directories found.' + Color.END)
                answer = ''
                while answer not in ('y', 'n'):
                    answer = input('Remove orca_calculations, equilibration, simulation and '
                                   'MCPB_setup and start over? [y/n] ').strip().lower()
                if answer == 'n':
                    return 0
            self.removeFolderContents()
        self.createFolders()
        self.createFiles()
        self.check = 1
        method, basis, dispersion = self.method_settings
        if self.qm_backend == 'pyscf':
            print(f'PySCF setup in {self.path}, {method}/{basis}, {self.cores} threads, '
                  f'{self.memory} MB per thread')
            return 1
        print(f'Initial setup complete in {self.path}\n'
              f'Method: {method}\nBasis: {basis}\nDispersion: {dispersion}\n'
              f'Solvent: {self.solvent}\nCPU Cores: {self.cores}\nMemory/Core: {self.memory} MB')
        return 1
