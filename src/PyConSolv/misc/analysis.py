import json
import math
import os
import shutil
import struct
import subprocess
import re
from pathlib import Path

from .clustering import Cluster
from .headless import ask
from .solvent import Solvent
from ..interfaces.calculate import Calculation, orca_executable, terminated_normally
from ..interfaces.cpptraj import CPPtraj
from ..utils.colorgen import Color


def _check_openmm_dcd(path, atoms, dry):
    """Check OpenMM's little-endian, all-atom DCD records before invoking CPPTRAJ."""
    with path.open('rb') as stream:
        header = stream.read(96)
        if len(header) != 96 or header[:8] != struct.pack('<i4s', 84, b'CORD'):
            raise ValueError(f'Invalid OpenMM DCD header in {path}')
        frames = struct.unpack_from('<i', header, 8)[0]
        box = struct.unpack_from('<i', header, 48)[0]
        title_bytes = struct.unpack_from('<i', header, 92)[0]
        if frames <= 0 or title_bytes < 4 or box != int(not dry):
            raise ValueError('DCD frame count or periodicity disagrees with OpenMM report')
        stream.seek(title_bytes, 1)
        if stream.read(16) != struct.pack('<4i', title_bytes, 4, atoms, 4):
            raise ValueError('DCD atom count disagrees with the simulation topology')
        # Three float32 coordinate arrays and, for periodic boxes, six
        # float64 cell values. Each record has two int32 length markers.
        frame_bytes = 3 * (4 * atoms + 8) + box * 56
        if path.stat().st_size != stream.tell() + frames * frame_bytes:
            raise ValueError(f'Incomplete or unsupported OpenMM DCD file: {path}')


class Analysis:
    def __init__(self, path: str, alignMask: str = '', memory: int = None, options=None):
        """
        Analyse trajectory created from the PyConSolv simulation

        Parameters:
            - path = path that contains the simulation output file

        Class variables:
            - self.pyconsolv = check if the simulation was created using pyconsolv
            - self.orcapath = path to call ORCA executable
            - self.path = root path for calculations
            - self.homefolder = current working directory when calculations are started
            - self.simname = base name for the simulation
            - self.alignMask = atom mask to align the simulation to
            - self.orcafile = name of the orca input file for the single point calculations
            - self.reps = list of the cluster representatives
            - self.status = status of the calculation. 0 means an error occurred and everything should be stopped
            - self.aligndryFile = input file for cpptraj to align a dried solvent using the provided atommask
            - self.dryfile = input file for cpptraj to dry a simulation
            - self.alignfile = input file for cpptraj to aling a simulation to the provided atommask with solvent
            - self.solvent = solvent used for the simulation
            - self.orcaqmmmfile = input file for orca qmmmm single point calculations
            - self.qmmm = flag for QM/MM calculation
        """
        if memory is not None and memory <= 0:
            raise ValueError('ORCA memory must be positive')
        self.memory = memory
        self.pyscf_settings = None
        self._rank_elements = None
        self.forcefield = 'amber'
        self.openmm_params = None
        self.options = options
        if options is not None:
            allowed = {'clusters', 'sieve', 'linkage', 'epsilon', 'minpoints', 'kdist', 'solvent',
                       'method', 'atoms', 'multiplicity', 'cpu', 'opt', 'iterations'}
            if set(options) - allowed:
                raise ValueError(f'Unknown analysis options: {sorted(set(options) - allowed)}')
        self.pyconsolv = None
        self.solvent = None
        self.cpptraj = CPPtraj()
        self.rank = []
        self.path = os.path.abspath(path)
        self.homefolder = '/'.join(self.path.split('/')[:-1])
        self.simname = self.path.split('/')[-1].split('.')[0]
        self.alignMask = alignMask
        self.reps = []
        self.orcafile = 'orca_sp.inp'
        os.chdir(self.homefolder)
        self.qmmm = False

        self.orcaqmmmfile = '''!QMMM {}
!L-OPT
%QMMM
        QMATOMS {} END
        ORCAFFFilename "LIG_solv.ORCAFF.prms"
END

%PAL NPROCS {} END
%geom
        maxIter 2000
end
%maxcore {}
%scf
maxiter 350
end

* xyzfile 0 1 input.xyz'''

        self.qmmmfile = '''parm {}
trajin {}
trajout rep.c{}_solv.pdb onlyframes {}
run
quit'''

        self.alignfile = '''parm {}
trajin {}
autoimage
align @{} first
trajout solv_aligned{}
run
quit'''
        self.dryfile = '''parm {}
trajin {}
strip :{}
autoimage
trajout dry{}
run
quit'''
        self.aligndryFile = '''parm {}
trajin {}
autoimage
align @{} first
trajout dry_aligned{}
run
quit'''

    def alignSolv(self):
        """
        Align solvated trajectory

        Parameters:

        Class variables:
        """
        self.cpptraj.run('align')

    def align(self):
        """
        Align dry trajectory

        Parameters:

        Class variables:
        """
        self.cpptraj.run('align_dry')

    def dry(self):
        """
        Remove solvent from trajectory

        Parameters:

        Class variables:
        """
        self.cpptraj.run('dry_sim')

    def Calculation(self, name: str, opt: bool = False):
        """
        Calculate the representative energy in a directory named for its PDB.

        Parameters:
            :param string name: name of the pdb file for which a calculation shall be performed
        Class variables:
        """
        dirname = name.replace('.pdb', '')
        folder = Path(dirname)
        folder.mkdir()
        atoms = self.convertToXYZ(dirname)
        shutil.copyfile(dirname + '.xyz', folder / 'input.xyz')
        if self.pyscf_settings is not None:
            from ..interfaces.pyscf_engine import calculate

            elements = [row[0] for row in atoms]
            if self._rank_elements is not None and elements != self._rank_elements:
                raise ValueError(f'Atom order or composition differs between cluster representatives: {name}')
            self._rank_elements = elements
            result = calculate(elements, [row[1:] for row in atoms],
                               log=str(folder / 'pyscf.log'), **self.pyscf_settings)
            energy = float(result['energy'])
            if not math.isfinite(energy):
                raise RuntimeError(f'Nonfinite PySCF energy for {name}')
            metadata = dict(energy_hartree=energy, settings=self.pyscf_settings)
            (folder / 'pyscf.json').write_text(json.dumps(metadata, indent=2, allow_nan=False) + '\n')
            self.rank.append([dirname, energy])
            return

        template = Path(self.orcafile).read_text()
        if self.memory is not None:
            directive = f'%maxcore {self.memory}'
            template, count = re.subn(r'(?im)^[ \t]*%maxcore[ \t]+\d+', directive, template)
            if not count:
                template = directive + '\n' + template
        (folder / 'orca_sp.inp').write_text(template)
        if self.qmmm:
            shutil.copyfile('LIG_solv.ORCAFF.prms', folder / 'LIG_solv.ORCAFF.prms')
        output = folder / 'orca_sp.out'
        with output.open('w') as log:
            calc = subprocess.run([self.orcapath, 'orca_sp.inp'], cwd=folder, stdout=log,
                                  stderr=subprocess.STDOUT)
        if calc.returncode or not terminated_normally(output):
            raise RuntimeError(f'ORCA failed. Check {output}')
        if opt:
            rows = (folder / 'orca_sp-minimize-ener.csv').read_text().splitlines()
            energy = rows[-1].split()[4].replace(';', '')
        else:
            energy = self.getEnergy(output)
        self.rank.append([dirname, float(energy)])

    def getReps(self):
        """
        Find all cluster representative pdb files generated by the clustering

        Parameters:

        Class variables:
        """
        self.reps = sorted(f for f in os.listdir(self.homefolder) if re.fullmatch(r'rep\.c\d+\.pdb', f))
        if not self.reps:
            raise RuntimeError('No cluster representative PDB files found. Check the cpptraj logs.')

    def convertToXYZ(self, basename):
        """
        Convert pdb files to XMOL format xyz files

        Parameters:
            :param string basename: basename for the pdb file to be converted
        Class variables:
        """
        data = []
        with open(basename + '.pdb') as pdb:
            for line in pdb:
                if line[:6].strip() not in ('ATOM', 'HETATM'):
                    continue
                # With a chain ID, split() shifts the coordinates by one field.
                # Fixed columns also work for adjacent negative coordinates.
                symbol = line[76:78].strip()
                if not symbol:
                    label = line[12:16].strip().lstrip('0123456789')
                    symbol = label[:2] if label[1:2].isalpha() else label[:1]
                x, y, z = (float(line[i:i+8]) for i in (30, 38, 46))
                data.append((symbol.capitalize(), x, y, z))
        if not data:
            raise ValueError(f'No atoms found in {basename}.pdb')
        Path(basename + '.xyz').write_text(
            f'{len(data)}\n{basename} converted from pdb\n' +
            ''.join(f'{symbol} {x} {y} {z}\n' for symbol, x, y, z in data))
        return data

    def getEnergy(self, output='orca_sp.out'):
        """
        Get energy from orca single point calculation output

        Parameters:

        Class variables:
        """
        energy = None
        with open(output) as log:
            for line in log:
                if 'FINAL SINGLE POINT ENERGY' in line:
                    energy = line.split()[-1]
        if energy is None:
            raise RuntimeError(f'Missing final energy in {output}')
        return energy

    def cluster(self, clustering, engine):
        """
        Cluster the dry_aligned trajectory

        Parameters:
            :param string clustering: type of clustering to be performed, for options see ..misc.clustering.py
        Class variables:
        """
        cluster = Cluster(clustering, engine, options=self.options, forcefield=self.forcefield)
        runtypes = cluster.runtypes
        if clustering in runtypes:
            print('clustering using {}\n'.format(clustering))
        else:
            raise ValueError(f'Unsupported clustering method. Choose from {runtypes}')
        basename = 'cluster_{}'.format(clustering)
        inputstring = cluster.createInput()
        self.createInput(inputstring, basename)
        self.cpptraj.run(basename)
        print('Clustering done!\n')

    def createInput(self, inputstring, filename):
        """
        Create input file from string

        Parameters:
            :param string inputstring: input string to be written to file
            :param string filename: basename for the file to be written
        Class variables:
        """
        f = open('{}.in'.format(filename), 'w')
        f.write(inputstring)
        f.close()

    def writeFile(self, name, template, replacelist):
        f = open(name, 'w')
        for line in template.format(*replacelist):
            f.write(line)
        f.close()

    def useMask(self, engine):
        if engine == 'gromacs':
            suffix = '.xtc'
            top = '.top'
        else:
            suffix = '.nc'
            top = '.prmtop'
        self.writeFile('align.in', self.alignfile, ['LIG_solv' + top, self.simname + suffix, self.alignMask, suffix])
        self.writeFile('align_dry.in', self.aligndryFile, ['LIG_dry' + top, 'dry' + suffix, self.alignMask, suffix])
        self.writeFile('dry_sim.in', self.dryfile, ['LIG_solv' + top, self.simname + suffix, self.solvent, suffix])

    def _prepare_openmm(self, nosp):
        """Validate one completed segment and prepare the dry trajectory for clustering."""
        from ..interfaces.openmm_engine import _topology_digest, load_structure

        trajectory = Path(self.path)
        if trajectory.name != 'trajectory.dcd' or not trajectory.is_file():
            raise ValueError('Supply the trajectory.dcd from a completed OpenMM dynamics segment')
        segment = trajectory.parent
        report = json.loads((segment / 'report.json').read_text())
        if (not isinstance(report, dict) or type(report.get('dry')) is not bool
                or type(report.get('steps')) is not int or report['steps'] <= 0):
            raise ValueError('Expected a completed OpenMM dynamics report')
        if self.forcefield != report.get('forcefield'):
            raise ValueError('Choose the --forcefield matching the OpenMM report')
        dry = report['dry']
        amber = self.forcefield == 'amber'
        setup = 'MCPB_setup' if amber else 'charmm_setup'
        job = segment.parent
        if not (job / setup).is_dir() and report.get('job_directory'):
            job = Path(report['job_directory'])
        if not (job / setup).is_dir():
            raise FileNotFoundError(f'Missing OpenMM topology directory {job / setup}')
        structure = load_structure(job, self.forcefield, dry=dry, params=self.openmm_params)
        if (len(structure.atoms) != report.get('atoms')
                or _topology_digest(structure) != report.get('topology_sha256')):
            raise ValueError('Simulation topology or coordinates disagree with the OpenMM report')
        _check_openmm_dcd(trajectory, len(structure.atoms), dry)
        solute = structure if dry else load_structure(job, self.forcefield, dry=True, params=self.openmm_params)
        n = len(solute.atoms)

        def identity(atom):
            return atom.name, atom.type, atom.atomic_number, atom.residue.name, atom.residue.idx

        if not n or [identity(a) for a in structure.atoms[:n]] != [identity(a) for a in solute.atoms]:
            raise ValueError('Dry solute must match the initial atoms of the OpenMM system in order')
        for field in self.alignMask.split(','):
            if not re.fullmatch(r'\d+(-\d+)?', field):
                raise ValueError('OpenMM alignment requires comma-separated atom IDs or ranges')
            ids = [int(i) for i in field.split('-')]
            if not 1 <= ids[0] <= ids[-1] <= n:
                raise ValueError(f'Alignment IDs must be in dry topology order from 1 to {n}')

        template = None
        if not nosp and self.pyscf_settings is None:
            template = next((p for p in (segment / 'orca_sp.inp', job / 'simulation/orca_sp.inp')
                             if p.is_file()), None)
            if template is None:
                raise FileNotFoundError('Provide orca_sp.inp beside trajectory.dcd for ORCA ranking')
        work = segment / 'analysis'
        work.mkdir()
        dry_topology = 'LIG_dry.prmtop' if amber else 'system.psf'
        wet_topology = 'LIG_solv.prmtop' if amber else 'solvated.psf'
        shutil.copyfile(job / setup / dry_topology, work / dry_topology)
        if template:
            shutil.copyfile(template, work / 'orca_sp.inp')
        commands = ['parm ' + (dry_topology if dry else wet_topology), 'trajin ../trajectory.dcd']
        if not dry:
            shutil.copyfile(job / setup / wet_topology, work / wet_topology)
            commands.append('autoimage')
            if n < len(structure.atoms):
                # Solvents, extra points and counterions all follow the dry solute.
                commands.append(f'strip !@1-{n}')
        commands.extend([f'align @{self.alignMask} first', 'trajout dry_aligned.nc netcdf nobox', 'run', 'quit'])
        self.homefolder = str(work)
        os.chdir(work)
        self.createInput('\n'.join(commands) + '\n', 'align_dry')
        self.align()

    def rankClusters(self):
        """
        Rank clusters according to energy

        Parameters:

        Class variables:
        """
        self.rank = sorted(self.rank, key=lambda x: x[1])
        reference_energy = float(self.rank[0][1])
        f = open('cluster_ranking.dat', 'w')
        f.write('Cluster Energy\n')
        for el in self.rank:
            f.write('{} {} Ha {} kJ/mol\n'.format(el[0], el[1], round((float(el[1]) - reference_energy) * 2625.5, 2)))
        f.close()

    def checkORCAFile(self) -> bool:
        """
        Check if orce file exists, if not, try to create one

        Parameters:

        Class variables:
        """
        found = False
        files = os.listdir(self.homefolder)
        for file in files:
            if file == 'orca_sp.inp':
                found = True

        if not found:
            try:
                tmp = []
                f = open(self.homefolder + '/../orca_calculations/opt/orca_opt.inp', 'r')
                for line in f:
                    if 'OPT' in line:
                        tmp.append(line.replace('OPT', 'SP'))
                        continue
                    tmp.append(line)
                f.close()
                f = open(self.homefolder + '/orca_sp.inp', 'w')
                for line in tmp:
                    f.write(line)
                f.close()
                found = True
            except:
                found = False
        return found

    def getSolvent(self):
        """
        Get the solvent used for the simulation

        Parameters:

        Class variables:
        """
        solvents = Solvent().solventDict
        solvent = Path('solvent').read_text().strip() if Path('solvent').is_file() else ''
        if solvent not in solvents:
            solvent = ask(self.options, 'solvent', 'Please provide the solvent (e.g. Water, CH2Cl2, custom): ')
        if solvent not in solvents:
            raise ValueError(f'Unsupported solvent {solvent}')
        self.solvent = solvents[solvent]

    def checkORCAPath(self):
        calc = Calculation(self.path)
        calc.checkpath()
        if calc.status == 0:
            raise FileNotFoundError("ORCA was not found in your PATH")
        else:
            self.orcapath = calc.orcapath

    def checkPyConSolv(self) -> bool:
        if os.path.exists('solvent'):
            return True
        else:
            return False

    def setupQMMM(self, method: str = 'BP86 def2-SVP D3', atoms: str = '0:1', cpu: int = 8, multiplicity: int = 1,
                  opt: bool = False, iterations: int = 2000):
        '''
        Set up the files needed to perform a qmmm calculation. Charge of the whole system should be 0, as the solvent box will neutralize any potential charges
        :return:
        '''
        print(method)
        inputfile = '''!QMMM {}
!SP

%QMMM
        QMATOMS {} END
        ORCAFFFilename "LIG_solv.ORCAFF.prms"
END
%PAL NPROCS {} END



%geom
        maxIter {}
end

%maxcore {}
%scf
maxiter 350
end

* xyzfile 0 {} input.xyz
'''.format(method, '{' + atoms + '}', cpu, iterations, self.memory or 2000, multiplicity)
        if opt:
            inputfile = inputfile.replace('!SP', '!L-OPT SP')
        f = open('orca_qmmm.inp', 'w')
        f.write(inputfile)
        f.close()
        self.orcafile = 'orca_qmmm.inp'
        self.extractSolvatedFrames()
        self.convertFF()

    def extractSolvatedFrames(self):
        self.parseSummary()
        if self.cpptraj == None:
            self.cpptraj = CPPtraj()
        for i in range(len(self.clusterFrames)):
            self.writeFile('qmmm.in', self.qmmmfile, ['LIG_solv.prmtop', 'solv_aligned.nc', i, self.clusterFrames[i]])
            self.cpptraj.run('qmmm')

    def parseSummary(self):
        '''parse the summary.dat file from the clustering to determine the frame numbers'''
        self.clusterFrames = []
        f = open('summary.dat')
        next(f)  # skip header
        for line in f:
            self.clusterFrames.append(line.split()[5])
        f.close()

    def convertFF(self):
        '''
        Convert forcefield from amber format to ORCA format
        :return:
        '''
        executable = orca_executable('orca_mm')
        if not executable:
            raise FileNotFoundError('orca_mm is required for QM/MM analysis')
        result = subprocess.run([executable, '-convff', '-AMBER', 'LIG_solv.prmtop'])
        if result.returncode:
            raise RuntimeError('Failed to convert LIG_solv.prmtop for QM/MM analysis')
        return result.returncode

    def run(self, clustering: object = 'kmeans', nosp: object = False, engine: object = 'amber', qmmm: bool = False):
        """
        Run clustering and ranking

        Parameters:
            :param string clustering: type of clustering to be performed, for options see ..misc.clustering.py

        Class variables:
        """


        if qmmm and engine == 'openmm':
            raise ValueError('QM/MM ranking requires an AMBER trajectory')
        if qmmm and self.pyscf_settings is not None:
            raise ValueError('QM/MM cluster ranking requires the ORCA backend')
        opt = False
        self.qmmm = qmmm
        self.pyconsolv = self.checkPyConSolv()
        if engine == 'openmm':
            self._prepare_openmm(nosp)
            self.cluster(clustering, engine)
        elif self.pyconsolv is False:
            print(
                'This simulation was not created using PyConSolv, but can still be analyzed. Skipping to clustering...\n')
            self.useMask(engine)
            self.align()
            self.cluster(clustering, engine)
        else:
            self.getSolvent()
            self.useMask(engine)
            self.alignSolv()
            self.dry()
            self.align()
            self.cluster(clustering, engine)
        if not nosp:
            if self.pyscf_settings is None:
                self.checkORCAPath()
            self.getReps()
            if self.qmmm:
                print(Color.GREEN +
                    'You have selected to use a QM/MM approach for the single point calculations. Please provide the following information:\n\n' + Color.END)
                method = ask(self.options, 'method', 'QM/MM method in ORCA format: ')
                atoms = ask(self.options, 'atoms', 'QM atoms (0-indexed, e.g. 0:10): ').replace('-', ':')
                multiplicity = int(ask(self.options, 'multiplicity', 'Multiplicity (default 1): ', 1) or 1)
                cpu = int(ask(self.options, 'cpu', 'Number of threads (default 8): ', 8) or 8)
                answer = ask(self.options, 'opt', 'Perform QM/MM optimization? [y/N]: ', False).lower()
                if answer not in ('', 'true', 'false', 'y', 'n'):
                    raise ValueError('QM/MM opt must be true or false')
                opt = answer in ('y', 'true')
                iterations = 2000
                if opt:
                    iterations = int(ask(self.options, 'iterations', 'Iterations (default 2000): ', 2000) or 2000)
                if min(cpu, multiplicity, iterations) < 1:
                    raise ValueError('QM/MM cpu, multiplicity and iterations must be positive')
                self.setupQMMM(method, atoms, cpu, multiplicity, opt=opt, iterations=iterations)
            if self.pyscf_settings is None and not self.qmmm and not self.checkORCAFile():
                raise FileNotFoundError('No calculation template. Provide orca_sp.inp in the simulation folder.')
            for rep in self.reps:
                print('Running calculation for {}'.format(rep))
                if self.qmmm:
                    self.Calculation(rep.replace('.pdb', '_solv.pdb'), opt=opt)
                else:
                    self.Calculation(rep)
            self.rankClusters()
            if opt and self.qmmm:
                print(
                    Color.BLUE + '\n\nNotice: The reported energy is the QM/MM Energy, it is recommended to run a single point calculation to obtain the QM zone energy\n\n' + Color.END)
            print(Color.CYAN + '\nCluster Energy\n' + Color.END)
            for el in self.rank:
                print(Color.CYAN + "{} {} Ha".format(el[0], el[1]) + Color.END)
        else:
            print('nosp option detected, Clusters have not been ranked.\n')
