import os
import shutil
import subprocess
from pathlib import Path
import numpy as np

from .parmed import Parmed
from ..misc.tleapAdderInterface import TleapAdder
from ..utils.colorgen import Color


class amberInterface:
    def __init__(self, path: str):
        """
        Interfaces to the Ambertools/Amber program package to set up the simulation and parametrize the complex.

        Parameters:
            :param string path: full path to the folder where parametrization will take place

        Class variables:
            - self.amberhome - path to amber install location
            - self.path - path to the folder where the parametrization will take place
            - self.status - error status, 1 for ok, 0 for error
            - self.original_wd - directory from where this function was called from
            - self.defaultbox - default box size for tleap
        """

        self.defaultbox = 10
        self.amberhome = None
        self.path = path
        self.status = 0
        self.original_wd = os.getcwd()
        os.chdir(self.path)

    def checkpath(self):
        """
        Check if Amber is available in PATH

        Parameters:

        Class variables:
        """
        self.status = 0
        self.amberhome = os.getenv('AMBERHOME')
        if self.amberhome == '':
            print(Color.RED + 'Amber is not in your PATH!!!' + Color.END)
            self.status = 0
        else:
            self.status = 1

    def inputFileGenerator(self, metals, ligands: list):
        """
        Creates an input file for MCPB.py.

        Parameters:
            :param metals: basename of the metal containing files - string or list of strings
            :param list[string] ligands: basename of the ligand containing files - list of strings

        Class variables:
            - self.inputfile = MCPB.py input file
        """
        # Handle both single metal (string) and multiple metals (list)
        if isinstance(metals, str):
            metals = [metals]

        metals, ligands = list(metals), list(ligands)
        if not metals or len(set(metals + ligands)) != len(metals) + len(ligands):
            raise ValueError('MCPB requires metal ions and distinct metal and ligand residue names')

        # Generate ion_ids (1-indexed, one for each metal)
        ion_ids = ' '.join(str(i + 1) for i in range(len(metals)))

        # Generate ion_mol2files line
        ion_mol2files = ' '.join(f'{m}.mol2' for m in metals)

        # Generate naa_mol2files and frcmod_files lines
        naa_mol2files = '.mol2 '.join(ligands) + '.mol2' if ligands else ''
        frcmod_files = '.frcmod '.join(ligands) + '.frcmod' if ligands else ''

        self.inputfile = f'''original_pdb Full_PDB.pdb
group_name LIG
cut_off 2.8
ion_ids {ion_ids}
software_version g16
ion_mol2files {ion_mol2files}
'''
        if ligands:
            self.inputfile += f'naa_mol2files {naa_mol2files}\nfrcmod_files {frcmod_files}\n'

        f = open(self.path + '/input.in', 'w')
        f.write(self.inputfile)
        f.close()

    def antechamber(self, name: str, charge: int) -> int:
        """
        Run Amber antechamber

        Parameters:
            :param string name: basename of the structure
            :param int charge: charge of the structure

        Class variables:
        """
        print('Running antechamber for {}.pdb'.format(name))
        antechamberCommand = 'antechamber -fi pdb -fo mol2 -i {}.pdb -o {}.mol2 -c bcc -pf y -nc {} > antechamber_{}.out'.format(
            name, name, int(float(charge)), name)
        calc = subprocess.run([antechamberCommand], shell=True)
        if calc.returncode == 0:
            print('Antechamber completed successfully for {}.pdb\n'.format(name))
            self.status = 1
        else:
            self.status = 0

        return self.status

    def runMCPB(self, step: str):
        """
        Run MCPB.py

        Parameters:
            - step = string, representing the step of MCPB.py to run

        Class variables:
        """
        os.chdir(self.path)
        MCPBCommand = 'MCPB.py -i input.in -s {} > MCPB_s{}.out'.format(step, step)
        calc = subprocess.run([MCPBCommand], shell=True)
        if calc.returncode == 0:
            print('MCPB.py step {} completed successfully\n'.format(step))
            self.status = 1
        else:
            self.status = 0
        return self.status

    def changeBoxSize(self, tleapfile: str,  sizeadd: int = 5):
        """
        Change system box size by adding to it

        Parameters:
            :param str tleapfile: location of tleapfile
            :param int sizeadd: by what value should be the size changed

        Class variables:
        """
        tleap = TleapAdder(os.getcwd(), None, None)
        tleap.changeTleapBox(sizeadd, tleapfile)

    def equilibrate(self, cpus: int=8):
        """
        Run equilibration with amber

        Parameters:
            :param int cpus: number of cpus to be used with pmemd.MPI

        Class variables:
        """

        os.chdir(self.path + '/../equilibration')
        equilibrateCommand = [
            'pmemd.cuda -O -i {:02d}.in -o {:02d}.out -p LIG_solv.prmtop -c {:02d}.rst7 -r {:02d}.rst7 -ref {:02d}.rst7',
            'mpirun -np {} pmemd -O -i {:02d}.in -o {:02d}.out -p LIG_solv.prmtop -c {:02d}.rst7 -r {:02d}.rst7 -ref {:02d}.rst7',
            # 4
            ]
        gpucodeerror = ' Periodic box dimensions have changed too much from their initial values'
        boxsizeerror = ' Small box detected'
        topologyerror = 'Error: Bad topology file'
        i = 1
        while i < 22:
            # if i != 3:
            calc = subprocess.run(equilibrateCommand[0].format(i, i, i - 1, i, i - 1), shell=True, stdout=subprocess.PIPE)

            if calc.stdout is not None:
                if gpucodeerror in calc.stdout.decode():
                    print('{}. Switching to CPU code for this step.\n'.format(gpucodeerror))
                    if cpus == 1:
                        calc = subprocess.run(equilibrateCommand[0].format(i, i, i - 1, i, i - 1).replace('.cuda',''), shell=True)
                    else:
                        calc = subprocess.run(equilibrateCommand[1].format(cpus, i, i, i - 1, i, i - 1), shell=True)
            if calc.stdout is not None:
                if boxsizeerror in calc.stdout.decode():
                    print('{}. Increasing box size to fix this issue.\n'.format(boxsizeerror))
                    self.changeBoxSize(self.path + '/LIG_tleap.in')
                    os.chdir(self.path)
                    self.runTleap()
                    try:
                        shutil.copyfile(self.path + '/LIG_solv.prmtop', self.path + '/../equilibration/LIG_solv.prmtop')
                        shutil.copyfile(self.path + '/LIG_solv.inpcrd', self.path + '/../equilibration/00.rst7')
                    except:
                        print('Could not copy files\n')
                    os.chdir(self.path + '/../equilibration')
                    i = 1
                    continue
            # if calc.stdout is not None:
            #     if gpucodeerror in calc.stdout.decode():
            #         parmed = Parmed(self.path + '/../equilibration')
            #         parmed.checkTop('LIG_solv')
            #         parmed.checkTop('LIG_dry')


            if calc.returncode == 0:
                print('Equlibration step {} completed successfully\n'.format(i))
                self.status = 1
            else:
                self.status = 0
                print('Equlibration step {} failed!\n'.format(i))
                f = open(self.path + '/../equilibration/restart_equil.sh','w')
                for j in range(i, 22):
                    if j != 3:
                        f.write(equilibrateCommand[0].format(j, j, j - 1, j, j - 1) + '\n')
                    else:
                        f.write(equilibrateCommand[1].format(cpus, j, j, j - 1, j, j - 1) + '\n')
                f.close()
                return self.status
            i += 1
        return self.status

    def runTleap(self):
        """
        Run tleap

        Parameters:

        Class variables:
        """

        tleapCommand = 'tleap -f LIG_tleap.in > tleap.log'
        calc = subprocess.run([tleapCommand], shell=True)
        if calc.returncode == 0:
            parmed = Parmed(self.path)
            parmed.checkTop('LIG_solv')
            parmed.checkTop('LIG_dry')
            print('Tleap completed successfully\n')
            self.status = 1
        else:
            print('Warning, something went wrong while running Tleap!')
            self.status = 0
        return self.status

    def runParmchk2(self, name: str):
        """
        Run parmchk2

        Parameters:
            :param string name: basename of the structure

        Class variables:
        """
        parmchk2Command = 'parmchk2 -i {}.mol2 -o {}.frcmod -f mol2'.format(name[1], name[1])
        calc = subprocess.run([parmchk2Command], shell=True)
        if calc.returncode == 0:
            print('Generated {}.frcmod...\n'.format(name[1]))
            self.status = 1
        else:
            self.status = 0
        return self.status

    def equil(self, path: str, restrained_residue: str='1', restrain: str = None, cart: str = None, cartstr: int = 100):
        """
        Create input files for a stepwise equilibration

        Parameters:
            :param string path: full path to the location of the solvated structure
            :param string restrained_residue: residue to be restrained in steps 1-19
            :param str restrain: definition of restraint
            :param str cart: labels of cartesian restraints
            :param int cartstr: strength of cartesian restrains

        Class variables:
        """

        minseq = np.array([1000, 500, 200, 100, 50, 20, 10, 5, 4, 3, 2, 1, 0.5])
        # print('Restrain Y is:\n {}'.format(restrain))
        if cart is not None:
            minseq[np.argwhere(minseq < cartstr)] = cartstr
            restrained_residue = cart

        if restrain is not None:
            nmropt = ', nmropt = 1'
        else:
            nmropt = ''
            restrain = ''
        # default amber settings
        minheader = "minimization\n&cntrl\n\timin=1,ncyc=500,maxcyc=1000,ntr=1,cut=8.0{},\n\t".format(nmropt)
        nvtheader = "equilibration\n&cntrl\n\tntb=1,ntc=2,ntf=2,ntt=3,gamma_ln=2.0,cut=8.0,\n\t"
        nptheader = "pressure equilibration\n&cntrl\n\tntb=2,ntp=1,pres0=1.0,tautp=2.0,\n\tntc=2,ntf=2,ntt=3,gamma_ln=2.0,\n\ttempi=300.0,temp0=300.0{},\n\t".format(nmropt)
        nvtheader2 = "equilibration\n&cntrl\n\tntb=1,ntc=2,ntf=2,ntt=3,ntr=1,gamma_ln=2.0,cut=8.0\n\t"

        restrained_residue = restrained_residue
        data = [[minheader, 'restraint_wt=1000.0,restraintmask="!@H="\n/\n{}'.format(restrain)],  # 1
                [minheader, 'restraint_wt=1000.0,restraintmask="!@H=&:{}",\n/\n{}'.format(restrained_residue, restrain)],  # 2
                [nvtheader,
                 'ntr=1,restraint_wt=1000.0,restraintmask="!@H=&:{}",\n\tnstlim=100000,nmropt=1,dt=0.001,\n/\n'.format(
                     restrained_residue) + '&wt TYPE=\'TEMP0\', istep1=0, istep2=100000, value1=100.0,value2=300.0 /\n&wt TYPE=\'END\' /\n{}'.format(restrain.replace('&wt TYPE=\'END\' /',''))],
                # 3
                [nptheader, 'ntr=1,restraint_wt=1000.0,restraintmask="!@H=&:{}",\n\tnstlim=30000,dt=0.001,\n/\n{}'.format(
                    restrained_residue, restrain)],  # 4s
                [nptheader, 'ntr=1,restraint_wt=1000.0,restraintmask="!@H=&:{}",\n\tnstlim=70000,dt=0.001,\n/\n{}'.format(
                    restrained_residue, restrain)],  # 4
                [nvtheader,
                 'ntr=1,restraint_wt=1000.0,restraintmask="!@H=&:{}",\n\tnstlim=100000,dt=0.001,nmropt=1,\n/\n'.format(
                     restrained_residue) + '&wt TYPE=\'TEMP0\', istep1=0, istep2=100000, value1=300.0,value2=100.0 /\n&wt TYPE=\'END\' /\n{}'.format(restrain.replace('&wt TYPE=\'END\' /',''))],
                # 5
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[0], restrained_residue, restrain)],  # 6
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[1], restrained_residue, restrain)],  # 7
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[2], restrained_residue, restrain)],  # 8
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[3], restrained_residue, restrain)],  # 9
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[4], restrained_residue, restrain)],  # 10
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[5], restrained_residue, restrain)],  # 11
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[6], restrained_residue, restrain)],  # 12
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[7], restrained_residue, restrain)],  # 13
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[8], restrained_residue, restrain)],  # 14
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[9], restrained_residue, restrain)],  # 15
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[10], restrained_residue, restrain)],  # 16
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[11], restrained_residue, restrain)],  # 17
                [minheader,
                 'restraint_wt={:0.1f},restraintmask="!@H=&:{}",\n/\n{}'.format(minseq[12], restrained_residue, restrain)],  # 18
                [nvtheader.replace(',ntr=1', ''),
                 'nstlim=200000,dt=0.001,nmropt=1,\n/\n' + '&wt TYPE=\'TEMP0\', istep1=0, istep2=200000, value1=100.0,value2=300.0 /\n&wt TYPE=\'END\' /\n{}'.format(restrain.replace('&wt TYPE=\'END\' /',''))],
                # 19
                [nptheader, 'nstlim=50000,dt=0.001,\n/\n{}'.format(restrain)]]  # 20

        # write input files
        if cart is not None:
            data[19][1] = data[19][1].replace('nmropt=1',
                                'nmropt=1,ntr=1,\nrestraint_wt={},restraintmask="!@H=&:{}"'.format(cartstr,cart))
            data[20][1] = data[20][1].replace('dt=0.001,',
                                'dt=0.001,ntr=1,\nrestraint_wt={},restraintmask="!@H=&:{}",'.format(cartstr, cart))
        for i in range(21):

            f = open(path + '/equilibration/{:>02}.in'.format(i + 1), 'w')
            f.write(data[i][0])
            f.write(data[i][1])
            f.close()

    def readMetalBonds(self, path: str) -> list:
        """
        Read atom-metal bond file

        Parameters:
            :param string path: full path to the folder containing the metalConnections file

        Returns:
            - metalbonds = [a] list of strings formatted as 'metalID @atomElementatomID atomID'
        Class variables:
        """

        metalbonds = []
        f = open(path + '/metalConnections', 'r')
        for line in f:
            metalbonds.append('{}-{} {}'.format(line.split()[0], line.split()[2], line.split()[1]))
        f.close()
        return metalbonds

    def readConnections(self, path: str) -> list:
        """
        Read atom-atom bond file

        Parameters:
            :param string path = full path to the folder containing the Connections file

        Returns:
            - connections = [a] list of atom ids, in the new pdb order
        Class variables:
        """

        connections = []
        f = open(path + '/Connections', 'r')
        for line in f:
            connections = connections + line.split()
        f.close()
        return connections

    @staticmethod
    def checkQMOrder(path: str):
        """A QM Hessian cannot be used with a differently ordered MCPB model."""
        order = [int(i) for i in (Path(path) / 'Connections_old').read_text().split()]
        if order != list(range(len(order))):
            raise ValueError('Atom order changed during optimization. Restart from the optimized '
                             'XYZ with --noopt before using the Hessian with MCPB.')

    def checkMCPBBonds(self, path: str):
        """Request missing metal bonds by PDB serial, including bridging ligands.

        The step-1 summary only reports whether *any* metal has a given
        ligand. The standard fingerprint records the actual LINK pairs.
        """
        path = Path(path)
        detected = set()
        with (path / 'LIG_standard.fingerprint').open() as source:
            for line in source:
                fields = line.split()
                if fields and fields[0] == 'LINK':
                    a, b = (int(field.split('-')[0]) for field in fields[1:3])
                    detected.add(tuple(sorted((a, b))))

        missing = []
        with (path / 'metalConnections').open() as source:
            for line in source:
                first, _, second = line.split()
                pair = tuple(sorted((int(first) + 1, int(second) + 1)))
                if pair not in detected:
                    missing.append(f'{pair[0]}-{pair[1]}')
                    detected.add(pair)
        if not missing:
            return True

        inputfile = path / 'input.in'
        requested = {pair for line in inputfile.read_text().splitlines()
                     if line.startswith('add_bonded_pairs ') for pair in line.split()[1:]}
        if requested.intersection(missing):
            raise ValueError('MCPB did not generate the requested metal bonds: ' + ', '.join(missing))
        with inputfile.open('a') as output:
            for pair in missing:
                output.write(f'add_bonded_pairs {pair}\n')
        return False

    def tleapChecker(self, path: str):
        """
        Remove duplicate lines that can sometimes appear within tleap

        Parameters:
            :param string path: full path to the folder containing the LIG_tleap.in file

        Class variables:
        """

        tmp = []
        f = open(path + '/LIG_tleap.in', 'r')
        for line in f:
            if line in tmp:
                continue
            else:
                tmp.append(line)
        f.close()

        f = open(path + '/LIG_tleap.in', 'w')
        for line in tmp:
            f.write(line)
        f.close()

    def tleapNoMetal(self, path: str, name: str = 'LIG'):
        """
        Remove duplicate lines that can sometimes appear within tleap

        Parameters:
            :param string path: full path to the folder containing the LIG_tleap.in file
            :param string name: name of the ligand file

        Class variables:
        """

        file = '''source oldff/leaprc.ff19SB
source leaprc.gaff
LIG = loadmol2 LIG.mol2
loadamberparams LIG.frcmod
check LIG
saveoff LIG LIG.lib
saveamberparm LIG LIG.prmtop LIP.rst7
quit
        '''.replace('LIG', name)
        f = open(path + '/LIG_tleap.in', 'w')
        f.write(file)
        f.close()

    def tleapNoMetalSolv(self, path: str, name: str = 'LIG'):
        """
        Remove duplicate lines that can sometimes appear within tleap

        Parameters:
            :param string path: full path to the folder containing the LIG_tleap.in file
            :param string name: name of the ligand file

        Class variables:
        """

        file = '''source oldff/leaprc.ff99SB
source leaprc.gaff
source leaprc.water.tip3p
LIG = loadmol2 LIG.mol2 
loadamberparams LIG.frcmod
saveamberparm LIG LIG_dry.prmtop LIG_dry.inpcrd
savepdb LIG LIG_dry.pdb
solvatebox LIG TIP3PBOX {} iso
savepdb LIG LIG_solv.pdb
saveamberparm LIG LIG_solv.prmtop LIG_solv.inpcrd
quit
'''.replace('LIG', name).format(self.defaultbox)
        f = open(path + '/LIG_tleap.in', 'w')
        f.write(file)
        f.close()

    def prepare(self, path, restrain: str = None, cart: str = None, cartstr: int = 100):
        self.checkpath()
        self.equil(path, restrain=restrain, cart= cart, cartstr= cartstr)