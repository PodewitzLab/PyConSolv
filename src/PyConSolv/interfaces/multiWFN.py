from pathlib import Path
import shutil
import subprocess

from ..utils.colorgen import Color
from .calculate import orca_executable, terminated_normally


class MultiWfnInterface:
    def __init__(self, path: str, orcaname: str = 'orca_freq'):
        """
        Interface to MultiWfn

        Parameters:
            :param string path: path to orca calculation

        Class variables:
            - self.path = path to orca calculation
            - self.status = checks if calculations failed or succeeded
        """
        self.path = str(Path(path).resolve())
        self.status = 0
        self.orcaname = orcaname

    def ECPcheck(self):
        """
        Checks ORCA output file for use of ECPs and creates a new molden.input file with the correct number of electrons
        This is needed to ensure RESP charge calculations are correct

        Parameters:

        Class variables:
        """
        ecp = []
        electrons = []
        skip = True

        f = open(self.path + '/' + self.orcaname + '.out', 'r')

        for line in f:
            if 'CARTESIAN COORDINATES (A.U.)' in line:
                skip = False
                continue
            if '----------------------------' in line:
                continue
            if 'ZA' in line:
                continue
            if 'core charge reduced due to ECP' in line:
                break
            if not skip:
                if not line.strip():
                    break # break loop if line is empty
                electrons.append(line.split()[2])
                if '*  ' in line:
                    ecp.append(line.split()[0:3])
                elif '--------------------------------' in line:
                    break
        f.close()
        if len(ecp) > 0:
            skip = True
            template = '{:<2}{:>4}{:>4}{:>22}{:>21}{:>21}\n'
            print('ECPs found, correcting molden input file\n')
            print('Atoms with ECP:')
            for at in ecp:
                print('{} with {} electrons\n'.format(at[1], int(float(at[2].replace('*', '')))))
            shutil.copyfile(self.path + '/' + self.orcaname + '.molden.input',
                            self.path + '/' + self.orcaname + '.molden.input_no_ECP')
            fin = open(self.path + '/' + self.orcaname + '.molden.input_no_ECP', 'r')
            fout = open(self.path + '/' + self.orcaname + '.molden.input', 'w')
            iterator = 0
            for line in fin:
                if '[Atoms] AU' in line:
                    skip = False
                    fout.write(line)
                    continue
                if not skip:
                    l = line.split()
                    l[2] = int(float(electrons[iterator].replace('*', '')))
                    fout.write(template.format(*l))
                    iterator += 1
                    if iterator >= len(electrons):
                        skip = True
                else:
                    fout.write(line)
            fin.close()
            fout.close()

    def generateMultiwfnInput(self):
        """
        Creates an input file for Multiwfn, for RESP charge calculation

        Parameters:
            - inputfile = full path to xyz inputfile

        Class variables:
        """
        template = '''{}
7
18
1




y
0
0
q
'''
        f = open(self.path + '/multiwfn.input', 'w')
        f.write(template.format('./' + self.orcaname + '.molden.input'))
        f.close()

    def _ensure_molden(self):
        """Generate missing or stale input, including for a manual ORCA restart."""
        base = Path(self.path, self.orcaname)
        output = base.with_suffix('.out')
        if not terminated_normally(output):
            print(Color.RED + f'ORCA did not terminate normally. Check {output}' + Color.END)
            return False
        molden = base.with_suffix('.molden.input')
        gbw = base.with_suffix('.gbw')
        if (molden.is_file() and molden.stat().st_size
                and molden.stat().st_mtime_ns >= output.stat().st_mtime_ns
                and (not gbw.exists() or molden.stat().st_mtime_ns >= gbw.stat().st_mtime_ns)):
            return True
        converter = orca_executable('orca_2mkl')
        if not converter or not gbw.is_file():
            print(Color.RED + f'Need orca_2mkl and {gbw} to generate Molden input.' + Color.END)
            return False
        if molden.is_file():
            molden.replace(molden.with_suffix('.input.bak'))
        result = subprocess.run([converter, self.orcaname, '-molden'], cwd=self.path)
        if result.returncode or not molden.is_file() or not molden.stat().st_size:
            # Partial output with a fresh timestamp must not pass the next restart.
            if molden.is_file():
                molden.replace(molden.with_suffix('.input.failed'))
            print(Color.RED + f'Failed to generate {molden}' + Color.END)
            return False
        return True

    def run(self, threads: int = 12) -> int:
        """Run Multiwfn and normalize the output filename used by different versions."""
        self.status = 0
        if not self._ensure_molden():
            return 0
        self.ECPcheck()
        self.generateMultiwfnInput()
        folder = Path(self.path)
        charges = folder / (self.orcaname + '.molden.chg')
        alternate = folder / (self.orcaname + '.chg')
        # Never pass stale charges to the next stage after a failed fit.
        for file in (charges, alternate):
            if file.is_file():
                file.replace(file.with_suffix('.chg.bak'))
        with (folder / 'multiwfn.input').open() as menu, (folder / 'multiwfn.out').open('w') as log:
            calc = subprocess.run(['Multiwfn', '-nt', str(threads), '-silent'],
                                  stdin=menu, stdout=log, stderr=subprocess.STDOUT, cwd=folder)
        if not charges.is_file() and alternate.is_file():
            shutil.copyfile(alternate, charges)
        if not calc.returncode and charges.is_file() and charges.stat().st_size:
            print('RESP charge calculation completed successfully!')
            self.status = 1
        else:
            print(Color.RED + f'Multiwfn failed. Check {folder / "multiwfn.out"}' + Color.END)
        return self.status
