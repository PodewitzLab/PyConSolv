"""Run ORCA with absolute binary paths and validate completed jobs."""
import os
from pathlib import Path
import shlex
import shutil
import subprocess

from ..utils.colorgen import Color


def terminated_normally(output):
    """Check the footer, avoiding an unbounded read of large ORCA log files."""
    output = Path(output)
    if not output.is_file():
        return False
    with output.open('rb') as log:
        log.seek(max(0, output.stat().st_size - 16384))
        tail = log.read()
        return (b'ORCA TERMINATED NORMALLY' in tail
                and b'PyConSolv: ORCA job failed' not in tail)


def orca_executable(name='orca'):
    """Locate ORCA or a companion program from the same installation."""
    configured = os.environ.get('PYCONSOLV_ORCA')
    if configured:
        driver = Path(configured).expanduser()
        if not driver.is_absolute() or not driver.is_file() or not os.access(driver, os.X_OK):
            raise ValueError('PYCONSOLV_ORCA must be the absolute path to an executable')
    else:
        driver = shutil.which('orca')
    if driver:
        driver = Path(driver).resolve()
        if name == 'orca':
            return str(driver)
        # A symlink or a renamed driver need not be called "orca" on disk.
        companion = driver.with_name(name + ('.exe' if driver.suffix.lower() == '.exe' else ''))
        if companion.is_file() and os.access(companion, os.X_OK):
            return str(companion)
        if configured:
            raise FileNotFoundError(f'Missing {name} alongside PYCONSOLV_ORCA: {companion}')
    found = shutil.which(name)
    return os.path.abspath(found) if found else None



class Calculation:
    def __init__(self, path):
        self.orcapath = None
        self.path = Path(path).resolve()
        self.status = 0

    def checkpath(self):
        self.orcapath = orca_executable()
        self.status = int(bool(self.orcapath))
        if self.orcapath:
            print('Found ORCA at ' + self.orcapath)
        else:
            print(Color.RED + 'ORCA was not found. Is orca in your PATH?' + Color.END)

    @staticmethod
    def _complete(directory, stem):
        artifact = '.hess' if stem == 'orca_freq' else '.xyz'
        return (terminated_normally(directory / (stem + '.out'))
                and all(p.is_file() and p.stat().st_size > 0
                        for p in (directory / (stem + ext) for ext in (artifact, '.gbw'))))

    def calculate(self, calctype: str, calcpath: str = '', resume: bool = False):
        """Keep run_calc.sh for manual reruns, but never execute through a shell."""
        self.status = 0
        if calctype not in ('opt', 'sp', 'freq'):
            raise ValueError(f'Unrecognized calculation type: {calctype}')
        job = 'freq' if calctype == 'freq' else 'opt'
        directory = self.path / (calcpath.lstrip('/') or job)
        stem = 'orca_' + job
        inp = directory / (stem + '.inp')
        out = directory / (stem + '.out')
        geometry = directory / 'input.xyz'
        if calctype == 'freq':
            optimized = self.path / 'opt' / 'orca_opt.xyz'
            if not geometry.is_file() or geometry.read_bytes() != optimized.read_bytes():
                shutil.copyfile(optimized, geometry)
                resume = False
        elif calctype == 'sp':
            shutil.copyfile(geometry, directory / 'orca_opt.xyz')

        # A recent log alone does not establish that the artifacts belong
        # to this deck. For SP the copied XYZ is our input, not ORCA output.
        artifacts = ['.out', '.gbw']
        if calctype != 'sp':
            artifacts.append('.hess' if calctype == 'freq' else '.xyz')
        if (resume and self._complete(directory, stem)
                and min((directory / (stem + ext)).stat().st_mtime_ns for ext in artifacts)
                >= max(inp.stat().st_mtime_ns, geometry.stat().st_mtime_ns)):
            print(f'Reusing completed calculation in {directory}')
            self.status = 1
            return
        if not self.orcapath:
            self.checkpath()
            if not self.orcapath:
                return

        print(f'Running {calctype} calculation in {directory}')
        command = [self.orcapath, inp.name]
        script = directory / 'run_calc.sh'
        script.write_text(f'#!/bin/bash\n{shlex.join(command)} > {out.name}\n')
        script.chmod(0o700)
        # ORCA may read a previous GBW as an initial guess. Leave restart
        # files in place but make sure this invocation actually wrote its output.
        required = ['.gbw']
        if calctype != 'sp':
            required.append('.hess' if calctype == 'freq' else '.xyz')
        old = {}
        for ext in required:
            target = directory / (stem + ext)
            if target.is_file():
                old[target] = target.stat().st_mtime_ns
        with out.open('w') as log:
            calc = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT)
        self.status = int(calc.returncode == 0 and self._complete(directory, stem)
                          and all(p.stat().st_mtime_ns != t for p, t in old.items()))
        if not self.status:
            # Even a failed wrapper can leave a normal ORCA footer behind.
            # A successful manual restart replaces the log including this marker.
            with out.open('a') as log:
                log.write('\nPyConSolv: ORCA job failed or produced incomplete output\n')
            print(Color.RED + f'ORCA failed or produced incomplete output. Check {out}' + Color.END)

    def run(self, freq: bool = True, opt: bool = True, resume: bool = False) -> int:
        """Run optimization or single point followed by an optional frequency job."""
        self.calculate('opt' if opt else 'sp', resume=resume)
        if self.status and freq:
            self.calculate('freq', resume=resume)
        return self.status
