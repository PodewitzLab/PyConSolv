import subprocess


class CPPtraj:
    def __init__(self):
        self.program = 'cpptraj'

    def run(self, basename):
        with open(f'{basename}.log', 'w') as log:
            result = subprocess.run([self.program, f'{basename}.in'], stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'cpptraj failed. Check {basename}.log')
