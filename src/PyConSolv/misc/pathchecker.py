import os
import shutil

from ..utils.colorgen import Color


class PATH:
    def __init__(self, program: str):
        self.program = program
        self.checkpath()

    def checkpath(self):
        executable = shutil.which(self.program)
        self.status = int(bool(executable))
        self.programpath = os.path.abspath(executable) if executable else ''
        if self.status:
            print(f'Found {self.program} at {self.programpath}')
        else:
            print(Color.RED + f'{self.program} was not found in your PATH.' + Color.END)
