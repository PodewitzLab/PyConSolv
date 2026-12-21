import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from tests.helpers import TESTFILES
from PyConSolv.misc.filestructure import Setup


class TestSetup(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.input = self.work / 'input.xyz'
        shutil.copyfile(Path(TESTFILES) / 'input.xyz', self.input)
        self.setup = Setup(str(self.input), charge=0, memory=4321)

    def test_createFolders(self):
        self.setup.createFolders()
        for directory in ('equilibration', 'simulation', 'MCPB_setup', 'orca_calculations',
                          'orca_calculations/opt', 'orca_calculations/freq'):
            with self.subTest(directory=directory):
                self.assertTrue((self.work / directory).is_dir())

    def test_createFiles(self):
        self.setup.Method(method='BP86', basis='def2-TZVP', DSP='D3', CPCM='CH2Cl2', CPU=8)
        self.setup.createFolders()
        self.setup.createFiles()
        for path, operation in [('orca_calculations/opt/orca_opt.inp', 'OPT'),
                                ('orca_calculations/freq/orca_freq.inp', 'FREQ'),
                                ('simulation/orca_sp.inp', 'SP')]:
            with self.subTest(path=path):
                lines = (self.work / path).read_text().splitlines()
                self.assertEqual([line.rstrip() for line in lines], [
                    '! BP86 def2-TZVP D3', '! ' + operation, '! CPCM(CH2Cl2)', '',
                    '%PAL NPROCS 8 END', '%maxcore 4321', '',
                    '%scf', 'maxiter 350', 'end', '', '* xyzfile 0 1 input.xyz',
                ])
        self.assertEqual((self.work / 'orca_calculations/opt/input.xyz').read_bytes(),
                         (Path(TESTFILES) / 'input.xyz').read_bytes())


if __name__ == '__main__':
    unittest.main()
