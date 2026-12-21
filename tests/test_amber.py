import shutil
import unittest
from pathlib import Path

from tests.helpers import REFERENCE, TESTFILES, TempDir
from PyConSolv.interfaces.amber import amberInterface


class TestSetup(unittest.TestCase):
    def setUp(self):
        # amberInterface changes cwd, so restore it even after a failed test.
        tmp = TempDir()
        self.work = Path(tmp.__enter__())
        self.addCleanup(tmp.__exit__, None, None, None)
        self.reference = Path(REFERENCE) / 'MCPB_setup'
        self.reduced = Path(TESTFILES) / 'input.in'
        self.amber = amberInterface(str(self.work))

    def test_inputFileGenerator(self):
        self.amber.inputFileGenerator('PT', ['B', 'C', 'D', 'E'])
        self.assertEqual((self.work / 'input.in').read_text(), self.reduced.read_text())

    def test_readMetalBonds(self):
        metalbonds = self.amber.readMetalBonds(str(self.reference))
        self.assertEqual(metalbonds, ['0-1 @N1', '0-5 @N5', '0-9 @Cl9', '0-10 @Cl10'])

    def test_readConnections(self):
        connections = self.amber.readConnections(str(self.reference))
        self.assertEqual(connections, [str(i) for i in range(11)])

    def test_checkMCPBBonds(self):
        for name in ('metalConnections', 'LIG_standard.fingerprint'):
            shutil.copyfile(self.reference / name, self.work / name)
        target = self.work / 'input.in'
        shutil.copyfile(self.reduced, target)

        # The recorded MCPB run contains all four Pt bonds, including
        # duplicated chloride LINKs. Do not request further bonds.
        self.assertTrue(self.amber.checkMCPBBonds(str(self.work)))
        self.assertEqual(target.read_text(), self.reduced.read_text())

        # Simulate MCPB missing both Pt-Cl bonds. The expected second pass
        # adds exactly these two bonds using one-based atom numbers.
        fingerprint = self.work / 'LIG_standard.fingerprint'
        lines = fingerprint.read_text().splitlines(keepends=True)
        fingerprint.write_text(''.join(line for line in lines
                                       if not (line.startswith('LINK ') and '-CL' in line)))
        self.assertFalse(self.amber.checkMCPBBonds(str(self.work)))
        self.assertEqual(target.read_text(), (self.reference / 'input.in').read_text())

        with self.assertRaisesRegex(ValueError, '1-10, 1-11'):
            self.amber.checkMCPBBonds(str(self.work))
        self.assertEqual(target.read_text(), (self.reference / 'input.in').read_text())


if __name__ == '__main__':
    unittest.main()
