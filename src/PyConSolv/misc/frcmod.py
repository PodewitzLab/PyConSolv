"""Combine parmchk2 output without losing single-letter types or Fourier terms."""
from .files import FileParser


class frcmodParser(FileParser):
    def joinFrcmod(self):
        sections = {key: {} for key in ('MASS', 'BOND', 'ANGLE', 'DIHE', 'IMPROPER', 'NONBON')}
        aliases = {'ANGL': 'ANGLE', 'DIHEDRAL': 'DIHE', 'IMPR': 'IMPROPER', 'NONB': 'NONBON'}
        for lines in self.files:
            section = None
            for line in lines:
                key = line.strip()
                if not key:
                    continue
                header = aliases.get(key, key)
                if header in sections:
                    section = header
                elif section is not None:
                    # Keep fixed-column type spacing intact. Compare complete
                    # records, never substrings or the first whitespace field.
                    sections[section][line.rstrip()] = None

        output = ['Combined PyConSolv fragment parameters']
        for header, records in sections.items():
            output.extend([header, *records, ''])
        return '\n'.join(output) + '\n'

    def writeCombinedFrcmod(self):
        self.readfiles('{}.frcmod')
        self.write('LIG.frcmod', self.joinFrcmod())
