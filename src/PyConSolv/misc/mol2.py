"""Assemble disconnected AMBER solutes from per-fragment, RESP-fitted MOL2 files."""
from .files import FileParser


class mol2Parser(FileParser):
    def joinMol2(self):
        atoms, bonds, residues = [], [], []
        for residue_id, lines in enumerate(self.files, 1):
            # Input atom and bond IDs are local to each file. A single ion
            # has no bonds, so a change in bond numbering cannot mark a boundary.
            ids = {}
            section = None
            first = len(atoms) + 1
            for line in lines:
                line = line.strip()
                if line.startswith('@<TRIPOS>'):
                    section = line
                    continue
                if not line or line.startswith('#'):
                    continue
                fields = line.split()
                if section == '@<TRIPOS>ATOM':
                    if len(fields) < 9 or fields[0] in ids:
                        raise ValueError(f'Invalid or repeated atom in fragment {residue_id}: {line}')
                    if ids and fields[7] != name:
                        raise ValueError(f'Expected one residue per fragment in fragment {residue_id}')
                    name = fields[7]
                    ids[fields[0]] = str(len(atoms) + 1)
                    fields[0] = ids[fields[0]]
                    fields[6] = str(residue_id)
                    atoms.append(' '.join(fields))
                elif section == '@<TRIPOS>BOND':
                    if len(fields) < 4 or fields[1] not in ids or fields[2] not in ids:
                        raise ValueError(f'Invalid bond in fragment {residue_id}: {line}')
                    fields[:3] = [str(len(bonds) + 1), ids[fields[1]], ids[fields[2]]]
                    bonds.append(' '.join(fields))
            if not ids:
                raise ValueError(f'No atoms found in fragment {residue_id}')
            residues.append(f'{residue_id} {name} {first} TEMP 0 **** **** 0 ROOT')

        if not atoms:
            raise ValueError('No solute fragments to combine')
        return '\n'.join(['@<TRIPOS>MOLECULE', 'LIG',
                          f'{len(atoms)} {len(bonds)} {len(residues)} 0 0',
                          'SMALL', 'USER_CHARGES', '', '@<TRIPOS>ATOM', *atoms,
                          '@<TRIPOS>BOND', *bonds, '@<TRIPOS>SUBSTRUCTURE', *residues, ''])

    def writeCombinedMol2(self):
        self.readfiles('{}.mol2')
        self.write('LIG.mol2', self.joinMol2())
