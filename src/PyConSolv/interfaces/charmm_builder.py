"""Build typed CHARMM structures from residue templates and PDB coordinates."""
import os
from itertools import combinations

import parmed as pmd


class CharmmBuilder:
    def __init__(self, workdir: str):
        self.workdir = workdir
        self.structure = None
        self.param_set = None
        self.status = 0

    def loadParameters(self, rtf_files: list, prm_files: list):
        self.param_set = pmd.charmm.CharmmParameterSet(*rtf_files, *prm_files)
        return self.param_set

    def _addResidue(self, structure, name, number, atom_names, segid):
        """Use PDB order, with atom types, charges and connectivity from the RTF."""
        template = self.param_set.residues[name]
        if sorted(atom_names) != sorted(atom.name for atom in template.atoms):
            raise ValueError(f'PDB atom names do not match {name} topology')
        if template.lonepairs:
            raise ValueError('CHARMM lone-pair sites require explicit coordinates')
        atoms = {}
        for label in atom_names:
            source = template[label]
            atype = self.param_set.atom_types_str[source.type]
            if not atype.mass or atype.epsilon is None or atype.rmin is None:
                raise ValueError(f'Missing mass or nonbonded parameters for {source.type}')
            atom = pmd.Atom(name=label, type=source.type, mass=atype.mass,
                            charge=source.charge, atomic_number=atype.atomic_number)
            structure.add_atom(atom, name, number, segid=segid)
            atoms[label] = atom
        for bond in template.bonds:
            structure.bonds.append(pmd.Bond(atoms[bond.atom1.name], atoms[bond.atom2.name]))
        for labels in template._impr:
            structure.impropers.append(pmd.Improper(*(atoms[label] for label in labels)))
        return atoms

    def loadStructure(self, pdb_file: str, rtf_files: list) -> pmd.Structure:
        pdb = pmd.formats.PDBFile.parse(os.fspath(pdb_file), skip_bonds=True)
        self.structure = pmd.charmm.CharmmPsfFile()
        self._addResidue(self.structure, 'LIG', 1,
                         [atom.name.upper() for atom in pdb.atoms], 'LIG')
        self.structure.coordinates = pdb.coordinates
        return self.structure

    def addMetalBonds(self, metal_bonds: list):
        atoms = self.structure.atoms
        for i, j in metal_bonds:
            if atoms[j] not in atoms[i].bond_partners:
                self.structure.bonds.append(pmd.Bond(atoms[i], atoms[j]))

    def applyParameters(self):
        """Generate the CHARMM AUTO ANGLES DIHE terms for the solute."""
        psf = self.structure
        if psf is None or self.param_set is None:
            raise RuntimeError('Structure or parameter set not loaded')
        for center in psf.atoms:
            for a, b in combinations(center.bond_partners, 2):
                psf.angles.append(pmd.Angle(a, center, b))
        for bond in psf.bonds:
            b, c = bond.atom1, bond.atom2
            for a in b.bond_partners:
                for d in c.bond_partners:
                    if a is not c and d is not b and a is not d:
                        psf.dihedrals.append(pmd.Dihedral(a, b, c, d))
        psf.load_parameters(self.param_set)

    def writePSF(self, basename: str = 'system') -> tuple:
        psf = os.path.join(self.workdir, basename + '.psf')
        pdb = os.path.join(self.workdir, basename + '.pdb')
        self.structure.save(psf, format='psf', overwrite=True)
        self.structure.save(pdb, format='pdb', overwrite=True)
        self.status = 1
        return psf, pdb

    def attachSolvatedBox(self, solvated_pdb: str, solvent_rtf_files: list,
                          solvent_prm_files: list, basename: str = 'solvated',
                          box=None) -> tuple:
        """Preserve the typed solute and add packed TIP3 waters and ions.

        Packmol preserves the order of the input structures. Its PDB residue
        numbers may repeat or wrap, so identify molecules by their atom names.
        """
        for path in solvent_rtf_files:
            self.param_set.read_topology_file(path)
        for path in solvent_prm_files:
            self.param_set.read_parameter_file(path)
        packed = pmd.formats.PDBFile.parse(os.fspath(solvated_pdb), skip_bonds=True)
        psf = self.structure
        names = [a.name.upper() for a in packed.atoms]
        if names[:len(psf.atoms)] != [a.name for a in psf.atoms]:
            raise ValueError('Packmol changed solute atom order')
        while len(psf.atoms) < len(names):
            start = len(psf.atoms)
            first = names[start]
            if first not in ('OH2', 'SOD', 'CLA'):
                raise ValueError(f'Unrecognized Packmol solvent atom {first}')
            water = first == 'OH2'
            res = 'TIP3' if water else first
            labels = names[start:start + (3 if water else 1)]
            atoms = self._addResidue(psf, res, len(psf.residues) + 1, labels,
                                     'WAT' if water else 'ION')
            # Rigid CHARMM waters may have an explicit H-H bond instead.
            if water and atoms['H2'] not in atoms['H1'].bond_partners:
                psf.angles.append(pmd.Angle(atoms['H1'], atoms['OH2'], atoms['H2']))
        psf.coordinates = packed.coordinates
        psf.box = box
        psf.load_parameters(self.param_set)
        return self.writePSF(basename)
