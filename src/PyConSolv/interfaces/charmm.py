import os
import shutil
import subprocess
from numbers import Integral

import numpy as np

from .cgenff import CGenFFInterface
from .fftk import FFTKBondedInterface, parseOrcaHessian, metalTypes
from .packmol import PackmolInterface
from .charmm_builder import CharmmBuilder
from ..misc import charmm_formats
from ..utils.colorgen import Color


DB_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'db')


class CharmmInterface:
    """Top-level CHARMM36 parametrization driver using ParmEd + Packmol.

    Coordinates CGenFF (organic ligands), the native FFTK Seminario
    back-end (metal centers + high-penalty bonded terms), ParmEd (PSF
    assembly), and Packmol (solvation). No VMD required; no easyPARM.
    """

    def __init__(self, path: str, cgenff_path: str = None,
                 packmol_cmd: str = 'packmol',
                 penalty_threshold: float = 50.0):
        self.path = path
        self.status = 0
        self.cgenff = CGenFFInterface(cgenff_path=cgenff_path)
        self.fftk = FFTKBondedInterface(path=path,
                                        penalty_threshold=penalty_threshold)
        self.packmol = PackmolInterface(packmol_cmd=packmol_cmd)
        self.builder = CharmmBuilder(workdir=path)

        self.base_files = []
        self.rtf_files = []
        self.prm_files = []
        self.psf = None
        self.pdb = None
        self.cgenff_penalties = {}
        if path and not os.path.isdir(path):
            os.makedirs(path, exist_ok=True)

    def checkDependencies(self) -> bool:
        ok = self.cgenff.checkpath()
        ok = self.packmol.checkpath() and ok
        if not shutil.which('antechamber'):
            print('Antechamber not found in PATH')
            ok = False
        if not ok:
            return False
        # A CGenFF stream only contains additions to the parent force field.
        base = os.environ.get('CHARMM_TOPPAR', '')
        self.base_files = [os.path.join(base, name) for name in
                           ('top_all36_cgenff.rtf', 'par_all36_cgenff.prm',
                            'toppar_water_ions.str')]
        for path in self.base_files:
            if not base or not os.path.isfile(path):
                raise FileNotFoundError(f'Set CHARMM_TOPPAR to the directory containing {path}')
        self.status = 1 if ok else 0
        return ok

    def generateLigandParams(self, mol2_file: str) -> tuple:
        str_file = self.cgenff.parametrize(mol2_file, output_dir=self.path)
        if not str_file:
            return '', ''
        rtf_text, prm_text = self.cgenff.splitSTR(str_file)
        base = os.path.splitext(os.path.basename(mol2_file))[0]
        rtf_path = os.path.join(self.path, base + '.rtf')
        prm_path = os.path.join(self.path, base + '.prm')
        with open(rtf_path, 'w') as f:
            f.write(rtf_text)
            if not rtf_text.rstrip().upper().endswith('END'):
                f.write('\nEND\n')
        with open(prm_path, 'w') as f:
            f.write(prm_text)
            if not prm_text.rstrip().upper().endswith('END'):
                f.write('\nEND\n')

        penalties = self.cgenff.parsePenalties(str_file)
        self.cgenff_penalties = penalties
        bad = {k: v for k, v in penalties.items() if v > 50}
        if bad:
            print(Color.YELLOW + 'Review CGenFF penalties > 50: {}'.format(bad) + Color.END)

        self.rtf_files.append(rtf_path)
        self.prm_files.append(prm_path)
        return rtf_path, prm_path

    def assembleSolute(self, xyz, pdb_file, metal_bonds, charge):
        """Parametrize each disconnected organic ligand and form one LIG residue.

        The metal centers must not enter Antechamber or CGenFF. Keep globally
        unique atom labels throughout, including when a ligand is reordered.
        """
        names = [charmm_formats.atomName(el, i+1) for i, el in enumerate(xyz.atoms)]
        lookup = {name: i for i, name in enumerate(names)}
        with open(pdb_file) as f:
            records = [line for line in f if line.startswith('ATOM')]
        xyz.connectedCompponents()
        metals = [i for i, element in enumerate(xyz.atoms) if xyz.isMetal(element)]
        types = metalTypes(xyz.atoms, metals)
        atoms = {i: (types[i], 0.0) for i in metals}
        bonds = {tuple(sorted(pair)) for pair in metal_bonds}
        impropers = []
        for n, component in enumerate(xyz.connected, 1):
            if component[0] in metals:
                continue
            if len(component) == 1 and xyz.atoms[component[0]].upper() == 'CL':
                atoms[component[0]] = ('CLA', -1.0)
                continue
            stem = os.path.join(self.path, f'ligand_{n}')
            with open(stem + '.pdb', 'w') as pdb:
                for j, i in enumerate(component, 1):
                    pdb.write(f'ATOM  {j:5d}' + records[i][11:])
                pdb.write('END\n')
            mol2 = stem + '.mol2'
            if os.path.isfile(mol2):
                os.remove(mol2)
            with open(stem + '.log', 'w') as log:
                calc = subprocess.run(
                    ['antechamber', '-fi', 'pdb', '-fo', 'mol2', '-i', stem + '.pdb',
                     '-o', mol2, '-at', 'sybyl', '-an', 'n', '-pf', 'y'],
                    cwd=self.path, stdout=log, stderr=subprocess.STDOUT)
            if calc.returncode != 0 or not os.path.isfile(mol2):
                raise RuntimeError(f'Ligand conversion failed. See {stem}.log')
            rtf, _ = self.generateLigandParams(mol2)
            if not rtf:
                raise RuntimeError(f'CGenFF failed for {mol2}')
            ligand = charmm_formats.readRTFAtoms(rtf)
            if sorted(a[0].upper() for a in ligand) != sorted(names[i] for i in component):
                raise ValueError(f'CGenFF changed atom names or introduced extra sites in {rtf}')
            for name, kind, q in ligand:
                atoms[lookup[name.upper()]] = (kind, q)
            with open(rtf) as f:
                for line in f:
                    fields = line.split('!', 1)[0].upper().split()
                    if not fields:
                        continue
                    if fields[0] in ('BOND', 'DOUBLE', 'TRIPLE'):
                        for a, b in zip(fields[1::2], fields[2::2], strict=True):
                            bonds.add(tuple(sorted((lookup[a], lookup[b]))))
                    elif fields[0].startswith(('IMPR', 'IMPH')):
                        impropers.append(' '.join(fields))

        rtf_path = os.path.join(self.path, 'LIG.rtf')
        with open(rtf_path, 'w') as f:
            f.write(f'* PyConSolv solute\n*\n36 1\nRESI LIG {charge:.4f}\nGROUP\n')
            for i, name in enumerate(names):
                kind, q = atoms[i]
                f.write(f'ATOM {name} {kind} {q:.6f}\n')
            for a, b in sorted(bonds):
                f.write(f'BOND {names[a]} {names[b]}\n')
            for line in impropers:
                f.write(line + '\n')
            f.write('END\n')
        self.rtf_files = [rtf_path]
        return rtf_path, [atoms[i][0] for i in range(len(names))], sorted(bonds), metals

    def applyRESPCharges(self, rtf_path: str, resp_charges: list,
                          atom_names: list = None,
                          target_total: float = None) -> str:
        """Overwrite CGenFF charges in ``rtf_path`` with RESP values.

        ``resp_charges`` must be in XYZ atom order. ``atom_names`` (also in
        XYZ order) lets the writer match by name rather than position,
        which is more robust when CGenFF reorders atoms inside the RESI
        block. ``target_total`` is the molecular charge used for rounding
        drift correction.
        """
        return charmm_formats.rewriteRTFCharges(
            rtf_path=rtf_path,
            charges=resp_charges,
            atom_order=atom_names,
            target_total=target_total,
        )

    @staticmethod
    def _metalTopology(types, bonds, metals):
        """Enumerate angles and metal torsions on the complete, uncapped solute."""
        from itertools import combinations
        neighbours = [set() for _ in types]
        for a, b in bonds:
            neighbours[a].add(b)
            neighbours[b].add(a)
        angles = [(a, b, c) for b, adjacent in enumerate(neighbours)
                  for a, c in combinations(sorted(adjacent), 2)]
        metal_set = set(metals)
        # CHARMM wildcards only match the ends of a dihedral. Enumerate
        # exact type tuples, including torsions with a terminal metal.
        torsions = set()
        for b, c in bonds:
            for a in neighbours[b] - {c}:
                for d in neighbours[c] - {b, a}:
                    indices = (a, b, c, d)
                    if metal_set.intersection(indices):
                        kinds = tuple(types[i] for i in indices)
                        torsions.add(min(kinds, kinds[::-1]))
        return angles, torsions

    def _writeMetalTorsions(self, torsions):
        if torsions:
            path = os.path.join(self.path, 'metal_torsions.prm')
            with open(path, 'w') as f:
                f.write('* Zero force for metal torsions\n*\nDIHEDRALS\n')
                for kinds in sorted(torsions):
                    f.write(' '.join(kinds) + ' 0.0 1 0.0\n')
                f.write('END\n')
            self.prm_files.append(path)

    def fitMetalCenters(self, xyz, hessian, types, bonds, metals, fragment=None):
        """Project metal terms using full-structure CGenFF types, omitting caps."""
        if fragment is not None:
            return self.fitMetalRegions(xyz, types, bonds, metals, [(hessian, *fragment)])
        angles, torsions = self._metalTopology(types, bonds, metals)
        self.generateMetalParams(xyz.coords, list(xyz.atoms), hessian,
                                 bonds, angles, metals, types)
        self._writeMetalTorsions(torsions)

    def fitMetalRegions(self, xyz, types, bonds, metals, regions):
        """Fit each (Hessian path, local geometry, full-index map) independently.

        Keep full-system metal names even when the local order differs. Null map
        entries mark cap hydrogens, which participate in the QM calculation but
        never in the final topology. Only one local Hessian is needed at a time.
        """
        metal_set = set(metals)
        if not metal_set or len(metal_set) != len(metals) or len(types) != len(xyz.atoms):
            raise ValueError('Invalid full-system CHARMM atom types or metal indices')
        if any(types[i] != kind for i, kind in metalTypes(xyz.atoms, metals).items()):
            raise ValueError('Expected distinct full-system metal types from assembleSolute')
        angles, torsions = self._metalTopology(types, bonds, metals)
        regions = list(regions)
        locations = {}
        for region, (_, geometry, indices) in enumerate(regions):
            if len(indices) != len(geometry.atoms):
                raise ValueError('Fragment atom mapping has the wrong length')
            for local, original in enumerate(indices):
                if original is None:
                    if geometry.atoms[local].upper() != 'H':
                        raise ValueError('Fragment excludes a non-hydrogen atom as a cap')
                    continue
                if (not isinstance(original, Integral) or isinstance(original, bool) or
                        not 0 <= original < len(types) or original in locations or
                        geometry.atoms[local].upper() != xyz.atoms[original].upper()):
                    raise ValueError('Inconsistent or overlapping fragment atom mapping')
                locations[original] = region, local

        if not metal_set.issubset(locations) or {locations[m][0] for m in metals} != set(range(len(regions))):
            raise ValueError('Each metal must belong to one region and each region must contain a metal')
        # Assign each full-system metal term to exactly one local Hessian.
        grouped = [([], []) for _ in regions]
        for kind, terms in enumerate((bonds, angles)):
            for term in terms:
                if not metal_set.intersection(term):
                    continue
                if any(i not in locations for i in term) or len({locations[i][0] for i in term}) != 1:
                    raise ValueError('Fragment excludes a metal bond or angle. Increase --radius')
                region = locations[term[0]][0]
                grouped[region][kind].append(tuple(locations[i][1] for i in term))

        bond_params, angle_params = [], []
        for (path, geometry, indices), (pairs, triples) in zip(regions, grouped):
            local_types = [types[i] if i is not None else 'H' for i in indices]
            local_metals = [j for j, i in enumerate(indices) if i in metal_set]
            fitted = self.fftk.projectTerms(geometry.coords, parseOrcaHessian(path),
                                             pairs, triples, local_metals, local_types)
            bond_params.extend(fitted[0])
            angle_params.extend(fitted[1])

        rtf, prm = self.fftk.writeParameters(metals, xyz.atoms, types, bond_params,
                                              angle_params, 'fftk_metal')
        self.rtf_files.append(rtf)
        self.prm_files.append(prm)
        self._writeMetalTorsions(torsions)

    def generateMetalParams(self, xyz_coords_ang, elements: list,
                            hessian_file: str,
                            bonds: list, angles: list,
                            metal_indices: list,
                            atom_types: list,
                            penalties: dict = None) -> tuple:
        """Native CHARMM36 bonded parametrization via Seminario.

        xyz_coords_ang : (N, 3) numpy array in Angstroms.
        elements       : list of element symbols.
        hessian_file   : path to ORCA .hess file.
        bonds, angles  : connectivity lists (0-based indices).
        metal_indices  : list of metal atom indices.
        atom_types     : list of CGenFF (and placeholder) types per atom.
        penalties      : optional {atom_idx: cgenff_penalty}.
        """
        H = parseOrcaHessian(hessian_file)
        penalties = penalties or self.cgenff_penalties
        rtf, prm = self.fftk.deriveParameters(
            xyz_coords_ang=np.asarray(xyz_coords_ang, dtype=float),
            elements=elements,
            hessian=H,
            bonds=bonds,
            angles=angles,
            metal_indices=metal_indices,
            atom_types=atom_types,
            penalties=penalties,
            out_basename='fftk_metal',
        )
        if rtf:
            self.rtf_files.append(rtf)
        if prm:
            self.prm_files.append(prm)
        return rtf, prm

    def mergeParameters(self, out_base: str = 'system') -> tuple:
        rtf_out = os.path.join(self.path, out_base + '.rtf')
        prm_out = os.path.join(self.path, out_base + '.prm')
        charmm_formats.mergeRTF(self.rtf_files, rtf_out)
        charmm_formats.mergePRM(self.prm_files, prm_out)
        return rtf_out, prm_out

    def buildPSF(self, pdb_file: str, metal_bonds: list = None,
                 basename: str = 'system') -> tuple:
        """Assemble the solute PSF via ParmEd."""
        self.builder.loadParameters(self.base_files + self.rtf_files, self.prm_files)
        self.builder.loadStructure(pdb_file, self.rtf_files)
        if metal_bonds:
            self.builder.addMetalBonds(metal_bonds)
        self.builder.applyParameters()
        psf, pdb = self.builder.writePSF(basename=basename)
        self.psf, self.pdb = psf, pdb
        return psf, pdb

    def solvate(self, padding: float = 10.0, solvent_name: str = 'water',
                solvent_pdbs: list = None,
                solvent_rtf_files: list = None,
                solvent_prm_files: list = None,
                concentration: float = 0.15,
                cation: str = 'SOD', anion: str = 'CLA') -> tuple:
        """Pack solvent and ions around the solute with Packmol, then attach
        parameters and emit the final PSF/PDB pair.
        """
        if not (self.psf and self.pdb):
            print(Color.RED + 'No PSF/PDB built yet' + Color.END)
            return '', ''

        if solvent_name.lower() not in ('water', 'tip3p') or (cation, anion) != ('SOD', 'CLA'):
            raise ValueError('CHARMM solvation supports TIP3P water with NaCl')
        if solvent_pdbs is None:
            solvent_pdbs = [os.path.join(DB_DIR, 'water_tip3p.pdb')]
        ion_pdbs = None
        charge = sum(atom.charge for atom in self.builder.structure.atoms)
        if not np.isclose(charge, round(charge), atol=1e-4):
            raise ValueError('CHARMM solute charge is not integral')
        if concentration > 0 or round(charge):
            ion_pdbs = [os.path.join(DB_DIR, 'ion_sod.pdb'),
                        os.path.join(DB_DIR, 'ion_cla.pdb')]

        packed = self.packmol.buildBox(
            solute_pdb=self.pdb,
            solvent_pdbs=solvent_pdbs,
            workdir=self.path,
            padding=padding,
            solvent_name=solvent_name,
            ion_pdbs=ion_pdbs,
            ion_concentration=concentration,
            output_pdb='packed.pdb',
            solute_charge=round(charge),
        )
        if not packed:
            return '', ''

        solvent_rtf_files = solvent_rtf_files or []
        solvent_prm_files = solvent_prm_files or []
        return self.builder.attachSolvatedBox(packed,
                                              solvent_rtf_files,
                                              solvent_prm_files,
                                              basename='solvated', box=self.packmol.box)
