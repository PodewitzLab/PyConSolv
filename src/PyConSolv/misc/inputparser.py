import os.path
import shutil
from pathlib import Path
from string import ascii_uppercase

import numpy as np
import pandas as pd

from ..utils.charge import ChargeChanger


class XYZ:
    def __init__(self, db_file: str, db_metal_file: str):
        """
        Initialize database of ionic radii from db_file

        Parameters:
            :param string db_file: file that contains the ionic radii for all elements
            :param string db_metal_file: file that contains the ionic radii for metals

        Class variables:
            - self.map = contains the mapping for atom types and id
            - self.molNotCreated = list of fragments for which antechamber needs to run for the creation of .mol2 files
            - self.charges = charges for each fragment, read from chargeMap.dat
            - self.path - path where pdb files are generated
            - self.hasMetal - True if structure contains a metal, False otherwise
            - self.files - List of lists containing PDB data for each molecule
            - self.connected - list which stores elements of each subgraph
            - self.chain - [x] length array which contains the chain number to which each atom belongs
            - self.linkList - list containing lists of partners for each atom
            - self.Adjmat - [x,x] np array which contains information about bonding; 1 means bonded, 0 means unbonded
            - self.Dmat - [x,x] shaped numpy array which contains the pair distances
            - self.Amat - [x,x] shaped numpy array which contains the pair elements
            - self.atoms = np array containing the atom labels
            - self.coords = np array containing the atom coordinates
            - self.db = dictionary which contains element names and corresponding ionic radius
            - self.metalList = list of all metal (as suppoterd by MCPB.py) atomic symbols, used to cross-reference
                                whether element is metal or not
            - self.metals = list of metals detected in the xyz file and the corresponding filename
            - self.ligands = list of non-metal ligands detected in the xyz file and the corresponding filename
            - self.filenames = contains the names of the PDB files which are written out
            - self.metalBonds = contains the atoms bonded to the metal center
            - self.metalRadius = contains the radius of the metal ion
        """

        self.map = None
        self.molNotCreated = None
        self.charges = None
        self.hasMetal = False
        self.path = None
        self.files = None
        self.chain = None
        self.connected = None
        self.linkList = None
        self.Adjmat = None
        self.Amat = None
        self.Dmat = None
        self.atoms = None
        self.coords = None
        df = pd.read_csv(db_file, delimiter='\t')
        self.db = {}
        for A, B in zip(df.values[:, 1], df.values[:, 5]):
            self.db[A] = B

        df = pd.read_csv(db_metal_file, sep='\t')
        df = df.drop(columns=['Charge', 'Crystal Radius'])
        df['Ion'] = df['Ion'].apply(str.upper)
        df = df.groupby(['Ion']).max()
        self.metalRadius = df.to_dict().get('Ionic Radius')

        self.metalList = ['LI', 'BE', 'NA', 'MG', 'AL', 'SI', 'K', 'CA', 'SC', 'TI', 'V', 'CR', 'MN', 'FE',
                          'CO', 'NI', 'CU', 'ZN',
                          'GA', 'GE', 'AS', 'SE', 'BR', 'RB', 'SR', 'Y', 'ZR', 'NB', 'MO', 'TC', 'RU', 'RH', 'PD', 'AG',
                          'CD', 'IN', 'SN', 'SB',
                          'TE', 'CS', 'BA', 'LA', 'CE', 'PR', 'ND', 'PM', 'SM', 'EU', 'GD', 'TB', 'DY', 'HO', 'ER',
                          'TM', 'YB', 'YB', 'LU', 'HF',
                          'TA', 'W', 'RE', 'OS', 'IR', 'PT', 'AU', 'HG', 'TL', 'PB', 'BI', 'PO', 'AT', 'FR', 'RA', 'AC',
                          'TH', 'PA', 'U', 'NP',
                          'PU', 'AM', 'CM', 'BK', 'CF', 'ES', 'FM', 'MD', 'NO',
                          'LR']  # Metals supported by MCPB, F and CL were moved
        self.metals = []
        self.ligands = []
        self.filenames = []
        self.metalBonds = []

    def readXYZ(self, path: str):
        """
        Read XYZ (XMOL format) file from path

        Parameters:
            :param string path: location of XYZ file

        Class variables:
            - self.coords - [x,3] sized array which contains the coordinates of all atoms in the XYZ file
            - self.atoms - [x] length array which contains atom element labels
        """
        self.coords = []
        self.atoms = []
        f = open(path, 'r')
        counter = 0
        for line in f:
            if counter < 2:
                counter = counter + 1
                continue
            if line.split() == []:
                continue
            else:
                self.atoms.append(line.split()[0].capitalize())
                self.coords.append(line.split()[1:])
        f.close()
        self.coords = np.asarray(self.coords, dtype=float)
        self.atoms = np.asarray(self.atoms)

    def calculateDistanceMatrix(self):
        """
        Calculate distances between each atom pair

        Parameters:

        Class variables:
        """
        self.Adjmat = None
        self.Dmat = np.empty((self.coords.shape[0], self.coords.shape[0]))
        self.Amat = np.empty((self.coords.shape[0], self.coords.shape[0]),
                             dtype='<U5')  # <U is better for string formatting due to less compatibility issues
        for i in range(self.coords.shape[0]):
            for j in range(self.coords.shape[0]):
                self.Dmat[i][j] = np.linalg.norm(self.coords[i] - self.coords[j])
                self.Amat[i][j] = self.atoms[i] + '-' + self.atoms[j]

    def generateAdjacencyMatrix(self):
        """
        Check whether atoms are connected to eachother; atoms are considered bonded, based on ionic radius from
        http://crystalmaker.com/support/tutorials/atomic-radii/index.html and
        http://abulafia.mt.ic.ac.uk/shannon/radius.php#R
        Bonds to metal are recorded in self.metalBonds. This is needed to check if all the residues are correctly found
        in MCPB.py, as Metal-C bonds are not autodetected.

        Parameters:

        Class variables:
        """

        self.Adjmat = np.zeros(self.Dmat.shape)
        self.metalBonds = []
        for i, first in enumerate(self.atoms):
            for j in range(i + 1, len(self.atoms)):
                second = self.atoms[j]
                if not (self.isMetal(first) or self.isMetal(second)):
                    if self.Dmat[i, j] <= 0.6 * (self.db[first] + self.db[second]):
                        self.Adjmat[i, j] = self.Adjmat[j, i] = 1
                    continue
                # A bridge may be bonded to multiple metals. Record each pair
                # once, always with the metal first, in original XYZ indices.
                metal, partner = (i, j) if self.isMetal(first) else (j, i)
                element = self.atoms[partner]
                radius = (self.metalRadius[element.upper()] if self.isMetal(element)
                          else self.db[element])
                if self.Dmat[i, j] <= self.metalRadius[self.atoms[metal].upper()] + radius:
                    self.metalBonds.append(f'{metal} @{element}{partner} {partner}')

    def generateLinkList(self):
        """
        Check whether atoms are connected to eachother; atoms are considered bonded, based on ionic radius from
        http://crystalmaker.com/support/tutorials/atomic-radii/index.html

        Parameters:

        Class variables:
        """

        if self.Adjmat is None:
            self.generateAdjacencyMatrix()
        self.linkList = [np.flatnonzero(row).tolist() for row in self.Adjmat]

    def connectedCompponents(self):
        """
        DFS algorithm for finding components

        Parameters:

        Class variables:
        """
        visited = []
        self.connected = []
        for i in range(len(self.linkList)):
            visited.append(0)
        for i in range(len(self.linkList)):
            if visited[i] == 0:
                temp = []
                self.connected.append(self.DFSaux(i, temp, visited))
        for elem in self.connected:
            elem.sort()
        # The QM geometry, PDB serials and MCPB ion_ids must all use the
        # same stable order, including when a second pass reads the QM XYZ.
        self.connected.sort(key=lambda group: not self.isMetal(self.atoms[group[0]]))

    def DFSaux(self, vertex, temp, visited):
        """
        Auxiliary helper function to perform DFS

        Parameters:

        Class variables:

        """
        visited[vertex] = 1
        temp.append(vertex)
        for i in self.linkList[vertex]:
            if visited[i] == 0:
                temp = self.DFSaux(i, temp, visited)
        return temp

    def assignChain(self):
        """
        Assign each atom to a chain

        Parameters:

        Class variables:
            - self.chain - contains the chain ID of each atom
        """
        temp = []
        for i in range(len(self.connected)):
            for j in range(len(self.connected[i])):
                temp.append([self.connected[i][j], i])
        self.chain = np.array(temp)
        self.chain = self.chain[np.lexsort((self.chain[:, 0], self.chain[:, 1]))]

    def createPDB(self):
        """Build one PDB per component with fixed-width coordinates and IDs."""
        self.files = []
        for index, group in enumerate(self.connected):
            records = []
            chain = str(index + 1) if index < 9 else 'A'
            residue = ascii_uppercase[index % 26]
            for serial, atom in enumerate(group, start=1):
                element = self.atoms[atom]
                coords = [str(x.round(3)) for x in self.coords[atom]]
                if any(len(x) > 8 for x in coords):
                    raise ValueError(f'Coordinates for atom {atom + 1} exceed the PDB field width')
                xyz = ''.join(f'{x:>8}' for x in coords)
                records.append(f'HETATM{serial:5} {element:<4} {residue:>3} {chain}{index+1:4}'
                               f'    {xyz}  1.00  0.00          {element:>2}\n')
            self.files.append(records + ['TER\n'])

    def _residueNames(self):
        """Yield distinct PDB/MOL2 basenames, leaving room for MCPB's '1' suffix."""
        # Allocate against the entire molecule before writing any files.
        # Single-atom names can collide even with an earlier fragment.
        # Bonded C/H/N/... have numbered labels. Keep their established
        # charge-map keys, but always reserve B for boron-containing jobs.
        reserved = {self.atoms[group[0]].upper() for group in self.connected if len(group) == 1}
        if any(atom.upper() == 'B' for atom in self.atoms):
            reserved.add('B')
        used = set()
        # Avoid names ending in 1: they can overwrite a final MOL2 file.
        aliases = (prefix + number for prefix in 'MNOPQRSTUVWXYZABCDEFGHIJKL'
                   for number in '23456789')
        for index, group in enumerate(self.connected):
            element = self.atoms[group[0]].upper()
            if self.isMetal(element):
                name = element
            else:
                name = ascii_uppercase[index] if index < len(ascii_uppercase) else None
                if name in reserved:
                    name = None
            if name is None or name in used:
                name = next(aliases, None)
                if name is None:
                    raise ValueError('Too many fragments for unique MCPB residue names')
            used.add(name)
            yield name

    @staticmethod
    def _atomName(symbol, number):
        """Keep atom names in four PDB columns, including large ligands."""
        width = 4 - len(symbol)
        if number < 10**width:
            return f'{symbol}{number}'
        # Continue past Cl99 / H999 with ClA0 / HA00, etc.
        suffix = np.base_repr(number - 10**width + 10 * 36**(width - 1), base=36)
        if len(suffix) > width:
            raise ValueError(f'Too many {symbol} atoms for unique PDB names')
        return symbol + suffix

    def writePDBFiles(self, path: str):
        """Write each residue and the combined PDB in the same atom order."""
        self.path = str(path) + '/'
        self.metals, self.ligands, self.filenames, self.atomtypes = [], [], [], []
        atomids = {}
        with open(Path(path) / 'Full_PDB.pdb', 'w') as full:
            for name, records in zip(self._residueNames(), self.files):
                filename = name + '.pdb'
                self.filenames.append(filename)
                single = len(records) == 2
                metal = single and self.isMetal(records[0][76:78].strip())
                fragments = self.metals if metal else self.ligands
                fragments.append([filename, name])
                with open(Path(path) / filename, 'w') as fragment:
                    for line in records[:-1]:
                        symbol = line[76:78].strip()
                        element = symbol.upper()
                        if metal:
                            label = element
                            line = line.upper()
                        else:
                            number = atomids.get(element, 0 if single else 1)
                            label = self._atomName(element if single else symbol, number)
                            atomids[element] = number + 1
                        self.atomtypes.append(label)
                        serial = len(self.atomtypes)
                        if serial > 99999:
                            raise ValueError('Too many atoms for PDB serial numbers')
                        record = f' {label:<4} {name:>3}' + line[20:]
                        fragment.write(f'HETATM{1 if single else serial:5}' + record)
                        full.write(f'HETATM{serial:5}' + record)
                    fragment.write('TER' if single else 'END')
            full.write('END')
        self.hasMetal = bool(self.metals)
        self.writeFilenames(path)

    def writeMol2Files(self, overrides=None):
        """Match charges to residues by name. Distinct ions may share an element."""
        with open(Path(self.path) / 'chargeMap.dat') as source:
            rows = [line.split() for line in source if line.strip()]
        names = [Path(filename).stem for filename in self.filenames]
        if (len(rows) != len(names) or any(len(row) != 2 for row in rows)
                or {row[0] for row in rows} != set(names)):
            raise ValueError('chargeMap.dat must supply exactly one charge for each fragment: '
                             + ', '.join(names))
        from .atom_parameters import atom_parameters
        isolated = {key: records[0][76:78].strip()
                    for key, records in zip(names, self.files)
                    if len(records) == 2 and not self.isMetal(records[0][76:78].strip())}
        custom = atom_parameters({} if overrides is None else overrides, isolated)
        charges = dict(rows)
        self.charges = [[name, charges[name]] for name in names]
        self.molNotCreated = []
        atomindex = 0
        for index, records in enumerate(self.files):
            name, charge = self.charges[index]
            if len(records) == 2:
                line = records[0]
                element = line[76:78].strip()
                coords = [line[i:i + 8] for i in (30, 38, 46)]
                atomtype = element.upper() if self.isMetal(element) else element
                if name in custom:
                    atomtype, frcmod = custom[name]
                    (Path(self.path) / f'{name}.frcmod').write_text(frcmod)
                # Each metal is a separate residue, but the atom label and
                # type must still name the chemical element, e.g. M2-FE.
                self.createMol2_new(name, coords, float(charge),
                                    atomtype=atomtype, atomlabel=self.atomtypes[atomindex])
            else:
                self.molNotCreated.append(self.charges[index])
            atomindex += len(records) - 1

    def createMol2_new(self, name: str, coords: list, charge: float = -1, index: str = '', atomtype: str = '', atomlabel: str = ''):
        """
        Write out mol2 file for metal and single atom ligands

        Parameters:
            :param string name: name of the mol2 file
            :param list coords: coordinates of atoms
            :param float charge: charge of atom
            :param string index: ID of residue
            :param string atomtype: Alternate label for atom type

        Class variables:
        """

        layout = '''@<TRIPOS>MOLECULE
{:<3}
1 0 1 0 0
SMALL
USER_CHARGES


@<TRIPOS>ATOM
1 {:<2}        {:>.4f}    {:>.4f}    {:>.4f}   {:<2}    1  {:>2} {:>.4f}
@<TRIPOS>BOND
@<TRIPOS>SUBSTRUCTURE
  1 {:<2}    1 TEMP 0 **** **** 0 ROOT
'''
        print('Writing out {} ... \n'.format(self.path + name + index + '.mol2'))
        f = open(self.path + name + index + '.mol2', 'w')
        f.write(
            layout.format(name, atomlabel, float(coords[0]), float(coords[1]), float(coords[2]),
                          atomtype + index, name, charge, name + index))
        f.close()

    def createFinalMol2(self, path: str, resp_stage=None):
        """
        Create final mol2 files for tleap, using the charges from the RESP calculation

        Parameters:
            :param string path: folder where files are located/created
        Class variables:

        """
        print('Changing charges')
        if self.filenames == []:
            self.readFilenames(path + '/MCPB_setup')
        self.readRESP(path + '/orca_calculations', stage=resp_stage)
        self.readMAP(path + '/MCPB_setup')
        self.orderRESP(self.path)
        self._writeFinalMol2()

    def orderRESP(self, directory):
        """Map the QM row order to the concatenated PDB order once per charge read."""
        order_path = Path(directory) / 'Connections_old'
        if order_path.is_file():
            order = [int(i) for i in order_path.read_text().split()]
            if sorted(order) != list(range(len(self.charges))):
                raise ValueError('RESP charges do not match the atoms in Connections_old')
            self.charges = [self.charges[i] for i in order]

    def _writeFinalMol2(self):
        if [row[0] for row in self.map] != list(range(1, len(self.charges) + 1)):
            raise ValueError('MCPB fingerprint does not cover every RESP atom. Check metal-site connectivity.')
        self.chargeChanger = ChargeChanger()
        for name in self.filenames:
            fname = name.split('.')[0]
            fin = self.path + '/' + fname + '.mol2'
            fout = self.path + '/' + fname + '1.mol2'
            self.chargeChanger.change(fin, fout, fname + '1', charges = self.charges, fragmented = True, mapfile = self.map)


    def createFinalMol2_old(self, path: str):
        """
        Create final mol2 files for tleap, using the charges from the RESP calculation

        Parameters:
            :param string path: folder where files are located/created
        Class variables:

        """

        if self.filenames == []:
            self.readFilenames(path + '/MCPB_setup')
        self.readRESP(path + '/orca_calculations')
        self.readMAP(path + '/MCPB_setup')
        iterator = 0  # keeps track of current atom id
        for name in self.filenames:
            switch = 0
            fname = name.split('.')[0]
            fin = open(self.path + '/' + fname + '.mol2', 'r')  # read mol2 files corresponding to the pdb files
            fout = open(self.path + '/' + fname + '1.mol2', 'w')  # create new mol2 file
            for line in fin:
                if 'USER_CHARGES' in line:
                    fout.write('RESP Charge\n')
                elif '@<TRIPOS>ATOM' in line:
                    switch = 1
                    fout.write(line)
                elif '@<TRIPOS>BOND' in line:
                    fout.write(line)
                    switch = 2
                elif '@<TRIPOS>SUBSTRUCTURE' in line:
                    fout.write(line)
                    switch = 3
                elif '@<TRIPOS>MOLECULE' in line:
                    fout.write(line)
                    switch = 4
                else:
                    if switch == 1:

                        tmp_line = line.split()[:-1]  # remove old charge

                        tmp_line.append(float(self.charges[iterator][-1]))  # add resp charge
                        tmp_line[-2] = fname + '1'
                        tmp_line[5] = self.map[iterator][-1]

                        fout.write(
                            '{:>7} {:<7}    {:>7}    {:>7}    {:>7}   {:<2}    {}  {:>2} {:>9.6f}\n'.format(*tmp_line))
                        iterator += 1
                    elif switch == 3:
                        fout.write('     1 {}         1 TEMP              0 ****  ****    0 ROOT\n'.format(fname + '1'))
                        switch = 0
                    elif switch == 4:
                        fout.write(fname + '1\n')
                        switch = 0
                    else:
                        if 'bcc' in line:
                            fout.write(line.replace('bcc', 'RESP Charge'))
                        else:
                            fout.write(line.replace('ar', '1'))
            fout.close()
            fin.close()

    def readRESP(self, path: str, stage=None):
        """
        Read RESP charges generated by Multiwfn and saved in orca_freq.molden.chg

        Parameters:
            :param string path: path to where charge file is located

        Class variables:
            - self.charges = contains the RESP charges generated by Multiwfn
        """
        # In fragment mode the full structure has an OPT but no FREQ.
        stages = ('freq', 'opt') if self.hasMetal else ('opt',)
        if stage is not None:
            stages = (stage,)
        for stage in stages:
            stem = Path(path) / stage / f'orca_{stage}'
            for ending in ('.molden.chg', '.chg'):
                filepath = stem.with_suffix(ending)
                if filepath.is_file():
                    with filepath.open() as source:
                        rows = [line.split() for line in source if line.strip()]
                    self.charges = [[i, row[0], row[-1]] for i, row in enumerate(rows, 1)]
                    return
        raise FileNotFoundError(f'No ORCA RESP charge file found in {path}')

    def readMAP(self, path: str):
        """Read MCPB atom types by explicit PDB serial, excluding LINK records."""
        self.map = []
        with open(Path(path) / 'LIG_standard.fingerprint') as source:
            for line in source:
                fields = line.split()
                if fields and fields[0] != 'LINK':
                    self.map.append([int(fields[1]), fields[0], fields[-1]])
        self.map.sort(key=lambda entry: entry[0])

    def isMetal(self, string: str) -> bool:
        """
        checks if given string is a metal element or not

        Parameters:
            :param string string: string to check

        Class variables:

        Returns:
            - Bool - True if string is metal, False if it is not
        """
        if string.upper() in self.metalList:
            return True
        else:
            return False

    def prepareMCPB(self, inputfile: str):
        """
        Runs main PDB generation functionality of the XYZ class.

        Parameters:
            :param string inputfile: full path to xyz inputfile

        Class variables:
        """
        path = str(Path(inputfile).parent)
        self.readXYZ(inputfile)
        self.calculateDistanceMatrix()
        self.generateAdjacencyMatrix()
        self.generateLinkList()
        self.connectedCompponents()
        self.assignChain()
        self.createPDB()
        self.writePDBFiles(path)

    def remakeXYZ(self, path: str):
        """
        Creates new input.xyz file, with atom ordering suitable for further use with MCPB.py

        Parameters:
            :param string inputfile: full path to xyz inputfile

        Class variables:
        """
        if not self.connected:
            raise ValueError('Cannot write input.xyz without connectivity')
        # Keep the original precision for QM calculations, independent of
        # the 3-decimal PDB representation used by Amber.
        with open(Path(path) / 'input.xyz', 'w') as output:
            output.write(f'{len(self.atoms)}\nModified XYZ file for MCPB.py - PyConSolv\n')
            for group in self.connected:
                for atom in group:
                    xyz = ' '.join(f'{value:.14g}' for value in self.coords[atom])
                    output.write(f'{self.atoms[atom]:<2} {xyz}\n')

    def prepareInput(self, inputfile: str):
        """
        Analyze connectivity and create a structure properly organized for MCPB.py
        The atom names will be re-ordered and a map file will be created

        Parameters:
            :param string inputfile: full path to xyz inputfile

        Class variables:
        """
        path = str(Path(inputfile).parent)
        try:
            shutil.copyfile(inputfile, path + '/input.xyz.original')
        except:
            print('could not back up original file')
        self.readXYZ(inputfile)
        self.calculateDistanceMatrix()
        self.generateAdjacencyMatrix()
        self.generateLinkList()
        self.connectedCompponents()
        self.createPDB()
        self.remakeXYZ(path)

    def readFilenames(self, path: str):
        """
        Reads filenames from file. This is useful for restarting calculations

        Parameters:
            :param string path: full path to the folder containing the filenames.restart file

        Class variables:
        """
        f = open(path + '/filenames.restart', 'r')
        for line in f:
            self.filenames.append(line.strip())
        f.close()

    def writeFilenames(self, path: str):
        """
        writes filenames from file. This is useful for restarting calculations

        Parameters:
            :param string path: full path to the folder containing the filenames.restart file

        Class variables:
        """
        f = open(path + '/filenames.restart', 'w')
        for filename in self.filenames:
            f.write(filename + '\n')
        f.close()

    def writeMetalConnections(self, path: str):
        """
        Writes metal-atom connections to file. This is useful for restarting calculations

        Parameters:
            :param string path: full path to the folder containing the metalConnections file

        Class variables:
        """
        order = [atom for group in self.connected for atom in group]
        pdb_index = {atom: i for i, atom in enumerate(order)}
        with open(Path(path) / 'metalConnections', 'w') as output:
            for bond in self.metalBonds:
                first, _, second = bond.split()
                a, b = pdb_index[int(first)], pdb_index[int(second)]
                output.write(f'{a} @{self.atomtypes[b]} {b}\n')

    def writeConnections(self, path: str):
        """
        Writes initial atom ids for each chain to file. This is useful for restarting calculations

        Parameters:
            :param string path: full path to the folder containing the Connections file

        Class variables:
        """
        bondlen = 0
        f = open(path + '/Connections_old', 'w')
        f2 = open(path + '/Connections', 'w')
        for bond in self.connected:
            f.write(' '.join(str(x) for x in bond) + '\n')
            f2.write(' '.join(str(x) for x in range(0 + bondlen, len(bond) + bondlen)) + '\n')
            bondlen = bondlen + len(bond)
        f.close()
        f2.close()

