# PyConSolv

[![License](https://img.shields.io/badge/license-GPL3-blue)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1021%2Facs.jcim.3c00798-blue)](https://pubs.acs.org/doi/full/10.1021/acs.jcim.3c00798)

PyConSolv prepares metal complexes and organic solutes for molecular dynamics in explicit solvent. It also clusters trajectories and ranks representative structures.

## 1.1.0rc3

**[User manual](Manual/Manual_v1.1.md)** · [PDF](Manual/Manual_v1.1.pdf) · [Word](Manual/Manual_v1.1.docx) · [Backend guide](docs/backends.md)

PySCF and OpenMM are supported QM and MD backends. Select `--qm-backend pyscf` to run quantum calculations in Python, `--engine openmm` for dynamics, or both. Existing workflows default to ORCA and AMBER MD.

This release candidate supports unattended AMBER and CHARMM36 parametrization, [independent QM regions](docs/regions.md), an optional [internal RESP engine](docs/resp.md), [OpenMM dynamics and validation](docs/openmm.md) and [ligand torsion fits](docs/torsions.md). The [release checks](docs/validation.md) distinguish tests with real molecular data from tests of external program interfaces.

| Workflow | Output | Programs in addition to the Python package |
| --- | --- | --- |
| AMBER (default) | GAFF and MCPB.py parameters, dry and solvated topologies, equilibration and simulation inputs | PySCF or ORCA, AmberTools and an MD engine |
| CHARMM36 | Solute and solvated PSF/PDB pairs, RTF and PRM additions | PySCF or ORCA, Antechamber, local CGenFF, CHARMM parameter files and Packmol |
| Trajectory analysis | Cluster assignments, representatives and optional energy ranking | cpptraj, plus PySCF or ORCA for energies |

ORCA defaults to Multiwfn RESP. Internal RESP uses `orca_vpot` with ORCA and fits the density directly with PySCF. CHARMM with ORCA also offers a probe-water charge fit via `--charge-method water-interaction`.

## Installation

Use Python 3.10 or later. To install this candidate, run the following in a checkout of the `1.1` branch.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
pyconsolv --version
pyconsolv --help
```

The Python package pins NumPy below 2 for compatibility with older AmberTools environments. Keep AmberTools in a compatible environment when running other NumPy versions. Install the external programs separately. Make their executables available on `PATH`. The usual AMBER setup uses AmberTools 20 or newer, ORCA 5 or newer, Multiwfn 3.8 and AMBER MD. The interactive fragment viewer also needs Tk and a display.

### Try PySCF and OpenMM

From the checkout root, run these two independent examples without an external QM program or an AmberTools installation. The first optimizes water and computes a Hessian and RESP charges. The second validates a recorded cisplatin system and runs a short OpenMM simulation.

```sh
python -m pip install '.[pyscf,openmm]'
mkdir water-qm
cp docs/water.xyz water-qm/
pyconsolv water-qm/water.xyz --qm-backend pyscf --qm-only --headless \
  --method HF --basis '6-31g*' --cpu 1
cp -R tests/TestReference cisplatin-check
pyconsolv cisplatin-check --validate --openmm --config docs/openmm-smoke.json
```

Read `water-qm/orca_calculations/freq/pyscf.json`, `cisplatin-check/validation/report.json` and `cisplatin-check/openmm/report.json`. The historical QM folder name is shared by both backends. Building a new topology still requires the tools in the table above.

## Run a calculation

Use one job directory per structure and set the molecular charge and multiplicity explicitly. PyConSolv prepares a reordered `input.xyz` in the input directory and keeps the original in `input.xyz.original`. Review the detected connectivity before production simulations.

```sh
pyconsolv complex.xyz --charge 0 --multiplicity 1 --cpu 8 --memory 3000
```

`--memory` or `-mem` sets ORCA `%maxcore` in **MB per core**. New jobs default to 2000. Eight cores at 3000 MB request about 24 GB before overhead. ORCA defaults to PBE0/def2-SVP with D4. PySCF defaults to gas-phase PBE0/def2-SVP without dispersion. For PySCF the product of cores and memory is a soft budget in MB. Use `-d N` to omit the dispersion keyword, `--noopt` for a single point instead of full-structure optimization, and `--box` for solvent padding in ångströms.

AMBER prepares simulation files after equilibration. Use `--engine gromacs` to select the GROMACS route. AMBER restraints use `--restraint` or `--cartesianrst` and `--cartesianrststr`. Run each example below in its own directory.

### Headless jobs and multiple metals

`--headless` disables the review window, Tk charge assignment and terminal questions. `--config job.json` also enables headless mode. The configuration supplies answers that would otherwise require interaction. Paths in it resolve relative to the JSON file. For a complete command file, pass `pyconsolv @job.args` with one argument per line, including the input filename and options.

The file below assigns formal charges to cisplatin, using the atom order in [the reference XYZ](tests/TestReference/input.xyz). Copy the XYZ into a clean job directory first.

```json
{
  "fragment_charges": {"PT": 2, "B": 0, "C": 0, "D": -1, "E": -1}
}
```

```sh
pyconsolv cisplatin.xyz --config job.json --charge 0 --cpu 4 --memory 3000
```

AMBER uses PDB basenames for charge assignment. One component defaults to the molecular charge. For multiple components, specify every integer charge and check that they sum to `--charge`. The program lists the required names if the map is incomplete. Metal residues come first. Repeated metals receive separate names, such as `CU` and `M2`. For the idealized copper acetate dimer in the regression suite the map is `{"CU":2,"M2":2,"C":-1,"D":-1,"E":-1,"F":-1}`. Bond detection uses distance thresholds. Inspect metal–metal distances and bridging ligands, especially when optimization changes the coordination sphere.

| Optional JSON settings | Meaning |
| --- | --- |
| `counterion`, `counterion_count` | Explicit AMBER ion and positive integer count, e.g. `"Cl-"` and `2`. Omit to keep the default tleap behavior. A custom ion also needs `ion_xyz` and `ion_charge`. |
| `solvent_xyz`, `epsilon`, `refrac` | Inputs for `--solvent custom`. Set `save_solvent` to a new directory to export parameters. Use `load_solvent` with that directory on later jobs. |
| `restraints` | With `--restraint`, supply a list such as `[{"atoms":[1,3],"offset":0,"force":30,"width":0}]`. Use two to four distinct one-based atom IDs in the original XYZ. |
| `overwrite` | Defaults to false. On a fresh setup, true allows replacement of the working input and removal of the generated ORCA, MCPB, equilibration and simulation directories. |
| `substructure` | Settings specific to the capped fragment, including its own `fragment_charges` map when different from the full structure. |

Large polyatomic ions can cause tleap to demand substantially more space than expected. Inspect the final solvent box, density and ion count before equilibration.

### Substructure parametrization

```sh
pyconsolv complex.xyz --fragment --radius 4.0 --fragment-charge 0 --fragment-multiplicity 1
```

The fragment includes the neighborhoods of all detected metals, local rings and atoms needed to define coordination angles. Boundary atoms become hydrogen caps. Inspect `substructure/substructure.xyz` and verify the capped model's charge and spin, which otherwise default to the full system's values. Fragment hydrogens relax before the frequency calculation. The full structure still needs an optimization or single point and full-system charges. Only the fragment needs the costly Hessian. AMBER transfers metal bonds and angles by mapped atom identity. CHARMM uses the fragment Hessian with the full-system atom types. If the mapping fails, inspect the connectivity and try a larger fragment in a fresh directory.

### Two metal sites separated by an MM linker

Use `--plan-regions` to see which atoms enter each QM calculation. From the repository root, try the [platinum dimer](tests/Testfiles/diplatinum.xyz) and [sample job](docs/diplatinum.json).

```sh
mkdir pt-example
cp tests/Testfiles/diplatinum.xyz docs/diplatinum.json pt-example/
cd pt-example
pyconsolv diplatinum.xyz --plan-regions --config diplatinum.json
```

At 4 Å this gives two 14-atom models including one cap each. Atoms 7–30 stay in the MM linker. Inspect `regions/preview/plan.json` and the capped XYZ files. To change the selection interactively, run `pyconsolv diplatinum.xyz --edit-regions edited.json --config diplatinum.json`. Check the charge, spin and residue names again after any changes.

Start the [independent calculations](docs/jobs.md) in this directory when the external programs are available.

```sh
pyconsolv diplatinum.xyz --independent --config diplatinum.json --workers 2 --cpu 4 --memory 3000 --cache ../cache
```

Each site gets its own hydrogen relaxation, Hessian and metal parameters. Geometrically overlapping regions merge. Use a single group and include the relevant bridge atoms for coupled sites. The default still uses full-system QM for charges. To avoid a full-system calculation, supply mapped MM charges and add [`--regional-resp`](docs/charges.md). With this option the full structure retains its input coordinates. Add `--embedding` to include the static field of the surrounding atoms. Use `--scheduler slurm` for cluster jobs. The full assembly runs on the controller.

### CHARMM36

```sh
export CHARMM_TOPPAR=/path/to/parameter-directory
pyconsolv complex.xyz --forcefield charmm --solvent Water --headless
```

The directory must contain `top_all36_cgenff.rtf`, `par_all36_cgenff.prm` and `toppar_water_ions.str`. Antechamber converts the organic ligand components for CGenFF. PyConSolv derives metal bonded terms from the QM Hessian. ParmEd assembles the topology and Packmol builds a TIP3P water box with 0.15 M NaCl and neutralizing ions.

Use `charmm_setup/system.{psf,pdb}` for the solute and `solvated.{psf,pdb}` for the box. Load the generated `system.rtf` and `system.prm` alongside the base force field. CHARMM stops at file preparation unless you select OpenMM. Review ligand bond orders, CGenFF penalties, metal nonbonded parameters and charge states. Metal torsions use zero-force placeholders. Linear bends use two transverse projections. The implementation rejects incompatible geometries sharing an atom-type tuple. See [validation and limitations](docs/validation.md).

### Validation, OpenMM and torsion scans

Install the OpenMM backend with `python -m pip install '.[openmm]'` from the repository root. For a finished job, `pyconsolv job-directory --validate` reports dry geometry deviations, coordination and harmonic frequencies. A matching full-system Hessian enables the QM frequency comparison. `pyconsolv job-directory --openmm` minimizes the solvated system by default. Set the step count and other [OpenMM options](docs/openmm.md) in a JSON file for dynamics. Add `-ff charmm` for CHARMM directories. For a new calculation, `--engine openmm` selects this route after topology generation.

Use [`pyconsolv torsions`](docs/torsions.md) to prepare ligand scans, run or resume ORCA optimizations and fit periodic terms after subtracting the MM energy. The fit writes parameters for review and a CSV energy profile. Apply the replacement terms before rebuilding the topology.

### Counterion box size

For a polyatomic counterion (for example BARF-), tleap can reserve a very
large initial volume before adding the requested `--box` padding. Inspect
the final cell dimensions and solvent count before equilibration. Reducing
padding alone may leave a large box. PyConSolv does not change the requested
padding or replace the ion. See [the user report](https://github.com/PodewitzLab/PyConSolv/issues/75).

### Restarts and analysis

Rerun the same command in the same directory after correcting a failed job. Preserve the geometry, charge, spin, force field and fragment settings. The file `pyconsolv.restart` records progress using `setup`, `orca`, `antechamber`, `frcmod`, `multiwfn`, `mcpb`, `tleap`, `equilibration` or `DONE`. The legacy `orca` and `multiwfn` keys also cover PySCF and internal RESP. A fragment job has its own checkpoint.

To select a specific ORCA installation, set the absolute executable path before starting the job.

```sh
export PYCONSOLV_ORCA="/opt/ORCA 6/orca"
```

This setting takes precedence over PATH. Keep required companions such as
`orca_2mkl` or `orca_vpot` beside the resolved executable. An explicit installation
will not silently pick a missing helper from another version. Unset the variable
to return to PATH discovery. On manual restart keep the input deck and geometry
unchanged after the calculation finishes. Older GBW, XYZ or Hessian timestamps
can trigger a fresh calculation.

Existing ORCA inputs are preserved on restart. To raise memory after a frequency failure, edit `%maxcore` in `orca_calculations/freq/orca_freq.inp` and rerun. A successful manual restart must leave the normal termination footer and matching wavefunction and Hessian. Multiwfn mode regenerates missing Molden input using `orca_2mkl`.

```sh
pyconsolv sim-01 --analyze --headless --mask 1,2,6,10,11 --cluster kmeans --nosp
```

For OpenMM DCD input and restart instructions, see the [OpenMM guide](docs/openmm.md). Omit `--nosp` to rank structures. An `analysis` object in the JSON file accepts `clusters`, `sieve`, `linkage`, `epsilon`, `minpoints`, `kdist` and `solvent` as applicable. For `--qmmm`, provide `method` and `atoms` in ORCA format, with optional `cpu`, `multiplicity`, `opt` and `iterations`.

## Maintaining the manual

Edit [the Markdown source](Manual/Manual_v1.1.md), then run `python tools/build_manual.py` with Pandoc 3, python-docx and LibreOffice installed. Check the generated PDF and Word files before committing all three editions. The [1.0.6.3 manual](Manual/Manual_v1.0.6.3.pdf) remains available for earlier installations.

## Citation

R. A. Talmazan and M. Podewitz, [PyConSolv: A Python Package for Conformer Generation of (Metal-Containing) Systems in Explicit Solvent](https://pubs.acs.org/doi/full/10.1021/acs.jcim.3c00798), *Journal of Chemical Information and Modeling* **63** (2023), 5400–5407.


### Inspecting fragments

Use **View 3D** in the charge assignment or substructure review window to
rotate the original coordinates. Labels use local one-based indices. PDB bonds
are perceived by RDKit. XYZ previews show atomic positions. Check the generated fragment names before setting `fragment_charges`.
The fragment namer reserves single-atom symbols before assigning ligand
names, including B whenever boron occurs. Aliases such as M2 are residue
names only. PDB element columns and MOL2 atom types retain their own identities.
For connectivity the bundled table uses the [Mantina et al. boron radius](https://pmc.ncbi.nlm.nih.gov/articles/PMC3658832/#T12)
of 1.92 angstroms. Check inferred bonds, particularly near metals. Boron is
not treated as an MCPB metal.

### Supplying parameters for multiple isolated atoms (AMBER)

Use the optional `atom_parameters` object in the same JSON as
`fragment_charges`. Keys refer to generated **residue names**, not element
names or atom numbers. Read `MCPB_setup/filenames.restart` and the corresponding
PDB files to identify them. The following example illustrates the format with
synthetic test values. Replace them with validated parameters before simulation.

```json
{
  "fragment_charges": {"A": -1, "B": -1},
  "atom_parameters": {
    "A": {"element": "Cl", "type": "Z1", "mass": 35.45, "rmin_half": 2.0, "epsilon": 0.1},
    "B": {"element": "Cl", "type": "Z2", "mass": 35.45, "rmin_half": 2.1, "epsilon": 0.2}
  }
}
```

- Each entry targets one isolated nonmetal atom in the ligand graph.
  Use the canonical element spelling, mass in Da, AMBER Rmin/2 in angstroms
  (not sigma), and well depth epsilon in kcal/mol. Charges still follow the
  standard fragment-charge and RESP workflow.
- Choose unused one- or two-character types. Avoid X and M/Y prefixes.
  Reuse a type only for identical definitions. Check for collisions with
  loaded force fields. The supplied sites bypass parmchk2 and ligand cache
  lookup. Other fragments follow the normal pipeline.
- Provide separate maps inside `substructure` or each `regions` entry when
  needed. Labels are local to each model. Start in a fresh directory after
  changing parameters or when migrating a job with formerly colliding names.
- These settings supply mass and nonbonded terms only. Metal centers still
  use MCPB. Covalently bound atoms in a multi-atom ligand still require a
  force field with the appropriate bonded terms.

### Solvation analysis

For a separate solvent analysis run the following command on the **solvated**
AMBER topology and matching periodic trajectory with cpptraj on PATH.

```sh
python -m PyConSolv.solvation LIG_solv.prmtop sim-01.nc \
    --solute :1-3 --solvent :WAT --inner 3.4 --outer 5.0 --cutoff 12 --output hydration
```

Replace the example masks with disjoint residue names or numbers from your
topology. Check that both masks select atoms and the imaged solute is compact.
Use one residue per solvent molecule. Distances are in angstroms. Choose shell
boundaries appropriate to your solvent and a cutoff consistent with the box.
The output directory must be new.

- `shells.dat` contains per-frame [watershell](https://amberhub.chpc.utah.edu/watershell/) counts at both cutoffs.
- `interaction.dat` contains [LIE](https://amberhub.chpc.utah.edu/lie/) electrostatic and van der Waals terms in kcal/mol for **all** selected solvent within the energy cutoffs. These are cutoff-dependent interaction energies, not binding free energies or full PME energies.
- Add `--snapshots` to write one [mask](https://amberhub.chpc.utah.edu/mask/) PDB per frame showing the solute and whole first-shell solvent residues. Try a short trajectory first. The distance selection uses autoimaged coordinates.
- Review `solvation.in` and `cpptraj.log` for the exact commands, masks and warnings. Shell membership can change from frame to frame.
