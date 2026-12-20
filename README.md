# PyConSolv

[![License](https://img.shields.io/badge/license-GPL3-blue)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1021%2Facs.jcim.3c00798-blue)](https://pubs.acs.org/doi/full/10.1021/acs.jcim.3c00798)

PyConSolv prepares metal complexes and organic solutes for molecular dynamics in explicit solvent. It also clusters trajectories and ranks representative structures.

## 1.1.0rc1

This branch is a release candidate. It adds unattended runs, multi-metal and fragment parametrization, CHARMM36 file generation and an optional [internal RESP engine](docs/resp.md). The [release checks](docs/validation.md) distinguish tests with real molecular data from tests of external program interfaces.

| Workflow | Output | Programs in addition to the Python package |
| --- | --- | --- |
| AMBER (default) | GAFF and MCPB.py parameters, dry and solvated topologies, equilibration and simulation inputs | ORCA, AmberTools, an MD engine and a charge engine |
| CHARMM36 | Solute and solvated PSF/PDB pairs, RTF and PRM additions | ORCA, Antechamber, local CGenFF, CHARMM parameter files, Packmol and a charge engine |
| Trajectory analysis | Cluster assignments, representatives and optional energy ranking | cpptraj, plus ORCA for energy calculations |

Both force fields default to Multiwfn RESP. The experimental internal engine uses ORCA's `orca_vpot`. CHARMM also offers a probe-water charge fit via `--charge-method water-interaction`.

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

## Run a calculation

Use one job directory per structure and set the molecular charge and multiplicity explicitly. PyConSolv prepares a reordered `input.xyz` in the input directory and keeps the original in `input.xyz.original`. Review the detected connectivity before production simulations.

```sh
pyconsolv complex.xyz --charge 0 --multiplicity 1 --cpu 8 --memory 3000
```

`--memory` or `-mem` sets ORCA `%maxcore` in **MB per core**. New jobs default to 2000. Eight cores at 3000 MB request about 24 GB before overhead. The default method is PBE0/def2-SVP with D4. Use `-d N` to omit the dispersion keyword, `--noopt` for a single point instead of full-structure optimization, and `--box` for solvent padding in ångströms.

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

### CHARMM36

```sh
export CHARMM_TOPPAR=/path/to/parameter-directory
pyconsolv complex.xyz --forcefield charmm --solvent Water --headless
```

The directory must contain `top_all36_cgenff.rtf`, `par_all36_cgenff.prm` and `toppar_water_ions.str`. Antechamber converts the organic ligand components for CGenFF. PyConSolv derives metal bonded terms from the ORCA Hessian. ParmEd assembles the topology and Packmol builds a TIP3P water box with 0.15 M NaCl and neutralizing ions.

Use `charmm_setup/system.{psf,pdb}` for the solute and `solvated.{psf,pdb}` for the box. Load the generated `system.rtf` and `system.prm` alongside the base force field. CHARMM stops at file preparation. Review ligand bond orders, CGenFF penalties, metal nonbonded parameters and charge states. Metal torsions and near-linear angles can have zero force constants. The implementation rejects incompatible geometries sharing an atom-type tuple. See [validation and limitations](docs/validation.md).

### Restarts and analysis

Rerun the same command in the same directory after correcting a failed job. Preserve the geometry, charge, spin, force field and fragment settings. The file `pyconsolv.restart` records progress using `setup`, `orca`, `antechamber`, `frcmod`, `multiwfn`, `mcpb`, `tleap`, `equilibration` or `DONE`. The `multiwfn` key also covers the internal fitter. A fragment job has its own checkpoint.

Existing ORCA inputs are preserved on restart. To raise memory after a frequency failure, edit `%maxcore` in `orca_calculations/freq/orca_freq.inp` and rerun. A successful manual restart must leave the normal termination footer and matching wavefunction and Hessian. Multiwfn mode regenerates missing Molden input using `orca_2mkl`.

```sh
pyconsolv sim-01 --analyze --headless --mask 1,2,6,10,11 --cluster kmeans --nosp
```

Omit `--nosp` to rank structures. An `analysis` object in the JSON file accepts `clusters`, `sieve`, `linkage`, `epsilon`, `minpoints`, `kdist` and `solvent` as applicable. For `--qmmm`, provide `method` and `atoms` in ORCA format, with optional `cpu`, `multiplicity`, `opt` and `iterations`.

## Citation

R. A. Talmazan and M. Podewitz, [PyConSolv: A Python Package for Conformer Generation of (Metal-Containing) Systems in Explicit Solvent](https://pubs.acs.org/doi/full/10.1021/acs.jcim.3c00798), *Journal of Chemical Information and Modeling* **63** (2023), 5400–5407.
