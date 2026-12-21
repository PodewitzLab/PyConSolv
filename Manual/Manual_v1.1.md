# PyConSolv 1.1 user manual

**Release candidate 1.1.0rc3**

21 December 2026

PyConSolv builds molecular mechanics (MM) models for metal complexes and organic solutes, prepares solvated simulations and groups trajectory frames into conformers. This guide follows the [1.1 branch](https://github.com/Lapsis-glitch/PyConSolv/tree/1.1). Its examples assume a Unix shell.

### 1. Choose the calculation

| Your goal | Start here |
| --- | --- |
| See which atoms enter each quantum calculation | Install the package in Section 2, then preview the example below. |
| Run PySCF without ORCA | Try the water calculation in Section 13. |
| Parametrize the whole molecule | Use AMBER in Section 3 or CHARMM36 in Section 4. |
| Reduce the cost of a metal Hessian | Compare the three models in Section 5. |
| Keep the linker entirely in MM | Plan separate regions in Section 5 and supply charges in Section 6. |
| Run on a cluster or resume a job | Check resources, caching and Slurm in Section 7. |
| Check a force field or fit torsions | Use OpenMM in Section 8 and ligand scans in Section 9. |
| Analyze a trajectory or recover a run | See Section 10 for clustering, Section 11 for options and Section 12 for errors. |

### First result without external chemistry programs

From the repository root, copy the [platinum dimer](../tests/Testfiles/diplatinum.xyz) and [job settings](../docs/diplatinum.json) into a fresh directory. This preview needs only the Python package and its dependencies.

```sh
mkdir pt-example
cp tests/Testfiles/diplatinum.xyz docs/diplatinum.json pt-example/
cd pt-example
pyconsolv diplatinum.xyz --plan-regions --config diplatinum.json
```

Open `regions/preview/plan.json`. At the default 4 Å radius you should see **two capped models and 24 MM-only atoms**. Inspect the two XYZ files alongside the plan. No ORCA job has started.

The molecule is an idealized connectivity test. Review each site’s electronic state, coordination and cuts before using the same procedure on a research system.

## 2. Install and check the environment

Use Python 3.10 or later. These commands create a separate environment for the release candidate. Keep the checkout if you want to run the tutorials.

```sh
git clone --branch 1.1 https://github.com/Lapsis-glitch/PyConSolv.git
cd PyConSolv
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
python -m pip check
pyconsolv --version
```

Expect `PyConSolv 1.1.0rc3` for this edition. Install the optional dynamics and validation backend with `python -m pip install '.[openmm]'`. The package pins NumPy below 2. Keep any external AmberTools environment compatible with its own dependencies.

### Which programs do you need?

| Task | Additional software |
| --- | --- |
| Preview or edit regions | The editor needs an interactive Matplotlib backend and a display. The original fragment viewer uses Tk. |
| Geometries and force constants | ORCA on `PATH` or PySCF from Section 13. Check basis and ECP coverage for each element. |
| RESP charges | Multiwfn and `orca_2mkl` for default ORCA jobs. Internal RESP uses `orca_vpot` or the PySCF density. |
| AMBER setup and dynamics | AmberTools including Antechamber, Parmchk2, MCPB.py and tleap. Standard equilibration uses AMBER MD. GROMACS and OpenMM are alternatives. |
| CHARMM36 setup | Antechamber, a local CGenFF executable, CHARMM base files and Packmol. |
| Analysis or torsions | CPPTRAJ for clustering. ORCA or PySCF for energies and scans. OpenMM for MM energy subtraction. |

### Check the active environment

Run `command -v orca` and repeat it for each program you need, for example `command -v MCPB.py`. Check the same environment on compute nodes. The Python installer does not install these external chemistry programs.

Run each calculation in its own directory. Keep an untouched source XYZ with explicit hydrogens, one element and three Cartesian coordinates in ångströms per atom.

## 3. Parametrize cisplatin with AMBER

The [cisplatin fixture](../tests/TestReference/input.xyz) contains 11 atoms. The metal and four ligands form five AMBER residues. The molecular charge is zero and the multiplicity is one. Start from the repository root in a fresh directory.

```sh
mkdir cisplatin-amber
cp tests/TestReference/input.xyz cisplatin-amber/cisplatin.xyz
cp docs/cisplatin.json cisplatin-amber/job.json
cd cisplatin-amber
pyconsolv cisplatin.xyz --config job.json --charge 0 \
  --multiplicity 1 --cpu 4 --memory 3000
```

### What the job file means

The [example job](../docs/cisplatin.json) assigns integer fragment charges by PDB basename. Check these names for your own molecule. Residue names depend on connectivity and ordering.

```json
{
  "fragment_charges": {"PT": 2, "B": 0, "C": 0, "D": -1, "E": -1}
}
```

Here `PT` is Pt(II), `B` and `C` are neutral ammines, and `D` and `E` are chloride ligands. The sum must equal `--charge`. The partial charges for the final topology come from a separate fit. Two atoms of the same metal can have distinct residue names such as `PT` and `M2`.

### Follow the calculation

| Directory | What to inspect |
| --- | --- |
| `orca_calculations` | Check the optimized structure in `opt` and the Hessian in `freq`. Confirm four Pt contacts. |
| `MCPB_setup` | Check `chargeMap.dat`, the fingerprint and metal parameters. Match each `LIG_dry` or `LIG_solv` topology to its coordinate file. |
| `equilibration` | Check minimization and heating logs for instability and changes in the coordination sphere. |
| `simulation` | Review `simulation.in` and `run-simulation.sh` before starting production. |

The default route prepares production inputs after equilibration. Production starts separately. Review the generated launcher for the available hardware. Use `--engine openmm` to run a new job with OpenMM.

## 4. Prepare a CHARMM36 system

Use the same cisplatin geometry in a separate directory. Set `CHARMM_TOPPAR` to the directory that holds your licensed or locally installed base parameter files. Run the following from the repository root after replacing the example path.

```sh
export CHARMM_TOPPAR=/path/to/parameter-directory
mkdir cisplatin-charmm
cp tests/TestReference/input.xyz cisplatin-charmm/cisplatin.xyz
cd cisplatin-charmm
pyconsolv cisplatin.xyz --forcefield charmm --solvent Water \
  --charge 0 --multiplicity 1 --headless --cpu 4 --memory 3000
```

The required files are `top_all36_cgenff.rtf`, `par_all36_cgenff.prm` and `toppar_water_ions.str`. Keep the same base files when loading the resulting system.

### How the parameters are assembled

Antechamber converts the organic ligand components for CGenFF. PyConSolv assigns distinct metal types and projects the QM Hessian onto metal bonds and angles. A linear bend uses two perpendicular bending directions. Metal torsions have zero-force placeholders. Review them before production.

RESP is the default. The alternative `--charge-method water-interaction` uses QM probe-water calculations and needs suitable polar sites. It cannot be combined with internal or regional RESP. Check ligand bond orders, atom naming, oxidation states and any high CGenFF penalties.

### Load the outputs together

| Files under `charmm_setup` | Purpose |
| --- | --- |
| `system.psf` and `system.pdb` | Dry solute topology and coordinates. |
| `solvated.psf` and `solvated.pdb` | Packmol water box with ions. Check the box and total charge. |
| `system.rtf` and `system.prm` | Generated additions to load alongside the base force field. |

CHARMM setup currently uses TIP3P water with a default 0.15 M NaCl concentration and neutralizing ions. It stops after file preparation unless you select OpenMM. GROMACS and the AMBER restraint options are unavailable on this route.

To validate the dry model in the current directory, run `pyconsolv . -ff charmm --validate`. See Section 8 for interpreting the report.

## 5. Choose the QM regions

A metal can sit far from a second site in the same molecule. Decide whether the intervening ligand can stay in MM by checking the bonding and the expected electronic coupling.

![Heavy-atom projection of the two platinum sites. Dashed lines mark the bonds cut at 4 Å.](../docs/diplatinum-regions.png)

The diagram shows the heavy atoms of the [decane-1,10-diamine example](../docs/regions.md). At 4 Å the cuts run from atom 4 to 7 and from 31 to 28. Each capped region contains one Pt, two chlorides and both nitrogen donors. Atoms 7 through 30 stay outside both Hessians.

| Mode | Where the Hessian is calculated |
| --- | --- |
| Full system | One calculation for the complete metal complex. |
| `--fragment` | One capped model containing the neighborhoods of all metals. Distant pieces share one charge and spin. |
| `--independent` | One calculation per resulting region. Each model can have its own charge, spin, method, basis and dispersion. |

### Inspect or change the selection

In `pt-example`, run the first command on a machine with a display. Rotate the structure, select a metal, adjust the radius and inspect the caps. Use **Include**, **Exclude** or **Group**, then save. The second command also works headlessly with a hand-edited JSON file.

```sh
pyconsolv diplatinum.xyz --edit-regions edited.json \
  --config diplatinum.json
pyconsolv diplatinum.xyz --plan-regions --config edited.json
```

IDs start at 1 on the first coordinate row of the original XYZ. Overlaps, direct bonds and shared cap sites trigger merging. At 8 Å this example becomes one 50-atom model. Combine the settings for merged groups before running.

For coupled sites, put both IDs in one `metals` list and include the relevant bridge atoms. Grouping alone at 4 Å still leaves two disconnected pieces. Geometry alone cannot establish electronic independence.

## 6. Decide how to fit charges

Independent Hessians still use a full-system charge calculation by default. Choose the charge model separately. In particular, `--noopt` requests a full single point whenever full-system RESP is active.

| Choice | Calculation and inputs |
| --- | --- |
| Default RESP | Multiwfn fits the full structure using ORCA output converted by `orca_2mkl`. |
| `--resp-engine internal` | Python fits the potential from PySCF or ORCA with a total-charge constraint. |
| `--regional-resp` | Each capped site gets its own fit. The full structure keeps its input coordinates and the linker keeps the supplied MM charges. |
| `--embedding` | Each local QM job sees the fixed field of surrounding atoms. This can be used with either charge scope. |

### Prepare the MM charge array

Start with the unmodified `diplatinum.json` in `pt-example`. Supply a text file named `charges.txt` with one compatible partial charge in units of e per original XYZ atom. This example requires **50 values**, including hydrogens and metals. Do not append the two cap charges. Check the atom order before conversion.

```python
import json
from pathlib import Path

job = json.loads(Path("diplatinum.json").read_text())
values = Path("charges.txt").read_text().splitlines()
job["mm_charges"] = [float(q) for q in values]
Path("embedded.json").write_text(json.dumps(job, indent=2))
```

Run the job from the shell.

```sh
pyconsolv diplatinum.xyz --config embedded.json --independent \
  --regional-resp --embedding --workers 2 --cpu 4 --memory 3000
```

The sum of capped-model charges and charges on MM-only atoms must match the molecular charge within 0.0001 e. Each cap’s fitted charge transfers to its retained anchor. Check `regions/assembled.molden.chg` against the original XYZ and verify atoms 7–30 retain their supplied charges.

Embedding redistributes a boundary atom’s charge among its external neighbors for the field only. Inspect `environment.pc`. See the [boundary rules](../docs/charges.md) and [internal RESP limitations](../docs/resp.md). Compare fits at more than one radius before relying on them.

## 7. Run local or Slurm jobs

Start in a fresh copy of the platinum example. This command uses two local workers, full-system RESP and an optional shared cache. Use a private cache directory outside the calculation.

```sh
pyconsolv diplatinum.xyz --independent --config diplatinum.json \
  --workers 2 --cpu 4 --memory 3000 --cache ../cache
```

Each worker runs one region at a time. Two concurrent jobs at four cores and 3000 MB per core need eight cores and about 24,000 MB of QM working memory, plus overhead. The default is one worker. Slurm allocates one threaded task for PySCF and one task per core for ORCA.

### Submit regions to Slurm

Add the following fields at the top level of a copy of `diplatinum.json` and save it as `cluster.json`. Keep the existing `regions` and `fragment_charges`. Replace the partition name and choose a suitable time limit.

```json
{
  "scheduler": "slurm",
  "workers": 2,
  "slurm": {
    "partition": "chem",
    "time": "12:00:00",
    "poll_seconds": 30
  }
}
```

Submit the job from the shell.

```sh
pyconsolv diplatinum.xyz --independent --config cluster.json \
  --cpu 4 --memory 3000
```

Each site gets its own `sbatch` job. The controller waits and runs the full assembly, including any full-system QM work. Run it where that work is permitted. Make the same Python environment, programs, working paths and cache available on the compute nodes.

### Recover and reuse results

Read `regions/site-001/regional.log` for the first job. Repeat the original command after an interruption. PyConSolv checks pending IDs and verifies completed files. It reports whether each site ran, resumed or came from cache.

Exact matches can reuse regional outputs, AMBER ligand files and CGenFF streams. Use a new cache after changes to external parameter data or libraries. Read the [Slurm recovery guide](../docs/jobs.md) before intervening in pending jobs.

## 8. Validate a model and run OpenMM

You can check the recorded cisplatin system before running your own QM job. Install the OpenMM extra from Section 2. Run these commands from the repository root. They copy the recorded data so generated files stay outside the reference directory.

```sh
cp -R tests/TestReference cisplatin-check
pyconsolv cisplatin-check --validate
pyconsolv cisplatin-check --openmm --config docs/openmm-smoke.json
```

### Interpret the dry validation

Read `cisplatin-check/validation/report.json`. Verify the reference path and the `converged` flag before interpreting the spectrum. Inspect the coordination distances and angles for each metal. A missing topology bond cannot appear in this list.

| Diagnostic | Recorded cisplatin example |
| --- | --- |
| Aligned all-atom RMSD | About 0.096 Å after dry minimization. |
| Bond length RMSE | About 0.053 Å across topology bonds. |
| Frequency RMSE | About 180 cm⁻¹ against the recorded ORCA Hessian. Frequencies are paired by sorted order. |

These numbers describe a test fixture. Set acceptance criteria for your own chemical system. Without a matching full Hessian the report contains only MM frequencies. For a regional fit the reference coordinates may be the original input. Use `"validation": {"frequencies": false}` for geometry alone, especially above the default limit of 150 atoms.

### Inspect the short dynamics run

The [example settings](../docs/openmm-smoke.json) use the CPU platform, up to 150 minimization iterations and 20 steps of 1 fs in the solvated box. Check `openmm/log.csv` for finite energies and inspect `final.pdb`. This run checks execution. It is too short to establish equilibration.

With no settings, `--openmm` minimizes the solvated topology and stops. A positive step count adds fixed-volume Langevin dynamics. For a nonperiodic dry system set `"dry": true` inside `openmm`. For CHARMM add `-ff charmm` and supply the base files.

To continue, set `openmm.resume_from` to the previous run directory and `openmm.output` to a fresh directory. Set `steps` to the additional length. Keep the same system and platform. See the [checkpoint guide](../docs/openmm.md).

## 9. Fit ligand torsions

Use a connected ligand with explicit hydrogens and a matching dry MM topology. A 3D MOL or SDF file preserves the bond graph. For XYZ input, check the bonds that RDKit infers. Number atoms in the same order as the dry topology.

### Prepare a relaxed scan

For an n-butane molecule saved as `butane.sdf`, automatic selection finds the central C–C rotor. A 15° grid gives 24 points. Use a new directory for every scan definition.

```sh
pyconsolv torsions prepare butane.sdf scan --qm-backend pyscf \
  --method PBE0 --basis def2-SVP --cpu 4 --memory 2000
pyconsolv torsions run scan
```

Check `scan/scan.json` for the selected quartets and backend. Repeat `run` to resume. To specify a quartet, use `--dihedral 1 2 3 4` with the appropriate one-based ligand IDs. The method holds the selected dihedral fixed and relaxes the remaining degrees of freedom.

For ORCA, omit `--qm-backend pyscf` and put the method, basis and dispersion together in the scan’s `--method` string. This differs from the main parametrization command. Inspect optimized frames for broken bonds and abrupt conformational changes.

### Subtract the MM baseline

Choose the command matching your prepared ligand directory. The fitter uses OpenMM to evaluate the QM geometries with the selected proper terms zeroed. It fits the residual energies to periodic terms shared by all occurrences of the selected atom types.

```sh
pyconsolv torsions fit scan amber-job --order 3 --max-rmse 2
pyconsolv torsions fit scan charmm-job --forcefield charmm
```

The error threshold is in kcal/mol. Inspect `profile.csv` for incorrect barriers or minima. The fitted file is `amber_fit/torsions.frcmod` or `charmm_fit/torsions.prm` under the scan directory. Replace the old terms in a working copy and rebuild the topology. Loading both sets would double count the fitted interactions.

The [torsion tutorial](../docs/torsions.md) includes a complete eight-point hydrogen peroxide scan. This workflow targets acyclic ligand rotors. It does not fit metal coordination torsions or ring puckering.

## 10. Analyze a trajectory

Start in a completed AMBER `simulation` directory with `sim-01.nc`, both topologies and the `solvent` file. The alignment mask uses topology atom IDs. Choose a rigid part of the solute. The example uses the heavy atoms of the cisplatin fixture.

```sh
pyconsolv sim-01 --analyze --headless --mask 1,2,6,10,11 \
  --cluster kmeans --nosp
```

For the OpenMM example, start in the directory containing `cisplatin-check`. Use the generated DCD and its matching report and topology. Use a longer trajectory for clustering. The [small test configuration](../docs/cluster-smoke.json) selects two clusters from four frames for file checks only.

```sh
pyconsolv cisplatin-check/openmm/trajectory.dcd --engine openmm \
  --analyze --mask 1,2,6,10,11 --cluster kmeans --nosp \
  --config docs/cluster-smoke.json
```

### Set clustering parameters

CPPTRAJ performs the alignment and clustering. Put the algorithm settings inside the `analysis` object in a job JSON file, then pass `--config`. The defaults for `clusters` and `sieve` are both 10. Reduce them for short trajectories.

| `--cluster` value | Settings inside `analysis` |
| --- | --- |
| `kmeans` | `clusters` and `sieve` |
| `hierarchical` | `clusters`, `sieve` and `linkage`. Choose `averagelinkage`, `linkage` or `complete`. |
| `dbscan` | Supply `minpoints`, `epsilon` and `kdist`. |
| `dpeaks` | Supply `epsilon`. |

### Rank representative structures

Inspect `summary.dat` and the representative PDBs. Omit `--nosp` on a fresh analysis to calculate energies. With PySCF, specify `--qm-backend pyscf` and the representative’s charge, multiplicity, method and basis. With ORCA, check `orca_sp.inp`. Read absolute energies in hartree and relative energies in kJ/mol from `cluster_ranking.dat`.

For AMBER QM/MM ranking, use ORCA with `--qmmm` and `orca_mm`. Specify `analysis.method` and `analysis.atoms`. The latter uses **zero-based** ORCA atom IDs, for example `"0:10"`. Verify a neutral solvated system and the QM selection.

## 11. Command and configuration reference

Run `pyconsolv --help` for the installed options and `pyconsolv torsions --help` for the separate scanning commands. Choose the QM engine, force field and dynamics engine independently.

| Option | Default and meaning |
| --- | --- |
| `--qm-backend` | `orca` or `pyscf`. The latter uses internal RESP. |
| `-ff`, `--forcefield` | `amber` or `charmm`. |
| `-e`, `--engine` | `amber`, `gromacs` or `openmm`. CHARMM prepares files by default. |
| `-c`, `-mult` | Molecular charge 0 and multiplicity 1. Set both for each new molecule. |
| `-m`, `-b`, `-d` | PBE0 and def2-SVP. ORCA adds D4 unless you pass `-d N`. PySCF uses no dispersion correction. |
| `-p`, `-mem` | 12 cores and 2000 MB per core. Each worker receives these resources. |
| `-s`, `-box` | Water and 10 Å padding. PySCF uses gas phase unless you supply `pyscf.epsilon`. |
| `-r`, `--radius` | 4 Å for the fragment and regional modes. |
| `--headless` | Disable prompts and review windows. `--config` also enables headless mode. |
| `--qm-only` | Run the full geometry, Hessian and RESP stages without topology generation. See Section 13. |

### Keep a reusable job definition

A JSON job file contains settings such as `fragment_charges`, `regions`, `pyscf`, `openmm` and `validation`. Paths in it resolve from the JSON file. The presence of an `openmm` or `validation` section alone does not start those actions.

For repeatable CLI options use `pyconsolv @job.args`. Put one argument per line, including the input filename. These paths resolve from your working directory.

AMBER accepts a `restraints` list with `--restraint`. Each entry contains two to four original atom IDs, an offset, a force constant and a width. Check the [headless settings](../README.md#headless-jobs-and-multiple-metals) for counterions, custom solvents and restraints.

## 12. Resume and troubleshoot

Preserve the original XYZ, configuration and working folders. On restart use the same command. A file named `pyconsolv.restart` records the last completed stage. The names `orca` and `multiwfn` also identify the corresponding stages for PySCF and internal RESP.

| Symptom | What to check |
| --- | --- |
| The calculation asks for input | Pass `--headless` or `--config`. Supply each missing answer and check that all AMBER residues have integer charges. |
| Two regions became one | Look for a common donor, joined selections or shared boundary atoms. Combine the settings for the final model. |
| The charge budget fails | Compare original IDs, capped charges and remaining MM charges. Check protonation and the cut location. |
| ORCA ran out of memory | Check per-core allocation. For a standard restart, review the existing `%maxcore` in the failed input deck. |
| PySCF reports stale files | Check the structure, version and model settings. Use a new directory after changing chemistry. |
| A Slurm job seems lost | Inspect the job ID and pending record. Check the scheduler before submitting a second copy. |
| The validation report lacks QM modes | Supply a full reference XYZ and matching Hessian. A capped Hessian covers only part of the topology. |
| OpenMM refuses to resume | Check the original report, topology, platform, integration settings and checkpoint. Use a fresh output directory. |

The `overwrite` option can remove previous generated directories during setup. Use separate working copies for experiments. Move a known-good result to safety before trying to recover an incomplete calculation.

### Reporting and citation

For reproducibility, retain the exact command, program versions, inputs, atom maps, force-field sources and validation reports. See the [release checks](../docs/validation.md) for what has been tested.

Please cite R. A. Talmazan and M. Podewitz, [PyConSolv](https://doi.org/10.1021/acs.jcim.3c00798), *Journal of Chemical Information and Modeling* **63** (2023), 5400–5407. The original manual credits Hannah Schmitz, Maren Podewitz, Paul Csepan and Radu Alexandru Talmazan.

## 13. Run PySCF without ORCA

PySCF is a supported QM backend. Use it for single points, geometry optimization, Hessians, internal RESP, independent sites, relaxed torsion scans and dry representative ranking. OpenMM is the supported Python backend for validating and simulating prepared AMBER and CHARMM systems.

### Run a complete QM example

From the repository root with your environment activated, use the [water geometry](../docs/water.xyz). This example requires no external QM, charge or force-field executables.

```sh
python -m pip install '.[pyscf,openmm]'
mkdir water-qm
cp docs/water.xyz water-qm/
pyconsolv water-qm/water.xyz --qm-backend pyscf --qm-only \
  --method HF --basis '6-31g*' --cpu 1 --headless
```

In `water-qm/orca_calculations` the optimized example gives approximately −76.00934 hartree. The oxygen charge is around −0.81 e and the three charges sum to zero. Values depend on geometry, method and numerical settings.

| QM output file | Contents |
| --- | --- |
| `opt/orca_opt.xyz` | Optimized coordinates in the working atom order. |
| `freq/pyscf.json` | Final energy, solver options, version and checksums. |
| `freq/orca_freq.hess` | Cartesian Hessian and atom block in the format read by PyConSolv. |
| `freq/orca_freq.molden.chg` | Charges from the PySCF density, fitted in Python. |

Legacy names keep existing readers compatible. No ORCA wavefunction is produced. Run this same command again to verify reuse of completed stages.

### Select the physical model

Use HF or a supported density functional. Set charge, spin and element-specific basis or effective core potentials explicitly for metal complexes. The [platinum job](../docs/pyscf-cisplatin.json) shows per-element overrides. Gas phase is the default even when the MD solvent is Water. Set `pyscf.epsilon` for an experimental C-PCM model.

Remove `--qm-only` in a fresh directory to build a topology. Add `--engine openmm` to simulate it. The selected force field still requires its preparation tools. See the [backend guide](../docs/backends.md) for compatibility and numerical limitations.
