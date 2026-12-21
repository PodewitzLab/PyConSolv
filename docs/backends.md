# Supported QM and MD backends

PySCF and OpenMM are supported backends in PyConSolv 1.1. Install either extra or both from the repository root. ORCA and AMBER MD remain the defaults for existing commands.

```sh
python -m pip install '.[pyscf,openmm]'
python -m pip check
pyconsolv --version
```

| Stage | Choose it with | What else you need |
| --- | --- | --- |
| QM with PySCF | `--qm-backend pyscf` | PySCF 2.12 or later. Uses the internal RESP fitter directly on the density. |
| QM with ORCA | `--qm-backend orca` | ORCA and either Multiwfn plus `orca_2mkl`, or `--resp-engine internal` plus `orca_vpot`. |
| AMBER topology | `--forcefield amber` | AmberTools including MCPB.py for metal systems. |
| CHARMM36 topology | `--forcefield charmm` | Antechamber, local CGenFF, CHARMM base files and Packmol. |
| Dynamics with OpenMM | `--engine openmm` | OpenMM 8 or later and the prepared AMBER or CHARMM system. |
| Other dynamics | `--engine amber` or `--engine gromacs` | The corresponding MD installation. These routes use the AMBER force field. |

## Run PySCF on its own

The following example performs an optimization, a Hessian calculation and a restrained electrostatic potential fit. Run it from the checkout root. It needs no external programs.

```sh
mkdir water-qm
cp docs/water.xyz water-qm/
pyconsolv water-qm/water.xyz --qm-backend pyscf --qm-only \
  --method HF --basis '6-31g*' --cpu 1 --headless
```

The test geometry gives about −76.00934 hartree after optimization and an oxygen charge of about −0.81 e. Inspect `water-qm/orca_calculations/freq/pyscf.json`, `pyscf.log`, `orca_freq.hess` and `orca_freq.molden.chg`. The historical paths and Hessian format keep both force-field readers compatible. PySCF produces no ORCA wavefunction. The legacy `orca` checkpoint means that the QM stage completed.

`--qm-only` always requests a Hessian, including for nonmetals. Add `--noopt` for a fixed geometry. When an optimization is unnecessary, PySCF computes the energy, Hessian and charges in a single frequency stage. Repeat the command to verify and reuse completed stages. Use a clean directory for different geometry, backend, chemistry or a topology job.

## Use both backends in one job

Start in a new directory. The [example configuration](pyscf-cisplatin.json) selects PySCF, gives Pt a LANL2DZ basis and effective core potential (ECP) and sets the formal AMBER fragment charges. The following requires AmberTools and uses the default OpenMM minimization. Replace the illustrative method and basis as appropriate for the chemistry.

```sh
mkdir pt-md
cp tests/TestReference/input.xyz pt-md/cisplatin.xyz
pyconsolv pt-md/cisplatin.xyz --config docs/pyscf-cisplatin.json \
  --method HF --basis '6-31g*' --cpu 4 --memory 2000 \
  --engine openmm --validate
```

The option `--qm-backend` overrides the top-level `qm_backend` in a job. PySCF requires internal RESP. Leave `--resp-engine` unset or set it to `internal`. Selecting PySCF with Multiwfn, an explicit dispersion correction, the water-interaction fit, QM/MM ranking or custom solvent or counterion generation raises an error. Those features use ORCA. Standard AMBER counterions remain available.

For a prepared system, skip parametrization and run `pyconsolv pt-md --engine openmm --config md.json`. Specify positive `openmm.steps` to simulate. Read the [OpenMM guide](openmm.md) for CHARMM base files, checkpoint continuation and validation.

## Configure the electronic calculation

| Option | PySCF behavior |
| --- | --- |
| `--method` | PBE0 by default. HF selects RHF for a singlet and UHF for a higher multiplicity. RHF, UHF and PySCF density functional expressions are accepted. DFT selects RKS or UKS by spin. |
| `--basis` | def2-SVP by default. Set overrides by element in `pyscf.basis_overrides`. Review basis coverage and ECP selection for every metal. |
| `--charge` and `--multiplicity` | Integer net charge and positive spin multiplicity. PySCF receives spin equal to multiplicity minus one. |
| `--cpu` and `--memory` | Threads and MB per thread. The product sets the soft memory budget for one solver. Allow extra memory for arrays and external libraries. |
| `pyscf.ecp` | An ECP name or element-to-name mapping. The adapter looks up matching ECPs for def2 and LANL2 families where defined. |
| `pyscf.epsilon` | Omit for vacuum. A dielectric greater than one enables experimental C-PCM. `--solvent` sets the MD solvent independently. |
| `pyscf.max_iterations` | Positive iteration limit for the SCF and geometry optimizers, default 200. |
| `pyscf.grid_level` | Integer DFT grid level from 0 to 9, default 3. |

The gas-phase solver uses analytic Hessians when available. External point charges, C-PCM and fully spin-polarized cases use central differences of gradients, adding six SCF calculations per atom. Inspect convergence, the selected spin state and frequencies. A fixed geometry or hydrogen-only relaxation need not be a stationary point for the complete molecule.

## Independent regions, scans and analysis

Use `--qm-backend pyscf` with [independent sites](regions.md), including [regional RESP and fixed embedding](charges.md). Site method and basis overrides apply to the individual capped models. Per-element basis and ECP settings are inherited. A site with hydrogen atoms relaxes them while the heavy atoms stay fixed. Only `--regional-resp` avoids full-system QM in this workflow.

For [ligand torsion fits](torsions.md), select the backend during `torsions prepare`. For dry cluster ranking use `--analyze --qm-backend pyscf` with the appropriate charge and spin. CPPTRAJ performs clustering. [OpenMM trajectories](openmm.md) use the DCD, matching report and the original topology. ORCA remains necessary for AMBER QM/MM ranking.

## Python API

Use the calculation function for a geometry already in memory. Inputs are in ångströms, energy in hartree, the Cartesian Hessian in hartree/bohr² and charges in e. The example runs at a fixed geometry.

```python
from PyConSolv.interfaces.pyscf_engine import calculate

water = calculate(
    ["O", "H", "H"],
    [[0, 0, 0], [0.757, 0, 0.586], [-0.757, 0, 0.586]],
    method="HF", basis="6-31g*", cpu=1, hessian=True, resp=True,
)
print(water["energy"], water["charges"].sum())
```

Use `PyConSolv.interfaces.openmm_engine.run_openmm` and `validate_parameters` on a prepared job directory. Both return report dictionaries and write `report.json`. Refer to the [release checks](validation.md) for the scope of the molecular tests.
