# Running and checking a force field in OpenMM

Install OpenMM alongside PyConSolv from the checkout root.

```sh
python -m pip install '.[openmm]'
```

For a completed job, pass its directory or the setup directory. The following commands run independently of ORCA, AmberTools and CGenFF. Replace `job` with the directory containing the setup and any reference calculations.

```sh
pyconsolv job --validate
pyconsolv job --openmm --config md.json
pyconsolv charmm_job -ff charmm --validate --openmm --config md.json
```

For a new XYZ job, `--engine openmm` selects OpenMM after parametrization and skips the AMBER equilibration protocol. Add `--validate` to check the dry force field. Include the options below alongside any existing headless settings.

## Inputs

| Force field | Dry solute for validation or dry dynamics | Periodic system for dynamics |
| --- | --- | --- |
| AMBER, in `MCPB_setup` | `LIG_dry.prmtop` and `LIG_dry.inpcrd` | `LIG_solv.prmtop` and `LIG_solv.inpcrd` |
| CHARMM, in `charmm_setup` | `system.psf` and `system.pdb` | `solvated.psf` and `solvated.pdb` |

Both CHARMM paths load `system.rtf` and `system.prm` from the setup directory. Set `CHARMM_TOPPAR` to the directory containing `top_all36_cgenff.rtf`, `par_all36_cgenff.prm` and `toppar_water_ions.str`. An explicit `params` list of base file paths in each active section replaces that lookup. Use the same base parameters that produced the PSF.

## Example md.json

```json
{
  "openmm": {
    "steps": 1000,
    "temperature": 300,
    "timestep_fs": 1.0,
    "report_interval": 100,
    "seed": 2026,
    "cutoff_nm": 1.0,
    "platform": "CPU"
  },
  "validation": {
    "platform": "Reference",
    "frequencies": true,
    "max_atoms": 150
  }
}
```

By default, dynamics uses the solvated topology and OpenMM's choice of platform. With no settings, `--openmm` minimizes only. Positive `steps` run Langevin dynamics at fixed volume with a friction coefficient of 1 ps⁻¹. The example runs 1 ps at 300 K. This is a short stability check. Plan equilibration, pressure control and production sampling separately. Periodic systems use PME and require a cutoff below half the narrowest cell width. Use `"dry": true` in `openmm` for a nonperiodic simulation with all pair interactions.

Each active section accepts its own `max_iterations` for minimization (default 500) and `output` directory. Choose an empty or new directory for each run. Relative paths in the JSON file resolve from its directory. By default the job directory receives these outputs.

- `openmm/` contains `report.json`, minimized and final PDB files, serialized system and integrator XML files, final state XML and a checkpoint. Dynamics also writes `trajectory.dcd` and `log.csv`.
- `validation/` contains `report.json` and `minimized.pdb`.

## Reading the validation report

Validation minimizes the dry, unconstrained structure and reports energies and RMS force. In a separate dynamics run with rigid waters, the reported force includes components along constrained bonds and can remain large. A false `converged` flag means the force RMS exceeds 0.01 kJ mol⁻¹ nm⁻¹. Increase `max_iterations` and inspect the structure before interpreting harmonic frequencies.

The geometry comparison uses `orca_calculations/opt/orca_opt.xyz`, then `orca_calculations/freq/input.xyz`, then the starting topology coordinates. Override this with `validation.xyz`. Check where the geometry came from. In regional charge jobs, the full geometry can be a copy of the input. The report lists the all-atom RMSD after translation and rotation, bond length RMSE, and distances and angles for every topology-defined metal site. Indices start at 1 in topology order. These comparisons do not infer missing coordination bonds.

By default, the code differentiates MM forces numerically and compares the resulting harmonic spectrum to `orca_calculations/freq/orca_freq.hess` when available. Specify `validation.hessian` to use another ORCA Hessian with its matching XYZ. Both files must cover the full dry system in its original ORCA order. AMBER uses `Connections_old` to account for reordered atoms. A capped regional Hessian cannot serve as a full-system reference. Without a full Hessian, the report contains only the MM frequencies. Use `"frequencies": false` for geometry alone, particularly for systems above `max_atoms`. A numerical Hessian costs six force evaluations per atom plus matrix diagonalization.

Both spectra use topology masses and exclude overall translation and rotation. Negative wavenumbers mark imaginary modes. The reported RMSE pairs frequencies by increasing value, so it cannot identify corresponding normal modes when their order changes. Review the geometry and the individual frequencies before accepting parameters.

## Reproducing the regression checks

```sh
python -m pytest -q tests/test_openmm_engine.py
```

The recorded cisplatin system gives approximately 0.096 Å aligned RMSD, 0.053 Å bond length RMSE and 180 cm⁻¹ sorted frequency RMSE on OpenMM Reference. The tests also check reordered input, separate coordination reports for an idealized diplatinum complex, a linear stretch with known curvature and CHARMM water with test parameter tables. These numbers characterize the fixtures only.
