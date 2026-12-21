# Fitting ligand torsions from QM scans

Use this workflow for **one connected ligand** with a matching dry AMBER or CHARMM topology. The scan covers an acyclic single bond and relaxes all other degrees of freedom independently at each angle. It does not derive metal coordination terms, scan rings or fit a multidimensional potential.

## Prepare and run

Give the ligand in 3D MOL, SDF or XYZ format with explicit hydrogens in the same order as the dry topology. Use a single record. MOL or SDF preserves assigned bonds. For XYZ, RDKit infers bonds using the specified molecular charge. Confirm the bond graph and selected atom IDs in `scan.json` before using compute time.

Select the QM backend during `prepare`. The `run` and `fit` commands read that choice from `scan.json`. Older scan directories default to ORCA. Both backends run sequentially and can resume interrupted work. The angle step must divide 360 and be at most 45 degrees. The grid starts at −180° and excludes +180°. Each point has a rotated `input.xyz`. Inspect the relaxed structures for changes in bonding or conformational jumps.

### PySCF

Install the PySCF and OpenMM extras to prepare, run and fit scans using Python. Supply a PySCF method and a separate basis name. The defaults are PBE0 and def2-SVP without a dispersion correction. The PySCF scan uses an isolated ligand. The memory setting is in MB per core, so the example below gives PySCF a total budget of 8000 MB.

```sh
python -m pip install '.[pyscf,openmm]'
pyconsolv torsions prepare butane.sdf scan-pyscf --qm-backend pyscf \
    --method PBE0 --basis def2-SVP --step 15 --cpu 4 --memory 2000
pyconsolv torsions run scan-pyscf
```

For a small working example, run the following in a fresh directory with PySCF installed. The explicit quartet selects the two hydrogens flanking the O–O bond. This inexpensive test method is for checking the workflow.

```sh
cat > peroxide.xyz <<'XYZ'
4
Hydrogen peroxide in angstroms
O 0 0 0
O 1.47 0 0
H -0.084 0.957 0
H 1.554 0 0.957
XYZ
pyconsolv torsions prepare peroxide.xyz peroxide-scan --qm-backend pyscf \
    --dihedral 3 1 2 4 --method HF --basis sto-3g --step 45
pyconsolv torsions run peroxide-scan
```

Each of the eight points produces `pyscf.log`, the relaxed `scan.xyz` and a `pyscf.json` record with the energy in hartree and the software versions. Repeat `run` to reuse verified points. A changed input, setting, version or optimized geometry triggers recalculation. The fitter checks the input and output hashes and rejects mixed software versions or a torsion more than 1° from the target.

### ORCA

```sh
pyconsolv torsions prepare butane.sdf scan --step 15 --cpu 4 --memory 2000
pyconsolv torsions run scan
```

The example creates 24 constrained optimizations for n-butane. Automatic selection chooses one heavy-atom quartet per acyclic rotatable bond, excluding amides and thioamides. For explicit control, use one-based atom IDs and repeat `--dihedral` for different central bonds. For example, with the five carbons of n-pentane numbered consecutively, run the following command in a fresh directory.

```sh
pyconsolv torsions prepare pentane.mol pentane-scan \
    --dihedral 1 2 3 4 --dihedral 2 3 4 5 --step 30 \
    --method 'PBE0 def2-SVP D4' --charge 0 --multiplicity 1
```

The ORCA backend is the default. The default method is PBE0 def2-SVP D4 with Opt and TightSCF. Include the basis in the ORCA `--method` string. `--memory` sets ORCA's `%maxcore` in MB **per process**. Each ORCA `scan.inp` fixes the starting dihedral with zero-based atom indices.

Place ORCA on PATH for `run`. It processes jobs sequentially and stops on failure. Repeat the command to resume. To distribute work manually, run each optimization in its point directory, saving stdout to `scan.out` and keeping the optimized `scan.xyz`. Keep output timestamps at least as recent as both inputs. Before fitting, PyConSolv requires normal termination, convergence, a final single-point energy, the expected element order and an angle within 1° of the target. Inspect the relaxed structures for changes in bonding or conformational jumps.

## Subtract the MM baseline and fit

Install OpenMM 8 or later. Use the completed scan directory as the first positional path, for example `scan-pyscf` for the PySCF butane example. Give the matching PyConSolv job directory as the second positional path. The default AMBER workflow reads `MCPB_setup/LIG_dry.prmtop` and `LIG_dry.inpcrd`. CHARMM reads `system.psf`, `system.pdb`, `system.rtf` and `system.prm` under `charmm_setup`. Set `CHARMM_TOPPAR` or supply the required base parameter files explicitly.

```sh
pyconsolv torsions fit scan amber-job --order 3 --max-rmse 2
pyconsolv torsions fit scan charmm-job --forcefield charmm \
    --params top_all36_cgenff.rtf par_all36_cgenff.prm toppar_water_ions.str
```

The MM atom elements, bonds and total charge must match the ligand. OpenMM evaluates the optimized geometries in vacuum without a cutoff or minimization. It zeros the proper torsion terms for **all occurrences** of each selected atom-type quartet, including reversed matches. Other interactions, including impropers and 1–4 terms, remain in the baseline.

The fit subtracts this baseline from the QM energies and solves for signed cosine coefficients simultaneously across scans. Each scan has its own constant offset. All occurrences of a type share coefficients, using their actual angles on every frame. A signed coefficient becomes a positive amplitude with phase 0° or 180° in the force-field form `K [1 + cos(n φ − δ)]`. The default maximum periodicity is 3. Choose 1 through 6 with at least `2 × order + 1` points per scan. Rank-deficient, ill-conditioned or high-error fits fail before export. The default global RMSE limit is 2 kcal/mol.

## Review and apply

Successful fits produce `amber_fit/torsions.frcmod` or `charmm_fit/torsions.prm` inside the scan directory. PyConSolv rereads the file with ParmEd to verify amplitudes, phases and periodicities. AMBER exports preserve the original SCEE and SCNB scaling factors. The accompanying `profile.csv` reports QM, baseline and fitted energies relative to the first point of each scan, and the signed least-squares residual including the fitted offset. Energies are in kcal/mol. Move the existing fit directory before repeating a fit for the same force field.

Review the reported atom quartets and profiles, particularly barriers and minima. Replace the old proper terms for these exact types in a working copy of the force field, then rebuild the topology. Adding both old and new terms would double count their contributions. Verify the rebuilt MM energies on the scan frames and on independent conformers before production. Type changes may affect other molecules using the same parameters.

The regression suite exercises n-butane with test AMBER and CHARMM parameters, shared parameters in n-pentane and fresh rigid and relaxed hydrogen peroxide QM scans with PySCF. It uses a test executable for ORCA process handling. These checks do not validate a specific production level of theory or an installed ORCA version.
