# Validating PyConSolv 1.1

## Repeat the regression suite

Start in a checkout with Python 3.10 or later. These commands exercise the optional PySCF, OpenMM and Packmol tests on Linux. They also build and install a wheel. Without the optional dependencies, pytest reports skips for the corresponding integration checks.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install '.[pyscf,openmm]' pytest build packmol
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m pytest -q
python -m build
python -m pip install --no-deps --force-reinstall dist/*.whl
python -m pip check
pyconsolv --version
pyconsolv --help
```

The tests use temporary directories. The original ORCA, MCPB and AMBER data in `tests/TestReference` should remain unchanged.

## Molecular checks

| System | Input and computation | Regression criteria |
| --- | --- | --- |
| Cisplatin, Pt(NH₃)₂Cl₂ | Recorded ORCA geometry, Hessian and RESP charges. Recorded AMBER topologies loaded by ParmEd. Fresh packing by Packmol. | Verify all 561 independent Hessian entries, four Pt bonds, charge order and neutrality. Check that packing adds 142 waters at 6 Å padding without moving the solute. |
| Copper acetate dimer, Cu₂(OAc)₄ | Idealized paddlewheel geometry with four acetate bridges | Keep both Cu sites distinct and all eight Cu–O contacts when reducing the 30-atom system to an 18-atom capped model. |
| Water and Li₂F₂ | Fresh PySCF RHF/6-31G* electrostatic potentials on fixed geometries, fitted by the internal RESP engine | Check total charge, signs and near-equivalence, then evaluate the relative RMS error on 218 independent cube points. Require less than 13% on these fixtures. |
| Repeated and mixed metals | Synthetic CHARMM types, Hessians and CGenFF streams, real ParmEd and Packmol | Reload dry and solvated PSFs and PDBs. Verify atom identities, force constants, connectivity, charges and box dimensions. |
| Bridged Pt(II) dimer | Idealized 50-atom model, two independent 14-atom PySCF density-fitted RHF calculations with LANL2DZ/ECP on Pt and 6-31G* on the ligands | Compare site energies and charges, preserve the 24 supplied MM test charges, and verify total charge after cap removal. Separate worker tests use synthetic Hessians and test executables. |
| Cisplatin in OpenMM | Recorded AMBER files and ORCA reference | Compare minimized geometry and sorted frequencies. Exercise actual minimization, integration and restart file output. |
| Hydrogen peroxide, n-butane and n-pentane | Fresh rigid RHF/STO-3G peroxide scan, test ligand force fields and known corrections | Exercise periodic fitting, MM energy subtraction, shared coefficients, AMBER and CHARMM exports. |

On the Python 3.12 validation run, the water and Li₂F₂ relative RMS errors were 8.4% and 9.9%. These are regression measurements for the two fixed geometries. They do not establish agreement with Multiwfn or validate transition-metal charges.

### Interpretation of the molecular tests

The platinum dimer tests independence and atom mapping. The two equivalent sites agree to within 0.01 *e* for Pt on the test geometry. Fitted Pt charges are sensitive to the electronic structure model. With LANL2DZ/ECP on Pt, initial RHF calculations with STO-3G on the other atoms gave about −0.37 *e*. Density-fitted RHF with 6-31G* on the other atoms gave about +0.12 *e*. These partial charges should not be used to assign an oxidation state. Validate the choice of basis, cut, embedding and level of theory before using a fit.

For the recorded cisplatin case, OpenMM minimization gave about 0.096 Å aligned RMSD and 180 cm⁻¹ sorted frequency RMSE. The latter is a diagnostic of differences from the QM reference. A separate 20-step CPU run on the 6,251-atom solvated system checked finite energies only. The system needs independent equilibration. The CHARMM dynamics test uses a small water model with test parameters.

## Backend checks for 1.1.0rc3

Run `python -m pytest -q -rs` with both extras installed. Verify that the PySCF and OpenMM checks run. The [backend examples](backends.md) exercise the installed CLI.

- PySCF tests compare H₂ Hessians with independent energy curvatures, optimize water, exercise spin-polarized DFT and fit charges on real electronic densities. A two-worker lithium fluoride test exercises mapped regional fits.
- A separate bridged-platinum smoke run used RHF/STO-3G with Pt LANL2DZ/ECP, hydrogen relaxation, two fresh Hessians and two internal fits. The CHARMM projection gave the same Pt–N and Pt–Cl force constants at both sites. The run used illustrative linker charges, test ligand types and simulated downstream topology and solvation steps.
- An eight-point PySCF relaxed peroxide scan tests constrained optimization. OpenMM tests include AMBER cisplatin and CHARMM water. A separate 6,251-atom periodic cisplatin run continued from 20 to 40 steps. The DCD tests use real trajectories and mock CPPTRAJ.

## Before publishing a stable release

Test the complete external workflows on a host with the intended ORCA, AmberTools, Multiwfn, CGenFF, CHARMM topology files and MD programs. The automated suite exercises many subprocess paths with test executables or recorded outputs. It does not determine whether an installed vendor release accepts every generated deck or whether a model is appropriate for production.

For AMBER, copy `tests/TestReference/input.xyz` into a clean directory as `cisplatin.xyz`. Save the [cisplatin charge map](../README.md#headless-jobs-and-multiple-metals) as `job.json`. Run each of these in a separate clean copy.

```sh
pyconsolv cisplatin.xyz --config job.json --cpu 4 --memory 3000
pyconsolv cisplatin.xyz --config job.json --fragment --radius 4 --cpu 4 --memory 3000
pyconsolv cisplatin.xyz --config job.json --resp-engine internal --cpu 4 --memory 3000
```

Check the optimized geometry and frequencies, the four Pt contacts, independent ligand and ion charges, and the dry and solvated topologies. Verify the generated equilibration runs and inspect the trajectory for distorted coordination. On a larger complex, compare full and capped metal force constants and inspect cap placement. Compare both RESP engines on identical geometries, including an effective core potential case. Repeat a failed frequency job after changing its memory and confirm the optimization is reused.

For CHARMM, use a well-characterized compound with known CGenFF parameters. Check the dry and solvated PSF/PDB pairs against the base topology and the generated parameter additions. Inspect guessed ligand bond orders, CGenFF penalties, metal oxidation states, coordination and the energy of the loaded structure. The current model uses zero-force metal torsions and averages the two perpendicular bending projections for linear angles. Symmetry-related metal terms are averaged. A bond-length spread above 0.25 Å or angle spread above 25° for one CHARMM type combination causes an error. This can affect complexes in which the same ligand types form both cis and trans angles. Explicit lone-pair sites are unsupported.

### Scope of bug fixes

The regression suite covers headless input (#34), substructure transfer (#47), coordinate ordering (#64), long PDB labels (#67), custom solvent reuse (#68), ORCA memory (#69), cluster ranking (#70), dispersion omission (#73), restart recovery (#74) and ORCA path handling (#76). Tests include repeated metals and single-letter residue collisions (#12 and #14). A new parameter set for an unsupported element such as boron is outside this change. AmberTools compatibility with NumPy 2 (#71) depends on the external installation. The package retains a NumPy 1.x dependency. Large polyatomic ions (#75) can still require oversized boxes in tleap.
