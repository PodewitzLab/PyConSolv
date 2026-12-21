# Internal RESP fitting

With `--qm-backend pyscf`, PyConSolv fits the molecular electrostatic potential directly from the converged density. Neither Multiwfn nor `orca_vpot` is required. The same single-stage solver and sampling shells are used by both backends. See the [PySCF water example](backends.md).

## ORCA input and files

```sh
pyconsolv input.xyz --charge 1 --resp-engine internal
```

Set `--charge` to the net charge of the modeled structure. With ORCA the default engine remains `multiwfn`. The internal engine performs a single-stage restrained electrostatic potential (RESP) fit in Python. ORCA still supplies the wavefunction and the electrostatic potential. Put the matching [orca_vpot executable](https://www.faccts.de/docs/orca/6.1/manual/contents/utilitiesvisualization/utilities.html#orca-vpot) on `PATH`.

For a restart, keep the completed job's `.out`, `.gbw`, SCF density (`.scfp` or the corresponding entry in `.densities`) and matching geometry. A frequency job uses `freq/input.xyz`. An optimization or single point uses `opt/orca_opt.xyz`. If the SCF density is missing, rerun ORCA with `! KeepDens`. Mixed files from different jobs can give incorrect charges even when the fit converges.

The engine samples the exposed parts of four shells at 1.4, 1.6, 1.8 and 2.0 times the RDKit van der Waals radii, with about one point per square ångström on each shell. It evaluates the potential in atomic units and minimizes half the summed squared potential error plus a hyperbolic penalty on non-hydrogen atoms (`a = 0.0005`, `b = 0.1`). The sum of the charges is constrained to the requested net charge. See [Bayly et al.](https://doi.org/10.1021/j100142a004) for the RESP method.

The job directory contains `<job>.vpot.log` for diagnostics, `<job>.vpot.out` for sampled points and potentials in atomic units and `<job>.molden.chg` for fitted charges in XYZ order (element, coordinates in ångströms, charge in units of e). The fit stops if ORCA fails, the grid is inconsistent or the charges fail to converge.

This implementation fits one conformation without symmetry, fragment charge constraints or second-stage refitting. Values may differ from Multiwfn and two-stage Amber RESP. Validate charges against reference calculations for your systems, especially buried metals and systems with effective core potentials, before production use.
