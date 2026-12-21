# Clustering and ranking

Run CPPTRAJ with `--analyze`. Headless analysis requires `--mask` and `--cluster`. The mask is a comma-separated list of one-based atom IDs or ranges in dry topology order. Choose a rigid part of the solute. Use a fresh analysis directory for each run.

## OpenMM segments

Keep `trajectory.dcd` and `report.json` from the same completed dynamics segment. Keep the matching job directory with its original topology and coordinates. Run the following from the checkout root after the [cisplatin example](../README.md#try-pyscf-and-openmm).

```sh
pyconsolv cisplatin-check/openmm/trajectory.dcd --engine openmm \
  --analyze --mask 1,2,6,10,11 --cluster kmeans --nosp \
  --config docs/cluster-smoke.json
```

The [small test configuration](cluster-smoke.json) selects two clusters with sieve 1. Four frames suffice for a file check only. Use longer trajectories and evaluate cluster stability before interpreting populations. Use `--engine openmm` for DCD analysis. The `--openmm` shortcut launches dynamics.

PyConSolv checks the DCD header and size, topology fingerprint and dry solute ordering before preparing CPPTRAJ inputs in `analysis/` beside the DCD. For a periodic trajectory it applies autoimaging and keeps the leading solute atoms. For CHARMM add `-ff charmm` and use the same `CHARMM_TOPPAR` or `openmm.params` as in the original job. The output folder must be new.

## AMBER trajectories

Run this in the simulation folder containing `sim-01.nc`, `solvent`, `LIG_dry.prmtop` and `LIG_solv.prmtop`. The mask below selects the cisplatin heavy atoms.

```sh
pyconsolv sim-01 --analyze --headless --mask 1,2,6,10,11 \
  --cluster kmeans --nosp
```

Inspect `summary.dat`, the representative PDBs and the CPPTRAJ logs. K-means and hierarchical clustering use `analysis.clusters`, with a default of 10. The default sieve is 10. Hierarchical clustering accepts `analysis.linkage` with `averagelinkage`, `linkage` or `complete`. DBSCAN needs `minpoints`, `epsilon` and `kdist`. Density peaks (`dpeaks`) needs `epsilon`.

## Energy ranking

Omit `--nosp` on a new run to rank representatives by energy. Check the composition, charge, spin and settings before comparing energies. OpenMM trajectories support dry ranking. To use PySCF add `--qm-backend pyscf` and the appropriate main CLI method, basis, charge and multiplicity. For ORCA provide `orca_sp.inp` beside the OpenMM DCD or in the job’s `simulation` folder. Energies in `cluster_ranking.dat` are in hartree with relative energies in kJ/mol.

For an AMBER trajectory, `--qmmm` uses ORCA and `orca_mm` on a neutral solvated system. Set `analysis.method` and `analysis.atoms` using zero-based ORCA indices. Optional settings include `analysis.multiplicity`, `analysis.cpu`, `analysis.opt` and `analysis.iterations`. A QM/MM energy includes contributions outside the QM zone.
