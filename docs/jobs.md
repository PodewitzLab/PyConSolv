# Running independent regions and reusing ligand parameters

Start with the [two-platinum example](regions.md) and copy [diplatinum.json](diplatinum.json) to `job.json` in the same directory as the XYZ file. Preview the selections and check the charges of both capped models before submitting jobs. Run the independent regions locally in parallel with the following commands.

```sh
pyconsolv diplatinum.xyz --plan-regions --config job.json
pyconsolv diplatinum.xyz --independent --config job.json \
  --workers 2 --cpu 4 --memory 3000 --cache ../pyconsolv-cache
```

By default one region runs at a time on the local host. The example runs up to two concurrent processes, each with four ORCA cores and a `%maxcore` setting of 3000 MB per core. Allow for eight cores, 24,000 MB of ORCA working memory and additional process overhead on the host. Results are collected in region order even when the jobs finish out of order. `--workers` limits the number of active region jobs, including queued jobs on Slurm.

For PySCF add `--qm-backend pyscf`. The CPU count sets the number of threads per worker and the product of CPU count and memory sets the soft memory budget. Jobs include the PySCF version in the cache key. See the [backend options](backends.md) for model selection.

## Slurm

Merge the following fields into the top level of `job.json`, keeping the existing chemistry settings and region definitions. Replace the example partition and account with those of your cluster.

```json
{
  "workers": 2,
  "scheduler": "slurm",
  "cache": "../pyconsolv-cache",
  "slurm": {
    "partition": "chem",
    "account": "my-project",
    "time": "1-12:00:00",
    "poll_seconds": 30
  }
}
```

```sh
pyconsolv diplatinum.xyz --independent --config job.json --cpu 4 --memory 3000
```

`--workers`, `--scheduler` and `--cache` override the respective JSON fields. A relative cache path in JSON is resolved from the job file. A command-line path is resolved from the current directory.

- Each new region gets a separate `sbatch` submission on one node. The ORCA example requests `--ntasks=4 --cpus-per-task=1 --mem-per-cpu=3000M`. PySCF uses `--ntasks=1 --cpus-per-task=4` with the same per-CPU allocation. Check that site memory limits allow for ORCA overhead.
- `time` sets the wall-clock limit for **each** region. The example allows 36 hours. Omit it for the cluster default. The other optional Slurm strings are `partition`, `account`, `qos` and `constraint`. Use a positive `poll_seconds` to change the default 30-second polling interval.
- The controlling PyConSolv process waits for results. Only the regional commands are submitted to Slurm. Run the controller on a host where the remaining workflow is permitted. Make the same working directories, environment, executables and cache available on compute nodes. The filesystem must support file locking and atomic renames.
- Look for the printed Slurm job IDs and each region's `regional.log`. PyConSolv uses `squeue` for monitoring and checks `sacct` when available to identify timeouts, cancellations and other terminal failures.

## Resuming a run

Rerun the same command with the same inputs and working directory. Verified completed jobs are reused even without a shared cache. PyConSolv records pending submissions in each region's `.pyconsolv-pending.json`. Interrupting the controller leaves submitted jobs in the queue. The next invocation waits for them or reads their exit status. It refuses to overwrite inputs while a job is pending.

If a submission response is lost or the queue cannot be checked, PyConSolv stops to avoid duplicate work. Inspect the job ID or the name `pyconsolv-<token>` recorded by the pending file. Retry after the scheduler recovers. If the job cannot produce an exit record, verify with the scheduler that it is no longer queued or running before moving aside its pending file. For a confirmed timeout, increase `slurm.time` before retrying.

## Cache contents and limits

Caching is opt-in. Use a private, trusted directory outside the output tree. For ligand-only reuse in a standard headless workflow, add `--cache DIR` to the usual `--config` command.

| Stage | Reusable result | Inputs checked |
| --- | --- | --- |
| Independent region | Declared output files and directories | Input file contents, command, calculation settings, cores, memory and output names |
| AMBER ligand | Antechamber MOL2 and Parmchk2 FRCMOD | Fragment PDB, charge, residue filename, AmberTools executables and `AMBERHOME` |
| AMBER single-atom ligand | Parmchk2 FRCMOD | Generated charged MOL2 and the same tool settings |
| CHARMM ligand | CGenFF stream | Input MOL2, filename and CGenFF executable |

Cache keys include the PyConSolv version. Executable fingerprints include the resolved path and SHA-256 digest. The cache uses exact matches, so moving atoms or renaming residues can cause misses. Each restored file is copied and its checksum verified. Missing or corrupt results cause a fresh calculation. Superseded declared outputs are moved into `.pyconsolv-history` in the working directory.

Changes to external force-field data, shared libraries or programs behind a wrapper may leave the executable fingerprint unchanged. Use a fresh cache and working directory after those changes. Cache integrity checks cannot assess the physical quality of the parameters. Inspect ligand assignments, charge totals and CGenFF penalty scores before running dynamics.

## Regression checks

```sh
python -m pytest -q tests/test_regional_jobs.py
```

The tests use real local subprocesses, recorded cisplatin data, a synthetic CGenFF stream and a private simulated Slurm queue. They never submit cluster jobs. Before deploying to a cluster, run a small two-region example there, interrupt the controller once, and verify that resuming attaches to the same job IDs.
