# Independent regional RESP charges

For two metal sites separated by an MM linker, PyConSolv can fit each
capped site separately and retain the original MM charges on the linker.
Inspect the planned regions first. Sites that share a donor or have
overlapping neighborhoods may end up in one region. Treat electronically
coupled sites together even if the geometry would allow separate fits.

```sh
pyconsolv structure.xyz --config job.json --independent --regional-resp
```

Set the net charge of the entire input structure with `--charge` and
specify the charge and multiplicity of each **capped** model in the
region settings. For the [internal RESP engine](resp.md), add
`--resp-engine internal`.

## Preparing the charges

Set `mm_charges` at the top level of the job JSON to a list of partial
charges in units of *e*, one finite number per atom in the original XYZ
order. Include every atom, including hydrogens and metals. Supply charges
from a compatible MM model with an independently checked atom mapping.
This list has no entries for cap hydrogens.

For example, to add charges from a plain text file with one charge per
line to an existing job configuration, run the following Python code.

```python
import json
from pathlib import Path

job = json.loads(Path("job.json").read_text())
job["mm_charges"] = [float(q) for q in Path("charges.txt").read_text().splitlines()]
job["embedding"] = True
Path("embedded.json").write_text(json.dumps(job, indent=2))
```

Use `--config embedded.json` for the resulting job. You can also enable
the field with `--embedding` on the command line. Omit both the flag and
the `embedding` setting to fit each isolated model. With embedding off,
the original charges on the retained QM atoms are ignored. If the
regions together cover the entire input and embedding is off,
`mm_charges` can be omitted entirely.

Before fitting, the sum of the integer regional charges plus the charges
of all atoms outside every region must match the input net charge to
within 0.0001 *e*. If the sum fails, check atom order, boundaries and
protonation. PyConSolv does not rescale the MM charges.

## Fixed electrostatic embedding

With `"embedding": true`, each calculation sees the supplied charges of
the other sites and the MM environment at their original coordinates.
All sites use the same initial charge list. There is no iterative
polarization between sites.

For each cut bond, PyConSolv omits the first external atom from the point
charges and shares its charge equally among its bonded neighbors that
remain in the external field. This avoids placing a point charge next to
a link hydrogen. The original MM charges are unchanged in the assembled
structure. Enlarge the model if a nonzero boundary charge has no eligible
neighbor or if a remaining point charge is closer than 1 Å to a model atom.

Inspect `environment.pc` in each regional QM calculation directory. ORCA reads the point charges from the input deck and PySCF reads the same data directly. The first
line gives the count and each remaining line gives `charge x y z` in *e*
and ångströms. A model covering the entire input has no external field.

## Checking the result

Each fitted model must conserve its requested charge to within 0.0001 *e*.
PyConSolv maps fitted atoms back to the original structure and adds each
cap hydrogen's fitted charge to its bonded QM atom. The output file
`regions/assembled.molden.chg`
contains one `element x y z charge` row per original atom in input order,
with the original coordinates and no caps. Its total is checked again.

Charge conservation alone cannot validate a boundary. Check the fitted
charges near each cut and compare the electrostatic potential with a larger
region or a full-system calculation before using this approximation in MD.
