# Choosing QM regions for multiple metal sites

Two distant sites can share a molecule while the middle of the linker stays in the MM model. Preview the cuts and decide whether the electronic states can be treated independently before starting the expensive calculations. A long conjugated bridge or magnetic coupling can justify a joint model even when the geometric selections are disjoint.

## Try the platinum dimer

The [50-atom fixture](../tests/Testfiles/diplatinum.xyz) has two square-planar Pt(II) centers connected by decane-1,10-diamine. Each Pt also binds one ammine and two chloride ligands. The coordinates are idealized. From the repository root, copy the file to a working directory and preview two radii.

```sh
mkdir -p pt-example
cp tests/Testfiles/diplatinum.xyz pt-example/
cd pt-example
pyconsolv diplatinum.xyz --plan-regions -r 4
pyconsolv diplatinum.xyz --plan-regions -r 8
```

All atom IDs in the editor and JSON start at **1** on the first coordinate row of the original XYZ. The atom count and comment are excluded.

| Radius | QM models | Boundary bonds, retained atom first | Atoms remaining in MM |
| --- | --- | --- | --- |
| 4 Å | Pt 37 and Pt 44 each have 13 original atoms and one H cap | 4–7 and 31–28 | 7 through 30 |
| 8 Å | One model with all 50 atoms | None | None |

The second calculation includes the complete bridge. Putting both Pt IDs in one group at 4 Å instead gives **one job with two disconnected capped fragments**. If the bridge participates in electronic coupling, include the relevant bridge atoms explicitly or enlarge the radius.

![The two platinum sites and their cuts at a radius of 4 Å](diplatinum-regions.png)

The diagram omits hydrogens for clarity. See [supported QM engines](backends.md) for ORCA and PySCF options.

## Edit in 3D

On a machine with an interactive Matplotlib backend and a display, run the editor. To adjust an existing job, add `--config existing.json`. The output retains the other settings in that file.

```sh
pyconsolv diplatinum.xyz --edit-regions job.json -r 4
pyconsolv diplatinum.xyz --plan-regions --config job.json
```

- Drag the model to rotate it. In **Inspect**, click a metal to select its group or another atom to read its ID. **Atom labels** toggles all labels. **Focus** switches between the active model and the full structure.
- Blue marks the active QM model, green marks other QM models and gray marks MM atoms. Metals are orange. Pink crosses show the added H caps.
- Edit the radius in ångströms and press Enter. **Include**, **Exclude** and **Clear edit** change the override for the clicked atom in the selected group. Clearing an override restores automatic selection.
- To couple two sites, select the first metal, choose **Group**, then click the second metal. Both radii must match. If either group has chemistry settings, combine the groups in JSON and specify chemistry for the combined model.
- **Undo** restores the previous edit. **Save JSON** writes the groups and closes the window. Closing the window directly discards the edits.

## Configure without a display

The following `job.json` defines two neutral singlet models for the 4 Å example. The top-level AMBER charge map covers the entire complex. A group can override the default radius, method, basis, dispersion, charge, multiplicity and fragment charges. Regional charge and multiplicity refer to the **capped model**. Check the spin state and fragment assignments for each job.

```json
{
  "fragment_charges": {"PT": 2, "M2": 2, "C": 0, "D": -1, "E": -1, "F": 0, "G": -1, "H": -1, "I": 0},
  "regions": [
    {
      "metals": [37],
      "radius": 4,
      "charge": 0,
      "multiplicity": 1,
      "fragment_charges": {"PT": 2, "B": 0, "C": -1, "D": -1, "E": 0}
    },
    {
      "metals": [44],
      "radius": 4,
      "charge": 0,
      "multiplicity": 1,
      "fragment_charges": {"PT": 2, "B": 0, "C": -1, "D": -1, "E": 0}
    }
  ]
}
```

For example, adding `"include": [7]` to the first group moves its cut to 7–10 and retains the two hydrogens attached to atom 7. At 5 Å, `"exclude": [7]` moves the cut back to 4–7. Recheck charge assignments after changing a selection.

The [complete AMBER example](diplatinum.json) includes the full charge map. The preview writes capped XYZ files and `regions/preview/plan.json`. Its `original_ids` arrays give one original atom ID per model row and `null` for each link hydrogen. The `cuts` pairs are ordered from retained to omitted atom. The latest plan lists the active files.

Use `--plan-regions` to review the geometry. For a run with `--independent`, supply the full-system job settings as well as the per-model settings. The optional [regional RESP and electrostatic embedding](charges.md) workflow needs mapped MM charges when the linker is outside the regional fits.

## How selections are resolved

Each metal starts in a separate group unless specified together in a `metals` list. A metal can appear in at most one explicit group. The planner selects heavy atoms within the radius of any metal in the group. It preserves directly coordinated atoms and their bonded neighbors, rings of up to ten atoms, attached hydrogens and atoms that would receive two cuts. Excluding a required atom raises an error.

Models merge if they overlap, have a direct bond between them or would cap the same external atom. The planner repeats this check after each merge. Use a single explicit group and supply combined chemistry settings if separately configured groups merge. Inspect the inferred connectivity and avoid cuts through multiple bonds, delocalized groups or chemically important interactions. Distance-based bond detection cannot establish electronic independence.

For scripting, `PyConSolv.misc.regions.plan_regions(path, radius=4.0, groups=None)` accepts the same one-based group specifications. Its returned Python indices are zero-based. Each model lists retained atoms in input order followed by one `None` per cap in boundary order. The `boundary` pairs identify the retained and external original atoms. The `group_ids` list refers to positions in the supplied groups list.

## Running and restarting

```sh
pyconsolv diplatinum.xyz --independent --config ../docs/diplatinum.json --workers 2 --cpu 4
```

Each capped model requires a charge and multiplicity. For a common default, pass `--fragment-charge` and `--fragment-multiplicity`. Each group can override these defaults and the command-line method, basis and dispersion. AMBER requires a separate integer residue map per capped model and one for the full input. CHARMM uses the full ligand topology for all CGenFF assignments. Independent jobs support built-in solvents for AMBER and Water for CHARMM.

Site outputs live under `regions/site-001/regional`, `regions/site-002/regional` and so on. The zero-based `order.json` maps each reordered QM row back to its capped XYZ row. The full-system AMBER or CHARMM assembly maps these rows into the final topology and discards cap atoms. Check the [scheduler, retry and cache details](jobs.md) before submitting large calculations.

Repeat the command in the same directory to resume. After full assembly starts, keep the same structure, region definitions, program versions, force field and calculation options. Use a clean directory for changed chemistry. One controller owns a job directory at a time.
