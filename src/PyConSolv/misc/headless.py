"""Noninteractive equivalents of the prompts in a PyConSolv job."""
import json
from pathlib import Path


def load_config(filename):
    """Paths in a job file are relative to that file, independent of later chdir calls."""
    path = Path(filename).resolve()
    data = json.loads(path.read_text(encoding="utf-8"))

    def validate(options, nested=False):
        allowed = {"fragment_charges", "counterion", "counterion_count", "ion_xyz",
                   "ion_charge", "solvent_xyz", "epsilon", "refrac", "save_solvent",
                   "load_solvent", "restraints", "overwrite", "analysis"}
        if not nested:
            allowed.add("substructure")
        if not isinstance(options, dict):
            raise ValueError("Headless job settings must be a JSON object")
        unknown = set(options) - allowed
        if unknown:
            raise ValueError(f"Unknown job settings: {sorted(unknown)}")
        for key in ("fragment_charges", "analysis"):
            if key in options and not isinstance(options[key], dict):
                raise ValueError(f"{key} must be a JSON object")
        if type(options.get("overwrite", False)) is not bool:
            raise ValueError("overwrite must be true or false")
        for key in ("ion_xyz", "solvent_xyz", "save_solvent", "load_solvent"):
            if key in options:
                if not isinstance(options[key], str) or not options[key].strip():
                    raise ValueError(f"{key} must be a non-empty path")
                options[key] = str((path.parent / options[key]).resolve())
        if "substructure" in options:
            validate(options["substructure"], nested=True)

    validate(data)
    return data


def ask(options, key, prompt, default=None):
    if options is None:
        return input(prompt)
    value = options.get(key, default)
    if value is None:
        raise ValueError(f"Missing headless setting '{key}'")
    return str(value)


def write_charges(directory, pdbs, charges, total):
    """Match by residue name, preserving PDB order in chargeMap.dat."""
    names = [Path(pdb).stem for pdb in pdbs]
    if len(names) == 1 and not charges:
        charges = {names[0]: total}
    if not names or len(set(names)) != len(names) or set(charges) != set(names):
        raise ValueError(f"Set fragment_charges for exactly these residues: {', '.join(names)}")
    if any(type(q) is not int for q in charges.values()) or sum(charges.values()) != total:
        raise ValueError(f"Integer fragment_charges must sum to the system charge ({total})")
    (Path(directory) / "chargeMap.dat").write_text(
        "".join(f"{name} {charges[name]}\n" for name in names), encoding="utf-8")
