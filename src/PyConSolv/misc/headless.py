"""Noninteractive equivalents of the prompts in a PyConSolv job."""
import json
from pathlib import Path


def load_config(filename):
    """Paths in a job file are relative to that file, independent of later chdir calls."""
    path = Path(filename).resolve()
    data = json.loads(path.read_text(encoding="utf-8"))

    def resolve(value, key):
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{key} must be a non-empty path")
        return str((path.parent / value).resolve())

    def validate(options, nested=False):
        allowed = {"fragment_charges", "atom_parameters", "counterion", "counterion_count", "ion_xyz",
                   "ion_charge", "solvent_xyz", "epsilon", "refrac", "save_solvent",
                   "load_solvent", "restraints", "overwrite", "analysis"}
        if not nested:
            allowed.update({"substructure", "regions", "workers", "scheduler", "slurm", "cache",
                            "mm_charges", "embedding", "regional_resp", "openmm", "validation",
                            "qm_backend", "pyscf"})
        if not isinstance(options, dict):
            raise ValueError("Headless job settings must be a JSON object")
        unknown = set(options) - allowed
        if unknown:
            raise ValueError(f"Unknown job settings: {sorted(unknown)}")
        for key in ("fragment_charges", "atom_parameters", "analysis", "openmm", "validation", "slurm", "pyscf"):
            if key in options and not isinstance(options[key], dict):
                raise ValueError(f"{key} must be a JSON object")
        for key in ("overwrite", "embedding", "regional_resp"):
            if key in options and type(options[key]) is not bool:
                raise ValueError(f"{key} must be true or false")
        if "regions" in options and not isinstance(options["regions"], list):
            raise ValueError("regions must be a list")
        if options.get("cache") is None:
            options.pop("cache", None)
        for section in ("openmm", "validation"):
            settings = options.get(section, {})
            for key in ("output", "xyz", "hessian", "resume_from"):
                if key in settings:
                    settings[key] = resolve(settings[key], key)
            if "params" in settings:
                if not isinstance(settings["params"], list):
                    raise ValueError("params must be a list of parameter paths")
                settings["params"] = [resolve(name, "params") for name in settings["params"]]
        for key in ("ion_xyz", "solvent_xyz", "save_solvent", "load_solvent", "cache"):
            if key in options:
                options[key] = resolve(options[key], key)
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
