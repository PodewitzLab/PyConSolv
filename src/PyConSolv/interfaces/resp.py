"""Experimental single-stage RESP fitting to an ORCA electrostatic potential."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from rdkit.Chem import GetPeriodicTable
from scipy.constants import physical_constants
from scipy.spatial.distance import cdist, pdist

from .calculate import orca_executable, terminated_normally

BOHR_ANGSTROM = physical_constants["Bohr radius"][0] * 1e10


def _geometry(elements, coordinates):
    xyz = np.asarray(coordinates, dtype=float)
    if not len(elements) or xyz.shape != (len(elements), 3) or not np.isfinite(xyz).all():
        raise ValueError("Expected three finite coordinates per atom")
    if np.any(pdist(xyz) < 1e-8):
        raise ValueError("Coincident atoms cannot be fitted independently")
    return xyz


def fit_resp(elements, coordinates, points, potential, charge, *,
             restraint=0.0005, width=0.1, max_iterations=200):
    """Fit charges to one geometry, with coordinates, grid and ESP in atomic units.

    Minimize 1/2 ||Aq - V||² + a sum_non-H(sqrt(q² + b²) - b), where
    A[i,j] = 1 / distance(point_i, atom_j), subject to sum(q) = charge.
    """
    xyz = _geometry(elements, coordinates)
    grid = np.asarray(points, dtype=float)
    esp = np.asarray(potential, dtype=float)
    n = len(elements)
    if grid.ndim != 2 or grid.shape[1] != 3 or len(grid) < n:
        raise ValueError("Expected at least one 3D ESP point per atom")
    if esp.shape != (len(grid),) or not np.isfinite(esp).all() or not np.isfinite(grid).all():
        raise ValueError("Expected a finite potential for every finite grid point")
    if not np.isfinite([charge, restraint, width]).all() or restraint < 0 or width <= 0:
        raise ValueError("Invalid RESP charge or restraint parameters")

    # Accumulate normal equations in blocks to bound memory on large complexes.
    # The final row and column impose the charge constraint via a multiplier.
    system = np.ones((n + 1, n + 1))
    system[:n, :n] = 0
    system[n, n] = 0
    rhs = np.zeros(n + 1)
    rhs[n] = charge
    for start in range(0, len(grid), 4096):
        chunk = slice(start, start + 4096)
        distances = cdist(grid[chunk], xyz)
        if np.any(distances < 1e-8):
            raise ValueError("ESP point coincides with an atom")
        a = 1.0 / distances
        system[:n, :n] += a.T @ a
        rhs[:n] += a.T @ esp[chunk]

    non_hydrogen = np.array([el.upper() != "H" for el in elements])
    diagonal = system.diagonal()[:n].copy()
    indices = np.arange(n)
    q = np.full(n, charge / n)
    for _ in range(max_iterations):
        # Reweight the hyperbolic penalty until the charges are self-consistent.
        system[indices, indices] = diagonal + restraint * non_hydrogen / np.hypot(q, width)
        try:
            updated = np.linalg.solve(system, rhs)[:n]
        except np.linalg.LinAlgError as exc:
            raise ValueError("Singular RESP fit, check the geometry and sampling grid") from exc
        if not np.isfinite(updated).all() or abs(updated.sum() - charge) > 1e-8:
            raise RuntimeError("RESP fit produced invalid charges")
        if np.max(np.abs(updated - q)) < 1e-8:
            return updated
        q = updated
    raise RuntimeError("RESP fit did not converge")


def _surface(elements, xyz):
    """Sample exposed van der Waals shells, in angstroms, at ~1 point per Å²."""
    table = GetPeriodicTable()
    known = {table.GetElementSymbol(i) for i in range(1, 119)}
    unknown = set(elements) - known
    if unknown:
        raise ValueError(f"Unknown elements in RESP geometry: {sorted(unknown)}")
    radii = np.array([table.GetRvdw(el) for el in elements])
    shells = []
    for scale in (1.4, 1.6, 1.8, 2.0):
        for center, radius in zip(xyz, radii * scale):
            # Fibonacci sphere with uniform spacing in z and golden-angle azimuth.
            count = round(4 * np.pi * radius ** 2)
            i = np.arange(count)
            z = 1 - (2 * i + 1) / count
            r = np.sqrt(1 - z * z)
            phi = np.pi * (3 - np.sqrt(5)) * i
            points = center + radius * np.column_stack((r * np.cos(phi), r * np.sin(phi), z))
            exposed = (cdist(points, xyz) >= scale * radii - 1e-8).all(axis=1)
            shells.append(points[exposed])
    return np.vstack(shells)


def _potential(path, points):
    """Read orca_vpot's point count and x/y/z/potential rows in atomic units."""
    with path.open() as stream:
        if int(stream.readline()) != len(points):
            raise ValueError("Unexpected point count from orca_vpot")
        data = np.loadtxt(stream, ndmin=2)
    if data.shape != (len(points), 4) or not np.allclose(
            data[:, :3], points, rtol=0, atol=1e-5):
        raise ValueError("orca_vpot output does not match the requested grid")
    return data[:, 3]


def fit_orca_resp(path, orcaname, charge) -> Path:
    """Run orca_vpot and write atom-ordered Multiwfn-compatible .chg records."""
    folder = Path(path).resolve()
    vpot = orca_executable("orca_vpot")
    if not vpot:
        raise FileNotFoundError("Internal RESP requires orca_vpot on PATH")
    if orcaname not in ("orca_freq", "orca_opt"):
        raise ValueError("Expected orca_freq or orca_opt as the ORCA job name")
    if not terminated_normally(folder / f"{orcaname}.out"):
        raise RuntimeError(f"ORCA did not terminate normally, check {folder / orcaname}.out")
    gbw = folder / f"{orcaname}.gbw"
    if not gbw.is_file() or not gbw.stat().st_size:
        raise FileNotFoundError(f"Missing wavefunction {folder / orcaname}.gbw")
    # ORCA also accepts the virtual .scfp name inside a .densities container.
    densities = [folder / f"{orcaname}.{ext}" for ext in ("scfp", "densities")]
    if not any(item.is_file() and item.stat().st_size for item in densities):
        raise FileNotFoundError(f"Missing {orcaname} SCF density. Rerun ORCA with KeepDens.")
    geometry = folder / ("input.xyz" if orcaname == "orca_freq" else "orca_opt.xyz")
    lines = geometry.read_text().splitlines()
    atoms = [row.split() for row in lines[2:] if row.strip()]
    if not atoms or int(lines[0]) != len(atoms) or any(len(row) < 4 for row in atoms):
        raise ValueError(f"Invalid XYZ geometry in {geometry}")
    elements = [row[0].capitalize() for row in atoms]
    xyz = _geometry(elements, [row[1:4] for row in atoms])
    points = _surface(elements, xyz) / BOHR_ANGSTROM
    log = folder / f"{orcaname}.vpot.log"
    output = folder / f"{orcaname}.molden.chg"
    # Isolate output so an old vpot grid can never be mistaken for a new one.
    with TemporaryDirectory(dir=folder) as temp:
        grid = Path(temp) / "grid.xyz"
        result = Path(temp) / "grid.out"
        np.savetxt(grid, points, fmt="%.12f", header=str(len(points)), comments="")
        with log.open("w") as stream:
            proc = subprocess.run(
                [vpot, f"{orcaname}.gbw", f"{orcaname}.scfp",
                 str(grid), str(result)], cwd=folder, stdin=subprocess.DEVNULL,
                stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode or not result.is_file():
            raise RuntimeError(f"orca_vpot failed, see {log}")
        esp = _potential(result, points)
        q = fit_resp(elements, xyz / BOHR_ANGSTROM, points, esp, charge)
        charges = Path(temp) / "charges.chg"
        with charges.open("w") as stream:
            for el, (x, y, z), value in zip(elements, xyz, q):
                stream.write(f"{el} {x:.10f} {y:.10f} {z:.10f} {value:.12f}\n")
        result.replace(folder / f"{orcaname}.vpot.out")
        charges.replace(output)
    return output
