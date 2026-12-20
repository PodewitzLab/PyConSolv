"""Fixed point-charge embedding and charge transfer from capped QM regions."""
from math import dist, fsum, isfinite
from numbers import Integral
from pathlib import Path

from .fragmenting import Fragmentor


_TOLERANCE = 1e-4  # e, including printed charge rounding


def _geometry(text):
    lines = text.splitlines()
    atoms = [row.split() for row in lines[2:] if row.strip()]
    if not atoms or len(atoms) != int(lines[0]) or any(len(row) != 4 for row in atoms):
        raise ValueError('Expected an XYZ file with one coordinate row per atom')
    coords = [tuple(map(float, row[1:])) for row in atoms]
    if not all(isfinite(x) for xyz in coords for x in xyz):
        raise ValueError('Nonfinite coordinates in XYZ file')
    return [row[0].capitalize() for row in atoms], coords


def validate_mm_charges(xyz_path, mm_charges):
    """Return one partial charge per original atom, in units of e."""
    elements, _ = _geometry(Path(xyz_path).read_text())
    if (not isinstance(mm_charges, list) or len(mm_charges) != len(elements)
            or any(type(q) not in (int, float) or not isfinite(q) for q in mm_charges)):
        raise ValueError(f'mm_charges must contain {len(elements)} finite numbers in original XYZ order')
    return list(map(float, mm_charges))


def _retained(region, n):
    indices = [i for i in region.indices if i is not None]
    if (not indices or any(type(i) is not int or not 0 <= i < n for i in indices)
            or len(set(indices)) != len(indices)
            or region.indices != indices + [None] * len(region.boundary)):
        raise ValueError('Invalid regional atom or cap mapping')
    keep = set(indices)
    outside = set()
    for inside, excluded in region.boundary:
        if inside not in keep or not 0 <= excluded < n or excluded in keep or excluded in outside:
            raise ValueError('Invalid region boundary. Include the shared boundary atom.')
        outside.add(excluded)
    return keep


def write_embedding(directory, region, xyz_path, mm_charges):
    """Write ORCA point charges in e and Å, shifting cut-site charges to MM neighbors."""
    n = len(_geometry(Path(xyz_path).read_text())[0])
    keep = _retained(region, n)
    if len(keep) == n:
        return ''
    charges = validate_mm_charges(xyz_path, mm_charges)
    graph = Fragmentor(str(xyz_path)).xyz
    cut = {j for _, j in region.boundary}
    external = set(range(n)) - keep - cut
    # Do not place a point charge next to a link hydrogen. Share the charge
    # of each removed MM boundary atom among its *remaining* bonded neighbors.
    for anchor, j in region.boundary:
        if j not in graph.linkList[anchor]:
            raise ValueError('Region boundary is not a bond in the input structure')
        recipients = external.intersection(graph.linkList[j])
        if not recipients and charges[j] != 0:
            raise ValueError(f'No MM neighbors for charge on boundary atom {j + 1}. Enlarge the region.')
        for neighbor in recipients:
            charges[neighbor] += charges[j] / len(recipients)
    if not external:
        return ''
    _, model_coords = _geometry(region.xyz)
    rows = []
    for i in sorted(external):
        position = graph.coords[i]
        if any(dist(position, atom) < 1.0 for atom in model_coords):
            raise ValueError(f'MM atom {i + 1} is too close to the capped region. Enlarge the region.')
        x, y, z = position
        rows.append(f'{charges[i]:.12f} {x:.12f} {y:.12f} {z:.12f}')
    path = Path(directory) / 'environment.pc'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f'{len(rows)}\n' + '\n'.join(rows) + '\n')
    return '%pointcharges "environment.pc"'


def validate_charge_budget(xyz_path, total_charge, mm_charges, regions, region_charges):
    """Check that local net charges plus the untouched MM atoms give the solute charge."""
    n = len(_geometry(Path(xyz_path).read_text())[0])
    if (type(total_charge) is not int or len(regions) != len(region_charges) or not regions
            or any(type(q) is not int for q in region_charges)):
        raise ValueError('Specify an integer net charge for the full system and each QM region')
    covered = set()
    for region in regions:
        retained = _retained(region, n)
        if retained & covered:
            raise ValueError('Overlapping QM regions cannot be assigned independent charges')
        covered.update(retained)
    mm = set(range(n)) - covered
    if mm_charges is None and mm:
        raise ValueError(f'Provide mm_charges in original XYZ order for the {len(mm)} MM atoms')
    charges = validate_mm_charges(xyz_path, mm_charges) if mm_charges is not None else []
    net = sum(region_charges) + fsum(charges[i] for i in mm)
    if abs(net - total_charge) > _TOLERANCE:
        raise ValueError(f'QM region charges plus MM charges sum to {net:.8g} e, expected {total_charge} e')


def assemble_charges(xyz_path, total_charge, mm_charges, results, output_path):
    """Assemble a full-system .chg in original XYZ order, without global rescaling.

    Each result is (region, map_to_local, chg_path, expected_region_charge).
    map_to_local[k] is the zero-based capped model atom corresponding to
    row k of the fitted file, including the individual link hydrogens.
    """
    results = list(results)
    validate_charge_budget(xyz_path, total_charge, mm_charges,
                           [r[0] for r in results], [r[3] for r in results])
    elements, coords = _geometry(Path(xyz_path).read_text())
    charges = list(mm_charges) if mm_charges is not None else [0.] * len(elements)
    for region, order, path, expected in results:
        lines = [row.split() for row in Path(path).read_text().splitlines() if row.strip()]
        count = len(region.indices)
        order = list(order)
        if (len(lines) != count or any(len(row) != 5 for row in lines)
                or any(isinstance(i, bool) or not isinstance(i, Integral) for i in order)
                or sorted(order) != list(range(count))):
            raise ValueError(f'Invalid regional charge count or mapping for {path}')
        local = [0.] * count
        for row, i in zip(lines, order):
            idx = region.indices[i]
            element = 'H' if idx is None else elements[idx]
            if row[0].capitalize() != element:
                raise ValueError(f'Charge atom order does not match regional geometry in {path}')
            x, y, z, q = map(float, row[1:])
            if not all(map(isfinite, (x, y, z, q))):
                raise ValueError(f'Nonfinite regional charge data in {path}')
            # The regional ORCA optimization only relaxes hydrogen atoms.
            if element != 'H' and dist((x, y, z), coords[idx]) > 1e-3:
                raise ValueError(f'Heavy atom {idx + 1} moved or was reordered in {path}')
            local[i] = q
        if abs(fsum(local) - expected) > _TOLERANCE:
            raise ValueError(f'Charges in {path} do not sum to {expected} e')
        for idx, q in zip(region.indices, local):
            if idx is not None:
                charges[idx] = q
        # Apply cap corrections after assigning all retained atoms, even if
        # ORCA placed a cap first or several cuts share one anchor.
        for i, (anchor, _) in enumerate(region.boundary, count - len(region.boundary)):
            charges[anchor] += local[i]
    if abs(fsum(charges) - total_charge) > _TOLERANCE:
        raise ValueError('Assembled regional RESP charges do not conserve the total charge')
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(''.join(f'{el} {x:.12f} {y:.12f} {z:.12f} {q:.12f}\n'
                              for el, (x, y, z), q in zip(elements, coords, charges)))
    return output
