"""Publish PySCF calculations for the existing AMBER and CHARMM consumers.

The orca_* paths are historical interchange names. Only XYZ, point charges
and Hessian blocks are exported there. The engine identity, provenance and
checksums live in each stage's pyscf.json, written last on success.
"""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .. import __version__
from ..misc.regional_charges import _geometry
from ..misc.regional_jobs import file_digest
from .resp import BOHR_ANGSTROM


def _embedding(path):
    if not path.exists():
        return None
    lines = path.read_text().splitlines()
    rows = [line.split() for line in lines[1:] if line.strip()]
    if not rows or int(lines[0]) != len(rows) or any(len(row) != 4 for row in rows):
        raise ValueError(f'Expected a point count and charge x y z records in {path}')
    points = np.asarray(rows, dtype=float)
    if not np.isfinite(points).all():
        raise ValueError(f'Nonfinite embedding data in {path}')
    return points


def _write_hessian(path, symbols, xyz, hessian):
    """Emit the two blocks needed by FFTK, MCPB conversion and validation."""
    from pyscf.data.elements import MASSES, charge

    n = 3 * len(symbols)
    hessian = np.asarray(hessian, dtype=float)
    if hessian.shape != (n, n) or not np.isfinite(hessian).all():
        raise ValueError('Invalid Cartesian Hessian from PySCF')
    with path.open('w') as stream:
        print('$hessian', n, sep='\n', file=stream)
        for start in range(0, n, 5):
            print(*range(start, min(start + 5, n)), file=stream)
            for i, row in enumerate(hessian):
                print(i, *(f'{x:.15e}' for x in row[start:start + 5]), file=stream)
        print('$atoms', len(symbols), sep='\n', file=stream)
        for atom, coords in zip(symbols, xyz / BOHR_ANGSTROM):
            print(atom, MASSES[charge(atom)], *(f'{x:.12f}' for x in coords), file=stream)
        print('$end', file=stream)


def _cached(folder, inputs, outputs):
    try:
        record = json.loads((folder / 'pyscf.json').read_text())
        if (isinstance(record, dict) and record.get('inputs') == inputs
                and record.get('outputs') == {name: file_digest(folder / name) for name in outputs}
                and type(record.get('energy_hartree')) in (int, float)
                and np.isfinite(record['energy_hartree'])):
            return record
    except (OSError, ValueError):
        pass
    return None


def _stage(folder, settings, backend, source, field, optimize, freq, resp, verify):
    from .pyscf_engine import calculate

    stem = 'orca_freq' if freq else 'orca_opt'
    outputs = ['input.xyz', 'orca_freq.hess'] if freq else ['orca_opt.xyz']
    if resp:
        outputs.append(stem + '.molden.chg')
    inputs = dict(backend=backend, settings=settings, xyz_sha256=file_digest(source),
                  embedding_sha256=file_digest(field) if field.exists() else None,
                  optimize=optimize, hessian=freq, resp=resp)
    cached = _cached(folder, inputs, outputs)
    if cached:
        return cached
    if verify:
        raise ValueError(f'PySCF settings or files changed in {folder}. Use a fresh calculation directory.')

    symbols, coords = _geometry(source.read_text())
    points = _embedding(field)
    folder.mkdir(exist_ok=True)
    (folder / 'pyscf.json').unlink(missing_ok=True)
    result = calculate(symbols, np.asarray(coords), **settings, point_charges=points, optimize=optimize,
                       hessian=freq, resp=resp, log=str(folder / 'pyscf.log'))
    energy = float(result['energy'])
    xyz = np.asarray(result['coordinates'], dtype=float)
    if xyz.shape != (len(symbols), 3) or not np.isfinite(xyz).all() or not np.isfinite(energy):
        raise ValueError('Invalid geometry or energy from PySCF')
    if not optimize and not np.allclose(xyz, coords, atol=1e-8, rtol=0):
        raise ValueError('PySCF changed a fixed geometry')
    if (file_digest(source) != inputs['xyz_sha256']
            or (file_digest(field) if field.exists() else None) != inputs['embedding_sha256']):
        raise RuntimeError('Geometry or embedding changed during PySCF execution')

    rows = [f'{el} {x:.12f} {y:.12f} {z:.12f}' for el, (x, y, z) in zip(symbols, xyz)]
    with TemporaryDirectory(dir=folder) as temp:
        stage = Path(temp)
        if freq:
            (stage / 'input.xyz').write_bytes(source.read_bytes())
            _write_hessian(stage / 'orca_freq.hess', symbols, xyz, result['hessian'])
        else:
            (stage / 'orca_opt.xyz').write_text(f'{len(rows)}\nPySCF {energy:.14f} Ha\n' +
                                                 '\n'.join(rows) + '\n')
        if resp:
            q = np.asarray(result['charges'], dtype=float)
            if (q.shape != (len(symbols),) or not np.isfinite(q).all()
                    or abs(q.sum() - settings.get('charge', 0)) > 1e-7):
                raise ValueError('Invalid RESP charges from PySCF')
            (stage / (stem + '.molden.chg')).write_text(
                ''.join(f'{row} {value:.12f}\n' for row, value in zip(rows, q)))
        record = dict(inputs=inputs, energy_hartree=energy,
                      outputs={name: file_digest(stage / name) for name in outputs})
        (stage / 'pyscf.json').write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
        for name in [*outputs, 'pyscf.json']:
            (stage / name).replace(folder / name)
    return record


def _job(root, settings, opt, freq, hydrogens_only, fit_charges, verify):
    try:
        import pyscf
    except ImportError as exc:
        raise RuntimeError('Install the PyConSolv pyscf extra to use the PySCF backend') from exc
    backend = dict(name='pyscf', version=pyscf.__version__, pyconsolv=__version__)
    qm = Path(root).resolve() / 'orca_calculations'
    geometry = qm / 'opt'
    field = geometry / 'environment.pc'
    if not freq and (qm / 'freq/orca_freq.hess').exists():
        raise ValueError('Existing Hessian conflicts with this PySCF job. Use a fresh calculation directory.')
    source = geometry / 'input.xyz'
    if freq and not opt:
        # A fixed-geometry Hessian already requires an SCF solve. Avoid a
        # redundant single point, and verify the geometry before any reuse.
        if (geometry / 'pyscf.json').exists():
            raise ValueError('Existing PySCF stage conflicts with --noopt. Use a fresh calculation directory.')
        output = geometry / 'orca_opt.xyz'
        if not output.is_file() or file_digest(output) != file_digest(source):
            if verify:
                raise ValueError('PySCF input geometry changed. Use a fresh calculation directory.')
            output.write_bytes(source.read_bytes())
    else:
        optimize = 'hydrogens' if opt and hydrogens_only else opt
        record = _stage(geometry, settings, backend, source, field, optimize, False,
                        fit_charges and not freq, verify)
    if freq:
        record = _stage(qm / 'freq', settings, backend, geometry / 'orca_opt.xyz', field,
                        False, True, fit_charges, verify)
    return record


def run_pyscf(root, settings, *, opt, freq, hydrogens_only=False, fit_charges=True):
    """Run or reuse each completed stage. Fit the density at the final geometry."""
    return _job(root, settings, opt, freq, hydrogens_only, fit_charges, verify=False)


def verify_pyscf(root, settings, *, opt, freq, hydrogens_only=False, fit_charges=True):
    """Refuse to mix stale QM data with later stages of a restarted workflow."""
    return _job(root, settings, opt, freq, hydrogens_only, fit_charges, verify=True)
