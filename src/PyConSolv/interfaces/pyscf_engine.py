"""Molecular PySCF calculations in atomic units with an angstrom input boundary."""
from contextlib import nullcontext
from numbers import Integral
from pathlib import Path
import re

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist

from .resp import BOHR_ANGSTROM, _geometry, _surface, fit_resp


def _pyscf():
    try:
        from pyscf import dft, gto, lib, qmmm, scf, solvent
    except ImportError as exc:
        raise RuntimeError("Install PyConSolv[pyscf] to use the PySCF backend") from exc
    return dft, gto, lib, qmmm, scf, solvent


def _name(value):
    return isinstance(value, str) and value.strip() and len(value.splitlines()) == 1


def validate_options(*, charge=0, multiplicity=1, method='PBE0', basis='def2-SVP', ecp=None,
                     cpu=1, memory=2000, epsilon=None, point_charges=None, optimize=False,
                     hessian=False, resp=False, max_iterations=200, grid_level=3, log=None,
                     dihedral=None):
    """Check user settings before starting a calculation or launching workers."""
    if type(charge) is not int:
        raise ValueError('PySCF charge must be an integer')
    for key, value in (('multiplicity', multiplicity), ('cpu', cpu), ('memory', memory),
                       ('max_iterations', max_iterations)):
        if type(value) is not int or value < 1:
            raise ValueError(f'PySCF {key} must be a positive integer')
    if type(grid_level) is not int or not 0 <= grid_level <= 9:
        raise ValueError('PySCF grid_level must be an integer between 0 and 9')
    if epsilon is not None and (type(epsilon) not in (int, float)
                                or not np.isfinite(epsilon) or epsilon <= 1):
        raise ValueError('PySCF epsilon must exceed 1 for C-PCM or be null for vacuum')
    if point_charges is not None:
        external = np.asarray(point_charges, dtype=float)
        if external.ndim != 2 or external.shape[1] != 4 or not np.isfinite(external).all():
            raise ValueError('Expected finite point charges in q, x, y, z order')
    if type(optimize) is not bool and optimize != 'hydrogens':
        raise ValueError("PySCF optimize must be a boolean or 'hydrogens'")
    if type(hessian) is not bool or type(resp) is not bool:
        raise ValueError('PySCF hessian and resp must be booleans')
    if dihedral is not None:
        if (optimize is not True or not isinstance(dihedral, (list, tuple, np.ndarray))
                or len(dihedral) != 4
                or any(not isinstance(i, Integral) or isinstance(i, bool) or i < 0 for i in dihedral)
                or len(set(dihedral)) != 4):
            raise ValueError('A fixed dihedral requires optimization and four distinct zero-based indices')
    for key, option in (('basis', basis), ('ecp', ecp)):
        if key == 'ecp' and option is None:
            continue
        if not (_name(option) or isinstance(option, dict) and option and all(
                _name(k) and _name(v) for k, v in option.items())):
            raise ValueError(f'PySCF {key} requires a name or element-to-name mapping')
    if not _name(method):
        raise ValueError('Specify HF, RHF, UHF or a PySCF functional as method')
    if re.search(r'[- ]D[34]', method, re.IGNORECASE):
        raise ValueError('PySCF dispersion corrections are unsupported. Choose an uncorrected method.')
    dft, gto = _pyscf()[:2]
    for option in (basis, ecp):
        if isinstance(option, dict):
            keys = {k.capitalize() for k in option}
            if len(keys) != len(option) or any(
                    k != 'Default' and k not in gto.mole.ELEMENTS[1:] for k in keys):
                raise ValueError('Use distinct chemical element symbols in PySCF basis and ECP maps')
    if method.upper() == 'RHF' and multiplicity != 1:
        raise ValueError('RHF requires a singlet. Use HF or UHF for open shells.')
    if method.upper() not in ('HF', 'RHF', 'UHF'):
        try:
            dft.libxc.parse_xc(method)
        except (ValueError, KeyError, TypeError, RuntimeError) as exc:
            raise ValueError(f'Unknown PySCF method {method!r}') from exc


def _atom_options(gto, elements, basis, ecp):
    """Expand named basis sets and ECPs for the elements actually in a region."""
    def settings(option):
        if isinstance(option, dict):
            return {k.capitalize(): v for k, v in option.items()}
        return {'Default': option}

    bases, potentials = settings(basis), settings(ecp)
    selected, cores = {}, {}
    for symbol in sorted(set(elements)):
        name = bases.get(symbol, bases.get('Default'))
        if not name:
            raise ValueError(f'No PySCF basis specified for {symbol}')
        selected[symbol] = name
        potential = potentials.get(symbol, potentials.get('Default'))
        # A valence-only heavy atom basis with an all-electron Hamiltonian
        # can converge to a meaningless result. Use its matching core.
        if potential is None and name.lower().startswith(('def2', 'lanl2')):
            potential = name
        if potential:
            data = gto.basis.load_ecp(potential, symbol)
            if data:
                cores[symbol] = data
            elif symbol in potentials or name.lower().startswith('def2') and gto.charge(symbol) > 36:
                raise ValueError(f'No {potential} ECP available for {symbol}')
    if isinstance(ecp, str) and not cores:
        raise ValueError(f'No {ecp} ECP found for the selected elements')
    return selected, cores


def _fit(mf, elements, xyz, charge):
    """Fit the polarized QM density without adding the embedding field to its ESP."""
    mol = mf.mol
    density = np.asarray(mf.make_rdm1())
    if density.ndim == 3:
        density = density.sum(axis=0)
    grid = _surface(elements, xyz) / BOHR_ANGSTROM
    coords = mol.atom_coords()
    values = np.empty(len(grid))
    # Bound temporary AO integrals to a fraction of the calculation budget.
    block = max(1, min(256, int(mol.max_memory * 1e6 / (64 * mol.nao**2))))
    for start in range(0, len(grid), block):
        chunk = slice(start, start + block)
        points = grid[chunk]
        nuclear = (1 / cdist(points, coords)) @ mol.atom_charges()
        integrals = mol.intor('int1e_grids', grids=points)
        values[chunk] = nuclear - np.einsum('gij,ij->g', integrals, density)
    return fit_resp(elements, coords, grid, values, charge)


def _relax(xyz, movable, evaluate, max_iterations, dihedral):
    """Use Cartesian gradients in Ha/bohr, freezing non-selected atoms exactly."""
    def geometry(x):
        current = xyz.copy()
        current[movable] = x.reshape(-1, 3)
        return current

    def objective(x):
        energy, gradient = evaluate(geometry(x))
        return energy, gradient[movable].ravel()

    x0 = xyz[movable].ravel()
    if not len(x0):
        return xyz
    if dihedral is None:
        result = minimize(objective, x0, jac=True, method='L-BFGS-B',
                          options=dict(maxiter=max_iterations, gtol=3e-5, ftol=1e-13))
    else:
        from ..misc.torsions import _dihedral
        if max(dihedral) >= len(xyz):
            raise ValueError('Dihedral atom outside the PySCF geometry')
        target = _dihedral(xyz, dihedral)

        def difference(x):
            delta = _dihedral(geometry(x), dihedral) - target
            return np.arctan2(np.sin(delta), np.cos(delta))

        result = minimize(objective, x0, jac=True, method='SLSQP',
                          constraints={'type': 'eq', 'fun': difference},
                          options=dict(maxiter=max_iterations, ftol=1e-10))
        if abs(difference(result.x)) > 1e-5:
            raise RuntimeError('PySCF optimization missed its torsion constraint')
    if dihedral is None and np.max(np.abs(result.jac)) > 1e-4:
        raise RuntimeError('PySCF optimization did not reduce the maximum force below 0.0001 Ha/bohr')
    if not result.success:
        raise RuntimeError(f'PySCF geometry optimization failed: {result.message}')
    return geometry(result.x)


def _hessian(mf, xyz, gradient, numeric):
    n = xyz.size
    if numeric:
        # The gas-phase Hessian lacks derivatives of external point charges.
        # Differentiate the complete embedded or solvated gradient in bohr.
        step = 0.001
        matrix = np.empty((n, n))
        for i in range(n):
            delta = np.zeros_like(xyz)
            delta.flat[i] = step
            plus = gradient(xyz + delta)
            minus = gradient(xyz - delta)
            matrix[:, i] = ((plus - minus) / (2 * step)).ravel()
    else:
        blocks = mf.Hessian().kernel()
        matrix = blocks.transpose(0, 2, 1, 3).reshape(n, n)
    if not np.isfinite(matrix).all():
        raise RuntimeError('Nonfinite PySCF Hessian')
    return (matrix + matrix.T) / 2


def calculate(elements, coordinates, *, charge=0, multiplicity=1, method='PBE0',
              basis='def2-SVP', ecp=None, cpu=1, memory=2000, epsilon=None,
              point_charges=None, optimize=False, hessian=False, resp=False,
              max_iterations=200, grid_level=3, log=None, dihedral=None):
    """Run molecular HF or DFT and return coordinates in Å and energies in Ha.

    Memory is MB per CPU. Point charges use e and Å. A non-null dielectric
    enables C-PCM. The Cartesian Hessian, when requested, covers *all* atoms
    in input order and has units Ha/bohr² even after H-only optimization.
    """
    validate_options(charge=charge, multiplicity=multiplicity, method=method, basis=basis,
                     ecp=ecp, cpu=cpu, memory=memory, epsilon=epsilon, point_charges=point_charges,
                     optimize=optimize, hessian=hessian, resp=resp, max_iterations=max_iterations,
                     grid_level=grid_level, dihedral=dihedral)
    dft, gto, lib, qmmm, scf, solvent = _pyscf()
    elements = [el.capitalize() for el in elements]
    initial = _geometry(elements, coordinates)
    xyz = initial / BOHR_ANGSTROM
    external = None if point_charges is None else np.asarray(point_charges, dtype=float)
    hf = method.upper() in ('HF', 'RHF', 'UHF')
    unrestricted = multiplicity > 1 or method.upper() == 'UHF'
    try:
        bases, cores = _atom_options(gto, elements, basis, ecp)
        with lib.with_omp_threads(cpu), (Path(log).open('w') if log else nullcontext()) as stream:
            mol = gto.Mole()
            if stream is not None:
                mol.stdout = stream
            mol.build(atom=list(zip(elements, xyz)), unit='Bohr', basis=bases, ecp=cores,
                      charge=charge, spin=multiplicity - 1, verbose=3 if stream else 0,
                      max_memory=cpu * memory, parse_arg=False)
            if mol.nelectron < 1 or mol.nelectron < mol.spin or mol.nelec[0] > mol.nao:
                raise ValueError('Impossible electron count for the selected charge and multiplicity')

            def solve(coords, dm=None):
                _geometry(elements, coords)
                molecule = mol.set_geom_(coords, unit='Bohr', inplace=False)
                if hf:
                    mf = scf.UHF(molecule) if unrestricted else scf.RHF(molecule)
                else:
                    mf = dft.UKS(molecule) if unrestricted else dft.RKS(molecule)
                    mf.xc = method
                    mf.grids.level = grid_level
                if external is not None and len(external):
                    if np.any(cdist(coords * BOHR_ANGSTROM, external[:, 1:]) < 1e-5):
                        raise ValueError('Point charge coincides with a QM atom')
                    mf = qmmm.mm_charge(mf, external[:, 1:], external[:, 0], unit='Angstrom')
                if epsilon is not None:
                    mf = solvent.PCM(mf)
                    mf.with_solvent.method = 'C-PCM'
                    mf.with_solvent.eps = epsilon
                mf.chkfile = None
                mf.conv_tol = 1e-11
                mf.max_cycle = max_iterations
                mf.kernel(dm0=dm)
                if not mf.converged or not np.isfinite(mf.e_tot):
                    raise RuntimeError('PySCF SCF calculation did not converge')
                return mf

            def gradient(mf):
                grad = mf.nuc_grad_method()
                if not hf:
                    grad.grid_response = True
                values = grad.kernel()
                if not np.isfinite(values).all():
                    raise RuntimeError('Nonfinite PySCF gradient')
                return values

            if optimize:
                last_dm = None

                def evaluate(coords):
                    nonlocal last_dm
                    current = solve(coords, last_dm)
                    last_dm = current.make_rdm1()
                    return current.e_tot, gradient(current)

                movable = np.array([optimize is True or el == 'H' for el in elements])
                xyz = _relax(xyz, movable, evaluate, max_iterations, dihedral)
                final = solve(xyz, last_dm)
            else:
                final = solve(xyz)
            coords = initial.copy()
            if optimize:
                coords[movable] = xyz[movable] * BOHR_ANGSTROM
            matrix = None
            if hessian:
                dm = final.make_rdm1()
                # The unrestricted analytical response needs occupied orbitals
                # in both spin blocks. A fully polarized system has no beta block.
                numeric = external is not None or epsilon is not None or mol.nelec[1] == 0
                matrix = _hessian(final, xyz, lambda pos: gradient(solve(pos, dm)), numeric)
            charges = _fit(final, elements, coords, charge) if resp else None
            return dict(coordinates=coords, energy=float(final.e_tot), hessian=matrix, charges=charges)
    except (KeyError, TypeError, AssertionError, IndexError, np.linalg.LinAlgError) as exc:
        raise ValueError(f'Invalid or unsupported PySCF calculation: {exc}') from exc
