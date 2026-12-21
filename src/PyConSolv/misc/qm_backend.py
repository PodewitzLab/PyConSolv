"""Common QM selection and conversion of CLI and job options."""
from importlib.metadata import PackageNotFoundError, version


def select_engines(backend, resp_engine):
    if backend not in ('orca', 'pyscf'):
        raise ValueError('Choose orca or pyscf as the QM backend')
    if resp_engine is None:
        resp_engine = 'internal' if backend == 'pyscf' else 'multiwfn'
    if resp_engine not in ('multiwfn', 'internal'):
        raise ValueError(f'Unsupported RESP engine: {resp_engine}')
    if backend == 'pyscf' and resp_engine != 'internal':
        raise ValueError('PySCF requires internal RESP. Omit --resp-engine or select internal.')
    return resp_engine


def dispersion(backend, value):
    if value is None:
        return 'D4' if backend == 'orca' else ''
    if value.lower() in ('n', 'none', ''):
        return ''
    if backend == 'pyscf':
        raise ValueError('PySCF does not support --dispersion. Omit this option or choose ORCA.')
    return value


def pyscf_version():
    try:
        return version('pyscf')
    except PackageNotFoundError as exc:
        raise ImportError("Install PySCF with python -m pip install 'PyConSolv[pyscf]'") from exc


def pyscf_settings(options, *, method, basis, charge, multiplicity, cpu, memory):
    """Use a separate dielectric for quantum calculations and MD solvent."""
    extra = dict(options)
    unknown = set(extra) - {'basis_overrides', 'ecp', 'epsilon', 'grid_level', 'max_iterations'}
    if unknown:
        raise ValueError(f'Unknown pyscf settings: {sorted(unknown)}')
    overrides = extra.pop('basis_overrides', {})
    if not isinstance(overrides, dict) or 'default' in overrides:
        raise ValueError('pyscf.basis_overrides must map element symbols to basis names')
    if overrides:
        basis = {'default': basis, **overrides}
    return dict(method=method, basis=basis, charge=charge, multiplicity=multiplicity,
                cpu=cpu, memory=memory, **extra)
