"""Run independent, file-based calculations and reuse verified results."""
from concurrent.futures import as_completed, ThreadPoolExecutor
from contextlib import contextmanager
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
from tempfile import TemporaryDirectory
from threading import Event
from uuid import uuid4

from .. import __version__


def _digest(obj):
    payload = json.dumps([1, __version__, obj], sort_keys=True, allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def executable_key(names):
    """Fingerprint installed programs without executing them or guessing versions."""
    tools = {}
    for name in names:
        name = os.fspath(name)
        if name in ('orca', 'orca_2mkl', 'orca_vpot', 'orca_mm'):
            from ..interfaces.calculate import orca_executable
            path = orca_executable(name)
        else:
            path = shutil.which(name)
        tools[name] = (dict(path=str(Path(path).resolve()), sha256=file_digest(path))
                       if path else None)
    return tools


def _paths(root, names):
    if not isinstance(names, (list, tuple)) or not names:
        raise ValueError('Specify a nonempty list of relative artifact paths')
    paths = []
    for name in names:
        path = Path(name)
        if (path.is_absolute() or not path.parts or '..' in path.parts
                or path.parts[0].startswith('.pyconsolv') or path.parts[0] == 'regional.log'):
            raise ValueError(f'Invalid job path: {name}')
        if any((root / p).is_symlink() for p in (path, *path.parents) if p.parts):
            raise ValueError(f'Symbolic links are not allowed in job paths: {name}')
        if any(p.is_relative_to(path) or path.is_relative_to(p) for p in paths):
            raise ValueError('Job inputs and outputs must be distinct and non-overlapping')
        paths.append(path)
    return paths


def _manifest(root, names):
    """Checksum all files, including large wavefunctions, without following symlinks."""
    records = {}

    def visit(path):
        name = str(path.relative_to(root))
        if path.is_symlink():
            raise ValueError(f'Refusing to cache a symbolic link: {path}')
        if path.is_dir():
            records[name] = None
            for child in path.iterdir():
                visit(child)
        elif path.is_file():
            records[name] = file_digest(path)
        else:
            raise FileNotFoundError(f'Missing or invalid artifact: {path}')

    for path in _paths(root, names):
        visit(root / path)
        if not any(value and (root / name).stat().st_size
                   for name, value in records.items() if Path(name).is_relative_to(path)):
            raise ValueError(f'Empty artifact: {root / path}')
    return records


def _verified(root, names, expected):
    try:
        return bool(expected) and _manifest(root, names) == expected
    except (FileNotFoundError, ValueError):
        return False


def _replace_text(path, text):
    tmp = path.with_name(path.name + '.' + uuid4().hex)
    try:
        tmp.write_text(text, encoding='utf-8')
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def _write(path, data):
    _replace_text(path, json.dumps(data, sort_keys=True))


@contextmanager
def _lock(path):
    with path.open('a') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        yield


def write_job_inputs(directory, files):
    """Stage text inputs without changing a queued or running calculation."""
    root = Path(directory).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if not isinstance(files, dict) or not all(isinstance(s, str) and s for s in files.values()):
        raise ValueError('Job inputs must be a mapping of filenames to nonempty text')
    with _lock(root / '.pyconsolv-job.lock'):
        names = _paths(root, list(files))
        pending = root / '.pyconsolv-pending.json'
        if pending.exists():
            state = json.loads(pending.read_text())
            expected = {str(name): hashlib.sha256(text.encode()).hexdigest()
                        for name, text in zip(names, files.values())}
            if (state.get('inputs', expected) != expected
                    or not _verified(root, names, expected)):
                raise RuntimeError(f'Cannot change the inputs of a pending SLURM job. Check {pending}.')
        else:
            for name, text in zip(names, files.values()):
                target = root / name
                if not target.is_file() or target.read_bytes() != text.encode():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    _replace_text(target, text)
    return list(files)


def archive_artifacts(root, names):
    """Only move declared, stale outputs. A failed rerun cannot reuse them."""
    root = Path(root)
    backup = root / '.pyconsolv-history' / uuid4().hex
    for name in _paths(root, names):
        source = root / name
        if source.exists():
            (backup / name).parent.mkdir(parents=True, exist_ok=True)
            source.rename(backup / name)


def _copy(source, target, outputs):
    for name in outputs:
        src, dst = source / name, target / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.is_dir():
            shutil.copytree(src, dst)
        else:
            shutil.copy2(src, dst)


def _entry(cache, directory, outputs, key):
    directory = Path(directory).resolve()
    root = Path(cache).resolve()
    paths = _paths(directory, outputs)
    if any(root.is_relative_to(directory / name) for name in paths):
        raise ValueError('Cache must be outside the output artifacts')
    root.mkdir(parents=True, exist_ok=True)
    entry = root / _digest([key, [str(p) for p in paths]])
    if entry.is_symlink() or (entry / 'files').is_symlink():
        raise ValueError(f'Invalid cache entry: {entry}')
    return entry


def restore_artifacts(cache, directory, outputs, key):
    """Restore a complete cache hit only. The caller supplies the chemistry key."""
    if cache is None:
        return False
    root = Path(directory).resolve()
    entry = _entry(cache, root, outputs, key)
    with _lock(entry.with_suffix('.lock')):
        try:
            expected = json.loads((entry / 'manifest.json').read_text())
        except (FileNotFoundError, json.JSONDecodeError, UnicodeDecodeError):
            return False
        if not _verified(entry / 'files', outputs, expected):
            return False
        archive_artifacts(root, outputs)
        _copy(entry / 'files', root, outputs)
        if not _verified(root, outputs, expected):
            raise RuntimeError(f'Failed to restore cache entry {entry}')
        return True


def store_artifacts(cache, directory, outputs, key):
    """Publish an immutable copy, never a hard link to a working calculation."""
    if cache is None:
        return
    root = Path(directory).resolve()
    entry = _entry(cache, root, outputs, key)
    manifest = _manifest(root, outputs)
    with _lock(entry.with_suffix('.lock')):
        if entry.exists() and _verified(entry / 'files', outputs, manifest):
            _write(entry / 'manifest.json', manifest)
            return
        with TemporaryDirectory(dir=entry.parent) as temp:
            stage = Path(temp) / 'new'
            _copy(root, stage / 'files', outputs)
            if not _verified(stage / 'files', outputs, manifest):
                raise RuntimeError(f'Output changed during cache write: {directory}')
            _write(stage / 'manifest.json', manifest)
            if entry.exists():
                entry.rename(Path(temp) / 'old')
            stage.rename(entry)


_SLURM_KEYS = {'partition', 'account', 'time', 'qos', 'constraint'}


def _submit(root, command, digest, cpu, memory, options, pending, sources, threaded=False):
    # Persist a token before calling sbatch. A crashed controller must never
    # blindly enqueue a second copy, even if it missed the sbatch response.
    token = uuid4().hex
    marker = '.pyconsolv-exit-' + token
    script = root / '.pyconsolv-region.sh'
    _replace_text(script,
        '#!/bin/sh\n' + shlex.join(command) +
        f'\ncode=$?\nprintf "%s\\n" "$code" > {marker}.tmp && mv {marker}.tmp {marker}\nexit "$code"\n')
    tasks, threads = (1, cpu) if threaded else (cpu, 1)
    args = ['sbatch', '--parsable', '--nodes=1', f'--ntasks={tasks}', f'--cpus-per-task={threads}',
            f'--mem-per-cpu={memory}M', '--output=regional.log',
            '--job-name=pyconsolv-' + token]
    args.extend(f'--{key}={options[key]}' for key in sorted(_SLURM_KEYS & options.keys()))
    state = dict(token=token, digest=digest, inputs=sources)
    _write(pending, state)
    try:
        result = subprocess.run([*args, script.name], cwd=root, capture_output=True, text=True)
    except OSError:
        pending.unlink()
        raise
    if result.returncode:
        pending.unlink()
        raise RuntimeError(f'sbatch rejected job in {root}: {result.stderr.strip()}')
    job_id = result.stdout.strip().split(';')[0]
    if not job_id.isdigit():
        raise RuntimeError(f'Unknown sbatch response. Inspect {pending} before retrying.')
    state['id'] = job_id
    _write(pending, state)
    print(f'Submitted SLURM job {job_id} for {root}', flush=True)


def _wait(root, pending, digest, poll, stop):
    state = json.loads(pending.read_text())
    if state['digest'] != digest:
        raise RuntimeError(f'Inputs changed while a SLURM job is outstanding. Check {pending}.')
    token = state['token']
    if not re.fullmatch('[a-f0-9]{32}', token):
        raise ValueError(f'Invalid SLURM state in {pending}')
    marker = root / ('.pyconsolv-exit-' + token)
    job_id = state.get('id')
    while not marker.is_file():
        if stop.wait(poll):
            raise RuntimeError(f'SLURM job remains submitted. Rerun to resume from {pending}')
        if marker.is_file():
            break
        if not job_id or not job_id.isdigit():
            raise RuntimeError(f'Check job pyconsolv-{token} before resuming from {pending}')
        queue = subprocess.run(['squeue', '--noheader', '--jobs=' + job_id, '--format=%T'],
                               cwd=root, capture_output=True, text=True)
        if not queue.returncode and queue.stdout.strip():
            continue
        if marker.is_file():
            break
        # A hard kill, timeout or cancellation can prevent the exit marker.
        # Fail closed if accounting is delayed or unavailable.
        if shutil.which('sacct'):
            result = subprocess.run(['sacct', '-nP', '-j', job_id, '-o', 'JobIDRaw,State'],
                                    cwd=root, capture_output=True, text=True)
            failures = {'FAILED', 'CANCELLED', 'TIMEOUT', 'OUT_OF_MEMORY', 'NODE_FAIL', 'BOOT_FAIL'}
            for line in result.stdout.splitlines():
                fields = line.strip().split('|')
                if (not result.returncode and len(fields) >= 2 and fields[0] == job_id
                        and fields[1].split(' ')[0] in failures):
                    pending.unlink()
                    raise RuntimeError(f'SLURM job {job_id} ended with {fields[1]}. Check {root}/regional.log')
        raise RuntimeError(f'Cannot verify SLURM job {job_id}. Retry to resume from {pending}.')
    return int(marker.read_text()), marker


def _run(job, scheduler, cache, options, stop):
    root = Path(job['directory']).resolve()
    inputs, outputs = job['inputs'], job['outputs']
    command = [os.fspath(arg) for arg in job['command']]
    cpu, memory = job['cpu'], job['memory']
    pending = root / '.pyconsolv-pending.json'
    done = root / '.pyconsolv-done.json'
    with _lock(root / '.pyconsolv-job.lock'):
        sources = _manifest(root, inputs)
        digest = _digest([job['key'], command, cpu, memory, sources, list(map(str, outputs))])
        marker = None
        if not pending.exists():
            if done.exists():
                try:
                    state = json.loads(done.read_text())
                except (json.JSONDecodeError, UnicodeDecodeError):
                    state = {}
                if (isinstance(state, dict) and state.get('digest') == digest
                        and _verified(root, outputs, state.get('files'))):
                    return 'resumed'
                done.unlink()
            if restore_artifacts(cache, root, outputs, digest):
                _write(done, dict(digest=digest, files=_manifest(root, outputs)))
                return 'cached'
            if stop.is_set():
                raise RuntimeError('Job cancelled before launch')
            archive_artifacts(root, outputs)
            if scheduler == 'slurm':
                _submit(root, command, digest, cpu, memory, options, pending, sources, job.get('threaded', False))
            else:
                with (root / 'regional.log').open('w') as stream:
                    status = subprocess.run(command, cwd=root, stdin=subprocess.DEVNULL,
                                            stdout=stream, stderr=subprocess.STDOUT).returncode
        if pending.exists():
            status, marker = _wait(root, pending, digest, options.get('poll_seconds', 30), stop)
        try:
            if status:
                raise RuntimeError(f'Region job failed with exit code {status}. Check {root}/regional.log')
            if _manifest(root, inputs) != sources:
                raise RuntimeError(f'Job inputs changed during execution in {root}')
            manifest = _manifest(root, outputs)
        except (RuntimeError, ValueError, FileNotFoundError):
            if marker:
                pending.unlink()
                marker.unlink()
            raise
        _write(done, dict(digest=digest, files=manifest))
        if marker:
            pending.unlink()
            marker.unlink()
        store_artifacts(cache, root, outputs, digest)
        return 'ran'


def run_jobs(jobs, *, workers=1, scheduler='local', cache=None, slurm=None):
    """Execute independent jobs, blocking until every required result is verified."""
    if scheduler not in ('local', 'slurm') or type(workers) is not int or workers < 1:
        raise ValueError('Expected scheduler local or slurm and a positive integer workers')
    options = {} if slurm is None else slurm
    if not isinstance(options, dict) or set(options) - _SLURM_KEYS - {'poll_seconds'}:
        raise ValueError('Invalid SLURM settings')
    poll = options.get('poll_seconds', 30)
    if type(poll) not in (int, float) or not math.isfinite(poll) or poll <= 0:
        raise ValueError('Expected positive SLURM poll_seconds')
    for key in _SLURM_KEYS & options.keys():
        if not isinstance(options[key], str) or not re.fullmatch(r'[a-zA-Z0-9_.:+,&|*\[\]-]+', options[key]):
            raise ValueError(f'Invalid SLURM setting: {key}')
    jobs = list(jobs)
    roots = []
    for job in jobs:
        root = Path(job['directory']).resolve(strict=True)
        if not root.is_dir() or any(root.is_relative_to(r) or r.is_relative_to(root) for r in roots):
            raise ValueError('Each job needs a separate existing working directory')
        roots.append(root)
        _paths(root, job['inputs'])
        _paths(root, job['outputs'])
        _paths(root, [*job['inputs'], *job['outputs']])
        if not isinstance(job['command'], (list, tuple)) or not job['command']:
            raise ValueError('Each job needs an executable and argument list')
        if any(type(job[k]) is not int or job[k] <= 0 for k in ('cpu', 'memory')):
            raise ValueError('Job cpu and memory must be positive integers')
    stop = Event()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(_run, job, scheduler, cache, options, stop) for job in jobs]
        try:
            for future in as_completed(futures):
                future.result()
            return [future.result() for future in futures]
        except BaseException:
            stop.set()
            for future in futures:
                future.cancel()
            raise
