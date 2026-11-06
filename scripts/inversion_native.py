#!/usr/bin/env python3
"""Build/cache the optional inversion extension with the selected Python.

Activation permits fallback (exit 2). Release builds and verification are strict.
No dependency downloads or compilation happen when the scoring module imports.
"""
import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
import sysconfig
import tempfile

PACKAGE = Path('cphasing/algorithms/inversion')
SOURCES = ('setup.py', 'pyproject.toml', *(str(PACKAGE / name) for name in
           ('_native.c', '_scan.c', '_scan.h', '_input.c', '_input.h')))
BUILD_ENV = ('CC', 'CPP', 'CFLAGS', 'CPPFLAGS', 'LDFLAGS', 'LDSHARED')
POLICY = 1


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identity():
    arch = platform.machine().lower()
    arch = 'aarch64' if arch == 'arm64' else arch
    if (platform.system() != 'Linux' or arch not in ('x86_64', 'aarch64')
            or sys.implementation.name != 'cpython'):
        raise ValueError('Inversion builds support linux-64 and linux-aarch64.')
    return {'implementation': sys.implementation.name, 'python': list(sys.version_info[:2]),
            'soabi': sysconfig.get_config_var('SOABI'),
            'extension_suffix': sysconfig.get_config_var('EXT_SUFFIX'), 'architecture': arch}


def signature(root):
    return {'policy': POLICY, 'runtime': identity(),
            'sources': {name: digest(root / name) for name in SOURCES}}


def paths(root):
    runtime = identity()
    key = hashlib.sha256(json.dumps(runtime, sort_keys=True).encode()).hexdigest()[:16]
    return (root / PACKAGE / ('_native' + runtime['extension_suffix']),
            root / ('.native-install-inversion-' + key + '.json'))


def read_record(path):
    try:
        value = json.loads(path.read_text())
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def write_record(path, record):
    fd, temporary = tempfile.mkstemp(prefix=path.name + '-', dir=path.parent)
    try:
        with os.fdopen(fd, 'w') as stream:
            json.dump(record, stream, indent=2)
            stream.write('\n')
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def build_flags():
    return {name: os.environ.get(name, '') for name in BUILD_ENV}


def attempt_identity():
    command = shlex.split(os.environ.get('CC') or sysconfig.get_config_var('CC') or 'cc')
    executable = shutil.which(command[0]) if command else None
    stamp = None
    if executable:
        info = Path(executable).stat()
        stamp = [executable, info.st_size, info.st_mtime_ns]
    return {'flags': build_flags(), 'compiler': stamp, 'python': sys.executable}


def check_elf(path, arch):
    with path.open('rb') as stream:
        header = stream.read(20)
    if len(header) != 20 or header[:6] != b'\x7fELF\x02\x01':
        raise ValueError('Inversion extension is not a 64-bit little-endian ELF file.')
    if int.from_bytes(header[18:20], 'little') != (62 if arch == 'x86_64' else 183):
        raise ValueError('Inversion extension has the wrong CPU architecture.')


def probe(root, binary, installed=False):
    check_elf(binary, identity()['architecture'])
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONPATH=str(root),
               OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    # A successful repair must be checkable from a previously degraded shell.
    env.pop('CPHASING_INVERSION_FALLBACK', None)
    command = [sys.executable, str(Path(__file__).resolve()), '--root', str(root),
               '--probe', str(binary)]
    if installed:
        command.append('--installed')
    result = subprocess.run(command, cwd=root, env=env, capture_output=True,
                            text=True, timeout=60)
    if result.returncode:
        raise ValueError('Inversion load/score check failed: ' +
                         (result.stderr or result.stdout or str(result.returncode))[-2000:].strip())


def check_score(root, binary, installed=False):
    """Small independent buffer/ordered-score check, also used by release CI."""
    import numpy as np
    if installed:
        sys.path.insert(0, str(root))
        from cphasing.algorithms.inversion import native
        module = native._native
        if module is None or Path(module.__file__).resolve() != binary.resolve():
            raise ValueError('Python loaded another package or did not enable the packaged extension.')
        if Path(native.__file__).resolve() != (root / PACKAGE / 'native.py').resolve():
            raise ValueError('Python loaded the inversion wrapper from another installation.')
    else:
        spec = importlib.util.spec_from_file_location('_native', binary)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    if not all(hasattr(module, name) for name in (
            'prepare_bounds', 'reversal_bounds', 'ordered_sums', 'graph_reversals')):
        raise ValueError('Native inversion extension lacks the full-scan kernels; rebuild it.')
    if not all(hasattr(module, name) for name in (
            'input_hash_strings', 'input_map_points', 'input_partition_ids', 'input_radix_count')):
        raise ValueError('Native inversion extension lacks the PQS input kernels; rebuild it.')
    rng = np.random.default_rng(812)
    ca, cb = np.triu_indices(8, 1)
    ca, cb = ca.astype(np.int32), cb.astype(np.int32)
    counts = rng.uniform(.01, 20., len(ca))
    exposure = rng.uniform(.01, 2., len(ca))
    f = np.exp(-np.arange(16, dtype=float)/3.)
    logf = np.log(f)
    old = rng.normal(size=len(ca))
    context = module.prepare(ca, cb, ca, cb, counts, exposure, f, logf, 2., 8, 8)
    for start in range(8):
        for end in range(start, 8):
            inside = np.zeros(8, dtype=np.uint8)
            inside[start:end+1] = 1
            positions = rng.uniform(0., 80., 8)
            changed = inside[ca] != inside[cb]
            indexes = np.minimum((np.abs(positions[ca]-positions[cb])/2.).astype(int), len(f)-1)
            values = old.copy()
            values[changed] = (counts*logf[indexes]-exposure*f[indexes])[changed]
            expected = np.cumsum(values)[-1]
            actual, updates = module.score(context, inside, old, positions)
            if np.float64(actual).tobytes() != expected.tobytes() or updates != int(changed.sum()):
                raise ValueError('Native inversion score differs from the ordered NumPy reference.')
    # Tiny wrapper/graph check. The runtime separately checks the installed
    # NumPy reduction order at every pairwise boundary before using this path.
    graph = rng.normal(size=(4, 4))
    right, left = np.array([1, 3], np.int32), np.array([0, 2], np.int32)
    a, b = np.array([0, 0, 1], np.int32), np.array([0, 1, 1], np.int32)
    scores = np.empty(3)
    module.graph_reversals(right, left, graph.ravel(), a, b, scores)
    if not np.array_equal(scores, graph[[0, 2, 1], [2, 1, 3]]):
        raise ValueError('Native inversion graph scores differ from the reference.')
    prefix = b'42\0\0'
    strings = [b'read-1', 'read-α'.encode(), b'x' * 129]
    data = np.frombuffer(b''.join(strings), np.uint8)
    offsets = np.array([0, *np.cumsum([len(value) for value in strings])], np.int64)
    hashed = np.empty(len(strings), np.uint64)
    module.input_hash_strings(data, offsets, np.ones(len(strings), np.uint8), np.frombuffer(prefix, np.uint8), hashed)
    expected = [int.from_bytes(hashlib.blake2b(prefix + value, digest_size=8).digest(), 'little') for value in strings]
    if not np.array_equal(hashed, np.array(expected, np.uint64)):
        raise ValueError('Native PQS molecule hashes differ from hashlib.')
    values = np.array([1, 2, 1, 1 << 63], np.uint64)
    partitioned, offsets = np.empty_like(values), np.empty(65, np.int64)
    module.input_partition_ids(values, 6, partitioned, offsets)
    for bucket in range(64):
        if not np.array_equal(partitioned[offsets[bucket]:offsets[bucket + 1]], values[values >> 58 == bucket]):
            raise ValueError('Native PQS molecule partition differs from the reference.')
    summary = np.empty(7, np.uint64)
    module.input_radix_count(partitioned, summary)
    if not np.array_equal(partitioned, np.sort(values)) or not np.array_equal(summary, [3, 1, 2, 1, 1, 1, 0]):
        raise ValueError('Native PQS molecule counts differ from the reference.')
    dtype = np.dtype([(key, '<i8') for key in ('low', 'high', 'start', 'end', 'offset', 'length')]
                     + [(key, '<i4') for key in ('orientation', 'sign', 'group', 'node')])
    intervals = np.array([(0, 10, 0, 10, 0, 10, 1, -1, 0, 1)], dtype=dtype)
    groups, nodes, points = np.empty(3, np.int32), np.empty(3, np.int32), np.empty(3)
    module.input_map_points(np.zeros(3, np.int32), np.array([1, 10, 11], np.int64), np.ones(3, np.uint8),
                            np.array([0, 1], np.int64), intervals.view(np.uint8), groups, nodes, points)
    if (not np.array_equal(groups, [0, 0, -1]) or not np.array_equal(nodes, [1, 1, -1])
            or not np.array_equal(points, [9.5, .5, 0.])):
        raise ValueError('Native PQS endpoint mapping differs from the reference.')
    print('Inversion native load, ordered-score and PQS input checks passed: ' + str(binary))


def build(root, work, log, portable=False):
    """Build to staging; optional setuptools failures must not look successful."""
    command = [sys.executable, 'setup.py', 'build_ext', '--force',
               '--build-temp', str(work / 'objects'), '--build-lib', str(work / 'lib')]
    env = dict(os.environ, TMPDIR=str(work), PYTHONDONTWRITEBYTECODE='1')
    with log.open('w') as stream:
        subprocess.run(command, cwd=root, env=env, stdout=stream, stderr=subprocess.STDOUT,
                       check=True, timeout=180)
    candidate = work / 'lib' / PACKAGE / ('_native' + identity()['extension_suffix'])
    if not candidate.is_file():
        raise ValueError('Compiler/Python headers unavailable or the optional extension build failed.')
    check_elf(candidate, identity()['architecture'])
    if portable:
        subprocess.run(['patchelf', '--remove-rpath', str(candidate)], check=True, timeout=30)
        versions = subprocess.run(['readelf', '--version-info', str(candidate)],
                                  check=True, capture_output=True, text=True, timeout=30).stdout
        required = [tuple(map(int, v)) for v in re.findall(r'GLIBC_(\d+)\.(\d+)', versions)]
        if required and max(required) > (2, 17):
            raise ValueError('Release inversion extension requires glibc newer than 2.17.')
    return candidate


def matching(record, wanted, binary):
    return (record.get('signature') == wanted and binary.is_file()
            and record.get('sha256') == digest(binary))


def reusable(record, wanted, binary, build_only):
    return (record.get('status') in ('ready', 'built') and matching(record, wanted, binary)
            and (record.get('origin') == 'release' or
                 (not build_only and record.get('build_flags') == build_flags())))


def ensure(root, retry=False, build_only=False, verify_only=False):
    root = root.resolve()
    binary, marker = paths(root)
    wanted = signature(root)
    record = read_record(marker)
    # A packaged, read-only installation does not need a lock or writable cache.
    if not retry and record.get('status') == 'ready' and reusable(record, wanted, binary, build_only):
        try:
            if build_only:
                check_elf(binary, identity()['architecture'])
            else:
                probe(root, binary, installed=True)
            return True
        except (OSError, ValueError, subprocess.SubprocessError):
            if verify_only:
                raise
    with (root / '.native-install-inversion.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        record = read_record(marker)
        if not retry and reusable(record, wanted, binary, build_only):
            try:
                if build_only:
                    check_elf(binary, identity()['architecture'])
                else:
                    probe(root, binary, installed=True)
                    record['status'] = 'ready'
                    write_record(marker, record)
                print('[CPhasing] Inversion C extension ready.', flush=True)
                return True
            except (OSError, ValueError, subprocess.SubprocessError):
                if verify_only:
                    raise
        if verify_only:
            raise ValueError('Missing, stale, or incompatible packaged inversion extension.')
        attempt = attempt_identity()
        if (not retry and record.get('status') == 'failed' and record.get('signature') == wanted
                and record.get('attempt') == attempt):
            raise ValueError('Previous build failed; not recompiling unchanged inputs. ' +
                             str(record.get('error', 'See .release-work/inversion-build.log.')))
        work_root = root / '.release-work'
        work_root.mkdir(exist_ok=True)
        log = work_root / 'inversion-build.log'
        record = {'signature': wanted, 'attempt': attempt, 'build_flags': build_flags(),
                  'origin': 'release' if build_only else 'source', 'status': 'failed'}
        try:
            print('[CPhasing] Building inversion C extension with ' + sys.executable + '.', flush=True)
            with tempfile.TemporaryDirectory(prefix='inversion-', dir=work_root) as directory:
                candidate = build(root, Path(directory), log, portable=build_only)
                if not build_only:
                    probe(root, candidate)
                if signature(root) != wanted:
                    raise ValueError('Inversion source/build policy changed during compilation; activate again.')
                # Only replace the previous extension after a successful build/check.
                os.replace(candidate, binary)
                if not build_only:
                    probe(root, binary, installed=True)
            record.update(status='built' if build_only else 'ready', sha256=digest(binary))
            write_record(marker, record)
            return True
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            record['error'] = str(error) + ' Build log: ' + str(log)
            write_record(marker, record)
            raise ValueError(record['error']) from error


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--retry', action='store_true', help='Retry even a cached build failure.')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--build-only', action='store_true', help='Release build; validate in runtime Python next.')
    mode.add_argument('--verify-only', action='store_true', help='Require a matching installed extension; never build.')
    parser.add_argument('--probe', type=Path, help=argparse.SUPPRESS)
    parser.add_argument('--installed', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    try:
        if args.probe:
            check_score(args.root.resolve(), args.probe, args.installed)
        else:
            ensure(args.root, retry=args.retry, build_only=args.build_only, verify_only=args.verify_only)
        return 0
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        if args.build_only or args.verify_only or args.probe:
            print('[CPhasing] Inversion extension verification/build failed: ' + str(error), file=sys.stderr)
            return 1
        print('[CPhasing] Inversion native acceleration unavailable: ' + str(error) +
              '\n[CPhasing] Falling back to the existing NumPy/Numba inversion backend. '
              'After fixing the compiler/headers, retry with the runtime Python: '
              'python scripts/inversion_native.py --retry, then activate again.', file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
