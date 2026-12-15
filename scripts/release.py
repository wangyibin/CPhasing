#!/usr/bin/env python3
"""Manage the CPhasing project version and build native Linux archives."""
import argparse
from contextlib import contextmanager
import difflib
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CONFIG = Path(__file__).with_name('release-components.json')
ROOT_FILES = {'LICENSE', 'README.md', 'requirements.txt', 'pyproject.toml',
              'setup.py', 'pixi.toml', 'pixi.lock'}
LAUNCHERS = {'activate_cphasing', 'deactivate_cphasing', 'cphasing',
             'cphasing-cli', 'hitig', 'methalign', 'migrate_cphasing_env'}
EXAMPLE_FILES = {'examples/README.md', 'examples/download.sh', 'examples/run_example.sh'}
INSTALLER_FILES = {'scripts/release.py', 'scripts/install_native.py',
                   'scripts/release-components.json', 'scripts/native-build/pixi.toml',
                   'scripts/native_provider.py', 'scripts/native_release.py'}
INSTALLER_FILES.update({'scripts/inversion_native.py', 'scripts/inversion-build/pixi.toml'})
SOURCE_SUFFIXES = {'.py', '.smk', '.yaml', '.yml', '.json', '.md', '.txt'}
INVERSION_SOURCE = 'cphasing/algorithms/inversion/_native.c'
INVERSION_SOURCES = (INVERSION_SOURCE, 'cphasing/algorithms/inversion/_scan.c',
                     'cphasing/algorithms/inversion/_scan.h',
                     'cphasing/algorithms/inversion/_input.c', 'cphasing/algorithms/inversion/_input.h')


def command(args, cwd=None, capture=False, env=None):
    result = subprocess.run([str(x) for x in args], cwd=cwd, env=env,
                            check=True, stdout=subprocess.PIPE if capture else None,
                            text=True)
    return result.stdout.strip() if capture else None


def architecture():
    machine = platform.machine().lower()
    if platform.system() != 'Linux' or machine not in ('x86_64', 'aarch64', 'arm64'):
        raise ValueError('Build on native Linux x86_64 or aarch64.')
    return 'aarch64' if machine in ('aarch64', 'arm64') else 'x86_64'


def release_identity(version, revision, arch, source_version):
    version = (version or source_version).lstrip('v')
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*', version):
        raise ValueError('Use a safe version label.')
    full = re.fullmatch(r'(.+)\.r([0-9]+)', version)
    source = re.fullmatch(r'(.+)\.r([0-9]+)', source_version.lstrip('v'))
    if full:
        version, embedded = full.groups()
        if revision is not None and revision != embedded:
            raise ValueError('--revision conflicts with the revision in --version.')
        revision = embedded
    if revision is None and source:
        revision = source.group(2)
    if revision is None or not re.fullmatch(r'[0-9]+', revision):
        raise ValueError('Specify --revision or set __version__ with an .rNNN suffix.')
    normalized = '%s.r%s' % (version, revision)
    platform_name = 'linux-64' if arch == 'x86_64' else 'linux-aarch64'
    return normalized, 'CPhasing.v%s.%s' % (normalized, platform_name)


def release_tag(version):
    return 'v' + pixi_package_version(full_project_version(version))


def validate_release_tag(mode, tag, version):
    if mode not in ('artifacts', 'draft', 'publish'):
        raise ValueError('Choose artifacts, draft or publish as the release mode.')
    if mode == 'artifacts':
        return
    expected = release_tag(version)
    # Older releases included the exact source revision in the tag.
    if tag not in (expected, 'v' + version):
        raise ValueError('Release tag must match the source version: ' + expected)


def version_fields(root):
    for filename, key in (('cphasing/__init__.py', '__version__'), ('pixi.toml', 'version')):
        text = (root / filename).read_bytes().decode('utf-8')
        start, end = 0, len(text)
        if filename == 'pixi.toml':
            table = re.search(r'^[ \t]*\[package\][ \t]*(?:#[^\n]*)?\r?\n(.*?)(?=^[ \t]*\[|\Z)',
                              text, re.MULTILINE | re.DOTALL)
            if not table:
                raise ValueError('Cannot find the [package] table in pixi.toml.')
            start, end = table.span(1)
        pattern = re.compile(rf"""^[ \t]*{key}[ \t]*=[ \t]*(?P<quote>['"])(?P<value>[^'"\r\n]+)"""
                             r'(?P=quote)[ \t]*(?:#[^\r\n]*)?\r?$', re.MULTILINE)
        matches = list(pattern.finditer(text, start, end))
        if len(matches) != 1:
            raise ValueError(f'Expected one quoted {key} field in {filename}.')
        yield filename, text, matches[0]


def pixi_package_version(version):
    return re.sub(r'\.r[0-9]+\Z', '', version)


def project_version(root):
    python_version, pixi_version = (match['value'] for _, _, match in version_fields(root))
    expected_pixi = pixi_package_version(python_version)
    if pixi_version != expected_pixi:
        raise ValueError(f'CPhasing version mismatch: expected Pixi {expected_pixi} for Python {python_version}, '
                         f'found {pixi_version}. Run python3 scripts/release.py --set-version {python_version}')
    return python_version


def full_project_version(version):
    if version.startswith('v'):
        version = version[1:]
    release_number = r'[0-9]+(?:\.[0-9]+)*'
    prerelease = r'(?:[._-]?(?:alpha|beta|preview|pre|rc|a|b|c)[._-]?[0-9]*)?'
    if not re.fullmatch(release_number + prerelease + r'\.r[0-9]+', version):
        raise ValueError('Provide the full project version with its revision, e.g. 0.3.15.r325.')
    return version


def set_project_version(root, version):
    version = full_project_version(version)
    patch = []
    for filename, text, match in version_fields(root):
        start, end = match.span('value')
        value = pixi_package_version(version) if filename == 'pixi.toml' else version
        changed = text[:start] + value + text[end:]
        for line in difflib.unified_diff(text.splitlines(keepends=True), changed.splitlines(keepends=True),
                                         fromfile='a/' + filename, tofile='b/' + filename):
            patch.append(line if line.endswith('\n') else line + '\n\\ No newline at end of file\n')
    if patch:
        # Git checks every hunk before applying the edits to the working tree.
        subprocess.run(['git', 'apply', '--whitespace=nowarn', '-'], cwd=root,
                       input=''.join(patch), encoding='utf-8', check=True)


def components(path):
    data = json.loads(path.read_text())
    if set(data) != {'chromap', 'cphasing-rs'}:
        raise ValueError('Components must contain chromap and cphasing-rs.')
    for name, spec in data.items():
        if not re.fullmatch(r'[0-9a-f]{40}', spec.get('commit', '')):
            raise ValueError('%s must pin a full commit SHA.' % name)
        if not spec.get('url', '').startswith('https://github.com/'):
            raise ValueError('%s must use a public HTTPS GitHub source URL.' % name)
    policy = data['cphasing-rs'].get('conda')
    if policy is not None:
        if (not isinstance(policy, dict)
                or not re.fullmatch(r'\d+\.\d+\.\d+', policy.get('version', ''))
                or not isinstance(policy.get('commands'), list)
                or not policy['commands']
                or any(not isinstance(item, str) or not re.fullmatch(r'[a-z][a-z0-9-]*', item)
                       for item in policy['commands'])):
            raise ValueError('cphasing-rs.conda requires an exact version and required commands.')
    asset_config = data['cphasing-rs'].get('release')
    if asset_config is not None:
        if not policy or asset_config.get('tag') != 'v' + policy['version']:
            raise ValueError('Release tag must match the cphasing-rs version policy.')
        for platform, asset in asset_config.get('assets', {}).items():
            prefix = data['cphasing-rs']['url']
            if prefix.endswith('.git'):
                prefix = prefix[:-4]
            prefix += '/releases/download/' + asset_config['tag'] + '/'
            if (platform not in ('linux-64', 'linux-aarch64')
                    or not asset.get('url', '').startswith(prefix)
                    or not re.fullmatch(r'[0-9a-f]{64}', asset.get('sha256', ''))
                    or not asset.get('binary')):
                raise ValueError('Release assets require a platform, pinned URL, SHA-256 and binary path.')
    return data


def source_info(root, allow_dirty):
    commit = command(['git', 'rev-parse', 'HEAD'], cwd=root, capture=True)
    dirty = bool(command(['git', 'status', '--porcelain'], cwd=root, capture=True))
    if dirty and not allow_dirty:
        raise ValueError('CPhasing has local changes. Commit them for a release, or '
                         'explicitly use --allow-dirty for a development package.')
    return {'commit': commit, 'dirty': dirty}


def runtime_path(name):
    path = Path(name)
    if path.is_absolute() or '..' in path.parts:
        return False
    if name in INSTALLER_FILES or name in EXAMPLE_FILES:
        return True
    if name in INVERSION_SOURCES:
        return True
    if len(path.parts) == 1:
        return name in ROOT_FILES
    if path.parts[0] == 'bin':
        return len(path.parts) == 2 and path.name in LAUNCHERS
    if path.parts[0] != 'cphasing':
        return False
    if any(p.startswith('.') or p in ('__pycache__', 'target', 'build', 'dist')
           for p in path.parts):
        return False
    return path.suffix in SOURCE_SUFFIXES


def copy_runtime(root, stage):
    # Ask Git for source paths, never walk environments, vendor trees or datasets.
    result = subprocess.run(['git', 'ls-files', '-z', '--cached', '--others',
                             '--exclude-standard', '--', *sorted(ROOT_FILES | INSTALLER_FILES | EXAMPLE_FILES),
                             'cphasing', 'bin'], cwd=root, check=True,
                            stdout=subprocess.PIPE)
    names = {os.fsdecode(n) for n in result.stdout.split(b'\0') if n}
    for name in sorted(names):
        if not runtime_path(name):
            continue
        source = root / name
        if not source.exists():  # Respect working-tree deletions in development mode.
            continue
        if source.is_symlink() or root.resolve() not in source.resolve().parents:
            raise ValueError('Refusing source symlink outside the release: ' + name)
        if not source.is_file():
            continue
        dest = stage / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, dest)
    for required in ('LICENSE', 'pixi.toml', 'pixi.lock', 'requirements.txt',
                     'bin/activate_cphasing', 'bin/cphasing', 'cphasing/__init__.py',
                     'setup.py', 'pyproject.toml', *INVERSION_SOURCES, *sorted(EXAMPLE_FILES),
                     'scripts/inversion_native.py', 'scripts/inversion-build/pixi.toml'):
        if not (stage / required).is_file():
            raise ValueError('Missing runtime source file: ' + required)


def checkout(spec, dest):
    dest.mkdir()
    command(['git', 'init', '--quiet'], cwd=dest)
    command(['git', 'fetch', '--depth', '1', spec['url'], spec['commit']], cwd=dest)
    command(['git', 'checkout', '--quiet', '--detach', 'FETCH_HEAD'], cwd=dest)
    actual = command(['git', 'rev-parse', 'HEAD'], cwd=dest, capture=True)
    if actual != spec['commit']:
        raise ValueError('Fetched source does not match pinned commit.')
    command(['git', 'submodule', 'update', '--init', '--recursive'], cwd=dest)


RUST_BUILD = r'''
set -euo pipefail
host=$(rustc -vV | sed -n "s/^host: //p")
[[ -n "$host" ]] || exit 1
linker_var=CARGO_TARGET_${host^^}_LINKER
linker_var=${linker_var//-/_}
linker=$(command -v "${CC:?Pixi C compiler is not activated}")
export "$linker_var=$linker"
# Ignore repository target-cpu=native so the package does not require this host CPU.
unset CARGO_ENCODED_RUSTFLAGS
if [[ "$host" == x86_64-* ]]; then
    export RUSTFLAGS="-C target-cpu=x86-64"
else
    export RUSTFLAGS="-C target-cpu=generic"
fi
export LIBCLANG_PATH="$CONDA_PREFIX/lib"
export CARGO_TARGET_DIR="$1/target"
unset CARGO_BUILD_TARGET
if [[ ! -f "$1/Cargo.lock" ]]; then
    echo '[CPhasing] Source has no Cargo.lock; resolving Rust dependencies before locked build.'
    cargo generate-lockfile --manifest-path "$1/Cargo.toml"
fi
cargo build --manifest-path "$1/Cargo.toml" --locked --release --bin cphasing-rs -j "$3"
install -m 755 "$1/target/release/cphasing-rs" "$2/bin/cphasing-rs"
'''


@contextmanager
def build_cpu_affinity(jobs):
    """Let nested LLVM tools size their thread pools from the build's CPU budget."""
    available = os.sched_getaffinity(0)
    if len(available) <= jobs:
        yield
        return
    os.sched_setaffinity(0, sorted(available)[:jobs])
    try:
        yield
    finally:
        os.sched_setaffinity(0, available)


def build_components(specs, work, stage, jobs, build_rust=True, build_chromap=True):
    info = {}
    for name, spec in specs.items():
        if (name == 'cphasing-rs' and build_rust) or (name == 'chromap' and build_chromap):
            checkout(spec, work / name)
    chromap = work / 'chromap'
    if build_chromap:
        # Cargo's -j controls simultaneous jobs. Each rust-lld also has a thread pool.
        with build_cpu_affinity(jobs):
            command(['make', 'install', 'PREFIX=' + str(stage), 'PQSIO_PROFILE=release'],
                    cwd=chromap)
    if build_rust:
        (stage / 'bin').mkdir(parents=True, exist_ok=True)
        rust = work / 'cphasing-rs'
        command(['pixi', 'run', '--locked', '--manifest-path', rust / 'pixi.toml',
                 'bash', '-c', RUST_BUILD, 'bash', rust, stage, str(jobs)], cwd=rust)
        command(['patchelf', '--set-rpath', '$ORIGIN/../lib', stage / 'bin/cphasing-rs'])
        dest = stage / 'share/licenses/cphasing-rs'
        dest.mkdir(parents=True)
        shutil.copy2(rust / 'LICENSE', dest / 'LICENSE')
        lock_dest = stage / 'share/cphasing/build/cphasing-rs'
        lock_dest.mkdir(parents=True)
        shutil.copy2(rust / 'Cargo.lock', lock_dest / 'Cargo.lock')
        info['cphasing_rs_cargo_lock_sha256'] = sha256(rust / 'Cargo.lock')
    # pqsio is pinned by Chromap. Record the actual source identity as well.
    if build_chromap:
        info['pqsio_commit'] = command(['git', 'rev-parse', 'HEAD'],
                                      cwd=chromap / '.deps/pqsio', capture=True)
    return info


def build_release_components(specs, work, stage, jobs):
    # Release bundles use published, checksum-pinned Rust binaries. Source builds
    # remain available to the activation installer, but are not a silent fallback
    # for failed Release downloads.
    import native_release
    info = native_release.install(specs['cphasing-rs'], architecture(), work, stage)
    if info is None:
        raise ValueError('No compatible cphasing-rs Release asset. Check the network and '
                         'scripts/release-components.json, then retry.')
    info.update(build_components(specs, work, stage, jobs, build_rust=False))
    return info


def verify_runtime(root, stage, arch, environment='default', app_root=None, rust_provider=None, component=None):
    expected = 62 if arch == 'x86_64' else 183
    names = {'chromap': ('bin/_chromap', 'lib/libpqsio.so'),
             'cphasing-rs': ('bin/cphasing-rs',),
             None: ('bin/_chromap', 'bin/cphasing-rs', 'lib/libpqsio.so')}[component]
    for name in names:
        if name == 'bin/cphasing-rs' and rust_provider:
            continue
        with (stage / name).open('rb') as handle:
            header = handle.read(20)
        if len(header) != 20 or header[:6] != b'\x7fELF\x02\x01':
            raise ValueError(name + ' is not a 64-bit little-endian ELF binary.')
        if int.from_bytes(header[18:20], 'little') != expected:
            raise ValueError(name + ' has the wrong CPU architecture.')
    # Verify against CPhasing's runtime environment, not the compiler environment.
    # It is created beside the source project and is never copied into the archive.
    command(['pixi', 'run', '--locked', '--manifest-path', root / 'pixi.toml', '-e', environment,
             'bash', '-c', r'''
set -euo pipefail
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
export PATH="$1/bin:$PATH"
export PYTHONPATH="$2"
if [[ "$3" == all || "$3" == chromap ]]; then "$1/bin/_chromap" --help >/dev/null; fi
if [[ "$3" == all || "$3" == cphasing-rs ]]; then "$1/bin/cphasing-rs" --help >/dev/null; fi
if [[ "$3" == all ]]; then python "$2/bin/cphasing" --help >/dev/null; fi
if [[ "$3" == all ]]; then python "$2/scripts/inversion_native.py" --root "$2" --verify-only; fi
''', 'bash', stage, app_root or stage, component or 'all'], cwd=stage)


def build_inversion(root, stage):
    # A separate compiler environment targets the runtime's CPython 3.12 ABI and
    # glibc 2.17 on both architectures. Runtime verification happens afterwards.
    command(['pixi', 'run', '--manifest-path', root / 'scripts/inversion-build/pixi.toml',
             'python', stage / 'scripts/inversion_native.py', '--root', stage, '--build-only'], cwd=stage)


def inversion_artifact(stage, arch):
    # Only fresh staging records qualify; source-tree .so files are never copied.
    records = list(stage.glob('.native-install-inversion-*.json'))
    if len(records) != 1:
        raise ValueError('Release requires exactly one verified inversion extension record.')
    info = json.loads(records[0].read_text())
    runtime = info.get('signature', {}).get('runtime', {})
    if (info.get('status') != 'ready' or info.get('origin') != 'release'
            or runtime.get('architecture') != arch):
        raise ValueError('Release inversion extension is unverified or has the wrong architecture.')
    suffix = runtime.get('extension_suffix', '')
    if not re.fullmatch(r'\.[A-Za-z0-9_.-]+\.so', suffix):
        raise ValueError('Invalid inversion extension suffix in build record.')
    name = 'cphasing/algorithms/inversion/_native' + suffix
    if sha256(stage / name) != info.get('sha256'):
        raise ValueError('Release inversion extension checksum mismatch.')
    return name, info


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def archive(stage, path):
    # No timestamps/owners from the build host leak into the archive metadata.
    def normalize(info):
        info.uid = info.gid = info.mtime = 0
        info.uname = info.gname = ''
        return info
    with path.open('xb') as output:
        with gzip.GzipFile(filename='', fileobj=output, mode='wb', mtime=0) as zipped:
            with tarfile.open(fileobj=zipped, mode='w') as tar:
                tar.add(stage, arcname=stage.name, filter=normalize)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', help='Defaults to cphasing.__version__, e.g. 0.3.3.r313')
    parser.add_argument('--revision', help='Override the source revision number, e.g. 314')
    parser.add_argument('--components', type=Path, default=CONFIG)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'release-artifacts')
    parser.add_argument('--jobs', type=int, default=4,
                        help='Rust build concurrency and maximum CPUs for the Chromap build')
    parser.add_argument('--allow-dirty', action='store_true')
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--plan', action='store_true', help='Print inputs without downloading/building')
    action.add_argument('--set-version', metavar='VERSION', help='Set the full Python version and the Pixi base version')
    action.add_argument('--print-tag', action='store_true', help='Check the project versions and print the Git tag')
    args = parser.parse_args(argv)
    if args.set_version is not None or args.print_tag:
        if args.version is not None or args.revision is not None:
            parser.error('--version and --revision label archives. Use --set-version VERSION to update the project.')
        if args.set_version is not None:
            set_project_version(ROOT, args.set_version)
        print(release_tag(project_version(ROOT)))
        return 0
    if args.jobs < 1:
        parser.error('Use a safe version label and a positive --jobs value.')
    arch = architecture()
    specs = components(args.components)
    info = source_info(ROOT, args.allow_dirty or args.plan)
    version, name = release_identity(args.version, args.revision, arch, project_version(ROOT))
    info.update(version=version, architecture=arch, components=specs)
    output = args.output_dir.resolve()
    artifact = output / (name + '.tar.gz')
    if args.plan:
        print(json.dumps(dict(info, artifact=str(artifact)), indent=2))
        return 0
    for tool in ('git', 'make', 'pixi', 'patchelf'):
        if shutil.which(tool) is None:
            raise ValueError('Install the build tool: ' + tool)
    if artifact.exists() or artifact.with_suffix('.gz.sha256').exists():
        raise ValueError('Release output already exists; choose a new label/output directory.')
    output.mkdir(parents=True, exist_ok=True)
    work_root = ROOT / '.release-work'
    work_root.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='build-', dir=work_root) as temp:
        work = Path(temp)
        stage = work / name
        stage.mkdir()
        copy_runtime(ROOT, stage)
        info.update(build_release_components(specs, work, stage, args.jobs))
        build_inversion(ROOT, stage)
        verify_runtime(ROOT, stage, arch)
        inversion_path, inversion_info = inversion_artifact(stage, arch)
        info['sha256'] = {name: sha256(stage / name) for name in
                          ('bin/_chromap', 'bin/cphasing-rs', 'lib/libpqsio.so', inversion_path)}
        info['inversion'] = inversion_info
        # Extension build intermediates and lock files do not belong in a release.
        if (stage / '.release-work').exists():
            shutil.rmtree(stage / '.release-work')
        (stage / '.native-install-inversion.lock').unlink(missing_ok=True)
        (stage / 'build-info.json').write_text(json.dumps(info, indent=2) + '\n')
        temporary_artifact = work / artifact.name
        archive(stage, temporary_artifact)
        checksum = sha256(temporary_artifact)
        shutil.move(str(temporary_artifact), artifact)
        artifact.with_suffix('.gz.sha256').write_text(checksum + '  ' + artifact.name + '\n')
    print(artifact)
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit('Release failed: ' + str(error))
