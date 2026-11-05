#!/usr/bin/env python3
"""Ensure the pinned native components are installed before environment activation."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import subprocess
import tempfile

import release
import native_provider
import native_release
import inversion_native

FILES = ('bin/_chromap', 'bin/cphasing-rs', 'lib/libpqsio.so')


COMPONENT_FILES = {'chromap': ('bin/_chromap', 'lib/libpqsio.so'),
                   'cphasing-rs': ('bin/cphasing-rs',)}


def component_ready(root, specs, arch, component, environment='default'):
    marker = root / ('.native-install-' + component + '.json')
    # Once a component has its own record, never fall back to older metadata.
    records = (marker,) if marker.exists() else (root / '.native-install.json', root / 'build-info.json')
    for record in records:
        try:
            info = json.loads(record.read_text())
            if (info.get('components', {}).get(component) != specs[component]
                    or info.get('architecture') != arch):
                continue
            provider = info.get('rust_provider') if component == 'cphasing-rs' else None
            for item in COMPONENT_FILES[component]:
                path = root / item
                if provider:
                    if path.read_text() != native_provider.launcher(root, provider):
                        break
                else:
                    with path.open('rb') as handle:
                        header = handle.read(20)
                    if len(header) != 20 or header[:6] != b'\x7fELF\x02\x01':
                        break
                    if int.from_bytes(header[18:20], 'little') != (62 if arch == 'x86_64' else 183):
                        break
                if item.startswith('bin/') and not os.access(path, os.X_OK):
                    break
                checksum = info.get('installed_sha256', {}).get(item)
                if checksum and release.sha256(path) != checksum:
                    break
            else:
                if component == 'cphasing-rs':
                    if not native_provider.compatible(
                            root, specs[component]['conda'],
                            library_prefix=root / '.pixi/envs' / environment):
                        print('[CPhasing] Installed cphasing-rs does not pass version/command checks '
                              '(required ' + specs[component]['conda']['version'] + '); reinstalling.', flush=True)
                        continue
                return True
        except (OSError, ValueError, KeyError, TypeError):
            pass
    return False


def ready(root, specs, arch, environment='default'):
    return all(component_ready(root, specs, arch, name, environment) for name in COMPONENT_FILES)


def publish(root, stage, info, component):
    # Validate first; record success last. Each component survives other failures.
    marker = root / ('.native-install-' + component + '.json')
    # An incomplete record prevents reuse through stale legacy metadata if a
    # file replacement is interrupted. The other component is unaffected.
    temp_marker = stage / 'installed.json'
    temp_marker.write_text('{}\n')
    os.replace(temp_marker, marker)
    paths = list(COMPONENT_FILES[component])
    for directory in ('share/licenses', 'share/cphasing/build'):
        paths.extend(str(p.relative_to(stage)) for p in
                     (stage / directory).rglob('*') if p.is_file())
    info['installed_sha256'] = {name: release.sha256(stage / name)
                                for name in COMPONENT_FILES[component]}
    for name in paths:
        dest = root / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        os.replace(stage / name, dest)
    temp_marker.write_text(json.dumps(info, indent=2) + '\n')
    os.replace(temp_marker, marker)


def ensure(root, environment='default', jobs=4):
    specs = release.components(root / 'scripts/release-components.json')
    arch = release.architecture()
    with (root / '.native-install.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        for component in COMPONENT_FILES:
            if component_ready(root, specs, arch, component, environment):
                continue
            provider = None
            print('[CPhasing] Installing ' + component + '.', flush=True)
            work_root = root / '.release-work'
            work_root.mkdir(exist_ok=True)
            with tempfile.TemporaryDirectory(prefix='activate-' + component + '-', dir=work_root) as temp:
                work = Path(temp)
                stage = work / 'install'
                stage.mkdir()
                (work / 'components.json').write_text(json.dumps(specs))
                details = (native_release.install(specs[component], arch, work, stage)
                           if component == 'cphasing-rs' else None)
                downloaded = details is not None
                if component == 'cphasing-rs' and not downloaded:
                    provider = native_provider.select(root, environment, specs[component], arch)
                if provider:
                    native_provider.write_launcher(stage, root, provider, staged=True)
                elif not downloaded:
                    release.command(['pixi', 'run', '--manifest-path',
                                     root / 'scripts/native-build/pixi.toml', 'python',
                                     root / 'scripts/install_native.py', '--worker', work,
                                     '--component', component, '--jobs', str(jobs)])
                    details = json.loads((work / 'component-info.json').read_text())
                release.verify_runtime(root, stage, arch, environment=environment, app_root=root,
                                       rust_provider=provider, component=component)
                if component == 'cphasing-rs' and not native_provider.compatible(
                        stage, specs[component]['conda'],
                        library_prefix=root / '.pixi/envs' / environment):
                    raise ValueError('New cphasing-rs failed version/command checks; required '
                                     + specs[component]['conda']['version'])
                if provider:
                    native_provider.write_launcher(stage, root, provider)
                info = {'components': {component: specs[component]}, 'architecture': arch,
                        'rust_provider': provider}
                info.update(details or {})
                publish(root, stage, info, component)
            print('[CPhasing] ' + component + ' installed successfully.', flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--environment', default='default')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--worker', type=Path, help=argparse.SUPPRESS)
    parser.add_argument('--component', choices=tuple(COMPONENT_FILES), help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    root = Path(__file__).resolve().parents[1]
    if args.worker:
        if not args.component:
            parser.error('--worker requires --component')
        info = release.build_components(release.components(args.worker / 'components.json'),
                                        args.worker, args.worker / 'install', args.jobs,
                                        build_rust=args.component == 'cphasing-rs',
                                        build_chromap=args.component == 'chromap')
        (args.worker / 'component-info.json').write_text(json.dumps(info))
    else:
        ensure(root, args.environment, args.jobs)
        # This process already uses the selected runtime Python. Optional
        # inversion failure is distinct from a mandatory native-tool failure.
        return inversion_native.main(['--root', str(root)])
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit('[CPhasing] Native installation failed; activate again to retry. ' + str(error))
