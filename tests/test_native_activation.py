"""Activation/install contracts with tiny fixtures; no network or compilation."""
import json
import io
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import tarfile
import urllib.error
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import install_native as native
REAL_COMPATIBLE = native.native_provider.compatible


class NativeActivation(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='native-test-', dir=ROOT / 'tests')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        selection = patch.object(native.native_provider, 'select', return_value=None)
        selection.start()
        self.addCleanup(selection.stop)
        downloads = patch.object(native.native_release, 'install', return_value=None)
        downloads.start()
        self.addCleanup(downloads.stop)
        compatibility = patch.object(native.native_provider, 'compatible', return_value=True)
        compatibility.start()
        self.addCleanup(compatibility.stop)
        (self.root / 'scripts').mkdir()
        self.specs = json.loads((ROOT / 'scripts/release-components.json').read_text())
        (self.root / 'scripts/release-components.json').write_text(json.dumps(self.specs))

    def binaries(self, root, names=None):
        header = bytearray(20)
        header[:6] = b'\x7fELF\x02\x01'
        header[18:20] = (62).to_bytes(2, 'little')
        for name in (native.FILES if names is None else names):
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(header)
            path.chmod(0o755)

    def worker(self, args, **kwargs):
        manifest = Path(args[args.index('--manifest-path') + 1])
        self.assertEqual(manifest.relative_to(self.root), Path('scripts/native-build/pixi.toml'))
        self.assertTrue((ROOT / manifest.relative_to(self.root)).is_file())
        work = Path(args[args.index('--worker') + 1])
        component = args[args.index('--component') + 1]
        self.binaries(work / 'install', native.COMPONENT_FILES[component])
        (work / 'component-info.json').write_text('{"pqsio_commit": "fixture"}')

    def test_actual_old_version_overrides_matching_metadata_and_triggers_upgrade(self):
        self.binaries(self.root)
        (self.root / '.native-install.json').write_text(json.dumps(
            {'components': self.specs, 'architecture': 'x86_64'}))
        actual_version = ['0.3.6']
        def run(args, **kwargs):
            output = 'cphasing-rs ' + actual_version[0] if args[-1] == '--version' else 'help'
            return subprocess.CompletedProcess(args, 0, stdout=output)
        def worker(args, **kwargs):
            self.worker(args, **kwargs)
            actual_version[0] = self.specs['cphasing-rs']['conda']['version']
        with patch.object(native.native_provider, 'compatible', side_effect=REAL_COMPATIBLE), \
             patch.object(native.native_provider.subprocess, 'run', side_effect=run), \
             patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=worker) as build, \
             patch.object(native.release, 'verify_runtime'):
            self.assertFalse(native.component_ready(self.root, self.specs, 'x86_64', 'cphasing-rs'))
            native.ensure(self.root)
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[0][-3], 'cphasing-rs')
            native.ensure(self.root)
            self.assertEqual(build.call_count, 1)

    def test_bad_new_version_is_not_published(self):
        self.binaries(self.root)
        old = (self.root / 'bin/cphasing-rs').read_bytes()
        version = self.specs['cphasing-rs']['conda']['version']
        with patch.object(native.native_provider, 'compatible', return_value=False), \
             patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker), \
             patch.object(native.release, 'verify_runtime'):
            with self.assertRaisesRegex(ValueError, re.escape(f'required {version}')):
                native.ensure(self.root)
        self.assertEqual((self.root / 'bin/cphasing-rs').read_bytes(), old)
        self.assertFalse((self.root / '.native-install-cphasing-rs.json').exists())
        self.assertTrue(native.component_ready(self.root, self.specs, 'x86_64', 'chromap'))

    def test_first_install_then_skip_and_repair_missing_file(self):
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker) as build, \
             patch.object(native.release, 'verify_runtime') as verify:
            native.ensure(self.root)
            self.assertTrue(native.ready(self.root, self.specs, 'x86_64'))
            native.ensure(self.root)
            self.assertEqual(build.call_count, 2)
            self.assertEqual(verify.call_count, 2)
            (self.root / 'bin/_chromap').unlink()
            native.ensure(self.root)
            self.assertEqual(build.call_count, 3)
            self.assertEqual(build.call_args.args[0][-3], 'chromap')

    def test_release_bundle_skips_build_and_version_change_does_not(self):
        self.binaries(self.root)
        (self.root / 'build-info.json').write_text(json.dumps(
            {'components': self.specs, 'architecture': 'x86_64'}))
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command') as build:
            native.ensure(self.root)
            build.assert_not_called()
        self.assertFalse(native.ready(self.root, self.specs, 'aarch64'))
        changed = json.loads(json.dumps(self.specs))
        changed['chromap']['commit'] = '0' * 40
        self.assertFalse(native.ready(self.root, changed, 'x86_64'))

    def test_failed_build_or_verification_preserves_previous_binary(self):
        self.binaries(self.root)
        original = (self.root / 'bin/_chromap').read_bytes()
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker), \
             patch.object(native.release, 'verify_runtime', side_effect=ValueError('bad runtime')):
            with self.assertRaisesRegex(ValueError, 'bad runtime'):
                native.ensure(self.root)
        self.assertFalse((self.root / '.native-install.json').exists())
        self.assertEqual((self.root / 'bin/_chromap').read_bytes(), original)

    def test_packaged_provider_is_recorded_and_revalidated(self):
        provider = {'kind': 'conda', 'prefix': 'provider'}
        with patch.object(native.native_provider, 'select', return_value=provider), \
             patch.object(native.native_provider, 'compatible', return_value=True), \
             patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker), \
             patch.object(native.release, 'verify_runtime') as verify:
            native.ensure(self.root)
            self.assertTrue(native.ready(self.root, self.specs, 'x86_64'))
            self.assertEqual(verify.call_args.kwargs['rust_provider'], provider)
            (self.root / 'bin/cphasing-rs').write_text('corrupt')
            self.assertFalse(native.ready(self.root, self.specs, 'x86_64'))

    def test_rust_failure_keeps_chromap_and_retry_only_builds_rust(self):
        calls = []
        def worker(args, **kwargs):
            component = args[args.index('--component') + 1]
            calls.append(component)
            if component == 'cphasing-rs' and calls.count(component) == 1:
                raise subprocess.CalledProcessError(101, 'cargo')
            self.worker(args, **kwargs)
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=worker), \
             patch.object(native.release, 'verify_runtime'):
            with self.assertRaises(subprocess.CalledProcessError):
                native.ensure(self.root)
            self.assertTrue(native.component_ready(self.root, self.specs, 'x86_64', 'chromap'))
            self.assertFalse(native.component_ready(self.root, self.specs, 'x86_64', 'cphasing-rs'))
            original = (self.root / 'bin/_chromap').stat().st_mtime_ns
            native.ensure(self.root)
            self.assertEqual(calls, ['chromap', 'cphasing-rs', 'cphasing-rs'])
            self.assertEqual((self.root / 'bin/_chromap').stat().st_mtime_ns, original)
            self.assertTrue(native.ready(self.root, self.specs, 'x86_64'))

    def test_component_version_and_corruption_are_independent(self):
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker) as build, \
             patch.object(native.release, 'verify_runtime'):
            native.ensure(self.root)
            self.specs['cphasing-rs']['commit'] = '0' * 40
            (self.root / 'scripts/release-components.json').write_text(json.dumps(self.specs))
            native.ensure(self.root)
            self.assertEqual(build.call_count, 3)
            self.assertEqual(build.call_args.args[0][-3], 'cphasing-rs')
            with (self.root / 'lib/libpqsio.so').open('ab') as handle:
                handle.write(b'corrupt')
            native.ensure(self.root)
            self.assertEqual(build.call_count, 4)
            self.assertEqual(build.call_args.args[0][-3], 'chromap')

    def test_legacy_record_reuses_chromap_when_rust_is_missing(self):
        self.binaries(self.root)
        (self.root / '.native-install.json').write_text(json.dumps(
            {'components': self.specs, 'architecture': 'x86_64'}))
        (self.root / 'bin/cphasing-rs').unlink()
        with patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command', side_effect=self.worker) as build, \
             patch.object(native.release, 'verify_runtime'):
            native.ensure(self.root)
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[0][-3], 'cphasing-rs')

    def test_release_success_skips_conda_and_source_build(self):
        self.binaries(self.root)
        (self.root / 'build-info.json').write_text(json.dumps(
            {'components': self.specs, 'architecture': 'x86_64'}))
        (self.root / 'bin/cphasing-rs').unlink()
        def download(spec, arch, work, stage):
            self.binaries(stage, ('bin/cphasing-rs',))
            return {'rust_release': {'tag': spec['release']['tag']}}
        with patch.object(native.native_release, 'install', side_effect=download), \
             patch.object(native.native_provider, 'select') as select, \
             patch.object(native.release, 'architecture', return_value='x86_64'), \
             patch.object(native.release, 'command') as build, \
             patch.object(native.release, 'verify_runtime'):
            native.ensure(self.root)
        select.assert_not_called()
        build.assert_not_called()
        info = json.loads((self.root / '.native-install-cphasing-rs.json').read_text())
        self.assertEqual(info['rust_release']['tag'], self.specs['cphasing-rs']['release']['tag'])



    def test_shell_activation_runs_installer_and_propagates_failure(self):
        # Redirect only the fixture's environment directory, never inspect a real Pixi env.
        bin_dir = self.root / 'bin'
        bin_dir.mkdir()
        script = (ROOT / 'bin/activate_cphasing').read_text().replace('.pixi/envs/', 'test-envs/')
        (bin_dir / 'activate_cphasing').write_text(script)
        (self.root / 'pixi.toml').touch()
        environment = self.root / 'test-envs/default'
        (environment / 'bin').mkdir(parents=True)
        (environment / '.install_success').touch()
        (environment / 'bin/python').symlink_to(sys.executable)
        (self.root / 'scripts/install_native.py').write_text(
            'import os, sys\nprint("INSTALLER_CALLED")\nsys.exit(int(os.environ["INSTALL_EXIT"]))\n')
        shell = '''
pixi() { if [ "$1" = shell-hook ]; then echo 'export ACTIVATION_COMPLETE=1'; else return 90; fi; }
if source "$1" --hook; then
    test "$ACTIVATION_COMPLETE" = 1
    if [ "$INSTALL_EXIT" = 2 ]; then
        test "$CPHASING_INVERSION_FALLBACK" = "$(dirname "$(dirname "$1")")"
    else
        test -z "$CPHASING_INVERSION_FALLBACK"
    fi
else
    exit 7
fi
'''
        for code in (0, 1, 2):
            result = subprocess.run(['bash', '-c', shell, 'bash', str(bin_dir / 'activate_cphasing')],
                                    env=dict(os.environ, INSTALL_EXIT=str(code),
                                             CPHASING_INVERSION_FALLBACK='/previous/check-out'),
                                    text=True, capture_output=True)
            self.assertIn('INSTALLER_CALLED', result.stdout)
            self.assertEqual(result.returncode, 7 if code == 1 else 0, result.stderr)


class ProviderSelection(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='provider-test-', dir=ROOT / 'tests')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.spec = json.loads((ROOT / 'scripts/release-components.json').read_text())['cphasing-rs']

    def test_reuse_never_installs(self):
        with patch.object(native.native_provider, 'compatible', return_value=True), \
             patch.object(native.native_provider.subprocess, 'run') as run:
            provider = native.native_provider.select(self.root, 'default', self.spec, 'x86_64')
        run.assert_not_called()
        self.assertEqual(provider['prefix'], '.pixi/envs/default')

    def test_provider_skips_rust_checkout_and_compilation(self):
        specs = json.loads((ROOT / 'scripts/release-components.json').read_text())
        with patch.object(native.release, 'checkout') as checkout, \
             patch.object(native.release, 'command', return_value='pqsio-sha') as command:
            native.release.build_components(specs, self.root, self.root / 'install', 2,
                                            build_rust=False)
        self.assertEqual(checkout.call_count, 1)
        self.assertEqual(checkout.call_args.args[0], specs['chromap'])
        self.assertFalse(any('cargo' in str(call) or 'patchelf' in str(call)
                             for call in command.call_args_list))

    def test_rust_only_build_does_not_fetch_or_build_chromap(self):
        specs = json.loads((ROOT / 'scripts/release-components.json').read_text())
        rust = self.root / 'cphasing-rs'
        rust.mkdir()
        (rust / 'LICENSE').write_text('fixture')
        (rust / 'Cargo.lock').write_text('fixture lock')
        stage = self.root / 'install'
        def command(args, **kwargs):
            self.assertTrue((stage / 'bin').is_dir())
            self.assertNotEqual(args[0], 'make')
            self.assertNotEqual(args[0], 'git')
        with patch.object(native.release, 'checkout') as checkout, \
             patch.object(native.release, 'command', side_effect=command):
            info = native.release.build_components(specs, self.root, stage, 2,
                                                   build_chromap=False)
        checkout.assert_called_once_with(specs['cphasing-rs'], rust)
        self.assertNotIn('pqsio_commit', info)
        self.assertEqual((stage / 'share/cphasing/build/cphasing-rs/Cargo.lock').read_text(),
                         'fixture lock')

    def test_conda_success_and_failure_are_isolated(self):
        manifest = self.root / 'pixi.toml'
        manifest.write_text('unchanged')
        for error, checks in ((None, [False, False, True]),
                              (subprocess.CalledProcessError(1, 'pixi'), [False, False]),
                              (None, [False, False, False])):
            with self.subTest(error=error, checks=checks), \
                 patch.object(native.native_provider, 'compatible', side_effect=checks), \
                 patch.object(native.native_provider.subprocess, 'run', side_effect=error) as run:
                provider = native.native_provider.select(self.root, 'default', self.spec, 'aarch64')
                isolated = Path(run.call_args.args[0][-1])
                self.assertIn('.native-envs', isolated.parts)
                self.assertIn('linux-aarch64', isolated.read_text())
                self.assertEqual(provider is not None, error is None and checks[-1])
                self.assertEqual(manifest.read_text(), 'unchanged')

    def test_version_commands_and_launcher_cwd_arguments(self):
        prefix = self.root / 'provider with spaces'
        binary = prefix / 'bin/cphasing-rs'
        binary.parent.mkdir(parents=True)
        version = self.spec['conda']['version']
        binary.write_text(f'#!/bin/sh\ncase "$1" in\n--version) echo "cphasing-rs {version}";;\n'
                          'pairs-filter|concat2pairs|bam2fastq) exit 0;;\n'
                          '*) printf "%s\\n" "$PWD" "$LD_LIBRARY_PATH" "$@";;\nesac\n')
        binary.chmod(0o755)
        self.assertTrue(native.native_provider.compatible(prefix, self.spec['conda']))
        wrong = dict(self.spec['conda'], version='0.3.6')
        self.assertFalse(native.native_provider.compatible(prefix, wrong))
        binary.write_text(binary.read_text().replace('bam2fastq) exit 0', 'bam2fastq) exit 1'))
        self.assertFalse(native.native_provider.compatible(prefix, self.spec['conda']))
        provider = {'prefix': 'provider with spaces', 'kind': 'conda'}
        native.native_provider.write_launcher(self.root, self.root, provider)
        caller = self.root / 'caller'
        caller.mkdir()
        result = subprocess.run([str(self.root / 'bin/cphasing-rs'), 'input with spaces', '--flag'],
                                cwd=caller, capture_output=True, text=True, check=True)
        self.assertEqual(result.stdout.splitlines(),
                         [str(caller), str(prefix / 'lib'), 'input with spaces', '--flag'])


class ReleaseDownloads(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='download-test-', dir=ROOT / 'tests')
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.stage = self.work / 'stage'
        self.stage.mkdir()
        self.spec = json.loads((ROOT / 'scripts/release-components.json').read_text())['cphasing-rs']

        # Download tests use explicit fixtures even when the current release
        # has no published assets.
        self.spec['release']['assets'] = {
            platform: {
                'url': f'https://example.invalid/{arch}/fixture.tar.gz',
                'sha256': '0' * 64,
                'binary': f'cphasing-{arch}/cphasing-rs',
            }
            for platform, arch in (('linux-64', 'x86_64'),
                                   ('linux-aarch64', 'aarch64'))
        }

    def test_unpublished_assets_skip_download(self):
        self.spec['release']['assets'] = {}
        with patch.object(native.native_release, 'download') as download:
            for arch in ('x86_64', 'aarch64'):
                self.assertIsNone(native.native_release.install(
                    self.spec, arch, self.work, self.stage))
        download.assert_not_called()

    def package(self, arch, symlink=False):
        platform = 'linux-64' if arch == 'x86_64' else 'linux-aarch64'
        asset = self.spec['release']['assets'][platform]
        archive = self.work / 'fixture.tar.gz'
        header = bytearray(20)
        header[:6] = b'\x7fELF\x02\x01'
        header[18:20] = (62 if arch == 'x86_64' else 183).to_bytes(2, 'little')
        with tarfile.open(archive, 'w:gz') as package:
            member = tarfile.TarInfo(asset['binary'])
            member.size = len(header)
            if symlink:
                member.type = tarfile.SYMTYPE
                member.linkname = '../../escape'
                member.size = 0
            package.addfile(member, io.BytesIO(header))
        asset['sha256'] = native.release.sha256(archive)
        return archive

    def test_platform_download_and_metadata(self):
        for arch in ('x86_64', 'aarch64'):
            archive = self.package(arch)
            work = self.work / arch
            work.mkdir()
            with patch.object(native.native_release, 'download',
                              side_effect=lambda url, dest: dest.write_bytes(archive.read_bytes())) as download, \
                 patch.object(native.native_provider, 'compatible', return_value=True):
                info = native.native_release.install(self.spec, arch, work, self.stage)
            self.assertIn(arch, download.call_args.args[0])
            self.assertEqual(info['rust_release']['tag'], self.spec['release']['tag'])
            self.assertTrue((self.stage / 'bin/cphasing-rs').is_file())

    def test_checksum_mismatch_stops(self):
        self.package('x86_64')
        with patch.object(native.native_release, 'download',
                          side_effect=lambda url, dest: dest.write_bytes(b'wrong')):
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                native.native_release.install(self.spec, 'x86_64', self.work, self.stage)
        self.assertFalse((self.stage / 'bin/cphasing-rs').exists())

    def test_download_failure_falls_back(self):
        with patch.object(native.native_release, 'download', side_effect=urllib.error.URLError('offline')):
            self.assertIsNone(native.native_release.install(self.spec, 'x86_64', self.work, self.stage))

    def test_incompatible_binary_falls_back(self):
        archive = self.package('x86_64')
        with patch.object(native.native_release, 'download',
                          side_effect=lambda url, dest: dest.write_bytes(archive.read_bytes())), \
             patch.object(native.native_provider, 'compatible', return_value=False):
            self.assertIsNone(native.native_release.install(self.spec, 'x86_64', self.work, self.stage))
        self.assertFalse((self.stage / 'bin/cphasing-rs').exists())

    def test_archive_symlink_is_rejected(self):
        archive = self.package('x86_64', symlink=True)
        with patch.object(native.native_release, 'download',
                          side_effect=lambda url, dest: dest.write_bytes(archive.read_bytes())):
            with self.assertRaisesRegex(ValueError, 'regular file'):
                native.native_release.install(self.spec, 'x86_64', self.work, self.stage)


if __name__ == '__main__':
    unittest.main()
