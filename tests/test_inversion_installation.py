"""Installer/cache/release contracts using small buffers and local fixtures."""
import contextlib
from concurrent.futures import ThreadPoolExecutor
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import inversion_native as inversion
import install_native
import release


def elf(path, arch='x86_64'):
    path.parent.mkdir(parents=True, exist_ok=True)
    header = bytearray(20)
    header[:6] = b'\x7fELF\x02\x01'
    header[18:20] = (62 if arch == 'x86_64' else 183).to_bytes(2, 'little')
    path.write_bytes(header)


class InversionInstallation(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='inversion-install-', dir=ROOT / 'tests')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        for name in inversion.SOURCES:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('fixture\n')
        self.probe = patch.object(inversion, 'probe')
        self.probe_mock = self.probe.start()
        self.addCleanup(self.probe.stop)
        self.builder = patch.object(inversion, 'build', side_effect=self.fake_build)
        self.build_mock = self.builder.start()
        self.addCleanup(self.builder.stop)

    def fake_build(self, root, work, log, portable=False):
        path = work / 'lib' / inversion.PACKAGE / ('_native' + inversion.identity()['extension_suffix'])
        elf(path, inversion.identity()['architecture'])
        log.write_text('fixture build\n')
        return path

    def test_first_activation_and_repeat_do_not_recompile(self):
        self.assertTrue(inversion.ensure(self.root))
        self.assertTrue(inversion.ensure(self.root))
        self.build_mock.assert_called_once()
        self.assertTrue(self.probe_mock.call_args.kwargs['installed'])
        binary, marker = inversion.paths(self.root)
        info = json.loads(marker.read_text())
        self.assertEqual(info['status'], 'ready')
        self.assertEqual(info['sha256'], inversion.digest(binary))

    def test_source_policy_flags_and_missing_binary_invalidate(self):
        inversion.ensure(self.root)
        for name in inversion.SOURCES:
            with (self.root / name).open('a') as stream:
                stream.write('changed\n')
            inversion.ensure(self.root)
        with patch.dict(os.environ, {'CFLAGS': '-DTEST_FLAG'}):
            inversion.ensure(self.root)
            inversion.ensure(self.root)
        self.assertEqual(self.build_mock.call_count, len(inversion.SOURCES) + 2)
        inversion.paths(self.root)[0].unlink()
        inversion.ensure(self.root)
        self.assertEqual(self.build_mock.call_count, len(inversion.SOURCES) + 3)

    def test_changed_abi_has_an_independent_artifact_and_cache(self):
        original = inversion.identity()
        inversion.ensure(self.root)
        old_binary, old_marker = inversion.paths(self.root)
        other = dict(original, soabi='cpython-313-test', python=[3, 13],
                     extension_suffix='.cpython-313-test.so')
        with patch.object(inversion, 'identity', return_value=other):
            inversion.ensure(self.root)
            inversion.ensure(self.root)
            self.assertNotEqual(inversion.paths(self.root)[1], old_marker)
        inversion.ensure(self.root)
        self.assertTrue(old_binary.exists())
        self.assertEqual(self.build_mock.call_count, 2)

    def test_failed_build_is_cached_and_explicit_retry_is_available(self):
        self.build_mock.side_effect = ValueError('Compiler absent')
        with contextlib.redirect_stderr(io.StringIO()) as output:
            self.assertEqual(inversion.main(['--root', str(self.root)]), 2)
            self.assertEqual(inversion.main(['--root', str(self.root)]), 2)
            self.assertEqual(self.build_mock.call_count, 1)
            self.assertEqual(inversion.main(['--root', str(self.root), '--retry']), 2)
        self.assertEqual(self.build_mock.call_count, 2)
        self.assertIn('Falling back', output.getvalue())
        self.assertIn('not recompiling', output.getvalue())
        self.assertIn('Build log:', output.getvalue())
        self.build_mock.side_effect = self.fake_build
        self.assertEqual(inversion.main(['--root', str(self.root), '--retry']), 0)

    def test_concurrent_activations_compile_only_once(self):
        def build(*args, **kwargs):
            time.sleep(.05)
            return self.fake_build(*args, **kwargs)
        self.build_mock.side_effect = build
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [pool.submit(inversion.ensure, self.root) for _ in range(2)]
            self.assertTrue(all(future.result() for future in futures))
        self.build_mock.assert_called_once()

    def test_source_change_during_build_is_not_published(self):
        def build(*args, **kwargs):
            binary = self.fake_build(*args, **kwargs)
            (self.root / 'setup.py').write_text('newer source')
            return binary
        self.build_mock.side_effect = build
        with self.assertRaisesRegex(ValueError, 'changed during compilation'):
            inversion.ensure(self.root)
        self.assertFalse(inversion.paths(self.root)[0].exists())

    def test_malformed_cache_is_rebuilt(self):
        inversion.paths(self.root)[1].write_text('incomplete json')
        inversion.ensure(self.root)
        self.build_mock.assert_called_once()

    def test_changed_compiler_retries_previous_failure(self):
        self.build_mock.side_effect = ValueError('Compiler absent')
        with self.assertRaises(ValueError):
            inversion.ensure(self.root)
        self.build_mock.side_effect = self.fake_build
        with patch.object(inversion, 'attempt_identity', return_value={'compiler': 'now present'}):
            inversion.ensure(self.root)
        self.assertEqual(self.build_mock.call_count, 2)

    def test_bad_candidate_never_replaces_working_binary(self):
        inversion.ensure(self.root)
        binary, marker = inversion.paths(self.root)
        previous = binary.read_bytes()
        (self.root / 'setup.py').write_text('changed\n')
        self.probe_mock.side_effect = ValueError('score mismatch')
        with self.assertRaisesRegex(ValueError, 'score mismatch'):
            inversion.ensure(self.root)
        self.assertEqual(binary.read_bytes(), previous)
        self.assertEqual(json.loads(marker.read_text())['status'], 'failed')

    def test_package_relocation_reuses_prebuilt_extension_without_compiler(self):
        inversion.ensure(self.root, build_only=True)
        inversion.ensure(self.root, verify_only=True)
        relocated = self.root / 'relocated'
        relocated.mkdir()
        binary, marker = inversion.paths(self.root)
        for path in [self.root / name for name in inversion.SOURCES] + [binary, marker]:
            dest = relocated / path.relative_to(self.root)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)
        with patch.dict(os.environ, {'CC': '/missing/compiler'}), \
             patch.object(inversion, 'attempt_identity', side_effect=AssertionError('compiler inspected')):
            inversion.ensure(relocated)
        self.build_mock.assert_called_once()
        self.assertFalse((relocated / '.native-install-inversion.lock').exists())

    def test_release_requires_verification_and_checksum(self):
        inversion.ensure(self.root, build_only=True)
        inversion.ensure(self.root, build_only=True)
        self.probe_mock.assert_not_called()
        with self.assertRaisesRegex(ValueError, 'unverified'):
            release.inversion_artifact(self.root, inversion.identity()['architecture'])
        inversion.ensure(self.root, verify_only=True)
        name, info = release.inversion_artifact(self.root, inversion.identity()['architecture'])
        self.assertEqual(info['status'], 'ready')
        with (self.root / name).open('ab') as stream:
            stream.write(b'corrupted')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            release.inversion_artifact(self.root, inversion.identity()['architecture'])
        self.build_mock.assert_called_once()

    def test_release_does_not_reuse_a_nonportable_source_build(self):
        inversion.ensure(self.root)
        inversion.ensure(self.root, build_only=True)
        self.assertEqual(self.build_mock.call_count, 2)
        self.assertTrue(self.build_mock.call_args.kwargs['portable'])

    def test_release_artifacts_for_both_native_architectures(self):
        for arch in ('x86_64', 'aarch64'):
            root = self.root / arch
            for name in inversion.SOURCES:
                dest = root / name
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(self.root / name, dest)
            runtime = dict(inversion.identity(), architecture=arch,
                soabi='cpython-312-' + arch + '-linux-gnu',
                extension_suffix='.cpython-312-' + arch + '-linux-gnu.so')
            with patch.object(inversion, 'identity', return_value=runtime):
                inversion.ensure(root, build_only=True)
                inversion.ensure(root, verify_only=True)
                name, info = release.inversion_artifact(root, arch)
                self.assertIn(arch, name)
                self.assertEqual(info['signature']['runtime']['architecture'], arch)

    def test_release_missing_native_fails_without_rebuild(self):
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(inversion.main(['--root', str(self.root), '--verify-only']), 1)
        self.build_mock.assert_not_called()

    def test_release_build_failure_is_strict(self):
        self.build_mock.side_effect = ValueError('compiler failed')
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(inversion.main(['--root', str(self.root), '--build-only']), 1)

    def test_both_architectures_and_wrong_elf_are_checked(self):
        path = self.root / 'extension.so'
        for arch in ('x86_64', 'aarch64'):
            elf(path, arch)
            inversion.check_elf(path, arch)
            other = 'aarch64' if arch == 'x86_64' else 'x86_64'
            with self.assertRaisesRegex(ValueError, 'wrong CPU'):
                inversion.check_elf(path, other)
        path.write_bytes(b'not an ELF')
        with self.assertRaisesRegex(ValueError, 'ELF'):
            inversion.check_elf(path, 'x86_64')

    def test_activation_optional_status_and_selected_root(self):
        with patch.object(install_native, 'ensure') as mandatory, \
             patch.object(install_native.inversion_native, 'main', return_value=2) as optional:
            self.assertEqual(install_native.main(['--environment', 'methalign']), 2)
        mandatory.assert_called_once_with(ROOT, 'methalign', 4)
        optional.assert_called_once_with(['--root', str(ROOT)])

    def test_portable_build_uses_separate_environment(self):
        with patch.object(release, 'command') as command:
            release.build_inversion(ROOT, self.root)
        args = command.call_args.args[0]
        self.assertIn(ROOT / 'scripts/inversion-build/pixi.toml', args)
        self.assertIn(self.root / 'scripts/inversion_native.py', args)
        self.assertEqual(args[-1], '--build-only')
        self.assertEqual(command.call_args.kwargs['cwd'], self.root)


class BuildFailures(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='inversion-build-', dir=ROOT / 'tests')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def test_optional_setuptools_success_without_extension_is_failure(self):
        with patch.object(inversion.subprocess, 'run'):
            with self.assertRaisesRegex(ValueError, 'optional extension build failed'):
                inversion.build(self.root, self.root, self.root / 'build.log')

    def test_release_rejects_new_glibc_and_removes_host_rpath(self):
        binary = self.root / 'lib' / inversion.PACKAGE / ('_native' + inversion.identity()['extension_suffix'])
        elf(binary, inversion.identity()['architecture'])
        def run(args, **kwargs):
            return subprocess.CompletedProcess(args, 0, stdout='Name: GLIBC_2.28')
        with patch.object(inversion.subprocess, 'run', side_effect=run) as command:
            with self.assertRaisesRegex(ValueError, 'glibc newer than 2.17'):
                inversion.build(self.root, self.root, self.root / 'build.log', portable=True)
        self.assertEqual(command.call_args_list[1].args[0][:2], ['patchelf', '--remove-rpath'])


@unittest.skipUnless(os.environ.get('CPHASING_TEST_NATIVE_BUILD') == '1',
                     'Set CPHASING_TEST_NATIVE_BUILD=1 to exercise a real local C build.')
class RealInstallation(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='inversion-real-', dir=ROOT / 'tests')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        for name in (*inversion.SOURCES, 'scripts/inversion_native.py',
                     'cphasing/__init__.py', 'cphasing/algorithms/__init__.py',
                     'cphasing/algorithms/inversion/__init__.py',
                     'cphasing/algorithms/inversion/native.py', 'cphasing/algorithms/inversion/kernels.py'):
            destination = self.root / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / name, destination)
        # The fixture needs no application dependencies to exercise package discovery.
        (self.root / 'requirements.txt').write_text('')
        (self.root / 'LICENSE').write_text('Fixture')
        # Keep the real loader/kernel but omit the unrelated refiner import.
        (self.root / 'cphasing/algorithms/inversion/__init__.py').write_text('')

    def test_native_build_reuse_relocation_and_scoped_fallback(self):
        inversion.ensure(self.root)
        binary, marker = inversion.paths(self.root)
        before = binary.stat().st_mtime_ns
        with patch.object(inversion, 'build', side_effect=AssertionError('unnecessary rebuild')):
            inversion.ensure(self.root)
        self.assertEqual(before, binary.stat().st_mtime_ns)
        script = ('from cphasing.algorithms.inversion import native; '
                  'assert native._native is None; '
                  'assert native.inversion_backend() == native.BACKEND')
        subprocess.run([sys.executable, '-c', script], cwd=self.root, check=True,
            env=dict(os.environ, PYTHONPATH=str(self.root), CPHASING_INVERSION_FALLBACK=str(self.root)))
        # A fallback from another checkout must not disable this installation.
        present = 'from cphasing.algorithms.inversion import native; assert native._native is not None'
        subprocess.run([sys.executable, '-c', present],
            cwd=self.root, check=True, env=dict(os.environ, PYTHONPATH=str(self.root), CPHASING_INVERSION_FALLBACK='/different/checkout'))
        moved = self.root.with_name(self.root.name + '-moved')
        shutil.move(str(self.root), moved)
        self.addCleanup(shutil.rmtree, moved)
        with patch.object(inversion, 'build', side_effect=AssertionError('relocation rebuilt')):
            inversion.ensure(moved)

    def test_wrong_package_import_is_rejected(self):
        inversion.ensure(self.root)
        binary, _ = inversion.paths(self.root)
        # Reproduce a package that redirects imports to an unrelated installation.
        (self.root / 'cphasing/__init__.py').write_text('__path__ = [' + repr(str(ROOT / 'cphasing')) + ']\n')
        with self.assertRaisesRegex(ValueError, 'another package'):
            inversion.probe(self.root, binary, installed=True)

    def test_real_compiler_failure_preserves_fallback(self):
        with patch.dict(os.environ, {'CC': '/bin/false'}):
            self.assertEqual(inversion.main(['--root', str(self.root)]), 2)
            self.assertFalse(inversion.paths(self.root)[0].exists())
            with patch.object(inversion, 'build', side_effect=AssertionError('repeated failed build')):
                self.assertEqual(inversion.main(['--root', str(self.root)]), 2)

    def test_portable_release_round_trip(self):
        inversion.ensure(self.root, build_only=True)
        inversion.ensure(self.root, verify_only=True)
        binary, marker = inversion.paths(self.root)
        name, info = release.inversion_artifact(self.root, inversion.identity()['architecture'])
        self.assertEqual(name, str(binary.relative_to(self.root)))
        self.assertEqual(info['origin'], 'release')
        with patch.dict(os.environ, {'CC': '/missing/compiler'}), \
             patch.object(inversion, 'build', side_effect=AssertionError('release rebuilt')):
            inversion.ensure(self.root)
        staging = self.root.with_name(self.root.name + '-package')
        self.addCleanup(shutil.rmtree, staging)
        shutil.copytree(self.root, staging, ignore=shutil.ignore_patterns('.release-work', '*.lock'))
        archive = self.root / 'local-release.tar.gz'
        release.archive(staging, archive)
        with tarfile.open(archive) as package:
            package.extractall(self.root / 'unpacked', filter='data')
        unpacked = self.root / 'unpacked' / staging.name
        with patch.dict(os.environ, {'CC': '/missing/compiler'}), \
             patch.object(inversion, 'build', side_effect=AssertionError('unpacked release rebuilt')):
            inversion.ensure(unpacked)


if __name__ == '__main__':
    unittest.main()
