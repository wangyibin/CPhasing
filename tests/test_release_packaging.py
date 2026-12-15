"""Small packaging fixtures; no downloads, native builds or real environments."""
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import native_release
spec = importlib.util.spec_from_file_location('release_builder', ROOT / 'scripts/release.py')
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


class ReleasePackaging(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='release-test-', dir=ROOT / 'tests')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.git('init', '--quiet')
        self.git('config', 'user.name', 'Release Test')
        self.git('config', 'user.email', 'release-test@example.invalid')
        for name in ('LICENSE', 'pixi.toml', 'pixi.lock', 'requirements.txt',
                     'bin/activate_cphasing', 'bin/cphasing', 'cphasing/__init__.py',
                     'setup.py', 'pyproject.toml', *release.INVERSION_SOURCES, *release.EXAMPLE_FILES,
                     'scripts/inversion_native.py', 'scripts/inversion-build/pixi.toml'):
            self.write(name, '# fixture\n')
        self.write('cphasing/__init__.py', '__version__ = \"0.3.3.r313\"\n')
        self.write('pixi.toml', '[package]\nversion = "0.3.3"\n')
        self.write('.gitignore', '/.release-work/\n/release-artifacts/\n')
        self.git('add', '.')
        self.git('commit', '--quiet', '-m', 'Fixture')

    def git(self, *args):
        subprocess.run(['git', *args], cwd=self.root, check=True,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def test_rust_missing_lock_bootstrap_and_existing_lock_failure(self):
        # Execute the actual build shell, substituting only the compiler/Cargo.
        # No real toolchain, package cache, network or compilation is involved.
        shell = r'''
rustc() { echo 'host: x86_64-unknown-linux-gnu'; }
cargo() {
    echo "$*" >> "$CALL_LOG"
    case "$1" in
        generate-lockfile) echo resolved > "$SOURCE/Cargo.lock" ;;
        build)
            [[ " $* " == *' --locked '* ]] || return 90
            [[ -f "$SOURCE/Cargo.lock" ]] || return 91
            [[ $(cat "$SOURCE/Cargo.lock") != invalid ]] || return 101
            mkdir -p "$SOURCE/target/release"
            echo fixture > "$SOURCE/target/release/cphasing-rs"
            ;;
        *) return 92 ;;
    esac
}
'''
        for initial in (None, 'existing', 'invalid'):
            with self.subTest(lock=initial):
                source = self.root / str(initial)
                source.mkdir()
                (source / 'Cargo.toml').touch()
                if initial is not None:
                    (source / 'Cargo.lock').write_text(initial)
                stage = source / 'stage'
                (stage / 'bin').mkdir(parents=True)
                log = source / 'calls'
                result = subprocess.run(
                    ['bash', '-c', shell + release.RUST_BUILD, 'bash', str(source), str(stage), '1'],
                    env=dict(os.environ, CC='bash', CONDA_PREFIX=str(source),
                             SOURCE=str(source), CALL_LOG=str(log)),
                    text=True, capture_output=True)
                self.assertEqual(result.returncode, 101 if initial == 'invalid' else 0,
                                 result.stderr)
                calls = log.read_text().splitlines()
                self.assertEqual(any(line.startswith('generate-lockfile ') for line in calls),
                                 initial is None)
                self.assertEqual((source / 'Cargo.lock').read_text().strip(),
                                 'resolved' if initial is None else initial)

    def test_component_verification_does_not_require_the_other_binary(self):
        for component, names in (
                ('chromap', ('bin/_chromap', 'lib/libpqsio.so')),
                ('cphasing-rs', ('bin/cphasing-rs',))):
            stage = self.root / component
            header = bytearray(20)
            header[:6] = b'\x7fELF\x02\x01'
            header[18:20] = (62).to_bytes(2, 'little')
            for name in names:
                path = stage / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(header)
            with patch.object(release, 'command') as command:
                release.verify_runtime(self.root, stage, 'x86_64', component=component)
            self.assertEqual(command.call_args.args[0][-1], component)

    def test_set_version_updates_only_the_project_fields_and_prints_tag(self):
        python = '__version__ = "0.3.3.r313"  # release\nother = "0.3.3.r313"\n'
        pixi = ("[workspace]\nversion = '1.0'\n[package] # metadata\n"
                "name = 'CPhasing'\nversion = '0.3.0'  # release\n"
                "[package.build]\nbackend = {name = 'python-build', version = '*'}")
        self.write('cphasing/__init__.py', python)
        self.write('pixi.toml', pixi)
        with patch.object(release, 'ROOT', self.root), patch('builtins.print') as output:
            with self.assertRaisesRegex(ValueError, 'version mismatch'):
                release.main(['--print-tag'])
            with self.assertRaisesRegex(ValueError, 'version mismatch'):
                release.main(['--plan'])
            for args in (['--set-version', '0.3.4.r314'], ['--set-version', 'v0.3.4.r314'], ['--print-tag']):
                self.assertEqual(release.main(args), 0)
                output.assert_called_with('v0.3.4')
        self.assertEqual((self.root / 'cphasing/__init__.py').read_text(),
                         python.replace('0.3.3.r313', '0.3.4.r314', 1))
        self.assertEqual((self.root / 'pixi.toml').read_text(), pixi.replace('0.3.0', '0.3.4'))
        self.git('diff', '--cached', '--exit-code')

    def test_revision_only_update_keeps_pixi_at_the_base_version(self):
        release.set_project_version(self.root, '0.3.3.r314')
        self.assertEqual(release.release_tag(release.project_version(self.root)), 'v0.3.3')
        self.assertEqual(release.project_version(self.root), '0.3.3.r314')
        self.git('diff', '--exit-code', '--', 'pixi.toml')

    def test_set_version_repairs_a_pixi_version_with_the_revision(self):
        self.write('pixi.toml', '[package]\nversion = "0.3.3.r313"\n')
        with self.assertRaisesRegex(ValueError, r'expected Pixi 0\.3\.3 for Python'):
            release.project_version(self.root)
        release.set_project_version(self.root, '0.3.3.r313')
        self.assertEqual(release.project_version(self.root), '0.3.3.r313')
        self.git('diff', '--exit-code')

    def test_version_update_validates_before_editing(self):
        for invalid in ('0.3.4', '0.3.4.r', '0.bad.r314', '0.3.4.r314\n'):
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, 'full project version'):
                release.set_project_version(self.root, invalid)
        self.assertEqual(release.project_version(self.root), '0.3.3.r313')
        self.write('pixi.toml', '[package]\nname = "CPhasing"\n[other]\nversion = "1"\n')
        with self.assertRaisesRegex(ValueError, 'pixi.toml'):
            release.set_project_version(self.root, '0.3.4.r314')
        self.git('diff', '--exit-code', '--', 'cphasing/__init__.py')

    def test_print_tag_requires_a_revision_and_accepts_historical_beta_versions(self):
        self.write('cphasing/__init__.py', '__version__ = "0.2.7.beta"\n')
        self.write('pixi.toml', '[package]\nversion = "0.2.7.beta"\n')
        with patch.object(release, 'ROOT', self.root), patch('builtins.print') as output:
            with self.assertRaisesRegex(ValueError, 'revision'):
                release.main(['--print-tag'])
            release.main(['--set-version', '0.2.7.beta.r304'])
            release.main(['--print-tag'])
            output.assert_called_with('v0.2.7.beta')
        self.assertEqual((self.root / 'pixi.toml').read_text(), '[package]\nversion = "0.2.7.beta"\n')

    def test_release_tag_accepts_base_version_or_exact_legacy_revision(self):
        for mode in ('draft', 'publish'):
            release.validate_release_tag(mode, 'v0.3.4', '0.3.4.r314')
            release.validate_release_tag(mode, 'v0.3.4.r314', '0.3.4.r314')
            for tag in ('', 'v0.3.3', 'v0.3.4.r313', 'v0.3.4\n', 'v0.3.3.r313', '0.3.4.r314', 'v0.3.4.r314\n'):
                with self.subTest(mode=mode, tag=tag):
                    with self.assertRaisesRegex(ValueError, 'source version'):
                        release.validate_release_tag(mode, tag, '0.3.4.r314')
        release.validate_release_tag('artifacts', '', '0.3.4.r314')
        with self.assertRaisesRegex(ValueError, 'release mode'):
            release.validate_release_tag('', '', '0.3.4.r314')

    def test_chromap_build_children_inherit_cpu_budget_and_restore_on_exit(self):
        available = os.sched_getaffinity(0)
        for jobs, fail in ((1, False), (len(available) + 1, False), (1, True)):
            with self.subTest(jobs=jobs, fail=fail):
                observed = []

                def command(args, **kwargs):
                    if args[0] == 'make':
                        mask = subprocess.check_output(
                            [sys.executable, '-c',
                             'import json, os; print(json.dumps(sorted(os.sched_getaffinity(0))))'],
                            text=True)
                        observed.append(json.loads(mask))
                        if fail:
                            raise subprocess.CalledProcessError(2, args)
                    return 'fixture'

                with patch.object(release, 'checkout'), patch.object(release, 'command', command):
                    def build():
                        return release.build_components({'chromap': {}}, self.root, self.root / 'stage',
                                                        jobs, build_rust=False)
                    if fail:
                        with self.assertRaises(subprocess.CalledProcessError):
                            build()
                    else:
                        build()
                self.assertEqual(observed, [sorted(available)[:jobs]])
                self.assertEqual(os.sched_getaffinity(0), available)

    def test_release_uses_download_and_builds_only_chromap(self):
        specs = release.components(ROOT / 'scripts/release-components.json')
        tag = specs['cphasing-rs']['release']['tag']
        with patch.object(native_release, 'install', return_value={'rust_release': {'tag': tag}}), \
             patch.object(release, 'build_components', return_value={'pqsio_commit': 'fixture'}) as build:
            info = release.build_release_components(specs, self.root, self.root / 'stage', 2)
        build.assert_called_once_with(specs, self.root, self.root / 'stage', 2, build_rust=False)
        self.assertEqual(info['rust_release']['tag'], tag)
        self.assertEqual(info['pqsio_commit'], 'fixture')

    def test_release_download_failure_does_not_build_rust(self):
        specs = release.components(ROOT / 'scripts/release-components.json')
        with patch.object(native_release, 'install', return_value=None), \
             patch.object(release, 'build_components') as build:
            with self.assertRaisesRegex(ValueError, 'No compatible cphasing-rs Release asset'):
                release.build_release_components(specs, self.root, self.root / 'stage', 2)
        build.assert_not_called()

    def test_existing_release_naming(self):
        for arch, platform_name in [('x86_64', 'linux-64'), ('aarch64', 'linux-aarch64')]:
            version, name = release.release_identity(None, None, arch, '0.3.3.r313')
            self.assertEqual(version, '0.3.3.r313')
            self.assertEqual(name, 'CPhasing.v0.3.3.r313.' + platform_name)
        self.assertEqual(release.release_identity('v0.3.2.r312', None, 'x86_64', '0.3.3.r313')[1],
                         'CPhasing.v0.3.2.r312.linux-64')
        self.assertEqual(release.release_identity('0.3.4', '314', 'x86_64', '0.3.3.r313')[0],
                         '0.3.4.r314')
        with self.assertRaisesRegex(ValueError, 'conflicts'):
            release.release_identity('0.3.4.r314', '313', 'x86_64', '0.3.3.r313')

    def test_dirty_release_requires_explicit_opt_in(self):
        self.write('cphasing/local.py', 'local = True\n')
        with self.assertRaisesRegex(ValueError, 'local changes'):
            release.source_info(self.root, False)
        self.assertTrue(release.source_info(self.root, True)['dirty'])

    def test_runtime_copy_excludes_old_binaries_and_vendor(self):
        self.write('bin/_chromap', 'old native binary')
        self.write('vendor/secret.txt', 'must not ship')
        self.write('examples/data/contigs.fasta.gz', 'downloaded data')
        self.write('examples/cphasing_output_hic/groups.agp', 'local output')
        self.write('cphasing/new.py', 'new = True\n')
        self.write('scripts/install_native.py', '# installer fixture\n')
        self.write('scripts/native-build/pixi.toml', '# tools fixture\n')
        self.write('scripts/inversion_native.py', '# inversion installer\n')
        self.write('scripts/inversion-build/pixi.toml', '# compiler environment\n')
        self.write('cphasing/algorithms/inversion/_native.c', '/* source */\n')
        self.write('cphasing/algorithms/inversion/_native.cpython-312-old.so', 'stale binary')
        stage = self.root / 'staging'
        release.copy_runtime(self.root, stage)
        self.assertTrue((stage / 'cphasing/new.py').exists())
        self.assertTrue((stage / 'scripts/install_native.py').exists())
        self.assertTrue((stage / 'scripts/native-build/pixi.toml').exists())
        self.assertTrue((stage / 'scripts/inversion_native.py').exists())
        self.assertTrue((stage / 'scripts/inversion-build/pixi.toml').exists())
        for name in release.INVERSION_SOURCES:
            self.assertTrue((stage / name).exists())
        self.assertFalse((stage / 'cphasing/algorithms/inversion/_native.cpython-312-old.so').exists())
        self.assertFalse((stage / 'bin/_chromap').exists())
        self.assertFalse((stage / 'vendor').exists())
        self.assertFalse((stage / 'examples/data').exists())
        self.assertFalse((stage / 'examples/cphasing_output_hic').exists())
        self.assertFalse((stage / '.git').exists())

    def test_runtime_copy_rejects_symlinks(self):
        (self.root / 'cphasing/linked.py').symlink_to(self.root / 'LICENSE')
        with self.assertRaisesRegex(ValueError, 'symlink'):
            release.copy_runtime(self.root, self.root / 'staging')

    def test_missing_inversion_source_is_rejected_before_building(self):
        for index, name in enumerate(release.INVERSION_SOURCES):
            path = self.root / name
            path.unlink()
            with self.assertRaisesRegex(ValueError, Path(name).name):
                release.copy_runtime(self.root, self.root / f'staging-{index}')
            self.write(name, '# fixture\n')

    @staticmethod
    def fake_build(specs, work, stage, jobs):
        header = bytearray(20)
        header[:6] = b'\x7fELF\x02\x01'
        header[18:20] = (62).to_bytes(2, 'little')
        for name in ('bin/_chromap', 'bin/cphasing-rs', 'lib/libpqsio.so'):
            dest = stage / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(header)
            dest.chmod(0o755)
        return {'pqsio_commit': '1' * 40}

    def test_archive_pipeline_and_no_overwrite(self):
        original = release.command

        def command(args, **kwargs):
            if str(args[0]) == 'pixi':
                return None  # CLI runtime verification is mocked, not claimed tested.
            return original(args, **kwargs)

        output = self.root / 'release-artifacts'
        with patch.object(release, 'ROOT', self.root), \
             patch.object(release, 'architecture', return_value='x86_64'), \
             patch.object(release, 'build_release_components', side_effect=self.fake_build), \
             patch.object(release, 'build_inversion', side_effect=self.fake_inversion), \
             patch.object(release, 'command', side_effect=command), \
             patch.object(release.shutil, 'which', return_value='/fixture/tool'):
            args = ['--version', 'test', '--output-dir', str(output)]
            self.assertEqual(release.main(args), 0)
            artifact = output / 'CPhasing.vtest.r313.linux-64.tar.gz'
            self.assertTrue(artifact.exists())
            self.assertIn(release.sha256(artifact),
                          artifact.with_suffix('.gz.sha256').read_text())
            with tarfile.open(artifact) as tar:
                prefix = 'CPhasing.vtest.r313.linux-64/'
                examples = {item.name[len(prefix):] for item in tar.getmembers()
                            if item.isfile() and item.name.startswith(prefix + 'examples/')}
                self.assertEqual(examples, {'examples/README.md', 'examples/download.sh',
                                            'examples/run_example.sh'})
                info = json.load(tar.extractfile(prefix + 'build-info.json'))
                self.assertEqual(info['architecture'], 'x86_64')
                self.assertFalse(info['dirty'])
                self.assertEqual(len(info['sha256']), 4)
                self.assertEqual(info['inversion']['status'], 'ready')
                self.assertTrue(any(n.endswith('.cpython-312-x86_64-linux-gnu.so') for n in tar.getnames()))
                self.assertTrue(all('.release-work' not in n and '/.git/' not in n
                                    for n in tar.getnames()))
            with self.assertRaisesRegex(ValueError, 'already exists'):
                release.main(args)

    @staticmethod
    def fake_inversion(root, stage):
        suffix = '.cpython-312-x86_64-linux-gnu.so'
        binary = stage / ('cphasing/algorithms/inversion/_native' + suffix)
        binary.parent.mkdir(parents=True, exist_ok=True)
        binary.write_bytes(b'fixture extension')
        info = {'status': 'ready', 'origin': 'release', 'sha256': release.sha256(binary), 'signature': {'runtime': {
            'architecture': 'x86_64', 'extension_suffix': suffix}}}
        (stage / '.native-install-inversion-fixture.json').write_text(json.dumps(info))

    def test_failed_inversion_build_never_produces_an_archive(self):
        output = self.root / 'release-artifacts'
        with patch.object(release, 'ROOT', self.root), \
             patch.object(release, 'architecture', return_value='x86_64'), \
             patch.object(release, 'build_release_components', side_effect=self.fake_build), \
             patch.object(release, 'build_inversion', side_effect=ValueError('inversion failed')), \
             patch.object(release.shutil, 'which', return_value='/fixture/tool'):
            with self.assertRaisesRegex(ValueError, 'inversion failed'):
                release.main(['--version', 'test', '--output-dir', str(output)])
        self.assertFalse(list(output.glob('*.tar.gz')))

    def test_wrong_architecture_is_rejected_before_runtime(self):
        stage = self.root / 'staging'
        self.fake_build({}, self.root, stage, 1)
        with self.assertRaisesRegex(ValueError, 'wrong CPU architecture'):
            release.verify_runtime(self.root, stage, 'aarch64')


if __name__ == '__main__':
    unittest.main()
