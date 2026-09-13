"""Optional Conda provider for activation; release archives always build source."""
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess


def compatible(prefix, policy, library_prefix=None):
    binary = prefix / 'bin/cphasing-rs'
    libraries = [str(prefix / 'lib')]
    if library_prefix is not None:
        libraries.append(str(library_prefix / 'lib'))
    env = dict(os.environ, LD_LIBRARY_PATH=os.pathsep.join(libraries))
    try:
        result = subprocess.run([str(binary), '--version'], env=env,
                                capture_output=True, text=True, timeout=30, check=True)
        if not re.search(r'(?<![\w.])' + re.escape(policy['version']) + r'(?![\w.+-])',
                         result.stdout.strip()):
            return False
        for command in policy['commands']:
            subprocess.run([str(binary), command, '--help'], env=env,
                           capture_output=True, timeout=30, check=True)
        return True
    except (OSError, subprocess.SubprocessError):
        return False


def select(root, environment, spec, arch):
    policy = spec.get('conda')
    if not policy:
        return None
    prefix = root / '.pixi/envs' / environment
    if compatible(prefix, policy):
        print('[CPhasing] Reusing cphasing-rs from the runtime environment.', flush=True)
        return {'prefix': str(prefix.relative_to(root)), 'kind': 'conda'}
    key = hashlib.sha256(json.dumps([spec, arch], sort_keys=True).encode()).hexdigest()[:16]
    workspace = root / '.native-envs' / key
    prefix = workspace / '.pixi/envs/default'
    if not compatible(prefix, policy):
        workspace.mkdir(parents=True, exist_ok=True)
        manifest = workspace / 'pixi.toml'
        platform = 'linux-64' if arch == 'x86_64' else 'linux-aarch64'
        manifest.write_text('[workspace]\nname = "cphasing-rs-provider"\n'
                            'channels = ["conda-forge", "bioconda"]\n'
                            f'platforms = [{json.dumps(platform)}]\n\n[dependencies]\n'
                            f'cphasing-rs = {json.dumps("==" + policy["version"])}\n')
        print('[CPhasing] Trying cphasing-rs in a separate Bioconda environment.', flush=True)
        try:
            subprocess.run(['pixi', 'install', '--manifest-path', str(manifest)],
                           check=True, timeout=600)
        except (OSError, subprocess.SubprocessError) as error:
            print(f'[CPhasing] Bioconda unavailable ({error}); building pinned source.', flush=True)
            return None
        if not compatible(prefix, policy):
            print('[CPhasing] Conda version or commands incompatible; building pinned source.', flush=True)
            return None
    return {'prefix': str(prefix.relative_to(root)), 'kind': 'conda'}


def launcher(root, provider):
    # Relative prefix keeps an installed checkout relocatable. Direct execution
    # preserves caller cwd/arguments and cannot resolve back to this launcher.
    return ('#!/usr/bin/env bash\nset -euo pipefail\n'
            'root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)\n'
            'prefix="$root"/' + shlex.quote(provider['prefix']) + '\n'
            'export LD_LIBRARY_PATH="$prefix/lib"\n'
            'exec "$prefix/bin/cphasing-rs" "$@"\n')


def write_launcher(stage, root, provider, staged=False):
    path = stage / 'bin/cphasing-rs'
    path.parent.mkdir(parents=True, exist_ok=True)
    content = launcher(root, provider)
    if staged:
        content = content.replace('root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)',
                                  'root=' + shlex.quote(str(root)))
    path.write_text(content)
    path.chmod(0o755)
