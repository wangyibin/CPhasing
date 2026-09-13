"""Download explicitly pinned native Release assets, without extracting paths."""
import shutil
import tarfile
import urllib.error
import urllib.request

import native_provider
import release


def download(url, destination):
    with urllib.request.urlopen(url, timeout=60) as response, destination.open('wb') as out:
        shutil.copyfileobj(response, out)


def install(spec, arch, work, stage):
    config = spec.get('release', {})
    platform = {'x86_64': 'linux-64', 'aarch64': 'linux-aarch64'}[arch]
    asset = config.get('assets', {}).get(platform)
    if not asset:
        return None
    archive = work / 'cphasing-rs-release.tar.gz'
    print('[CPhasing] Downloading cphasing-rs ' + config['tag'] + ' for ' + platform + '.', flush=True)
    try:
        download(asset['url'], archive)
    except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
        print(f'[CPhasing] Release download unavailable ({error}); trying other providers.', flush=True)
        return None
    if release.sha256(archive) != asset['sha256']:
        raise ValueError('cphasing-rs Release SHA-256 mismatch; refusing this download.')
    candidate = work / 'release-candidate'
    binary = candidate / 'bin/cphasing-rs'
    binary.parent.mkdir(parents=True)
    with tarfile.open(archive, 'r:gz') as package:
        member = package.getmember(asset['binary'])
        if not member.isfile() or member.size > 512 * 1024 * 1024:
            raise ValueError('Release binary must be a regular file smaller than 512 MiB.')
        # Only copy the configured member to a fixed path; never extract symlinks
        # or archive-supplied paths into the installation directory.
        with package.extractfile(member) as source, binary.open('wb') as out:
            shutil.copyfileobj(source, out)
    binary.chmod(0o755)
    with binary.open('rb') as source:
        header = source.read(20)
    expected = 62 if arch == 'x86_64' else 183
    if (len(header) != 20 or header[:6] != b'\x7fELF\x02\x01'
            or int.from_bytes(header[18:20], 'little') != expected
            or not native_provider.compatible(candidate, spec['conda'])):
        print('[CPhasing] Release binary is incompatible; trying other providers.', flush=True)
        return None
    (stage / 'bin').mkdir(parents=True, exist_ok=True)
    shutil.copy2(binary, stage / 'bin/cphasing-rs')
    return {'rust_release': {'tag': config['tag'], 'platform': platform,
                             'url': asset['url'], 'sha256': asset['sha256']}}
