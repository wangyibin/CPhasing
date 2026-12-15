# Native Linux release assembly

Run from a native Linux x86_64 or aarch64 machine. The same command builds for
the machine it runs on; it does not cross-compile. Install Git, Make, Pixi,
patchelf and Python 3.8 or newer on the build machine.

Set the main CPhasing version once per release. The following example sets
`cphasing.__version__` to `0.3.15.r325`, sets the package version in
`pixi.toml` to `0.3.15` and prints the Git tag `v0.3.15`. A
revision-only update edits just `cphasing/__init__.py`. Setuptools represents
the `.r325` suffix as `.post325` in distribution metadata. Commit the version
changes with the release.

```sh
python3 scripts/release.py --set-version 0.3.15.r325
```

`python3 scripts/release.py --print-tag` checks the two versions and prints the
tag for the current checkout. To inspect or build the archive, run

```sh
python3 scripts/release.py --plan
python3 scripts/release.py
```

Archive names follow the existing release format:
`CPhasing.v0.3.3.r313.linux-64.tar.gz` or
`CPhasing.v0.3.3.r313.linux-aarch64.tar.gz`. The extracted directory has the
same name without `.tar.gz`. Version and revision default to `__version__` in
`cphasing/__init__.py`; the revision is not a Git commit count. Override with
`--version 0.3.4.r314` or `--version 0.3.4 --revision 314`. A version without an
`.rNNN` suffix keeps the source revision unless `--revision` is supplied. These
options label the archive. Use `--set-version` to update the project's version
before publishing. A normal release requires a clean CPhasing
checkout. For an intentionally local development snapshot:

```sh
python3 scripts/release.py --version 0.3.4-dev --allow-dirty
```

The script:

1. Copies the runtime Python source, launchers, Pixi manifest/lock and licenses
   from CPhasing, excluding vendored repositories, environments, caches, old
   native binaries and datasets. Explicit development mode includes eligible
   untracked source files and respects local deletions.
2. Fetches the exact Chromap and cphasing-rs commits in
   `release-components.json`. The Chromap branch is descriptive; the commit is
   authoritative. Local sibling checkouts and their uncommitted edits are not
   used. Update the JSON when adopting a new component release.
3. Builds Chromap and pqsio in its Pixi environment with `PQSIO_PROFILE=release`,
   and installs `_chromap`, `libpqsio.so` and licenses into a staging directory.
4. Builds cphasing-rs using its Pixi environment with `cargo build --release
   --locked`. If the pinned source has no `Cargo.lock`, first runs
   `cargo generate-lockfile` in that same environment. Existing locks are never
   silently regenerated on build failure. The resulting lock is saved under
   `share/cphasing/build/cphasing-rs/Cargo.lock`, with its SHA-256 in build metadata.
   Until the source repository commits its lock, dependency resolution can vary
   between builds even with the same source commit.
   It overrides `target-cpu=native` and stale native linker paths,
   then installs the binary with an `$ORIGIN/../lib` runtime search path.
5. Checks the ELF architectures and runs both binaries and CPhasing `--help`
   in CPhasing's locked runtime environment. Missing runtime dependencies fail
   the release rather than silently producing an unchecked archive.
6. Writes `build-info.json` with source commits, architecture, dirty status and
   binary checksums, then creates a `.tar.gz` and `.tar.gz.sha256` under
   `release-artifacts/`. Existing output names are never overwritten.

Work takes place under `.release-work/` and is cleaned up when the script exits.
Building can download substantial compiler and Cargo dependencies and consume
significant disk space. `--plan` only reads metadata and never installs anything.
`--jobs` controls cphasing-rs Cargo concurrency (default 4); Chromap's bootstrap
currently uses 4 jobs. No GitHub upload, tag, commit or push is performed.

## User installation

Unpack the archive and activate as before:

```sh
cd CPhasing.v0.3.3.r313.linux-aarch64
source bin/activate_cphasing
```

The archive contains the two native programs and pqsio, not the entire Pixi
environment. First activation still downloads runtime dependencies, but does
not compile these programs. Runtime libraries such as OpenMP, libstdc++, zlib
and OpenSSL come from Pixi. Other external tools required by particular
CPhasing workflows must still be available through the runtime environment;
this script does not rebuild the former allhic, c3align or partig binaries.

Build x86_64 and aarch64 artifacts on separate native runners. Chromap embeds
Bioconda's SSE2NEON compatibility layer; no installation-time patch is needed.
Its CI tests both native architectures. That does not by itself validate the
entire CPhasing/pqsio/Rust release on ARM: run this script and the relevant
workflow acceptance tests on the target runner before publishing. Use a build
environment appropriate for the oldest supported Linux runtime; building on a
newer host alone does not establish a minimum glibc version.

## Packaging tests

```sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/test_release_packaging.py
```

These use tiny local fixtures and mock native compilation/runtime commands.
They validate source selection, dirty-tree checks, architecture rejection,
archive metadata, checksums and overwrite protection. They do not replace an
actual two-architecture release build.

## First activation from a Git checkout

Git users only need to source `bin/activate_cphasing`. After Pixi prepares the
selected runtime environment, activation calls `scripts/install_native.py`.
It checks the pinned component identities, architecture and installed files.
Matching release bundles (`build-info.json`) and earlier successful installs
(`.native-install-chromap.json` and `.native-install-cphasing-rs.json`) skip
downloads and compilation independently. Legacy `.native-install.json` records
are also recognized per component.

If components are missing or their pins change, the installer selects cphasing-rs
in this order:

1. Download a configured GitHub Release asset for the host platform, if present.
   v0.3.6 currently pins no Release assets, so this step is skipped. When
   publishing binaries, add their URLs, SHA-256 values and archive member paths
   to `release-components.json`.
   Verify the checksum, ELF architecture, exact version and required subcommand
   help before installing the executable into `bin/cphasing-rs`. A checksum
   mismatch stops installation; unavailable downloads or incompatible binaries
   fall back to the next provider. Record the Release origin in the component's
   installation metadata. No GitHub API lookup is needed during activation.
2. Reuse a compatible executable from the selected CPhasing Pixi environment,
   or try Bioconda 0.3.6 in a separate `.native-envs/<configuration-hash>/`
   workspace. These attempts do not change the main manifest or lockfile.
3. Build the fixed GitHub commit for v0.3.6 using its Pixi environment.

Before reusing cphasing-rs, activation checks the actual installed executable
with `--version` and each required subcommand's `--help`, for every provider
including source builds and Release bundles. Matching metadata alone is not
enough. A wrong version, failed command or timeout triggers reinstallation.
The same checks run before publishing a new executable. Checks use the selected
CPhasing runtime libraries (Conda launchers retain their own provider libraries).
Compatible installed components are reused before any network request. When updating versions, update the version policy, Release
assets/checksums and source commit together.

For a Conda provider, `bin/cphasing-rs` is a small launcher referencing the
original environment and its libraries, preserving arguments and the caller's
working directory. Keep that environment installed. Activation rechecks its
compatibility and repairs a missing/broken provider. Version and help checks are
compatibility smoke checks, not a guarantee of identical behavior between builds.
Update the version/command policy alongside the source pin when requirements change.

Chromap still builds from its pinned fork, with build-only tools supplied by
`scripts/native-build/pixi.toml`. New programs are verified before installation into
`bin/`, `lib/` and `share/licenses/`. First source compilation can take several
minutes and substantial disk space. Release packaging deliberately always builds
both pinned sources (with the missing-lock caveat above): archives contain actual native binaries, never launchers
referencing a developer's Conda environment.

Concurrent activations share an installation lock. Each component is built,
validated and published before starting the next. Chromap and its pqsio library
form one component. If the Rust build fails, the successful Chromap installation
and its record remain; the next activation retries only Rust. Changing one
component pin or removing/corrupting its files rebuilds only that component.
New records include file checksums as well as source identity and architecture.
A build/validation failure leaves that component's previous files intact and
stops activation. Source the activation script again to retry. Update
`release-components.json` to adopt new component commits. All downloaded build
sources remain temporary and no submodule setup is required from the user.

Run the activation contracts without network/builds:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 tests/test_native_activation.py
```

## GitHub Actions release workflow

Pushing a matching `v*` tag starts the **Build CPhasing Release** workflow.
To run it manually, select the branch or tag in **Actions → Build CPhasing
Release → Run workflow** and choose a mode.

- `artifacts` (default): build both native architectures and retain downloadable
  Actions artifacts for 14 days; create no GitHub Release or tag.
- `draft`: create a draft GitHub Release with both archives and their checksums.
- `publish`: publish the GitHub Release after both builds and checks succeed.

For `draft` or `publish`, set `release_tag` to the output of
`python3 scripts/release.py --print-tag` from the selected commit. An existing
tag must point to that commit. A new tag targets the selected commit.
For example, tag `v0.3.15` produces the title `CPhasing v0.3.15` and archives
such as `CPhasing.v0.3.15.r325.linux-64.tar.gz`. Legacy tags that include the
exact source revision are also accepted. Choose a new base version for each
new public release because revision-only changes produce the same short tag.

Both jobs use the same source commit and `release-components.json`, with native
`ubuntu-24.04` and `ubuntu-24.04-arm` runners. Build jobs have read-only repository
permissions; only the optional Release job gets `contents: write`. User inputs
are passed as environment variables rather than interpolated into shell code.
The Release job waits for both builds and validates SHA256 files before upload.

The first full build downloads the Rust/Pixi toolchains and may need substantial
memory/disk, especially for Polars. The default hosted runners and the complete
ARM release have not yet been validated for this project. If their capacity is
insufficient, change the runner labels to suitable larger/native runners. This
workflow is prepared locally only; it has not been dispatched as part of setup.
