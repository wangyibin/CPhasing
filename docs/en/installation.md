---
icon: lucide/hard-drive-download
tags: 
    - Setup
---



# Installation

??? info "System Requirements & Environment Preparation (Click to expand)"
    CPhasing simplifies dependency management using modern package managers. All required software tools and libraries can be resolved automatically.

    ### 1. Operating Systems & Architecture
    - **Operating Systems**: Native **Linux** (e.g., Ubuntu >= 18.04, CentOS >= 7, Debian >= 10). Windows users can run it via WSL2. MacOS users can run it via Docker.  
    - **Architectures**: Supported on `linux-64` and `linux-aarch64`.  
    - **System Libraries**:  
      - Linux kernel `>= 3.10.0`  
      - GNU C Library (glibc) `libc >= 2.17`  

    ### 2. Environment Managers (Required)
    To install CPhasing, you should have one of the following environment managers ready:  

    - **Pixi (Recommended)**: A fast, multi-platform package manager. Pixi automatically downloads and isolates all external bioinformatics tools and Python packages inside the work environment.  
    - **Conda / Miniconda**: Supported as a traditional alternative for managing environments.  

    !!! note "Automatic Dependency Resolution"
        You do **not** need to manually install individual third-party tools (such as `minimap2`, `samtools`, `bedtools`) or PyPI libraries. All of them are pre-configured and will be resolved automatically when you install via **Pixi** or **Conda**.


---

## Installation Instructions

=== "recommended" 
    Download the CPhasing and activate environments by the `activate_cphasing`.  Choose the command corresponding to your system architecture:
    === "x86-64 (Standard Linux)"
        ```shell
        LATEST_URL=$(curl -s https://api.github.com/repos/wangyibin/CPhasing/releases/latest | grep "browser_download_url.*linux-64.tar.gz" | cut -d '"' -f 4)
        wget $LATEST_URL
        
        tar xzvf CPhasing*.tar.gz
        ```

    === "aarch64 (ARM64)"
        ```shell
        LATEST_URL=$(curl -s https://api.github.com/repos/wangyibin/CPhasing/releases/latest | grep "browser_download_url.*linux-aarch64.tar.gz" | cut -d '"' -f 4)
        wget $LATEST_URL
        
        tar xzvf CPhasing*.tar.gz
        ```
      
    ### Activate Environment
    After extracting, activate the environment:
    ```shell
    # Activate environment
    source ./CPhasing*/bin/activate_cphasing

    # Deactivate
    source ./CPhasing*/bin/deactivate_cphasing
    ```
    !!! note
        For the first configuration, run it when the network is accessible.
    
    !!! note
        If you can not download the `pixi`, you can download it from the github release page:
        ```bash
        mkdir -p ~/.pixi/bin
        cd ~/.pixi/bin
        wget https://github.com/prefix-dev/pixi/releases/download/v0.60.0/pixi-x86_64-unknown-linux-musl.tar.gz
        tar xzvf pixi-x86_64-unknown-linux-musl.tar.gz
        ```

        And rerun the `activate_cphasing` to install the dependencies of `CPhasing`

    !!! note
        If you do not have direct access to the anaconda repository, you can set the mirror for pixi.
    !!! note
        For the platform of **`linux-aarch64`**, please download from [github release](https://github.com/wangyibin/CPhasing/releases).
    
    !!! tip "Upgrading & Environment Migration"
        If you are upgrading from an older version of CPhasing, you can use the built-in migration tool to safely reuse previously downloaded package caches. This avoids re-downloading gigabytes of dependencies, resolving them rapidly and offline.

        Run the migration helper inside your **new** CPhasing directory:

        ```bash
        # Usage: bash bin/migrate_cphasing_env <path_to_old_cphasing_directory>
        bash bin/migrate_cphasing_env /path/to/old/CPhasing
        ```

        Once the migration script finishes, you can safely activate the environment using the normal `activate_cphasing` tool.


=== "Pixi from source"
    The activation script prepares dependencies from `pixi.toml`, then checks, downloads or builds the required native components. Both `linux-64` and `linux-aarch64` are supported. First activation requires network access and may compile components.

    ```bash
    git clone https://github.com/wangyibin/CPhasing.git
    cd CPhasing
    source bin/activate_cphasing
    cphasing --help
    cphasing-rs --version
    ```

    For methylation workflows, use `source bin/activate_cphasing methalign`. `pbmm2` and `pb-cpg-tools` are installed only on `linux-64`; `sparse_dot_mkl` is also limited to `linux-64`.

=== "conda"
    `environment.yml` mirrors the default `linux-64` dependencies in `pixi.toml`. Use Pixi on ARM64 to avoid the x86-64-only `sparse_dot_mkl` dependency. Optional `methalign`, `docs` and evaluation dependencies are separate. Conda does not run the native component installer: obtain native programs from a matching release bundle, or use the Pixi source installation above.

    Download the CPhasing and install environment by conda
    ```shell
    git clone https://github.com/wangyibin/CPhasing.git

    cd CPhasing
    conda env create -f environment.yml
    conda activate cphasing
    python -m pip install --no-deps --no-build-isolation .

    ```
    Add the following to the `~/.bash_profile`
    ```bash title="~/.bash_profile"
    export PATH=/path/to/CPhasing/bin:$PATH
    export PYTHONPATH=/path/to/CPhasing:$PYTHONPATH
    ```
    !!! note
        The hic pipeline require GLIBCXX_3.4.29, or you can add the following to the start of cphasing execute script, e.g.: `run.sh`
        ```bash title="run.sh"
        export LD_LIBRARY_PATH=/path/to/anaconda3/envs/cphasing/lib:$LD_LIBRARY_PATH
        ```

=== "Custom"
    To manage dependencies yourself, first activate your chosen Python environment, then install from source. The project uses `pyproject.toml` for build configuration, reads its version from `cphasing/__init__.py`, and reads Python dependencies from `requirements.txt`:
    ```bash
    git clone https://github.com/wangyibin/CPhasing.git
    cd CPhasing
    # Python 3.12.0 (matching pixi.toml)
    python -m pip install .
    ```

    Installation provides the `cphasing` and `cphasing-cli` commands in the active Python environment; setting `PYTHONPATH` is unnecessary. For development, use `python -m pip install -e .` so that source changes take effect directly.

    !!! note "Dependencies and external tools"
        Installing the Python package with `pip` does not build or install external programs such as `cphasing-rs`, `_chromap`, or `allhic`. Install tools compatible with your platform separately and add their directory to `PATH`. Dependencies such as `graph-tool` need to be installed beforehand using Conda or another suitable method. Use `python -m pip install --no-deps .` only when all dependencies in `requirements.txt` are already satisfied.

    If using the tools bundled in the source directory's `bin/`, add the following to `~/.bash_profile` or `~/.bashrc`, replacing the example path with the actual path. The bundled binaries must be compatible with your system architecture:
    ```bash title="~/.bash_profile" 
    export PATH="$PATH:/path/to/CPhasing/bin"
    ```

    After loading the path configuration, check the command entry points:
    ```bash
    cphasing --help
    cphasing-rs --version
    ```
    `cphasing-cli` also checks ALLHiC at startup, so install a compatible `allhic` first.

    #### Dependencies
    1. For core function  
        - [bedtools](https://bedtools.readthedocs.io/en/latest/)  
        - [seqkit](https://bioinf.shenwei.me/seqkit/)  
        - [pigz](https://github.com/madler/pigz)  
    2. For Pore-C pipeline   
        - [minimap2](https://github.com/lh3/minimap2)(>= v2.28, < v3)
    

## Inversion refinement acceleration

The optional inversion C extension supports `linux-64` and `linux-aarch64` with
the project's CPython 3.12 runtime. Release archives include a precompiled
extension and its source, ABI and checksum record. A matching Release does not
require a compiler on the user's machine.

For a source checkout, `source bin/activate_cphasing` checks the extension with
the selected environment's Python and builds it into the source package when
needed. It checks source/build-policy hashes, Python ABI, architecture, binary
checksum and actual package loading. Unchanged successful builds are reused,
including after moving a checkout; concurrent activations share a build lock.
Source compilation requires a C compiler, Python headers and setuptools.
Compiler dependencies are not added to the default runtime environment.

If compilation or loading fails, activation prints the reason and build-log
path, then selects the existing NumPy/Numba fallback for this checkout and its
worker processes. An unchanged failed attempt is cached to avoid recompiling
on every activation. After fixing the compiler/headers, explicitly retry with
the same runtime environment, then reactivate:

```bash
pixi run --as-is python scripts/inversion_native.py --retry
source bin/activate_cphasing
```

For a non-default environment, add `-e ENV` to `pixi run` and pass `ENV` to the
activation script. Successful activation clears the previous fallback state.
The refinement log and audit `inversion_kernel` field report the actual backend.
Build logs are in `.release-work/inversion-build.log`; installation records are
`.native-install-inversion-*.json`. Do not copy a `.so` between Python ABIs or
architectures. No compilation occurs during module import or chromosome search.

Source `pip install .` / `pip install -e .` also builds the optional extension
through setuptools. After installing into `site-packages`, avoid adding an
unbuilt source checkout to `PYTHONPATH`, which would shadow the installed package.

## Maintainers: automated releases

The **Build CPhasing Release** GitHub Actions workflow builds and publishes on
`v*` tag pushes. The tag must match the full version in `cphasing/__init__.py`.
After committing the version and source changes, for example:

```bash
git tag v0.3.4.r314
git push origin v0.3.4.r314
```

Alternatively, run the workflow manually from Actions with `artifacts` (downloadable
build artifacts only), `draft`, or `publish`. The latter two require a matching
release tag. Existing tags must point to the selected commit; existing Releases
are not overwritten.

Native Linux x86-64 and ARM64 runners build `_chromap` and `libpqsio.so`, and
download the matching `cphasing-rs` GitHub Release binary. Source commits, asset
URLs and SHA-256 checksums are pinned in `scripts/release-components.json`.
Download or compatibility failures stop packaging instead of compiling cphasing-rs.
They also build the inversion extension in the separate
`scripts/inversion-build/pixi.toml` environment, targeting CPython 3.12 and glibc
2.17 on both architectures. The build disables floating-point reassociation and
contraction, removes build-host RPATHs, and rejects newer glibc requirements.
The staged extension must then load from the staged package in the actual
CPhasing runtime and pass an exact ordered-score comparison with NumPy. Missing,
incompatible or unverified inversion binaries fail the release build; a fallback
is not accepted as a successful release. Its metadata and checksum are included
in `build-info.json`. Local stale `.so` files and build intermediates are excluded.
Both builds
must pass runtime and SHA-256 checks before publication. Asset names follow:

- `CPhasing.v0.3.4.r314.linux-64.tar.gz`
- `CPhasing.v0.3.4.r314.linux-aarch64.tar.gz`
- A corresponding `.tar.gz.sha256` file for each archive.

The version follows the source version. Archives contain runtime source, these
native components, and build metadata, but not the full Pixi environment. First
activation still requires network access. ALLHiC is not built by this workflow;
install it separately for workflows that require it.

## Detailed Software & Library Dependencies
??? info "Detailed Software & Library Dependencies (Click to expand)"
    CPhasing automatically resolves all dependencies. The main dependencies are listed below; `pixi.toml` is the source of truth for all versions and platform constraints.

    ### 1. Core Bioinformatics Tools
    ```plaintext
    # Alignment & Mapping
    minimap2 >= 2.28, < 3
    chromap >= 0.3.2, < 0.4
    bwa-mem2 >= 2.3, < 3
    minibwa >= 0.1, < 0.4
    minigraph >= 0.21, < 0.22
    wfmash 0.17.0.*

    # Sequence Processing & Manipulation
    samtools >= 1.20, < 1.21
    bedtools >= 2.31.1, < 3
    seqkit >= 2.9.0, < 3
    samblaster >= 0.1.26, < 0.2
    pigz >= 2.8, < 3
    crabz >= 0.10.0, < 0.11
    ```

    ### 2. Python Runtime & Core Libraries
    ```plaintext
    # Python Runtime
    python 3.12.0.*

    # Bioinformatics Libraries
    biopython >= 1.84, < 2
    pysam >= 0.22.1, < 0.23
    cooler >= 0.10.2, < 0.11
    hicmatrix >= 17.2, < 18
    pyranges >= 0.1.2, < 0.2
    ncls >= 0.0.68, < 0.0.69
    needletail >= 0.7.1, < 0.8

    # Data Manipulation & Performance
    pandas >= 2.2.3, < 3
    numpy >= 1.26.4, < 2
    polars >= 1.17.1, < 1.18.0
    pyarrow >= 18.1.0, < 19
    dask >= 2024.11.2, < 2025
    joblib >= 1.4.2, < 2
    pandarallel >= 1.6.5, < 2
    scikit-learn >= 1.5.2, < 2
    sparse_dot_mkl >= 0.9.10, < 0.10  (linux-64 only)

    # Graph & Networks
    networkx >= 3.4.2, < 3.5
    python-igraph >= 0.11.8, < 0.12
    cdlib >= 0.4.0, < 0.5
    graph-tool >= 2.97, < 3

    # Data Visualization
    matplotlib >= 3.9.3, < 4
    seaborn >= 0.13.2, < 0.14
    plotly >= 6.2.0, < 7
    plotnine >= 0.15.3, < 0.16
    patchworklib >= 0.6.3, < 0.7
    colormaps >= 0.4.2, < 0.5
    ```

    ### 3. Optional & Environment-Specific Dependencies
    ```plaintext
    # Methylation Alignment Flow (methalign)
    ont-modkit >= 0.4.3, < 0.5
    bammap2 >= 0.1.7, < 0.2
    pbmm2 >= 1.16.99, < 2  (linux-64 only)
    pb-cpg-tools >= 3.0.0, < 4  (linux-64 only)

    # Genome Evaluation & Assembly Comparison (eval & eval2)
    python 3.8.*  (specific runtimes inside evaluation workflows)
    syri >= 1.6.3, < 2
    plotsr >= 1.1.1, < 2
    nucflag == 1.0.0a2
    ```


## Tested Operating Systems
C-Phasing has been tested on the following platforms:

| Operating System | Architecture | Status |
|------------------|--------------|--------|
| CentOS 7.9.2009  | x86-64  | ✅ Tested |
| Rocky Linux 9.2  | x86-64  | ✅ Tested |
| Ubuntu 24.04 LTS | aarch64 | ✅ Tested |
| openEuler 22.03  | aarch64 | ✅ Tested |

## Hardware Requirements

C-Phasing does not require GPUs or other specialized hardware.

The software runs on standard Linux workstations. Memory and CPU requirements depend on the genome size, ploidy, sequencing depth, and the selected workflow.
The bundled example workflow can be completed using approximately 8 CPU threads and 16 GB RAM.

## Installation Verification (Example Run)

To verify that CPhasing and all its required external dependencies are correctly configured, we provide a pre-packaged lightweight example dataset and an automated verification script. For more info, see the full [examples/README.md](https://github.com/wangyibin/CPhasing/blob/main/examples/README.md) guide.


### Step 1: Download the Example Dataset
Navigate to the `examples` directory of your CPhasing installation:
```bash
# If installed via the recommended precompiled tar.gz:
cd CPhasing*/examples

# Or if you cloned the repository via Git:
cd CPhasing/examples
```


Download the test dataset and extract it:
```bash
# Download the lightweight example package
wget https://github.com/wangyibin/CPhasing/releases/download/v0.3.2/example_data.tar.gz

# Extract the archive (this will create the data/ folder)
tar -xzvf example_data.tar.gz
```

### Step 2: Activate Your CPhasing Environment
Ensure your installation environment is active:

* **Via Pixi (Recommended):**  
  ```bash
  source ../bin/activate_cphasing
  ```
* **Via Conda:**  
  ```bash
  conda activate cphasing
  ```

### Step 3: Run the Example Script
Execute the test automation script in the `examples/` directory:
```bash
bash run_example.sh
```

### Expected Results & Runtime
The script will run both the **Pore-C pipeline** and the **Hi-C pipeline** validation.  

* **Pore-C Output Directory:** `examples/cphasing_output_porec/`  
* **Hi-C Output Directory:** `examples/cphasing_output_hic/`  
* **Expected Runtime:** ~5 minutes on an 8-core CPU workstation.  

Successful runs that exit without errors indicate your installation and runtime dependencies are ready for real-world datasets.
