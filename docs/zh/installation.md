---
icon: lucide/hard-drive-download
tags: 
    - Setup
---

# 安装 (Installation)

??? info "系统要求 & 环境准备 (System Requirements) (点击展开)"
    ### 1. 操作系统与系统架构
    - **支持的操作系统**: 原生 **Linux**（例如 Ubuntu >= 18.04, CentOS >= 7, Debian >= 10）。Windows 用户可以通过 WSL2 运行。macOS 用户可以通过 Docker 运行。  
    - **系统架构**: 支持 `linux-64` 和 `linux-aarch64`。  
    - **基础系统库**:  
      - Linux 内核版本 `>= 3.10.0`  
      - GNU C Library (glibc) `libc >= 2.17`

    ### 2. 环境管理器（必需）
    要安装 CPhasing，你需要准备好以下环境管理器之一:  

    - **Pixi（推荐）**: 极速、跨平台的包管理器。Pixi 会自动下载并隔离运行环境中的所有外部生物信息学工具和 Python 包。  
    - **Conda / Miniconda**: 支持作为传统管理环境的备选方案。  

    !!! note "自动依赖解析"
        你**不需要**手动安装具体的第三方工具（如 `minimap2`、`samtools`、`bedtools`）或 Python 库。在通过 **Pixi** 或 **Conda** 进行安装时，所有这一切都预配置好并会自动被解析。

   
---

## 安装指南 (Installation Instructions)

=== "推荐方式 (Pixi)" 
    在一个空目录中，使用与系统架构对应的命令下载并解压 CPhasing：

    === "x86-64 (标准 Linux)"
        ```shell
        LATEST_URL=$(curl -fsSL https://api.github.com/repos/wangyibin/CPhasing/releases/latest | grep '"browser_download_url".*\.linux-64\.tar\.gz"' | cut -d '"' -f 4)
        wget -O "${LATEST_URL##*/}" "$LATEST_URL" && tar -xmzf "${LATEST_URL##*/}"
        ```

    === "aarch64 (ARM64)"
        ```shell
        LATEST_URL=$(curl -fsSL https://api.github.com/repos/wangyibin/CPhasing/releases/latest | grep '"browser_download_url".*\.linux-aarch64\.tar\.gz"' | cut -d '"' -f 4)
        wget -O "${LATEST_URL##*/}" "$LATEST_URL" && tar -xmzf "${LATEST_URL##*/}"
        ```
    
    ### 激活环境
    解压完成后，运行以下命令激活部署：
    ```shell
    source ./CPhasing*/bin/activate_cphasing
    ```
    
    ### 退出环境
    ```shell
    source ./CPhasing*/bin/deactivate_cphasing
    ```
    !!! note
        第一次配置需要在有网络的情况下运行`./CPhasing/bin/activate_cphasing`.
    
    !!! note
        大陆用户由于网络问题可能没办法安装`pixi`这个软件，可以直接自行从github release快速下载通道下载：
        例如：
        ```bash
        mkdir -p ~/.pixi/bin
        cd ~/.pixi/bin
        wget https://gh.zwy.one/https://github.com/prefix-dev/pixi/releases/download/v0.60.0/pixi-x86_64-unknown-linux-musl.tar.gz
        tar xzvf pixi-x86_64-unknown-linux-musl.tar.gz

        ```

        之后再次运行`activate_cphasing`安装`CPhasing`依赖的包

    
    !!! note
        如果你的服务器不能访问anaconda的仓库，可以配置镜像源，如配置浙江大学的镜像源：  
        1. 打开配置文件
        ```bash
        ~/.pixi/bin/pixi config edit
        ```
        2. 写入以下内容
        ```yaml
        [mirrors]
        "https://conda.anaconda.org/conda-forge" = [
            "https://mirrors.zju.edu.cn/anaconda/cloud/conda-forge"
        ]

        "https://conda.anaconda.org/bioconda" = [
            "https://mirrors.zju.edu.cn/anaconda/cloud/bioconda"
        ]
        ```
        3. ++ctrl+x+y++ : 按`ctrl + X`，然后再按`Y`, 保存退出
        
    !!! note
        ARM (**aarch64**) 用户可使用对应架构的 Release 包，或使用下面的 Pixi 源码安装方式。
    
    !!! tip "版本升级与环境迁移"
        在新版本目录运行 `bash bin/migrate_cphasing_env /path/to/old/CPhasing`，复用旧环境缓存；新增依赖仍可能需要联网下载。完成后运行 `source bin/activate_cphasing`。

=== "Pixi 源码安装"
    从仓库安装时，激活脚本会根据 `pixi.toml` 准备依赖，并检查、下载或构建所需的原生组件。支持 `linux-64` 和 `linux-aarch64`；首次运行需要网络，必要时还会编译组件。

    ```bash
    git clone https://github.com/wangyibin/CPhasing.git
    cd CPhasing
    source bin/activate_cphasing
    cphasing --help
    cphasing-rs --version
    ```

    甲基化流程使用 `source bin/activate_cphasing methalign`。`pbmm2` 和 `pb-cpg-tools` 仅在 `linux-64` 安装；`sparse_dot_mkl` 同样仅用于 `linux-64`。

=== "Conda"
    `environment.yml` 与 `pixi.toml` 的默认 `linux-64` 环境一致；ARM64 请使用 Pixi，避免安装仅支持 x86-64 的 `sparse_dot_mkl`。此环境不包含 `methalign`、`docs` 或评估环境的可选依赖。Conda 不会运行原生组件安装器：请使用匹配架构的 Release 包提供原生程序，或使用上面的 Pixi 源码安装方式。

    从 GitHub 仓库下载 C-Phasing 代码，并使用 Anaconda 或 Miniconda 导入环境依赖：
    ```shell
    git clone https://github.com/wangyibin/CPhasing.git

    cd CPhasing
    conda env create -f environment.yml
    conda activate cphasing
    python -m pip install --no-deps --no-build-isolation .

    ```
    接着配置以下命令道环境变量 `.bash_profile`或者`.bashrc`
    ```bash title="~/.bash_profile"
    export PATH=/path/to/CPhasing/bin:$PATH
    export PYTHONPATH=/path/to/CPhasing:$PYTHONPATH
    ```
    !!! note
        在比对Hi-C数据的时候，有用户遇到找不到`GLIBCXX_3.4.29`的报错，这种情况可以在运行`cphasing`命令前，配置以下命令：
        ```bash title="run.sh"
        export LD_LIBRARY_PATH=/path/to/anaconda3/envs/cphasing/lib:$LD_LIBRARY_PATH
        ```

=== "自定义安装 (Custom)"
    如果你希望自行管理依赖，请先激活准备使用的 Python 环境，再从源码安装。项目使用 `pyproject.toml` 配置构建，版本读取自 `cphasing/__init__.py`，Python 依赖读取自 `requirements.txt`：
    ```bash
    git clone https://github.com/wangyibin/CPhasing.git
    cd CPhasing
    # Python 3.12.0 (matching pixi.toml)
    python -m pip install .
    ```

    安装会在当前 Python 环境中提供 `cphasing` 和 `cphasing-cli` 命令，无需设置 `PYTHONPATH`。开发时可使用 `python -m pip install -e .`，让源码修改直接生效。

    !!! note "依赖与外部工具"
        `pip` 安装 Python 包时不会编译或安装 `cphasing-rs`、`_chromap`、`allhic` 等外部程序。请单独准备与平台匹配的工具，并将其所在目录加入 `PATH`。`graph-tool` 等依赖需要预先通过 Conda 等方式安装；仅当 `requirements.txt` 中的所有依赖均已满足时，才使用 `python -m pip install --no-deps .`。

    如果使用源码目录 `bin/` 中附带的工具，在 `~/.bash_profile` 或 `~/.bashrc` 中添加以下配置，将示例路径替换为实际路径；附带的二进制必须与系统架构兼容：
    ```bash title="~/.bash_profile" 
    export PATH="$PATH:/path/to/CPhasing/bin"
    ```

    在加载上述路径配置后，检查命令入口：
    ```bash
    cphasing --help
    cphasing-rs --version
    ```
    `cphasing-cli` 启动时还会检查 ALLHiC，请先准备兼容的 `allhic`。

    #### 第三方依赖包
    1. 核心功能依赖：  
        - [bedtools](https://bedtools.readthedocs.io/en/latest/)  
        - [seqkit](https://bioinf.shenwei.me/seqkit/)  
        - [pigz](https://github.com/madler/pigz)  
    2. Pore-C流程依赖：   
        - [minimap2](https://github.com/lh3/minimap2)(>= v2.28, < v3)
    

## 维护者：自动构建与发布

GitHub Actions 的 **Build CPhasing Release** 会在推送 `v*` 标签时自动构建并发布。
标签必须与 `cphasing/__init__.py` 中的完整版本一致，例如 `v0.3.4.r314`。
在版本及代码已提交后执行：

```bash
git tag v0.3.4.r314
git push origin v0.3.4.r314
```

也可以在 Actions 页面手动运行该 workflow：`artifacts` 仅生成可下载的构建产物，
`draft` 创建草稿 Release，`publish` 直接发布；后两种模式需要填写匹配版本的标签。
已有标签必须指向所选提交，已有 Release 不会被覆盖。

两个原生 Linux runner 分别构建 x86-64 和 ARM64 的 `_chromap`、`libpqsio.so`，
并下载对应架构的 `cphasing-rs` GitHub Release 二进制。组件源码提交、下载地址及
SHA-256 固定在 `scripts/release-components.json`。下载或兼容性检查失败会停止打包，
不会自动编译 cphasing-rs。
inversion 扩展使用独立的 `scripts/inversion-build/pixi.toml` 构建环境，
两种架构均以 CPython 3.12 和 glibc 2.17 为目标。构建禁用浮点重排和乘加融合，
移除构建主机的 RPATH，并拒绝要求更高 glibc 的产物。随后必须在 CPhasing
实际运行环境中从待打包目录加载扩展，通过与 NumPy 的原顺序评分精确比较。
扩展缺失、不兼容或验证失败会终止 Release 构建，不会将回退视为发布成功。
扩展元数据和校验和写入 `build-info.json`，本地旧 `.so` 和构建中间文件不会混入包内。
两种架构全部通过运行检查及 SHA-256 校验后，发布以下附件：

- `CPhasing.v0.3.4.r314.linux-64.tar.gz`
- `CPhasing.v0.3.4.r314.linux-aarch64.tar.gz`
- 每个安装包对应的 `.tar.gz.sha256` 文件。

版本号随源码版本变化。安装包包含源码、上述原生组件及构建记录，不包含完整 Pixi 环境；
用户首次激活仍需要联网安装运行依赖。ALLHiC 不在当前自动构建组件范围内，使用需要它的流程时需单独准备。

## 软件具体依赖包明细列表 (Detailed Software & Library Dependencies)
??? info "软件具体依赖包明细列表 (Detailed Software & Library Dependencies) (点击展开)"
    CPhasing 会自动解析并配置好全部底层依赖。以下列出主要依赖；完整版本与平台约束以 `pixi.toml` 为准。

    ### 1. 核心生物信息学工具
    ```plaintext
    # 序列比对与三维基因组构建
    minimap2 >= 2.28, < 3
    chromap >= 0.3.2, < 0.4
    bwa-mem2 >= 2.3, < 3
    minibwa >= 0.1, < 0.4
    minigraph >= 0.21, < 0.22
    wfmash 0.17.0.*

    # 序列处理与文件操作
    samtools >= 1.20, < 1.21
    bedtools >= 2.31.1, < 3
    seqkit >= 2.9.0, < 3
    samblaster >= 0.1.26, < 0.2
    pigz >= 2.8, < 3
    crabz >= 0.10.0, < 0.11
    ```

    ### 2. Python 运行时与核心库
    ```plaintext
    # Python 运行时
    python 3.12.0.*

    # 生物信息分析相关库
    biopython >= 1.84, < 2
    pysam >= 0.22.1, < 0.23
    cooler >= 0.10.2, < 0.11
    hicmatrix >= 17.2, < 18
    pyranges >= 0.1.2, < 0.2
    ncls >= 0.0.68, < 0.0.69
    needletail >= 0.7.1, < 0.8

    # 数据处理与计算性能
    pandas >= 2.2.3, < 3
    numpy >= 1.26.4, < 2
    polars >= 1.17.1, < 1.18.0
    pyarrow >= 18.1.0, < 19
    dask >= 2024.11.2, < 2025
    joblib >= 1.4.2, < 2
    pandarallel >= 1.6.5, < 2
    scikit-learn >= 1.5.2, < 2
    sparse_dot_mkl >= 0.9.10, < 0.10  (仅限 linux-64 平台)

    # 图论与网络分析
    networkx >= 3.4.2, < 3.5
    python-igraph >= 0.11.8, < 0.12
    cdlib >= 0.4.0, < 0.5
    graph-tool >= 2.97, < 3

    # 数据可视化
    matplotlib >= 3.9.3, < 4
    seaborn >= 0.13.2, < 0.14
    plotly >= 6.2.0, < 7
    plotnine >= 0.15.3, < 0.16
    patchworklib >= 0.6.3, < 0.7
    colormaps >= 0.4.2, < 0.5
    ```

    ### 3. 特定分析流程与可选依赖
    ```plaintext
    # 甲基化比对分析流程 (methalign)
    ont-modkit >= 0.4.3, < 0.5
    bammap2 >= 0.1.7, < 0.2
    pbmm2 >= 1.16.99, < 2  (仅限 linux-64 平台)
    pb-cpg-tools >= 3.0.0, < 4  (仅限 linux-64 平台)

    # 基因组评估与共线性比对流程 (eval & eval2)
    python 3.8.*  (该评估子工具中指定的环境)
    syri >= 1.6.3, < 2
    plotsr >= 1.1.1, < 2
    nucflag == 1.0.0a2
    ```

---

## 验证安装与运行示例 (Verifying Installation)

为了验证 CPhasing 及其所需的所有外部三方软件是否正确配置，我们提供了一套预包装的轻量化示例数据集和一键式自动测试脚本。详情亦可参阅完整的 [examples/README.md](https://github.com/wangyibin/CPhasing/blob/main/examples/README.md) 说明文档。

### 第一步：下载测试数据集 (Example Dataset)
导航到 CPhasing 的 `examples`（示例代码）目录，进行下载和解压：
```bash
# 如果是用推荐的一键式 tar.gz 方式安装的：
cd CPhasing*/examples

# 如果您是通过 Git 方式拉取的代码：
cd CPhasing/examples
```

下载示例数据：
```bash
# 下载轻量玩具测试数据集
wget https://github.com/wangyibin/CPhasing/releases/download/v0.3.2/example_data.tar.gz

# 提取并解压（这会自动生成 data/ 文件夹）
tar -xzvf example_data.tar.gz
```

### 第二步：激活 CPhasing 环境
在使用测试组件之前，确保你的应用隔离环境已被正确激活：  

* **如果是 Pixi 一键激活（推荐手法）:**  
  ```bash
  source ../bin/activate_cphasing
  ```
* **如果是 Conda 环境:**  
  ```bash
  conda activate cphasing
  ```

### 第三步：一键运行示例脚本
在 `examples/` 目录下执行自动验证脚本：
```bash
bash run_example.sh
```

### 预期结果与运行耗时
脚本会将 **Pore-C pipeline** 和 **Hi-C pipeline** 流程全部运行并验证完毕：

* **Pore-C 输出文件夹:** `examples/cphasing_output_porec/`  
* **Hi-C 输出文件夹:** `examples/cphasing_output_hic/`  
* **预期总运行时间:** 在主流 8 核处理器工作站上耗时约 **5 分钟**。  

在无报错的情况下干净利落地运行完毕，代表您的 `CPhasing` 状态已被完全正确部署，即可放心用于您大型的真实基因组数据集上。
