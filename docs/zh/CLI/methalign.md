# Methalign

为了提升比对的精度，特别是高度同源区域的互作数量，我们开发了一个模块**`Methalign`**。尝试使用甲基化信息(5mCG)，对模糊的比对进行二次分配。这个模块主要针对超复杂多倍体，它们存在大量的高度同源区域，这些区域，即使使用长度长的互作数据也难以区分。普通多倍体请使用`Mapper`处理Pore-C数据[:octicons-arrow-right-24:Mapper](mapper.md)。

!!!info
    如果你不需要使用甲基化信息，请使用 [:octicons-arrow-right-24:Mapper](mapper.md)

!!! note
    输入的bam文件应该包含`MM/ML`tags

先生成参考甲基化 bedGraph（**methbed**），再根据输入 reads 选择直接比对或已有比对二次分配。下面两种入口使用同一个 `output.methyl.bg` 文件。

## 1. 生成参考 methbed

methbed 是四列 bedGraph，依次为染色体、起点、终点和甲基化百分比（0–100）。坐标采用从 0 开始的左闭右开区间，染色体名称和位置必须与 `contigs.fasta` 一致。下面将输出文件命名为 `output.methyl.bg`，它就是后续 `--meth-bed` 参数或 `cphasing methalign` 的 `BEDGRAPH` 位置参数所需的文件。

准备 `contigs.fasta` 和带甲基化信息（`MM/ML` 标签）的 HiFi 或 ONT BAM reads，根据已有数据选择下面一种生成方式。这些 reads 用于建立参考甲基化图谱；需要比对的 Pore-C/HiFi-C reads 在第 2 步输入。

在已安装的 CPhasing 环境中运行，并确保可以调用 `cphasing-rs`。生成参考甲基化信息还需要 `samtools`，以及 `pbmm2` 和 `pb-cpg-tools`（HiFi 路线），或 `bammap2` 和 `modkit`（ONT 路线）。

=== "HiFi reads"

    使用 pbmm2 比对 HiFi reads，再按基因组坐标排序并建立索引。

    ```shell
    pbmm2 index --preset CCS contigs.fasta index.mmi
    pbmm2 align --preset CCS index.mmi HiFi_reads.bam | samtools view - -b -o HiFi.align.bam
    samtools sort HiFi.align.bam -o HiFi.align.sorted.bam
    samtools index HiFi.align.sorted.bam
    ```

    使用 pb-cpg-tools 计算甲基化信息，再提取四列生成 methbed。
    ```shell
    aligned_bam_to_cpg_scores --bam HiFi.align.sorted.bam --ref contigs.fasta --model pileup_calling_model.v1.tflite --modsites-mode reference -q 2
    awk '{print $1,$2,$3,$9}' OFS='\t' HiFi_align_sorted_bam_to_cpg_scores.combined.bed > output.methyl.bg
    ```

=== "ONT reads"
    使用 [bammap2](https://github.com/wangyibin/bammap2) 比对 ONT reads，再按基因组坐标排序并建立索引。

    ```shell
    bammap2 -x lr:hq -N 500 -t 20 --secondary=no contigs.fasta ont_reads.bam | samtools view -q 1 -@ 10 -b | samtools sort -@ 10 > ont.align.sorted.bam
    samtools index ont.align.sorted.bam
    ```

    使用 modkit 计算 CpG 甲基化信息，再提取四列生成 methbed。

    ```shell
    modkit pileup ont.align.sorted.bam output.methyl.bed --log-filepath pileup.log --cpg --ref contigs.fasta -t 60 --combine-strands --ignore h
    awk '{print $1,$2,$3,$11}' OFS='\t' output.methyl.bed > output.methyl.bg
    ```

两种路线都会生成相同四列格式的 `output.methyl.bg`。后续步骤使用该文件及同一份参考 FASTA。

!!! note
    上面按基因组坐标排序的 BAM 用于计算参考甲基化信息。下面的独立二次分配流程则要求 BAM 按 read 名分组，两者用途不同。

## 2. 运行 Methalign

### 路线 A：直接比对原始未比对 reads

对于带 MM/ML 标签的**原始未比对 BAM/SAM**，使用 `cphasing mapper --meth-bed` 或 `cphasing pipeline --meth-bed`。支持多个输入文件；FASTQ/FASTA 无法保留修饰标签。此入口要求原生程序支持 `cphasing-rs align --meth-bed`。Mapper 输出 `.paf.gz`、`.concat.pqs` 和 `.pairs.pqs`，详见 [Mapper](mapper.md)。

**以下两种方式二选一，无需依次运行。** 完整 pipeline 已包含比对步骤，不需要先运行 Mapper。

=== "仅运行 Mapper"

    适用于先生成比对和互作结果，之后再进行下游分析。

    ```shell
    cphasing mapper contigs.fasta reads.bam --meth-bed output.methyl.bg \
      --mm2-params '-x porec --meth-cpg --meth-designate-mapq 2' -t 20
    ```

=== "运行完整 pipeline"

    适用于从原始 reads 开始，继续完成分型和挂载。

    ```shell
    cphasing pipeline -f contigs.fasta -pcd reads.bam \
      --meth-bed output.methyl.bg -t 20 -n 8:4
    ```

### 路线 B：对已有候选比对进行二次分配

对于**已有比对 BAM**，使用 `cphasing methalign`。需要保留次级候选比对、AS 分数和主比对上的 MM/ML 标签。同一条 read 的记录必须连续排列，不能直接使用按基因组坐标排序的 BAM。必要时先运行 `samtools sort -n -o porec.name.bam porec.align.bam`，再使用其输出。

如果尚未生成候选比对，可以使用下面的命令，并保留次级比对：
```shell
bammap2 -t 40 -x lr:hq -N 500 --secondary=yes contigs.fasta porec_reads.bam > porec.align.bam
```

#### 二次分配并继续分型组装

使用第 1 步生成的参考 methbed：
```shell
cphasing methalign --cpg -t 20 contigs.fasta output.methyl.bg porec.align.bam -o porec.align.refined.paf.gz
```
!!! note
    这步会生成 PAF 文件和 concat PQS 目录：`porec.align.refined.paf.gz`和`porec.align.refined.concat.pqs`。

将生成的 `.concat.pqs` 目录传给 `cphasing pipeline`，继续分型组装：

```shell
cphasing pipeline -f contigs.fasta -pct porec.align.refined.concat.pqs -t 10 -n 8:4 -hcr -p AAGCTT
```

!!! tips
    - 将bam文件分割成多份以加快处理速度
    ```shell
    cphasing-rs split-bam porec.align.bam -o split_outdir/output.split
    cd split_outdir
    ```


## 3. 独立二次分配参数

`-o` 指定完整输出路径，必须以 `.paf.gz` 结尾；配套输出为 `.concat.pqs` 目录。默认输出为 `methalign.refined.paf.gz`。中间 refined BAM 保留在工作目录。多个输入 BAM 的文件名主干必须不同，PAF 结果会合并。

| 参数 | 默认值 | 含义 |
| --- | --- | --- |
| `-p / --penalty` | 2 | 同时设置参考和 read 甲基化不一致的罚分 |
| `-rc / --ref-prob-cutoff` | 50 | 参考甲基化阈值（0–100） |
| `-c / --prob-cutoff` | 128 | read 的 ML 阈值（0–255） |
| `-dq / --designate-mapq` | 2 | 对低于该 MAPQ 的分组重新评分，唯一最优比对赋为该值（1–60） |
| `--cpg` | 关闭 | 仅使用 CpG 位点 |
| `-t / --threads` | 8 | 每个 BAM 的线程数 |
| `--process` | 10 | 并行处理 BAM 的任务数 |

没有候选比对或缺少 AS 分数的分组会跳过；最高分并列时不会提升候选比对。原生后端不支持 `--recalculate-all`，也不支持旧参数值 `--designate-mapq -1`。

使用 `--meth-bed` 时，pipeline 必须启用步骤 0，且不能同时传入已有的 `--paf`、`--porectable`、`--pairs` 或 Hi-C 输入。仅续跑下游步骤时，请去掉 `--meth-bed`，显式传入已生成的接触数据。`--mm2-params` 中的 `--meth-*` 调参必须配合独立的 `--meth-bed` 选项，不能将 bed 路径藏在 `--mm2-params` 中。重复文件（包括符号链接别名）会被拒绝。

独立 `methalign` 要求至少一个已有比对 BAM，不接受目录或原始 SAM。输出及中间文件不能覆盖参考、bedGraph 或任一输入 BAM；多文件合并的输出路径也不能与中间 PAF 重合。MM/ML 标签及记录内容由原生后端校验。
