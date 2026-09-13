# 同源染色体聚类 (Prepartition)

`prepartition` 命令旨在通过将 contig 比对到近缘物种的参考基因组来实现同源染色体聚类（Pre-cluster）。

当你拥有一个高质量的近缘物种参考基因组（或单倍体参考基因组）时，此步骤可以基于同源共线性为 contig 提供一个可靠的初始分组。随后，可将此该聚类结果传递给 CPhasing 流程。

## 基本用法

通过提供参考基因组和你的草图 contigs 来运行 `prepartition` 命令：

```bash
cphasing prepartition monoploid.fasta contigs.fasta -t 40 -o prepartition.clusters.txt
```

## 与 `cphasing pipeline`结合使用
生成 `prepartition.clusters.tx`t 文件后，你可以通过在主流程中指定 `-fc (first cluster)` 参数将其引入。这允许程序跳过第一轮的同源染色体聚类，直接使用基于参考基因组引导的分组来进行后续的同源染色体分组。


```bash
cphasing pipeline -f contigs.fasta \
                  -hic1 hic_R1.fastq.gz \
                  -hic2 hic_R2.fastq.gz \
                  -t 40 \
                  -n 12:4 \
                  -hcr \
                  -p GATC \
                  -fc prepartition.clusters.txt
```

## 在 pipeline 中集成单倍体参考引导

现在可以只提供一次单倍体或近缘参考基因组，由 pipeline 自动执行参考引导的
prepartition、scaffold 排序/定向以及最终染色体命名：

```bash
cphasing pipeline -f contigs.fasta \
                  -hic1 hic_R1.fastq.gz \
                  -hic2 hic_R2.fastq.gz \
                  -t 40 \
                  -n 12:4 \
                  --mono-ref monoploid.fasta
```

指定 `--mono-ref` 后，这三个功能默认全部开启，可以分别关闭：

```text
--disable-mono-prepartition
--disable-mono-guided-scaffolding
--disable-mono-rename
```

共享控制参数包括 `--mono-aligner`、`--mono-min-mapq`、
`--mono-min-identity` 和 `--mono-force`。其中 mapping quality 和 identity
阈值同时用于 prepartition 和 scaffold tour 的参考锚点；`--mono-force` 用于强制
重新生成参考比对及其派生结果。

guided scaffolding 在构建 AGP 之前为每个 cluster 生成一个组内 `.tour`，不会把
contig 移动到其他 cluster。使用 `precision` 或 `allhic` 时，这个 reference tour
通过 `--resume` 交给 ALLHiC 继续优化；使用 `fast` 时，它直接替代 HapHiC
fastsort。`cphasing` scaffolding method 目前不支持 reference tour 初始化。

pipeline 的最终结果始终包括 `4.scaffolding/groups.final.agp` 和
`4.scaffolding/groups.final.asm.fasta`。顶层目录只保留最终结果、统计、日志和
复现脚本；各阶段 AGP、rename/reverse list、manifest 及阶段 FASTA 统一保存到
`4.scaffolding/intermediate/`。这套目录结构不会影响断点续跑。

step 4 使用单一、顺序推进的 AGP 数据流，不再在末尾独立选择多个结果：

```text
intermediate/groups.scaffolding.agp
  -> intermediate/groups.corrected.agp  （启用嵌合纠正时）
  -> intermediate/groups.reassemble.agp （启用 GFA reassemble 时）
  -> intermediate/groups.dup.agp        （处理重复的 collapsed contig ID 时）
  -> intermediate/groups.unrename.agp （启用 mono-reference rename 时）
  -> groups.final.agp        （唯一的下游/公开 AGP）
```

每个启用的变换都读取前一阶段结果。plot、curation 和生成的 Hi-C 命令始终读取
`groups.final.agp`。

prepartition 生成的完整 contig-to-reference 比对固定暴露为
`3.hyperpartition/mono-reference.paf`。guided scaffolding 直接读取这个 PAF；
rename 通过 `4.scaffolding/mono_reference_workdir/ref.<aligner>.paf` 符号链接
复用它。关闭自动 prepartition 时，pipeline 只生成相同的共享比对，不会生成或
替换用户提供的 cluster table。

启用 pipeline step 5 且存在 mono-reference PAF 时，CPhasing 还会把 contig
比对通过 `groups.final.agp` 投影到最终 scaffold 坐标，并输出：

```text
5.plot/mono-reference.dotplot.png
5.plot/mono-reference.dotplot.pdf
5.plot/plot.cmd.sh
```

可执行的 `plot.cmd.sh` 同时包含 Hi-C heatmap 和 reference dotplot 的绘制命令。

横轴为最终 scaffold assembly，纵轴为 monoploid reference。横轴每条同源染色体
只标一次，例如只显示 `Chr1`，不分别显示 `Chr1g1`、`Chr1g2` 和 `Chr1g3`；浅色
边界仍会区分各 haplotype scaffold。蓝线表示在最终 AGP 中相对参考为正向，红线
表示反向。因此图中反映的是 corrected、reassemble、
duplicated component、最终 scaffold 方向和染色体命名叠加后的结果，而不是原始
contig 布局。画布和主绘图区强制为正方形，并保留上下左右四条轴边框；紧凑画布会在
2.4--3.6 英寸之间随染色体数量和标签长度调整，字体、标签旋转、线宽和透明度也会
相应自适应。PDF 保留可编辑文字，PNG 以 600 dpi 导出。也可以独立重新生成：

```bash
cphasing dotplot 3.hyperpartition/mono-reference.paf \
    4.scaffolding/groups.final.agp \
    -o mono-reference.dotplot.png \
    -o mono-reference.dotplot.pdf
```

如果染色体命名规则不同，可以用 `--hap-pattern` 指定正则表达式，其中第一个捕获组
作为横轴显示的同源染色体名称。
默认绘制全部通过 `--min-mapq` 和 `--min-identity` 的比对；只有明确需要限制超大
PAF 时才设置 `--max-alignments`。
dotplot 不绘制未挂载 contig：如果一个 AGP object 仅包含一条 sequence record，
并且 object 名称等于 component ID，则判定为未挂载。排除数量会记录在 dotplot
统计和日志中。

启用 `--mono-ref` 时，生成的 `6.curation/curation.JBAT.cmd.sh` 会保留参考引导得到的
染色体顺序，不再写入基于 contact map 的 `sort-chromosomes --rename` 阶段，而是
直接使用 `4.scaffolding/groups.final.agp`。未指定 `--mono-ref` 的 pipeline 仍保留
原有的可选 chromosome sorting 逻辑。

自动 mono-reference prepartition 与 `--first-cluster` 冲突。如果希望使用已有
cluster table，同时继续启用参考引导的 scaffolding 和 rename，需要显式关闭自动
prepartition：

```bash
cphasing pipeline ... \
    --mono-ref monoploid.fasta \
    --disable-mono-prepartition \
    --first-cluster prepartition.clusters.txt
```
