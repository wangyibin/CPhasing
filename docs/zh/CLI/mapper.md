
`cphasing mapper` 是用来处理**Pore-C**或者**HiFi-C**数据的，它输出两个PQS目录：

1. 存储完整高阶互作信息的比对层级 Pore-C 表（`.concat.pqs`），可直接通过`cphasing pipeline -pct`输入。
2. 存储虚拟成对（VPC）互作的4DN pairs (`.pairs.pqs`)。
!!!note
    `.concat.pqs`输出是一个目录，而不是单个文件。旧的文本`.porec.gz`格式仍可作为`pipeline`输入。

!!!note

    默认情况下，`cphasing mapper` 使用 `minimap2` 作为比对软件。你可以通过 `-a` 或 `--aligner` 选项来指定不同的比对工具：
    - **`minimap2`** (默认): 标准长读长比对工具。
    - **`c3align`**: 兼容入口，内部调用 `cphasing-rs align`，无需独立安装 c3align。


## 示例

### 处理单个cell的Pore-C数据
```shell
cphasing mapper draft.contigs.fasta sample.porec.fastq.gz -t 40 
```

### 处理多个cell的Pore-C数据
#### 一个脚本完成比对
```shell
cphasing mapper draft.contigs.fasta sample1.porec.fastq.gz sample2.porec.fastq.gz -t 40 
```
or 
```shell
cphasing mapper draft.contigs.fasta sample*.porec.fastq.gz -t 40 
```
!!! note
    结果使用第一个文件的前缀作为输出前缀


#### 分别提交到集群

- 使用多个脚本提交任务到不同节点
```shell title="run_sample1.sh"
cphasing mapper draft.contigs.fasta sample1.porec.fastq.gz -t 40
```
```shell title="run_sample2.sh"
cphasing mapper draft.contigs.fasta sample2.porec.fastq.gz -t 40
```
```shell title="run_sample3.sh"
cphasing mapper draft.contigs.fasta sample3.porec.fastq.gz -t 40
```

- 合并结果
```shell
cphasing-rs concat-merge sample1.porec.concat.pqs sample2.porec.concat.pqs sample3.porec.concat.pqs -o sample.merge.concat.pqs -t 40
cphasing-rs pairs-merge sample1.porec.pairs.pqs sample2.porec.pairs.pqs sample3.porec.pairs.pqs -o sample.merge.pairs.pqs
```

原生`concat-merge`会保留PQS分片，合并后的目录可直接输入流程：

```shell
cphasing pipeline -f draft.contigs.fasta -pct sample.merge.concat.pqs -t 40 -n 8:4
```


### 处理单个cell的HiFi-C数据
```shell
cphasing mapper draft.contigs.fasta sample.porec.fastq.gz -t 40 --mm2-params "-x map-hifi"
```

### 处理多个cell的HiFi-C数据
与处理Pore-C数据的步骤一致，但需要加`--mm2-params "-x map-hifi"`参数。

## 在 pipeline 中使用 Methalign

提供参考甲基化 bedGraph，即可直接调用 `cphasing-rs align --meth-bed`：

```shell
cphasing pipeline -f contigs.fasta -pcd reads.bam -a c3align --meth-bed reference.bedgraph -t 40
```

输入必须是包含 MM/ML 标签的**原始未比对 BAM/SAM**；支持多个输入文件。
bedGraph 为四列：染色体、起点、终点、甲基化水平（0–100）。FASTQ/FASTA
不含所需标签，已有比对 BAM 也不适用于此入口。此模式自动使用原生 align，也支持 `--aligner c3align`，要求 `cphasing-rs align --help` 中有 `--meth-bed`。

也可单独运行 mapper；`--mm2-params` 在此模式下传给原生 align，可设置其甲基化参数：

```shell
cphasing mapper contigs.fasta reads.bam --meth-bed reference.bedgraph \
  --mm2-params '-x porec --meth-cpg --meth-designate-mapq 2' -t 40
```

BAM/SAM 直接交给 align，保留 MM/ML 标签，不经 BAM-to-FASTQ 转换。
结果继续生成 `.paf.gz`、`.concat.pqs` 和 `.pairs.pqs`，沿用下游质量过滤参数。
参考 bedGraph、输入或配置变化会重新比对；失败不会发布未完成的 PAF。
`cphasing mapper --force` 可强制重跑。不要额外指定 mapper 的 `--realign`；
原生 align 已包含细化步骤，可通过其 `--no-realign` 单独关闭局部 MAPQ rescue，
甲基化评分仍保留。
