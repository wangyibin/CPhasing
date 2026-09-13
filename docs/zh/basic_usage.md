
# 流程化的命令
## pipeline命令
以下案例中的参数`-n 8:4`表示组装一个染色体基数为**8**的四倍体（**4**），指定程序第一次分组输出8组，第二次再每一组里面输出4组，最终输出32条染色体。我们也支持自动分组，只需设置`-n 0:0`, 这表示两轮自动分组。也可以设置为第一分成8组第二次自动分组（`-n 8:0`）或者第一次自动分组第二次分4组（`-n 0:8`)
!!! note
    CPhasing也支持单套基因组的挂载，只需设置一个分组数，例如`-n 8`，染色体数为8，期望程序将contig分成8条染色体。`pipeline`会自动跳过`1.allele`这步，并且只执行一次contig分组.

!!! note
    如果用户输入的基因组为异源多倍体，亚基因组的相似性较低，可能无法实现理想的第一次分组，用户应该设置不同的`-n`参数，例如异源四倍体(2n=4x=32)，组装两套亚基因组的话，应该把它当成无需分型的二倍体组装，设置`-n 16`, 需要对两套亚基因组分别分型的话可以设置`-n 16:2`。  
    如果为异源六倍体(AAABBB, 2n=6x=48), 可以设置`-n 16:3`，另一种类型的异源六倍体（AABBCC，2n=6x=48），则设置`-n 24:2`。

!!! tip
    如果是hifiasm组装的contig，组装分型的基因组选择输入`p_utg.fasta`, 或者用户可以尝试合并hifiasm (hic)输出的多个hap*.p_ctg.fasta。


### 输入 **Pore-C 测序reads**:
```bash
cphasing pipeline -f draft.asm.fasta -pcd sample.fastq.gz -t 10 -n 8:4
```

### 输入多组 **Pore-C data**: 
每个数据指定一次`-pcd`参数
```bash
cphasing pipeline -f draft.asm.fasta -pcd sample1.fastq.gz -pcd sample2.fastq.gz -t 10 -n 8:4
```  
    
!!! note
    如果需要将不同 cell 的数据分别投递到多个节点，可以对每个 cell 运行一次`cphasing mapper`。该命令会生成`*.concat.pqs`比对目录；使用`cphasing-rs concat-merge sample1.concat.pqs sample2.concat.pqs -o sample.merge.concat.pqs -t 10`原生合并后，再通过`-pct`参数输入。详细文档[:octicons-arrow-right-24:Mapper](CLI/mapper.md)
   
### 输入 **Pore-C 比对表或`concat.pqs`目录**:

`-pct`同时支持旧的文本 Pore-C 表（`.porec.gz`）和`cphasing mapper`生成的比对层级`*.concat.pqs`（或`*.porec.pqs`）目录。

=== "`concat.pqs`"
    ```bash
    cphasing pipeline -f draft.asm.fasta -pct sample.concat.pqs -t 10 -n 8:4
    ```
=== "`.porec.gz`"
    ```bash
    cphasing pipeline -f draft.asm.fasta -pct sample.porec.gz -t 10 -n 8:4
    ```


### 输入**CiFi**数据
仅需比对的时候更改为`pipeline`或者`mapper`的`--mm2-params "-x cifi" `参数. 剩下步骤和生成的文件都与Pore-C数据一致。
```bash
cphasing pipeline -f draft.asm.fasta -pcd hific.fastq.gz --mm2-params "-x cifi" -t 10 -n 8:4
```
!!! note 
    CiFi的比对结果与Pore-C使用相同的流程。`cphasing mapper`会生成`*.concat.pqs`目录，可直接通过`-pct`输入，也可使用`cphasing-rs concat-merge`、`cphasing-rs concat-intersect`等命令处理。

### 输入**Hi-C/Omni-C data**数据
```bash
cphasing pipeline -f draft.asm.fasta -hic1 Lib_R1.fastq.gz -hic2 Lib_R2.fastq.gz -t 10 -n 8:4
```
!!! note
    - **1** | 指定多组数据可以设置多个`-hic1`和`-hic2`参数 (例如，`-hic1 sample1_R1.fastq.gz -hic1 sample2_R1.fastq.gz -hic2 sample1_R2.fastq.gz -hic2 sample2_R2.fastq.gz`)  
    - **2** | 如果基因组的大小大于8Gb，需要提高比对的`k` 和`w`的大小，避免`chromap`报错，例如 `-hic-mapper-k 27 -hic-mapper-w 14`.  
    - **3** | 你可以通过 `-hic-aligner` 选项切换 Hi-C 比对工具。当前支持的工具包括：  
        - **`_chromap`** (默认): C-Phasing 内置的修改版 Chromap。  
        - **`chromap`**: 官方原版 Chromap。  
        - **`bwa-mem2`**: 高性能的 BWA-MEM。  
        - **`minibwa`**: 更轻量、更快速的类 BWA 比对工具。  
        
        指定使用 `minibwa` 运行示例如下：
        ```bash
        cphasing pipeline -f draft.asm.fasta -hic1 Lib_R1.fastq.gz -hic2 Lib_R2.fastq.gz -hic-aligner minibwa -t 10 -n 8:4
        ```

### 输入4DN pairs (`.pairs.gz` or `.pairs.pqs`)文件

=== "`pairs.pqs`"
    ```bash
    cphasing pipeline -f draft.asm.fasta -prs sample.pairs.pqs -t 10 -n 8:4
    ```
=== "`pairs.gz`"
    ```bash
    cphasing pipeline -f draft.asm.fasta -prs sample.pairs.gz -t 10 -n 8:4
    ```

## 单倍体参考引导流程（`--mono-ref`）

在常规 pipeline 中通过 `--mono-ref` 提供单倍体或近缘物种的参考 FASTA，即可启用参考引导：

```bash
cphasing pipeline -f draft.asm.fasta -pct sample.concat.pqs \
    -t 10 -n 8:4 --mono-ref monoploid.fasta
```

指定该参数后，默认同时启用三个阶段：参考引导的 prepartition、每个 cluster 内的
scaffold 排序与定向，以及最终染色体命名。它不会在 cluster 之间移动 contig。运行
step 5 时，流程还会输出参考 dotplot：`5.plot/mono-reference.dotplot.png` 和 `.pdf`。

可通过 `--disable-mono-prepartition`、`--disable-mono-guided-scaffolding` 或
`--disable-mono-rename` 分别关闭各阶段。`--mono-aligner` 可选择 `minigraph`（默认）、
`minimap2` 或 `wfmash`；`--mono-min-mapq`、`--mono-min-identity` 和 `--mono-force`
用于控制参考比对及其缓存。`--first-cluster` 不能与自动 mono-reference prepartition
同时使用；如需保留已有 cluster table，请同时设置 `--disable-mono-prepartition`。

生成文件、可复用比对、不同 scaffolding 方法的兼容性和完整示例请参见
[:octicons-arrow-right-24:参考引导 pipeline 命令说明](CLI/prepartition.md)。

### 跳过一些步骤
```bash
## skip steps 1.alleles and 2.prepare steps 
cphasing pipeline -f draft.asm.fasta -pct sample.porec.gz -t 10 -n 8:4 -ss 1,2
```
### 只跑某一步
```bash
## run 3.hyperpartition 
cphasing pipeline -f draft.asm.fasta -pct sample.porec.gz -t 10 -n 8:4 -s 3
```
!!! tips
    `-s 3,4` to run step 3 and 4.

### 提升组装质量
大部分情况下，设置`-hcr`参数会使得组装质量更高，虽然这会让运行速度变慢，但是该参数的设置可以有效去除一些在全基因组频繁互作的区域对分型的影响。同时由于酶切位点分布的偏好性，建议指定`-p AAGCTT` 进行标准化。如果是Omni-C数据则不需要设置`-p`参数。
```bash
cphasing pipeline -f draft.asm.fasta -pct sample.porec.gz -t 10 -n 8:4 -hcr -p AAGCTT 
```  

### 塌缩补救 (Collapsed rescue)
- 从 Pore-C PAF 文件中识别塌缩的 unitig（包含 singletons）：
```bash
cphasing pipeline -f draft.asm.fasta -paf sample.paf.gz -t 10 -n 8:4 -hcr -p AAGCTT --collapsed-rescue 
```
- 或者从包含 unitig 对应 read 深度的 hifiasm GFA 文件中识别：
```bash
cphasing pipeline -f draft.asm.fasta -paf  sample.paf.gz -t 10 -n 8:4 -hcr -p AAGCTT --collapsed-rescue --gfa draft.asm.p_utg.noseq.gfa 
```
- 或者提供一个`collapsed.contigs.list` [:octicons-arrow-right-24:Collapse](CLI/collapse.md)
```bash
cphasing pipeline -f draft.asm.fasta -paf  sample.paf.gz -t 10 -n 8:4 -hcr -p AAGCTT --collapsed-contigs collapsed.contigs.list
```

- 另一种方式是直接提供自定义的塌缩 unitig 表格（格式为 contig\tcoverage\tcopynumber，详情请参考 [:octicons-arrow-right-24:collapse](CLI/collapse.md)）：
```bash
cphasing pipeline -f draft.asm.fasta -paf sample.paf.gz -t 10 -hcr -p AAGCTT --collapsed-contigs collapsed.contigs.table
```

## 人工调整基因组组装（Curation） {#curation}

相较于 Juicebox，C-Studio 支持检查和手动调整塌缩 contig，因此推荐优先使用 C-Studio 进行人工调整；Juicebox 继续作为兼容的备选流程提供支持。

### C-Studio（推荐）

流程第 6 步会生成用于 [C-Studio](https://github.com/wangyibin/C-Studio) 导入的脚本：

```bash
cd 6.curation
bash curation.c-studio.cmd.sh
```

脚本会创建 `c-studio_import` 目录，其中包含 `input.mcool` 和自动选择的 `input.agp`；如果相应文件存在，还会加入 `coverage.bg`、`input.gfa` 和 `ref.align.paf`。在 C-Studio 中直接导入该目录即可。单独生成参考比对、接触矩阵或深度文件的命令见 `c-studio_import/README.md`。

从远程服务器下载时，建议在打包时展开软链接：

```bash
tar -chzf c-studio_import.tar.gz c-studio_import
```

### Juicebox（备选）

运行 pipeline 自动生成的脚本即可创建 Juicebox 所需文件：

```bash
cd 6.curation
bash curation.JBAT.cmd.sh
```

!!! note
    无论是否启用嵌合纠错，公开供下游使用的 AGP 均为
    `4.scaffolding/groups.final.agp`。该脚本会选择最终 AGP 及与其匹配的 contacts；
    请勿改用中间文件 `groups.corrected.agp`，也无需手动运行 `pairs-break`。
    

- 调整完后生成agp和fasta文件
```shell
## convert assembly to agp
cphasing utils assembly2agp groups.review.assembly -n 8:4 
## or haploid or a homologous group
cphasing utils assembly2agp groups.review.assembly -n 8
## extract contigs from agp 
cphasing agp2fasta groups.review.agp draft.asm.fasta --contigs > contigs.fasta
## extract chromosome-level fasta from agp
cphasing agp2fasta groups.review.agp draft.asm.fasta > groups.review.asm.fasta
```


## 根据参考基因组重新命名和调整整条染色体的方向
我们内置了`cphasing rename`命令，该命令可以根据一套单倍型或者近缘物种的染色体水平基因组去调整多倍体分型组装的染色体编号和整条染色体的方向方向，可以查看详细的文档[:octicons-arrow-right-24:Rename](CLI/rename.md)
```bash
cphasing rename -r mono.fasta -f draft.asm.fasta -a groups.review.agp -t 20
```
!!! note 
    为了减少时间消耗，我们只对每套同源染色体组内的第一条进行比对，然后根据此比对结果，对整个同源组进行重命名和调整方向。这是因为我们在`scaffolding`步骤的时候已经把同源染色体的方向调整为一致了。如果你需要对所有同源组内的染色体进行比对，可以设置`--unphased`参数实现。

## 绘制热图
查看详细文档[:octicons-arrow-right-24:Plot](CLI/plot.md)
