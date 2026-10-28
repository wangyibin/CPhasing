Collapsed rescue 现在默认在写出最终分组前，联合归并候选块并处理拷贝归属竞争。
`cphasing pipeline` 调用 rescue 时使用同一逻辑，不需要额外开启参数。
这不改变 pipeline 原有的 rescue 启动条件：没有启用 collapsed rescue、也没有通过
GFA 或显式 collapsed contig 清单进入该阶段的流程，不会因此自动开始 rescue。

上游第二轮分组已恢复原来的按目标组数选择分辨率和归并的方式，撤回新增的
“因原 contig 等位冲突拒绝分辨率”和“所有归并有冲突就停止”的硬限制。
原有组间等位重叠评分继续使用；必要时仍按原归并顺序达到指定目标，最终冲突
报告用于复核，不再因这些新增限制保留 5–7 组。已有成员丢失检查和状态恢复修正保留。
这恢复的是目标组数策略，不保证所有等位冲突消失。resume 会重新计算分组及其
下游步骤，并备份旧输出；独立试验的 4 组文件不会自动替换 pipeline 输入。

pipeline 的第二轮目标组数与高 CN 过滤分别传递：

| pipeline 参数 | rescue 的 CN 过滤上限 | joint rescue 每个染色体家族的组数上限 |
|---|---:|---|
| `-n 10:4` | 4 | 4 |
| `-n 10:12` | 12 | 12 |
| `-n 12:0` | 4 | 不限制，自动确定 |

正整数第二轮目标同时传给 rescue 的 `-n/--ploidy` 和
`--joint-rescue-max-groups`。第二轮目标为 0 时，分别传 4 和 0：CN 超过 4 的
contig 不进入复制补救，允许补救的 contig 仍按自身 CN 与互作证据生成拷贝提案。
这不把 CN 较高的 contig 截成 4 份，也不把所有 contig 复制为 4 份。
单值 `-n` 或未指定目标时，保留原有 rescue CN 上限 2，本次不调整这一分支。

组数上限计算每个家族已有组加新增组的总数。达到上限时，候选块保留在原提案位置，
`group_decisions.tsv` 和 `copy_ledger.tsv` 记录 `retained_group_limit`，不删除拷贝。
尚有名额时，按原有固定候选顺序创建符合条件的新组；原组数量已经超过上限则明确
报错，要求重新分组或设置上限为 0。该约束只控制新增组数，没有重新推断候选块应
回填到哪个已有骨架；达到上限后保留提案并不代表已解决错误归属。

独立 rescue 的 `-n/--ploidy` 仍只控制 CN，组数上限需另外指定：
`--joint-rescue-max-groups 4` 表示每个家族最多 4 组；默认 0 保留原自动模式。
开启组数上限需要同时启用 joint rescue；pipeline 在 `--no-joint-rescue` 时
只传 CN 上限，不传 joint 组数选项。两种模式的公共 clique expansion 和接触过滤不变。

在原有 pipeline 命令后加 `--no-joint-rescue`，可使用原先的 rescue 分配方法。
独立 rescue 命令也提供同样的开关：

```bash
# 默认：生成拷贝提案 → 联合归并和竞争 → 最终 clusters
cphasing collapse rescue input.concat.pqs assembly.contigsizes \
    output.clusters.txt contigs.collapsed.contig.list --porec -n 4 \
    --alleletable assembly.allele.table

# Hi-C pairs PQS 同样默认启用
cphasing collapse rescue input.pairs.pqs assembly.contigsizes \
    output.clusters.txt contigs.collapsed.contig.list --pairs -n 4 \
    --alleletable assembly.allele.table

# 显式关闭联合归并
cphasing collapse rescue input.concat.pqs assembly.contigsizes \
    output.clusters.txt contigs.collapsed.contig.list --porec -n 4 \
    --alleletable assembly.allele.table --no-joint-rescue
```

`--joint-rescue` 可以显式开启，但默认已启用。`--joint-rescue-evidence PATH`
是可选的证据缓存目录；不提供时，从当前输入自动构建
`collapsed.rescue.joint/evidence/`。缓存包含固定拆分的两份接触矩阵及
来源清单。复用前核对源 PQS 元数据、shard 身份/大小/修改时间、缓存 SHA256 和源 contig
集合；输入不匹配时明确报错，不会继续使用旧证据。禁止将缓存参数与关闭参数同时使用。

无缓存且普通 rescue 使用 q1 时，超图与 joint 联系矩阵共用一次 PQS 分片读取，
由 `--threads` 控制分片并行。每份原始分片分别进入两套原有过滤逻辑；普通超图的
端部窗口、MAPQ、contig 次数与 joint 的全长分子过滤、1/(d−1) 权重均保持不变。
joint 矩阵按源分片顺序累加，避免线程完成次序改变累加顺序。若已有某一种缓存，
只构建缺少的一种；两者都有有效缓存时不读取 Parquet 数据记录。
`-q 0` 等使普通超图选择 q0 的设置仍各自读取 q0 与 q1，两套不同输入各读一次，
以保留原始过滤规则；不会使用 q1 代替 q0，也不会从 q0 推断 q1 证据。

重叠检查沿用按 read 坐标排序后的“此前所有片段最大终点”规则，超过 10 bp
才排除整条 read。非空、无缺失值的非负整数终点使用 NumPy 数组扫描：将连续
read 的编号放入整数高位、终点放入低位，执行一次前缀最大值后恢复原终点，
并将每条 read 的首项置空。编码前检查 uint64 容量，不使用浮点数；有缺失值、
负终点、非整数类型或超出编码容量时沿用原 Polars 窗口。仅替换窗口计算，
排序、过滤阈值、整条 read 排除和接触权重保持不变。

joint 过滤后的分子复用 `process_pore_c_table` 聚合 read–contig 记录，构建二值
incidence matrix，再调用公共 `HyperGraph.clique_expansion_init` 完成投影。
每个 read–contig 组合取 1，原始 read ID 决定固定拆分；单 contig 分子仍计入
exposure，但不产生 contig 间接触。公共 clique expansion 保持原样：joint 按不同
contig 数 d 分批，使用 `use_high_order=False` 计算整数共现次数，再在 joint 内
以 float64 除以 d−1 并累加。每批最多 2²⁴ 个分子，确保公共 float32 内核的整数
计数精确。joint 不裁剪小权重，不应用普通超图的端部窗口或等位边权重，只保存
严格上三角，因此保留 1/(d−1) 规则。

joint 内对 CSR 投影结果直接保留列索引大于行索引的元素，并按保留数重建行指针，
沿用 CSR 的排序和重复项合并以获得与原 `triu(..., k=1, format="csr")` 一致的输出。
保留显式零，不修改输入矩阵；非 CSR 输入仍使用原提取方法。后续 float64 转换、
除以 d−1、不同 degree/批次/分片的累加顺序保持原样，公共 clique expansion 不变。

需要定位 rescue 建图耗时时，可临时设置 `CPHASING_RESCUE_TIMING=1` 后执行原命令。
在需要重建 joint 证据时，会额外写出 `collapsed.rescue.joint/rescue_timing.json`，
并在日志中输出读取、过滤、去重、read 坐标排序、重叠检查、read–contig 聚合、
clique expansion、矩阵加权归并，以及普通 rescue 建图的计时。默认不开启。
重叠检查分为 `overlap_window`（read 内前缀最大终点及位移）、`overlap_find_bad`
（找出重叠超限的 read）和 `overlap_exclude`（排除整条 read）。
原 `projection_weight_reduce` 拆为四项：`projection_upper_triangle`
（严格上三角提取，含 CSR 构建）、`projection_cast_float64`（类型转换）、
`projection_weight`（原位除以 d−1）和 `projection_accumulate`（稀疏矩阵累加）。
四项按原计算顺序分别计时，没有嵌套的父计时项；其累计耗时之和可用于查看
原加权归并阶段的耗时，避免父子项重复计数。
报告记录各调用的墙钟区间及线程 ID：`elapsed_sum_seconds` 是累计调用耗时，
包含等待，不是 CPU 时间；并行线程间重叠，不能相加作为流程墙钟时间。
`active_wall_seconds` 是同一阶段时间区间的并集，不同阶段仍会重叠。
`sections.hypergraph_wall_seconds` 是整段共享建图的实际墙钟耗时。
clique 计时包含传入该次调用的列切片；原公共 clique 函数保持原样。
计时报告独立于证据缓存，不改变缓存校验、分子过滤、权重或分组结果。

当前联合模式支持 Hi-C pairs PQS 和带完整分子信息的原始 concat/porec PQS：

- Hi-C 使用 `--pairs` 输入；每行是一条接触，不要求完整分子标记、read 坐标或全局 read ID。
  兼容旧版 `read_id`、字符串 `read_idx` 以及省略 read ID 的 pairs PQS。
- Pore-C 使用 `--porec` 输入，元数据声明 `complete_groups=True`、`read_idx_scope='global'`。
  需要 `read_idx`、`chrom`、`start`、`end`、`read_start`、`read_end`、
  `mapping_quality`、`filter_reason` 列。两类输入的 contig 长度均须与 PQS 一致。
- 分组名需要包含家族及拷贝编号，例如 `Chr01g1`、`Chr01g2`。
- 文本 pairs/Pore-C 需先转换为 PQS；直接 `.hg` 和 shard 局部 read ID 的 Pore-C
  尚不支持联合证据构建，可用 `--no-joint-rescue` 保持原有流程。
- 建议提供 allele2 表。缺少该表时会记录警告，同源重复拷贝仍禁止同组，但无法使用强等位冲突约束。

Pore-C 接触证据采用经过 POJ 独立试验的固定方法：MAPQ 至少 1 且小于 255、通过过滤的
比对；先去除重复比对，仅保留 2–50 个比对片段的完整分子，并拒绝 read 坐标重叠超过
10 bp 的分子。同一分子上的每个源 contig 只计一次；含 d 个不同 contig 的分子对每条
contig 对贡献 1/(d−1)。使用原始序列的接触，不把复制后的 `_d2` 等实例视为独立观测。
这份全长 q1 证据独立于原提案器使用的图窗口和 MAPQ 参数。

Hi-C 使用 q1 中 MAPQ 至少 1 且小于 255 的接触，不做 Pore-C 分子长度或 read
重叠过滤。每行作为一个双端观测，同一 contig 只累计一次 exposure，跨 contig
接触权重为 1（d=2 时的 1/(d−1)）；自接触不生成对角边。不同记录即使坐标相同也
保留输入计数，去 PCR 重复仍由上游负责。复用原 pairs 加载器和公共 clique expansion，
共享读取发生在两套过滤之前，普通 rescue 仍执行原端部窗口及 MAPQ 过滤。
若 PQS 声明没有 MAPQ，则使用 q0 全部接触，不虚构质量分数或要求非空 q1。
Hi-C 按数字排序的分片及分片内原始行号形成全局序号，在过滤之前固定 80/20
拆分，兼容缺失或局部 read ID；同一输入不受线程数影响。拆分依赖源分片布局，
缓存严格核对来源，并用独立的 pairs recipe 标记，不能与 Pore-C 缓存混用。

在写出 `collapsed.rescue.clusters.txt` 和复制名称清单前，联合算法完成以下操作：

1. 固定 rescue 前已有成员以及原提案的每个源拷贝数。
2. 发现稳定接触核心；同一染色体家族内共同优化块间同组关系。
3. 为同源候选分摊接触证据；同一源的不同拷贝和强等位对禁止同组。
4. 同组关系必须满足传递约束，负分惩罚缺少支持的归并；不预设新增组数。
5. 在联合分区确定之后生成新组编号。小块、达到组数上限及未解决的候选保留原位置，不丢弃。
6. 对兼容块对翻转归属决定并重新求解，保存替代分区和评分差值。

本次移植保留 POJ `joint_run_v2` 的参数，包括单块至少 2 Mb/3 个 contig、最终新组
至少 10 Mb/3 个 contig。原有小组不重新分配，低于单块阈值的片段不会先加入联合优化；
这些已知限制没有在接口集成时改变。每个家族最多处理 60 个候选块，每次精确求解限时
30 秒；达到资源限制或未求得最优解时会终止并保留原提案，不能把未完成求解当作成功。

在 rescue 工作目录下新增 `collapsed.rescue.joint/` 审计目录，pipeline 中对应
`3.hyperpartition/collapsed.rescue.joint/`：

| 文件 | 内容 |
|---|---|
| `original.clusters.txt` | rescue 前已有组 |
| `proposals.clusters.txt` | 联合归并前的完整拷贝提案 |
| `final.clusters.txt` | 联合归并后的分组 |
| `copy_ledger.tsv` | 每个 `contig@原目标组` 实例的新去向及原因 |
| `block_decisions.tsv`、`group_decisions.tsv` | 候选筛选及最终成组决策 |
| `pair_scores.tsv`、`background_pairs.tsv` | 块间评分与背景接触 |
| `copy_competition.tsv` | 替代分区及归属歧义 |
| `solver_objectives.tsv`、`summary.json` | 求解状态、组数、拷贝守恒统计 |
| `evidence_source.json`、`evidence/` | 证据来源及自动构建的缓存 |

pipeline 的 resume 记录包含联合开关、`-n`、组数约束版本和显式缓存来源。
从旧的无上限实现升级、切换 `-n` 或联合开关、修改显式缓存会使
分组及其下游依赖失效，避免沿用另一种 rescue 结果。

POJ 集成对照使用保存的原始 rescue 提案与经校验的接触缓存。生产模块输出与
`joint_run_v2` 的最终 cluster 文件逐字节相同，所有实例去向相同：113 个原组、
8 个新候选组，共 8356 个实例；795 个实例、332,976,520 bp 转入新组。
此对照没有重新执行完整上游提案生成、scaffolding 或绘图；相同输入提案的对照不能
保证不同上游参数、输入或软件版本都会生成完全相同的热图。

两份分子拆分都用于发现和优化，因此不是独立生物学验证。生成的新组仍是候选，
不能直接解释为已确认的完整染色体或单倍型。rescue 内的拷贝账本守恒也不代表后续
GFA 整理必然保留每个预定放置；本次集成没有修改下游 GFA 过滤、无序片段保留或
FASTA 输出行为。独立试验中的无序 AGP 保留审计仍是单独的验证步骤。
