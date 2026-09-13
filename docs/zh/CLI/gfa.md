# GFA 重组装

`cphasing gfa reassemble AGP GFA` 在提供 split contacts 后默认开启局部重排和首尾延伸，
同时提供 contig sizes 时默认恢复遗漏节点。没有联系数据时保留旧模式。
新增实现全部位于 `cphasing/gfa.py`，无需独立实验目录或额外工具。
默认先运行旧连接算法的兼容阶段，再对剩余 gap 做增量优化，而非用新阈值替代旧连接。
兼容阶段跳过已有无 gap 连接，且不单独翻转已有连续块的首组件。

## 联系证据引导的 refinement

对已有 reassembled AGP，可运行：

```bash
cphasing gfa reassemble groups.reassemble.agp assembly.noseq.gfa \
    --split-contacts input.split.contacts.gz \
    --restore-missing --contig-sizes assembly.contigsizes \
    --local-reorder --extend-ends \
    --max-path-hops 20 --disable-remove-redundant \
    -o groups.refined.agp
```

`assembly.contigsizes` 为输出 AGP 将使用的 FASTA 的两列 source ID/长度索引。
AGP、GFA 和索引必须对应同一份组装；有嵌合断点时，校正后的 ID 和长度也要一致。
GFA 序列可以为 `*`，但必须有正确的长度与 overlap。该命令生成 AGP、统计及 JSON
审计，不生成新序列，也不执行 reads 共识。

若希望关闭局部重排和首尾延伸，使用 `--no-local-reorder --no-extend-ends`。
使用 `--no-restore-missing` 可禁止恢复遗漏节点。没有 contig sizes 时不会自动恢复遗漏节点。

| 参数 | 含义 |
|---|---|
| `--split-contacts FILE` | 开启证据模式。三列：两个 `source_0/1` 端点标签和联系数；`_0` 为左半段、`_1` 为右半段，支持压缩文件。 |
| `--legacy-first / --no-legacy-first` | 默认开启旧连接兼容阶段，再增量优化。关闭后仅运行严格证据 refinement，适合单独评估新规则。兼容阶段最多搜索 5 跳（用户设置更小时取更小值）。 |
| `--restore-missing` | 允许输入 AGP 中缺席的 GFA 节点参与内部桥接，仅输出最终接受路径上的节点。须同时提供 contig sizes。 |
| `--contig-sizes FILE` | 校验 source 与输出 FASTA 的长度对应，避免恢复不存在或不匹配的组件。 |
| `--local-reorder / --no-local-reorder` | 有联系数据时默认启用相邻 2–3 个无 gap 块的排列和翻转，比较窗口内部及两侧边界联系；不拆已有连续块、不跨 scaffold 搬移。 |
| `--extend-ends / --no-extend-ends` | 有联系数据时默认启用一轮首尾延伸，只使用已有未挂载 singleton，要求图出口唯一。 |
| `--min-contact-count FLOAT` | 增量阶段每条拟新增连接的最小联系数，默认 5，必须为正有限数；不追溯否决旧兼容阶段连接。 |
| `--min-score-ratio FLOAT` | 改善/竞争分离阈值，默认 1.2，必须大于 1。局部排序用长度归一化评分，共享节点路径争用用最弱边联系数。 |
| `--max-path-hops INT` | 路径最大 link 数，证据模式默认 20，旧模式默认 5。 |
| `--max-path-bp INT` | 内部路径新增长度上限，默认 5 Mb。 |
| `--max-search-states INT` | 每个有向锚点对最多累计入队搜索状态，默认 10,000；耗尽上限不能判为唯一路径。 |
| `--audit FILE` | 审计 JSON，默认 `OUTPUT.audit.json`；输出到 stdout 时需显式指定。须开启证据模式。 |

## 行为与保护条件

原有冗余删除策略仍会在 refinement 前执行。对已有组装使用示例中的
`--disable-remove-redundant`，可保留现有 source 份数。审计分别记录冗余删除、
恢复节点和 overlap 裁剪。`--restore-missing` 指**输入** AGP 中没有的节点，
不会重新引入本次被冗余策略显式删除的输入组件。

增量阶段仅接受预算内唯一路径，同时检查右锚点两个方向；如果唯一候选需要改变
右锚点方向，则保留 gap，避免只改善一端而破坏另一端。可选局部重排以整个块为
单位，同时检查窗口两侧。

增量阶段所有 gap 候选先收集，再统一处理节点争用。不会按 AGP 顺序让先处理的 scaffold
抢占节点；竞争路径必须满足评分差距，同一内部 source 最多使用一次。已有多组
source 份数被保留，除非显式执行冗余删除；四倍体不表示可将所有节点复制四份。
同轮可连接共享组件的两个不同端点；同时检查合并裁剪后的保留区间，若不足以支撑
另一侧已接受的 overlap，则以 `anchor_interval_conflict` 拒绝，而非因共享整个节点拒绝。

增量阶段要求图端点在 AGP 中真实暴露、overlap 明确且合法；仅接受单段 `M` 或 `=`。
未知、复杂、有冲突或吃空组件的 overlap 会被拒绝，不会补回被裁掉的组件区间，
不会重复裁剪已有无 gap 连接，也不会把部分 singleton 当作全长使用。旧模式行为不变。

输出前核对组件份数和所有长度变化，确保它们能由删除、新增 source 及 overlap
账本解释。`OUTPUT.audit.json` 包含参数、前后统计、接受路径/重排及拒绝原因，
同时输出 `OUTPUT.stat`。输入与输出、审计、统计路径不得互相覆盖。
审计中的 `after_legacy`、`legacy_overlap_trim_bp`、`incremental_overlap_trim_bp`
分别记录兼容阶段结果及两阶段裁剪量；输出前保证增量结果 gap 数不高于兼容阶段基线。
旧兼容阶段不受新增 contacts 阈值约束，保留旧图连接/定向规则，因此不能把全部输出
连接都解释为经过严格联系证据验证。需要全程严格筛选时使用 `--no-legacy-first`。

## 结果解释

预算内唯一不等于全图唯一，图连通也不能证明多倍体相位配对正确。联系证据仍是
source 级别，不能区分同一 source 的不同拷贝。增量阶段低支持或多路径 gap 保持不闭合。
局部重排、首尾延伸是可选的候选生成策略，正式采用前仍需检查 reads、碱基 overlap
及相位一致性。

Pipeline 提供 GFA 时，会自动传入 prepare 生成的 split contacts 和当前 FASTA 的
contig sizes，默认启用上述优化并输出审计。原有冗余删除策略不变。
已完成或跳过的 step 4 不会自动重算；需要重新执行重组装才能应用新默认值。

## 性能

contacts 使用现有 Polars 依赖分块解析和候选端点对筛选，每块约 8 MiB 解压文本，
不一次性展开整个压缩联系文件。筛选后的记录仍按原文件顺序逐条累加，以保持浮点结果；
不使用可能改变累加顺序的并行分组求和。空白分隔等非标准 TSV 自动回退到兼容解析，
无关联系中的非法标签、负数和非有限数也不会被跳过。局部重排只枚举块端点并缓存
连接检查，选中后才翻转整个块。这些优化不更改路径搜索预算或接受阈值。
