
# Methalign
> Methalign aims to leverage the fifth base (5mC) to rescue ambiguous or false mapping alignments. 

|         |                                                       |
| ------- | -------------------------------------------------------------------------|
| Main author | Xiaofei Zeng ([zengxiaofei](https://github.com/zengxiaofei))             |
| Co-authors  | Yibin Wang ([wangyibin](http://github.com/wangyibin))                |
|             | Xingtan Zhang ([tangerzhang](https://github.com/tangerzhang/))       |



Methalign supports direct mapping from original unaligned BAM/SAM (`cphasing mapper --meth-bed`, `cphasing pipeline --meth-bed`) and refinement of existing query-name-grouped candidate alignments (`cphasing methalign`). Both routes require MM/ML tags and a matching reference methylation bedGraph.

Methalign 支持原始未比对 BAM/SAM 的甲基化辅助比对，以及已有按 read 名分组的候选比对的二次分配。两种入口均需要 MM/ML 标签和匹配参考基因组的甲基化 bedGraph。

- [English documentation](../../docs/en/CLI/methalign.md)
- [中文文档](../../docs/zh/CLI/methalign.md)
