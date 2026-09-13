
Alleles 通过序列间的两两比较识别等位 contig。默认使用并行的
`cphasing-rs alleles` 后端；仅在需要旧 C 实现时使用
`--backend partig`。

Rust 后端会在读取 FASTA 时直接执行 `--trim-length`（默认 25,000 bp），
不会生成 `.trim.fasta` 临时文件。使用 `--trim-length 0` 可关闭末端裁剪。

## Examples
### Total length of genome < 10 Gb
```shell
cphasing alleles -f draft.asm.fasta
```
### Total length of genome >= 10 Gb
```shell
cphasing alleles -f draft.asm.fasta -k 27 -w 14
```
