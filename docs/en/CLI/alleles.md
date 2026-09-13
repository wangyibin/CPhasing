
Alleles aims to identify the allelic contig pairs by pairwise comparison.
The default backend is the parallel `cphasing-rs alleles` implementation. Use
`--backend partig` only when the legacy C backend is required.

The Rust backend applies `--trim-length` (25,000 bp by default) while reading
the FASTA and does not create a temporary `.trim.fasta`. Set `--trim-length 0`
to disable end trimming.

## Examples
### Total length of genome < 10 Gb
```shell
cphasing alleles -f draft.asm.fasta
```
### Total length of genome >= 10 Gb
```shell
cphasing alleles -f draft.asm.fasta -k 27 -w 14
```
