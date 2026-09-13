
`cphasing mapper` processes **Pore-C** or **CiFi** data and produces two PQS directories:

1. An alignment-level Pore-C table (`.concat.pqs`) that retains complete high-order contacts; use it directly with `cphasing pipeline -pct`.
2. 4DN pairs (`.pairs.pqs`) which only retain VPCs.
!!!note
    The `.concat.pqs` output is a directory, not a single file. The legacy text `.porec.gz` format remains supported as input to `pipeline`.
## Examples

### Process one cell Pore-C data
```shell
cphasing mapper draft.contigs.fasta sample.porec.fastq.gz -t 40 
```

!!!note
    By default, `cphasing mapper` uses `minimap2` as the aligner. You can specify different aligners using the `-a` or `--aligner` option:
    - **`minimap2`** (default): High-performance standard alignment tool.
    - **`c3align`**: Compatibility entry point for `cphasing-rs align`; no standalone c3align installation is needed.
  
    


### Process multiple cells Pore-C data
#### Process together 
```shell
cphasing mapper draft.contigs.fasta sample1.porec.fastq.gz sample2.porec.fastq.gz -t 40 
```
or 
```shell
cphasing mapper draft.contigs.fasta sample*.porec.fastq.gz -t 40 
```
!!! note
    It will output results using the `sample1.porec` as the prefix


#### Submit each cell to the cluster 

- use multiple scripts to run mapper for each sample
```shell title="run_sample1.sh"
cphasing mapper draft.contigs.fasta sample1.porec.fastq.gz -t 40
```
```shell title="run_sample2.sh"
cphasing mapper draft.contigs.fasta sample2.porec.fastq.gz -t 40
```
```shell title="run_sample3.sh"
cphasing mapper draft.contigs.fasta sample3.porec.fastq.gz -t 40
```

- merge results 
```shell
cphasing-rs concat-merge sample1.porec.concat.pqs sample2.porec.concat.pqs sample3.porec.concat.pqs -o sample.merge.concat.pqs -t 40
cphasing pairs-merge sample1.porec.pairs.pqs sample2.porec.pairs.pqs sample3.porec.pairs.pqs -o sample.merge.pairs.pqs
```

The native `concat-merge` operation preserves the PQS shards and can be passed to the pipeline directly:

```shell
cphasing pipeline -f draft.contigs.fasta -pct sample.merge.concat.pqs -t 40 -n 8:4
```


### Process one cell HiFi-C data
```shell
cphasing mapper draft.contigs.fasta sample.porec.fastq.gz -t 40 --mm2-params "-x map-hifi"
```
### Process multiple cells HiFi-C data
All the steps of this same with processing in the Pore-C data, with the parameter of `--mm2-params "-x map-hifi"`.

## Methalign in the pipeline

Pass a reference methylation bedGraph to use `cphasing-rs align --meth-bed` directly:

```shell
cphasing pipeline -f contigs.fasta -pcd reads.bam -a c3align --meth-bed reference.bedgraph -t 40
```

Inputs must be original **unaligned BAM/SAM with MM/ML tags**; multiple files are
supported. The bedGraph has four columns: chromosome, start, end, and methylation
level (0–100). FASTQ/FASTA and previously aligned BAM are unsuitable for this
entry point. This mode selects native align automatically and requires a build with `align --meth-bed`.
The existing `--aligner c3align` entry point now calls `cphasing-rs align` for
both ordinary mapping and methylation refinement; no standalone c3align is required.

The standalone mapper supports the same option. In this mode, `--mm2-params`
passes compatible arguments to native align, including its methylation options:

```shell
cphasing mapper contigs.fasta reads.bam --meth-bed reference.bedgraph \
  --mm2-params '-x porec --meth-cpg --meth-designate-mapq 2' -t 40
```

Reads go directly to align without BAM-to-FASTQ conversion. Outputs remain
`.paf.gz`, `.concat.pqs`, and `.pairs.pqs`, with downstream quality filtering
unchanged. Changes to the bedGraph, reads, or configuration trigger remapping;
failed runs do not publish incomplete PAF output. Use `cphasing mapper --force`
to force a rerun. Do not add the mapper's separate `--realign` pass: native align
already performs refinement. Its `--no-realign` option disables local MAPQ rescue
while retaining methylation scoring.
