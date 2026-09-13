# Methalign

To improve mapping accuracy by utilizing information from allele-specific 5mC sites, we developed a module called **`Methalign`**. This module comprises a pipeline for correcting alignments by the fifth base (5mCG). This module is designed for ultra-complex polyploids, which contain many high-similarity homologous regions and are hard to partition (unstable).

!!!info
    If you want to process Pore-C/HiFi-C data without 5mC information, please use the [:octicons-arrow-right-24:Mapper](mapper.md)

!!! note
    The input bam should contain the `MM/ML` tags

First generate a reference methylation bedGraph (**methbed**), then choose a mapping or refinement route for your input reads. Both routes below use the same `output.methyl.bg`.

## 1. Generate the reference methbed

Methbed is a four-column bedGraph containing chromosome, start, end, and methylation percentage (0–100). Coordinates are zero-based and half-open, and chromosome names and positions must match `contigs.fasta`. The examples below write `output.methyl.bg`; this is the file passed to `--meth-bed` or as the `BEDGRAPH` argument of `cphasing methalign`.

Start with `contigs.fasta` and HiFi or ONT BAM reads containing methylation calls (`MM/ML` tags). Choose one of the preparation routes below according to the available reads. These reads provide the reference methylation profile; the Pore-C/HiFi-C reads to be mapped are supplied in step 2.

Use the installed CPhasing environment with `cphasing-rs` available. Reference preparation additionally requires `samtools` and either `pbmm2` with `pb-cpg-tools`, or `bammap2` with `modkit`.

=== "HiFi reads"

    Align the HiFi reads by pbmm2

    ```shell
    pbmm2 index --preset CCS contigs.fasta index.mmi
    pbmm2 align --preset CCS index.mmi HiFi_reads.bam | samtools view - -b -o HiFi.align.bam
    samtools sort HiFi.align.bam -o HiFi.align.sorted.bam
    samtools index HiFi.align.sorted.bam
    ```

    Calculate the 5mC sites by pb-cpg-tools
    ```shell
    aligned_bam_to_cpg_scores --bam HiFi.align.sorted.bam --ref contigs.fasta --model pileup_calling_model.v1.tflite --modsites-mode reference -q 2
    awk '{print $1,$2,$3,$9}' OFS='\t' HiFi_align_sorted_bam_to_cpg_scores.combined.bed > output.methyl.bg
    ```

=== "ONT reads"
    Align the ONT reads by [bammap2](https://github.com/wangyibin/bammap2)

    ```shell
    bammap2 -x lr:hq -N 500 -t 20 --secondary=no contigs.fasta ont_reads.bam | samtools view -q 1 -@ 10 -b | samtools sort -@ 10 > ont.align.sorted.bam
    samtools index ont.align.sorted.bam
    ```

    Calculate the 5mC sites by modkit

    ```shell
    modkit pileup ont.align.sorted.bam output.methyl.bed --log-filepath pileup.log --cpg --ref contigs.fasta -t 60 --combine-strands --ignore h
    awk '{print $1,$2,$3,$11}' OFS='\t' output.methyl.bed > output.methyl.bg
    ```

Both routes produce the same four-column `output.methyl.bg` format. Use this file with the same reference FASTA in the following steps.

!!! note
    The coordinate-sorted BAM above is used to calculate reference methylation. Standalone alignment refinement below instead requires records grouped by read name.

## 2. Run Methalign

### Route A: map original unaligned reads

Use `cphasing mapper --meth-bed` or `cphasing pipeline --meth-bed` for original **unaligned BAM/SAM with MM/ML tags**. Multiple input files are supported; FASTQ/FASTA cannot preserve these tags. This route requires a native binary supporting `cphasing-rs align --meth-bed`. Mapper outputs are `.paf.gz`, `.concat.pqs`, and `.pairs.pqs`; see [Mapper](mapper.md).

**Choose one of the following options; do not run them sequentially.** The complete pipeline includes mapping, so it does not require running Mapper first.

=== "Mapper only"

    Use this option to generate alignment and contact outputs for later processing.

    ```shell
    cphasing mapper contigs.fasta reads.bam --meth-bed output.methyl.bg \
      --mm2-params '-x porec --meth-cpg --meth-designate-mapq 2' -t 20
    ```

=== "Complete pipeline"

    Use this option to start from the original reads and continue through phasing and scaffolding.

    ```shell
    cphasing pipeline -f contigs.fasta -pcd reads.bam \
      --meth-bed output.methyl.bg -t 20 -n 8:4
    ```

### Route B: refine existing candidate alignments

For **existing aligned BAM**, use `cphasing methalign`. Keep secondary candidates, AS scores, and MM/ML tags on primary records. Records for each read must be contiguous; coordinate-sorted BAM is unsuitable. If needed, run `samtools sort -n -o porec.name.bam porec.align.bam` and use that output.

If candidate alignments are not yet available, generate them while retaining secondary alignments:
```shell
bammap2 -t 40 -x lr:hq -N 500 --secondary=yes contigs.fasta porec_reads.bam > porec.align.bam
```

#### Refine and continue the pipeline

Use the reference methbed generated in step 1:
```shell
cphasing methalign --cpg -t 20 contigs.fasta output.methyl.bg porec.align.bam -o porec.align.refined.paf.gz
```
!!! note
    This step will output `porec.align.refined.paf.gz` and `porec.align.refined.concat.pqs`

Pass the resulting `porec.align.refined.concat.pqs` directory to the pipeline:
```shell
cphasing pipeline -f contigs.fasta -pct porec.align.refined.concat.pqs -t 10 -n 8:4 -hcr -p AAGCTT
```

!!! tips
    If you input a large aligned bam you can use `cphasing-rs split-bam` to split bam into several parts and run `methalign`, respectively.
    - Split bam to speed up the refine step
    ```shell
    cphasing-rs split-bam porec.align.bam -o split_outdir/output.split
    cd split_outdir
    ```

## 3. Standalone refinement options

`-o` is the exact output path ending in `.paf.gz`; the companion output is a `.concat.pqs` directory. The default is `methalign.refined.paf.gz`. Refined BAMs remain in the working directory. Multiple input BAMs must have distinct filename stems; their PAFs are merged.

| Option | Default | Meaning |
| --- | --- | --- |
| `-p / --penalty` | 2 | Both reference and read methylation mismatch penalties |
| `-rc / --ref-prob-cutoff` | 50 | Reference methylation cutoff (0–100) |
| `-c / --prob-cutoff` | 128 | Read ML cutoff (0–255) |
| `-dq / --designate-mapq` | 2 | Refine groups below this MAPQ and assign it to a unique best hit (1–60) |
| `--cpg` | off | Use CpG sites only |
| `-t / --threads` | 8 | Threads per BAM |
| `--process` | 10 | Concurrent BAM jobs |

Groups without alternatives or with missing AS scores are skipped. Tied best scores do not promote a candidate. The native backend does not support `--recalculate-all` or the old `--designate-mapq -1` value.

With `--meth-bed`, pipeline step 0 must be enabled. Do not combine it with existing `--paf`, `--porectable`, `--pairs`, or Hi-C inputs. For downstream-only resume, omit `--meth-bed` and explicitly supply the generated contact data. Methylation tuning flags in `--mm2-params` require a separate `--meth-bed` option; do not embed that option inside `--mm2-params`. Duplicate files, including symlink aliases, are rejected.

Standalone `methalign` requires at least one aligned BAM and rejects directories or original SAM inputs. Output and intermediate paths must not overwrite the reference, bedGraph, or any input BAM. A merged output must also differ from intermediate PAF paths. The native backend validates MM/ML tags and record content.
