# LongGF

Container and Nextflow process ([main.nf](main.nf)) to detect gene fusions in long-read RNA-seq with
[LongGF](https://github.com/WGLab/LongGF) (version 0.1.2 with its later corrections, GPL-3.0), from a BAM sorted by name.

> Liu Q, Hu Y, Stucky A, Fang L, Zhong JF, Wang K. (2020). LongGF: computational algorithm and software tool for fast and
> accurate detection of gene fusions by long-read transcriptome sequencing. BMC Genomics, 21, 793.
> https://doi.org/10.1186/s12864-020-07207-4

## Container

``` bash
docker build -t longgf:latest -f docker/Dockerfile .
```

LongGF and the script of this repository. Every push publishes the image as
`ghcr.io/msagniez/modules-containers/longgf:latest`.

## Nextflow process

| Input | Description |
|-------|-------------|
| `[ meta, bam, gtf ]` | Alignments **sorted by name** (`samtools sort -n`), and annotation of the same genome (`.gtf` or `.gtf.gz`, with `gene_type` or `gene_biotype`) |

| Output | Description |
|--------|-------------|
| `log` | `<prefix>_LongGF.log`, as written by LongGF. `grep SumGF` gives the list of the fusions, with 0-based positions |
| `oriented` | `<prefix>_longgf_oriented.tsv`: same fusions with 1-based positions and the 5' gene first |
| `versions` | `versions.yml` |

The command is `LongGF <bam> <gtf> 100 30 100`: minimum overlap with a gene, bin size and minimum length of the alignments.
Set `ext.args` to use other values, e.g. `ext.args = '100 30 100 0 0 1'` to get the fusions with only one supporting read
(2 by default).

## Script

[longgf_tools.py](scripts/longgf_tools.py) has two commands:

- `gtf`: annotation as LongGF needs it, not compressed and with a line for each gene. LongGF ignores the genes without type,
  without a warning: it is an error if none has it.
- `orient`: finds the 5' and the 3' gene from the side of the breakpoints covered by the supporting reads and the strand of the
  genes, and the exon boundary nearest to each breakpoint (within 20 bases by default). `oriented` is `no` if the genes are not
  joined in the same direction.
