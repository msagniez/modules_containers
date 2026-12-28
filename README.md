# FusionSeeker

Container and Nextflow process ([main.nf](main.nf)) to detect gene fusions in long-read RNA-seq with
[FusionSeeker](https://github.com/Maggi-Chen/FusionSeeker) (version 1.0.1), from a sorted BAM.

> Chen Y, et al. (2023). Gene Fusion Detection and Characterization in Long-Read Cancer Transcriptome Sequencing Data with
> FusionSeeker. Cancer Research, 83(1), 28-33. https://doi.org/10.1158/0008-5472.CAN-22-1628

## Container

``` bash
docker build -t fusionseeker:latest -f docker/Dockerfile .
```

FusionSeeker, minimap2, samtools, bsalign and the script of this repository. Every push publishes the image as
`ghcr.io/msagniez/modules-containers/fusionseeker:latest`.

## Nextflow process

| Input | Description |
|-------|-------------|
| `[ meta, bam, bai, fasta, gtf ]` | Alignments sorted by position (minimap2, with the `NM` and `SA` tags), genome they are aligned to, and annotation of this genome (`.gtf` or `.gtf.gz`, with `gene_name`) |

| Output | Description |
|--------|-------------|
| `fusions` | `<prefix>_confident_genefusion.txt`, as written by FusionSeeker: 0-based positions, genes in the order of the genome. Only a header if there is no fusion |
| `sequences` | `<prefix>_confident_genefusion_transcript_sequence.fa` |
| `oriented` | `<prefix>_fusionseeker_oriented.tsv`: same fusions with 1-based positions and the 5' gene first |
| `versions` | `versions.yml` |

Options of FusionSeeker can be added with `ext.args`, e.g. `ext.args = '--minsupp 5'`. By default it needs 3 supporting
reads, or more in large samples.

If the breakpoints can't be refined with the genome, FusionSeeker writes an incomplete table without an error. The process
then runs it again without this step, with a warning.

## Script

[fusionseeker_tools.py](scripts/fusionseeker_tools.py) has two commands:

- `genes`: annotation reduced to the position of the genes, all that FusionSeeker uses. It is much faster to read, and genes
  without a `gene` line are found from their exons.
- `orient`: finds the 5' and the 3' gene from the side of the breakpoints covered by the supporting reads and the strand of the
  genes, and the exon boundary nearest to each breakpoint (within 20 bases by default). `oriented` is `no` if the genes are not
  joined in the same direction.
