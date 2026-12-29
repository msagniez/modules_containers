# CTAT-LR-fusion

Container and Nextflow processes ([main.nf](main.nf)) to detect gene fusions in long-read RNA-seq with
[CTAT-LR-fusion](https://github.com/TrinityCTAT/CTAT-LR-fusion) (version 1.7.1, BSD 3-Clause), from the reads or from their
alignments.

> Qin Q, Popic V, Wienand K, Yu H, White E, Khorgade A, et al. (2025). Accurate fusion transcript identification from long-
> and short-read isoform sequencing at bulk or single-cell resolution. Genome Research, 35(4), 967-986.
> https://doi.org/10.1101/gr.279200.124

## Container

``` bash
docker build -t ctat-lr-fusion:latest -f docker/Dockerfile .
```

Image published by the authors of CTAT-LR-fusion, not modified, with the script of this repository. Every push publishes the
image as `ghcr.io/msagniez/modules-containers/ctat-lr-fusion:latest`.

## CTAT genome library

CTAT-LR-fusion needs a genome library of its authors (`ctat_genome_lib_build_dir`), with the index of minimap2. They are
listed on https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB. The current one is `GRCh38_gencode_v49_CTAT_lib_Dec152026`.
There is none for hg19 and hs1 (CHM13) anymore. The current library has no COSMIC annotation, unlike the older ones.

`CTAT_GENOME_LIBRARY` only downloads the 12 files that CTAT-LR-fusion reads: 7.7 GB instead of 45 GB, and 28 GB
on the disk. The rest is mostly the index of STAR, only used for short reads (`--left_fq` and `--right_fq`, which need the
whole library). To add another library, make its list of parts with
[make_library_recipe.py](tools/make_library_recipe.py):

``` bash
tools/make_library_recipe.py <url of the .plug-n-play.tar.gz> scripts/libraries/<name>.json
```

If the index of minimap2 is missing in a library made by you: `ctat-LR-fusion --prep_reference_only --genome_lib_dir <library> -T none`.

## Nextflow processes

| Process | Input | Output |
|---------|-------|--------|
| `CTAT_GENOME_LIBRARY` | Name of a library of [scripts/libraries](scripts/libraries) | `library`: `[ name, <name>/, <name>.complete ]`. Give a `storeDir` to the process to keep it |
| `CTAT_LR_FUSION_MODE` | `[ meta, bam, library ]` | `mode`: `bam` if the alignments can be used, otherwise `reads`, with the genome of the library and the reason |
| `CTAT_LR_FUSION` | `[ meta, reads, library ]`. `reads`: one BAM of minimap2, or fastq files | See below |

| Output of `CTAT_LR_FUSION` | Description |
|--------|-------------|
| `fusions` | `<prefix>_ctat-LR-fusion.fusion_predictions.tsv`, as written by CTAT-LR-fusion |
| `abridged` | Same file, without the names of the supporting reads |
| `oriented` | `<prefix>_ctat_lr_fusion_oriented.tsv`: same fusions, in the format of the other fusion tools |
| `html` | Alignments of the supporting reads, only with `--vis` in `ext.args` |
| `versions` | `versions.yml` |

- With a BAM, CTAT-LR-fusion does not align the reads to the genome (`--LR_bam`). The BAM must have been made with the genome
  of the library.
- `ext.args`: options of CTAT-LR-fusion.
- `ext.args2`: `--exclude-annotations <regular expression>` removes annotations from the results, e.g. `cosmic`.

## Script

[ctat_lr_fusion_tools.py](scripts/ctat_lr_fusion_tools.py) has three commands:

- `library`: downloads the needed parts of a library and unpacks them at the same time. The download goes on from where it was
  if the connection is lost, and the md5 of each part is checked.
- `mode`: tells if the alignments of a BAM can be used: same names and lengths of the chromosomes as in the library, and
  supplementary alignments, without which no fusion can be found.
- `results`: writes the outputs above, with only a header if there is no fusion.
