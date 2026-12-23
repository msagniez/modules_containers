# FUSILLI

This repository provides:

1. The Docker container definition of [FUSILLI](https://github.com/jwanglab/fusilli), a fusion caller for long-read RNA-seq.
2. The Nextflow process `FUSILLI_PREDICT` ([main.nf](main.nf)).

## Container

``` bash
docker build -t fusilli:latest -f docker/Dockerfile .
```

The version of FUSILLI is set by `FUSILLI_COMMIT` in the [Dockerfile](docker/Dockerfile). Every push
publishes the image as `ghcr.io/msagniez/modules-containers/fusilli:latest`.

## Nextflow process

``` groovy
include { FUSILLI_PREDICT } from './modules/local/FUSILLI/main.nf'

FUSILLI_PREDICT(ch_paf, [])                      // B-ALL genes provided with FUSILLI
FUSILLI_PREDICT(ch_paf, file('my_genes.bed'))    // other genes
```

| Input | Description |
|-------|-------------|
| `[ meta, paf ]` | Alignments of the reads to GRCh38, with the supplementary alignments. Chromosomes must have their RefSeq name (`NC_000001.11`), other names are ignored |
| `gene_bed` | Genes to look for: chromosome (RefSeq name), start, end, gene. 4 tab-separated columns, no header, one line per gene |

| Output | Description |
|--------|-------------|
| `fusilli_fusion_list` | `<prefix>_fusilli.txt`: sample, gene 1, gene 2 and number of supporting reads (tab-separated, no header). Empty if there is no fusion |
| `versions` | `versions.yml` |

Fusions are reported from 2 supporting reads:

- without `gene_bed`, only the pairs of genes listed in FUSILLI's B-ALL fusions
  (`/opt/fusilli/data/ball_fusion_master.txt`);
- with `gene_bed`, any pair of genes of this file (`--no_fusion_master`).

Options can be added with `ext.args`, e.g. `--mincount 3`.
