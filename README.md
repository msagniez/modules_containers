# JAFFAL

This repository provides scripts that use the results of [JAFFAL](https://github.com/Oshlack/JAFFA) (`jaffa_results.csv`), and
the Nextflow process `JAFFAL_FIGENO_INPUTS` ([main.nf](main.nf)) that runs them to draw the fusions with `FIGENO_SV_FIGURE`
([wf-modules, branch figeno](https://github.com/chusj-pigu/wf-modules/tree/figeno)).

JAFFAL itself is not here: it is run from the image of its authors, `docker.io/davidsongroup/jaffa`.

## Scripts

| Script | Description |
|--------|-------------|
| [jaffal2fusions.py](scripts/jaffal2fusions.py) | Regions to draw, one line per pair of genes: `<name> <region of the 5' gene> <region of the 3' gene>` |
| [jaffal2vcf.py](scripts/jaffal2vcf.py) | Breakpoints as a VCF, two linked breakends (BND) per fusion |

Both read fusion genes written as `GENE1:GENE2`. JAFFA writes `GENE1::GENE2` since version 2.5: replace `::` first, as done by
the process.

## Container

``` bash
docker build -t jaffal:latest -f docker/Dockerfile .
```

Python with the scripts, no other dependency. Every push publishes the image as
`ghcr.io/msagniez/modules-containers/jaffal:latest`.

## Nextflow process

| Input | Description |
|-------|-------------|
| `[ meta, fusions, gtf ]` | csv of JAFFAL, with only the fusions to draw, and annotation of the same genome (`.gtf` or `.gtf.gz`). Without annotation (`[]`), 20 kb are drawn on each side of the breakpoints |

| Output | Description |
|--------|-------------|
| `regions` | `<prefix>_fusions.txt`. The figures are named `<prefix>_<GENE1>-<GENE2>.png` by `FIGENO_SV_FIGURE` |
| `vcf` | `<prefix>.vcf` |
| `versions` | `versions.yml` |

Options can be added with `ext.args` (`jaffal2fusions.py`) and `ext.args2` (`jaffal2vcf.py`), e.g. `ext.args = '--pad 5000'`.
