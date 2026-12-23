# SIGNATURE classifier

This repository provides:

1\. The SIGNATURE Docker container definition.
2\. A script to run the B-ALL and T-ALL SIGNATURE models from gene-level counts.
3\. The Nextflow process `SIGNATURE_PREDICT`.

**The models and their reference data are not included and cannot be shared.** They must
never be added to this repository or to the image. `.gitignore` and `.dockerignore` only
allow the files of the module: to add a new one, allow it there.

------------------------------------------------------------------------

## Models directory

Given with `--resources` (script) or as the second input (Nextflow process):

```
<models>/
├── B-ALL/
│   ├── nnet_classifier.rds
│   ├── subtypes.rds
│   ├── reference.raw.counts.tsv
│   └── reference.clinical.metadata.tsv
└── T-ALL/
    ├── nnet_classifier.rds
    ├── subtypes.rds
    ├── all.readmatrix.tsv
    └── metadata_TALL.tsv
```

------------------------------------------------------------------------

## Installation

``` bash
docker build -t signature:latest -f docker/Dockerfile .
```

R packages are installed with [rv](https://github.com/A2-ai/rv), in the versions of `rv.lock`.

## Usage

``` bash
docker run --rm -v <data>:/data -v <models>:/models:ro signature:latest \
    Rscript /opt/scripts/SIGNATURE_runner.R \
        --input /data/gene_counts.tsv \
        --output /data/results \
        --resources /models \
        --verbose
```

The T-ALL model only runs if the B-ALL model predicts `T-cell`.

------------------------------------------------------------------------

## Contact

## CI/CD

[![Build Status](https://github.com/msagniez/modules_containers/actions/workflows/build-push.yml/badge.svg?branch=SIGNATURE)](https://github.com/msagniez/modules_containers/actions/workflows/build-push.yml?query=branch%3ASIGNATURE)
