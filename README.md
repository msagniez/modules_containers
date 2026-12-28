# AGFusion

This repository provides:

1. The Docker container definition of [AGFusion](https://github.com/murphycj/AGFusion) (MIT licence), which predicts the
   effect of gene fusions on the protein and draws their exons and protein domains.
2. The Nextflow processes `AGFUSION_REFERENCES` and `AGFUSION_ANNOTATE` ([main.nf](main.nf)).

## Container

``` bash
docker build -t agfusion:latest -f docker/Dockerfile .
```

All the versions are set in [requirements.txt](docker/requirements.txt): with other versions of its dependencies, AGFusion
1.5.0 may not be able to read the Ensembl files. Every push publishes the image as
`ghcr.io/msagniez/modules-containers/agfusion:latest`. The reference files are not in the image.

## Nextflow processes

### AGFUSION_REFERENCES

Prepares the reference files, about 3.4 GB. Needs 13 GB of memory. They only have to be made once: give a `storeDir` to the process to keep them.

| Input | Description |
|-------|-------------|
| `species`, `release`, `genome` | e.g. `homo_sapiens`, `115`, `GRCh38` |
| `md5` | md5 of the files, one line per file as printed by `md5sum` |
| `files` | With their original names: GTF (`<Species>.<genome>.<release>.gtf.gz`), cDNA (`cdna.all.fa.gz`), ncRNA (`ncrna.fa.gz`) and protein (`pep.all.fa.gz`) sequences of [Ensembl](https://ftp.ensembl.org/pub/), and `https://s3.amazonaws.com/agfusion/agfusion.<species>.<release>.db.gz` |

| Output | Description |
|--------|-------------|
| `references` | `[ species, release, directory, file showing that the directory is complete ]` |

### AGFUSION_ANNOTATE

| Input | Description |
|-------|-------------|
| `meta` | `[ id: ... ]` |
| `fusions` | Tab-separated file with a header: `id` (unique, used in the file names), `gene5`, `junction5`, `gene3`, `junction3`. The junctions are the last base of the 5' gene and the first base of the 3' gene that are in the fusion (1-based) |
| `species`, `release`, `references` | Output of `AGFUSION_REFERENCES` |

| Output | Description |
|--------|-------------|
| `summary` | `<prefix>_agfusion.tsv`: transcripts, effect, protein length and domains, one line per fusion. `note` tells why a fusion could not be annotated |
| `results` | `<prefix>_agfusion/<id>/`: files made by AGFusion (sequences, exons, domains, figures) |
| `figures` | `<prefix>_<id>.png`: exons and protein domains. Only for the fusions with a predicted protein |
| `versions` | `versions.yml` |

Only the canonical transcript of each gene is used, with the Pfam domains. Other domains can be chosen with `ext.args`, e.g.
`--protein_databases pfam smart`.
