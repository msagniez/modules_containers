# immune_infiltration

Container and Nextflow process ([main.nf](main.nf)) to estimate the immune cells of a solid or brain tumour from its gene
expression, with two methods that can be used for a single sample:

- [quanTIseq](https://bioconductor.org/packages/quantiseqr) (quantiseqr 1.18.0, GPL-3): percentage of 10 types of immune cells
  among all the cells.
- [MCP-counter](https://github.com/ebecht/MCPcounter) (1.2.0, GPL-3): mean expression of the markers of 10 populations, with
  fibroblasts and endothelial cells.

> Finotello F, Mayer C, Plattner C, et al. (2019). Molecular and pharmacological modulators of the tumor immune contexture
> revealed by deconvolution of RNA-seq data. Genome Medicine, 11, 34. https://doi.org/10.1186/s13073-019-0638-6

> Becht E, Giraldo NA, Lacroix L, et al. (2016). Estimating the population abundance of tissue-infiltrating immune and stromal
> cell populations using gene expression. Genome Biology, 17, 218. https://doi.org/10.1186/s13059-016-1070-5

**Not for leukemias and lymphomas**: their malignant cells are immune cells, and would be counted as infiltration.

For research use only. Both methods were made for short reads, and have not been validated with long reads.

## Container

``` bash
docker build -t immune_infiltration:latest -f docker/Dockerfile .
```

Both methods, the markers of MCP-counter and the script of this repository: no network is needed to run it. Every push publishes
the image as `ghcr.io/msagniez/modules-containers/immune_infiltration:latest`.

## Nextflow process

| Input | Description |
|-------|-------------|
| `[ meta, expression, counts, brain ]` | Two tables of one sample, separated by tabs, with a header: **gene names** (`CD3D`, not `ENSG00000167286`) and their expression (read counts, CPM or TPM, not in log), gene names and their read counts. `brain`: `true` if macrophages can be microglia, which changes their name in the results |

| Output | Description |
|--------|-------------|
| `scores` | `<prefix>_immune-infiltration.tsv`: method, cell type, score, unit, number of marker genes detected |
| `figure` | `<prefix>_immune-infiltration.png`: plot of the scores |
| `depth` | `<prefix>_immune-depth.tsv`: number of reads and of genes detected |
| `versions` | `versions.yml` |

`ext.prefix` sets the name of the files, and `ext.label` the title of the figure (default for both: `meta.id`).

## Script

[immune_infiltration.R](scripts/immune_infiltration.R):

- scales the expression to 1 million. With long reads, one read is one transcript whatever its length: this gives CPM, used in
  place of TPM. It does not change TPM;
- adds the values of the genes with the same name, and gives back their former name to the genes renamed since both signatures
  were made;
- runs quanTIseq with its settings for tumours (`is_tumordata = TRUE`, `scale_mRNA = TRUE`). The genes that are not in its
  signature are added together first, which takes seconds instead of minutes;
- writes `NA` if there are too few reads for a method.

The number of reads matters: with 60 public tumour profiles reduced to fewer reads, the error of the total percentage of immune
cells was below 1.1 points for 95% of them with 1 million reads, 3.6 points with 100,000 and 16 points with 10,000.
