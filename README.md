# leukemia_composition

Container and Nextflow process ([main.nf](main.nf)) to estimate the cell composition of a leukemia, or of a normal bone marrow or
blood, from its gene expression. It is made for the read counts of long-read RNA sequencing.

The sample is described as a mixture of 59 cell states of the healthy bone marrow. **Leukemic cells are counted with the normal
cells that they resemble most: the results are not a percentage of blasts.**

**Not for lymphomas and solid tumours**: their cells are not in the reference.

For research use only. It has not been validated with flow cytometry.

## Method

The model is the one of BayesPrism without the update of its reference, solved with the equations of InstaPrism: the reads are
drawn from the cell states, and the share of each state is the one that makes the observed counts most likely. It was written
again in R (about 25 lines), and runs until it converges. The code of these tools is not included.

The reference comes with the container, see [its sources and terms](reference/README.md).

> Chu T, Wang Z, Pe'er D, Danko CG (2022). Cell type and gene expression deconvolution with BayesPrism enables Bayesian
> integrative analysis across bulk and single-cell RNA sequencing in oncology. Nature Cancer, 3(4), 505-517.
> https://doi.org/10.1038/s43018-022-00356-3

> Hu M, Chikina M (2023). InstaPrism: an R package for fast implementation of BayesPrism. bioRxiv.
> https://doi.org/10.1101/2023.03.07.531579

## Container

``` bash
docker build -t leukemia_composition:latest -f docker/Dockerfile .
```

It contains R, the script and the reference of this repository: no network is needed to run it. Every push publishes the image
as `ghcr.io/msagniez/modules-containers/leukemia_composition:latest`.

## Nextflow process

| Input | Description |
|-------|-------------|
| `[ meta, counts ]` | Table of one sample, separated by tabs, with a header: **gene names** (`CD3D`, not `ENSG00000167286`) and their **read counts** (not TPM) |

| Output | Description |
|--------|-------------|
| `composition` | `<prefix>_cell-composition.tsv`: percentage of RNA and of cells for 16 cell types |
| `states` | `<prefix>_cell-states.tsv`: same for the 59 cell states. They are less reliable than the cell types |
| `figure` | `<prefix>_cell-composition.png`: plot of the cell types |
| `depth` | `<prefix>_composition-depth.tsv`: number of reads, and of reads and genes used |
| `versions` | `versions.yml` |

`ext.prefix` sets the name of the files, and `ext.label` the title of the figure (default for both: `meta.id`).

The values are `NA` if fewer than 200 reads can be used.

## Tests

| Public data | Result |
|-------------|--------|
| Single cells of 30 healthy donors left out of the reference, added together for each donor | 9% of the cells in the wrong cell type (correlation with the real percentages: 0.99) |
| Nanopore reads of 13 types of sorted blood cells ([PRJDB15836](https://www.ebi.ac.uk/ena/browser/view/PRJDB15836)) | 83 to 99% in the right cell type, except neutrophils: about 35%, the others being mostly counted as early progenitors |
| Mixtures of these Nanopore profiles with fewer reads, compared with 1 million | Largest error (95th percentile) of about 10 points with 3,000 reads, 4 points with 30,000 and 1 point with 300,000 |
| Nanopore reads of 6 leukemias: 2 T-ALL, 2 AML, a B-ALL and a B-ALL cell line (REH) | T-ALL: 54 and 58% of T cells. AML: mostly progenitors and monocytes. B-ALL: 27% of B precursors, with many neutrophils and monocytes (confirmed by their markers for the neutrophils). REH: 64% of B precursors instead of 100% |

What this means for a leukemia:

- blasts are spread over several cell types: here, a pure cell line is only 64% B precursors;
- **populations below about 15% can be false.** Genes that only the leukemia expresses are given to the normal cell type that is the
  least unlikely: one T-ALL had 15% of eosinophil/basophil/mast precursors without their markers. Leaving these genes out was
  tested, and also removed real populations;
- T-ALL blasts can't be told apart from normal T cells.

Some of these data were also used to choose the settings: the error on new samples can be higher.
