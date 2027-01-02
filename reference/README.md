# Reference of the normal cells

- `reference.tsv.gz`: mean expression (CPM) of 7,341 genes in 59 cell states of the healthy bone marrow.
- `cell_states.tsv`: group of each state in the results, and mean number of RNA molecules found per cell, used to convert
  percentages of RNA to percentages of cells.
- `build_reference.py`: how both files were made.

## Sources

| Data | Used for | Terms |
|------|----------|-------|
| [BoneMarrowMap](https://github.com/andygxzeng/BoneMarrowMap) ([data](https://cellxgene.cziscience.com/collections/f6c50495-3361-40ed-a819-fb9644396ed9)): 263,159 cells of 45 healthy donors | 55 cell states | CC BY 4.0 |
| [Tabula Sapiens](https://cellxgene.cziscience.com/collections/e5f58829-1a66-40b5-a624-9046778e74f5), bone marrow | Neutrophils (4 donors), absent from BoneMarrowMap | CC BY 4.0 |
| [GSE74246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74246): sorted cells in bulk RNA-seq | Correction of each gene, from 3' single-cell to whole-transcript sequencing | Public (GEO) |

Changes made to the data: sum per cell state, correction of the difference between both laboratories and of the sequencing
technology, and selection of the genes that differ between the cell types.

> Zeng AGX, et al. (2025). Single-cell transcriptional atlas of human hematopoiesis reveals genetic and hierarchy-based
> determinants of aberrant AML differentiation. Blood Cancer Discovery. https://doi.org/10.1158/2643-3230.BCD-24-0342

> The Tabula Sapiens Consortium (2022). The Tabula Sapiens: A multiple-organ, single-cell transcriptomic atlas of humans.
> Science, 376(6594), eabl4896. https://doi.org/10.1126/science.abl4896

> Corces MR, et al. (2016). Lineage-specific and single-cell chromatin accessibility charts human hematopoiesis and leukemia
> evolution. Nature Genetics, 48(10), 1193-1203. https://doi.org/10.1038/ng.3646
