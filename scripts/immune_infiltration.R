#!/usr/bin/env Rscript
# Immune infiltration of a tumour with quanTIseq and MCP-counter, from the expression of its genes.
#
# The expression is scaled to 1 million: this gives CPM from read counts (long reads: one read is one transcript, whatever
# its length) and does not change TPM. The values of genes with the same name are added.
# Not for leukemias and lymphomas: their malignant cells are immune cells, and would be counted as infiltration.

suppressPackageStartupMessages({
  library(quantiseqr)
  library(MCPcounter)
  library(ggplot2)
})

usage <- "immune_infiltration.R --expression <tsv: gene name, value> --prefix <prefix> [--counts <tsv: gene name, reads>] [--label <name in the figure>] [--brain]"
args  <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("--", name, " needs a value\n", usage, call. = FALSE)
  args[i + 1]
}
expression_file <- option("expression")
prefix <- option("prefix")
if (is.null(expression_file) || is.null(prefix)) stop(usage, call. = FALSE)
label <- option("label", prefix)
brain <- "--brain" %in% args

read_genes <- function(path) {
  x <- read.delim(path, quote = "", check.names = FALSE, colClasses = c("character", "numeric"))
  rowsum(x[[2]], x[[1]])
}

expression <- read_genes(expression_file)
if (!any(c("ACTB", "GAPDH", "B2M", "EEF1A1") %in% rownames(expression))) {
  stop("the first column of ", expression_file, " must have gene names (such as CD3D), not identifiers", call. = FALSE)
}
reads <- round(sum(read_genes(option("counts", expression_file))))
cpm   <- expression * 1e6 / max(sum(expression), 1e-9)   # no read: no score

# Genes renamed since the signatures were made (HGNC): new name -> name in the signatures
renamed <- c(
  PALM2AKAP2 = "AKAP2", ARK2C = "RNF165", FHIP2A = "FAM160B1", TENT5C = "FAM46C", GUCY1A1 = "GUCY1A3",  # quanTIseq
  VNN3P = "VNN3",
  CAVIN2 = "C"   # ENSG00000168497, written "C" in the markers of MCP-counter
)
i <- match(names(renamed), rownames(cpm))
i[renamed %in% rownames(cpm)] <- NA
rownames(cpm)[i[!is.na(i)]] <- renamed[!is.na(i)]
colnames(cpm) <- "sample"

detected <- function(genes) sprintf("%d/%d", sum(cpm[intersect(genes, rownames(cpm)), 1] > 0), length(genes))

# quanTIseq: fractions of all the cells. It looks for the current name of each gene, one by one, which takes several minutes
# for all of them, and only needs the sum of the genes that are not in its signature: they are added together here, in one of
# these genes (TTN). As quanTIseq does, the genes that are not in its list of names (HGNC, April 2017) are left out
signature <- read.delim(system.file("extdata", "TIL10_signature.txt", package = "quantiseqr", mustWork = TRUE), row.names = 1)
hgnc      <- read.csv(system.file("extdata", "HGNC_genenames_20170418.txt.gz", package = "quantiseqr", mustWork = TRUE), sep = "\t")
known     <- c(hgnc$ApprovedSymbol[hgnc$Status != "EntryWithdrawn"],
               setdiff(unlist(strsplit(c(hgnc$PreviousSymbols, hgnc$Synonyms), ",")), hgnc$ApprovedSymbol))
used      <- rownames(cpm) %in% rownames(signature)
til10     <- rbind(cpm[used, , drop = FALSE], TTN = sum(cpm[!used & rownames(cpm) %in% known, ]))
if (sum(til10[rownames(til10) != "TTN", ] > 0) >= 10) {   # not possible with almost no gene of the signature
  fractions <- as.data.frame(run_quantiseq(til10, signature_matrix = "TIL10", is_arraydata = FALSE, is_tumordata = TRUE, scale_mRNA = TRUE))
  fractions <- unlist(fractions[1, -1])
} else {
  fractions <- setNames(rep(NA_real_, 11), c("B.cells", "Macrophages.M1", "Macrophages.M2", "Monocytes", "Neutrophils", "NK.cells",
                                             "T.cells.CD4", "T.cells.CD8", "Tregs", "Dendritic.cells", "Other"))
}
quantiseq_names <- c(
  B.cells = "B cells", Macrophages.M1 = "Macrophages M1", Macrophages.M2 = "Macrophages M2", Monocytes = "Monocytes",
  Neutrophils = "Neutrophils", NK.cells = "NK cells", T.cells.CD4 = "T cells CD4+ (not regulatory)", T.cells.CD8 = "T cells CD8+",
  Tregs = "T cells regulatory", Dendritic.cells = "Dendritic cells", Other = "Other cells (tumour, stroma, normal tissue)"
)
stopifnot(setequal(names(fractions), names(quantiseq_names)))
fractions <- fractions[names(quantiseq_names)]

# MCP-counter: mean expression of the markers of each population
markers     <- read.delim("/opt/mcpcounter/genes.txt", check.names = FALSE, colClasses = "character")
populations <- split(markers[["HUGO symbols"]], markers[["Cell population"]])
mcp         <- vapply(populations, function(genes) 0, 0)
if (any(unlist(populations) %in% rownames(cpm))) {
  estimates <- suppressWarnings(MCPcounter.estimate(cpm, featuresType = "HUGO_symbols", genes = markers))
  mcp[]     <- estimates[match(names(populations), rownames(estimates)), 1]   # NA: no marker in the annotation
}
if (sum(expression) <= 0) mcp[] <- NA

results <- rbind(
  data.frame(method = "quanTIseq", cell_type = c("All immune cells", quantiseq_names),
             score = 100 * c(1 - fractions[["Other"]], fractions), unit = "% of cells",
             genes_detected = detected(rownames(signature))),
  data.frame(method = "MCP-counter", cell_type = names(populations), score = mcp, unit = "mean CPM of the markers",
             genes_detected = vapply(populations, detected, ""))
)
if (brain) {
  # Same markers: they can't be told apart
  results$cell_type <- sub("^(Macrophages|Monocytic lineage)", "\\1/microglia", results$cell_type)
}
results$score <- round(results$score, 2)
# Numbers without exponent (2e+06)
options(scipen = 999)
write.table(results, paste0(prefix, "_immune-infiltration.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(reads = reads, genes_detected = sum(expression > 0)), paste0(prefix, "_immune-depth.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

shown <- results[!grepl("^Other cells", results$cell_type), ]
shown$panel <- factor(ifelse(shown$method == "quanTIseq", "quanTIseq (% of all the cells)", "MCP-counter (mean CPM of the markers)"),
                      levels = c("quanTIseq (% of all the cells)", "MCP-counter (mean CPM of the markers)"))
shown$cell_type <- factor(shown$cell_type, levels = rev(unique(shown$cell_type)))
figure <- ggplot(shown, aes(x = score, y = cell_type)) +
  geom_col(fill = "#2a6f97", width = 0.7, na.rm = TRUE) +
  geom_text(aes(label = ifelse(is.na(score), "not available", format(score, trim = TRUE, drop0trailing = TRUE)), x = ifelse(is.na(score), 0, score)),
            hjust = -0.15, size = 3.2, colour = "grey25") +
  facet_wrap(~panel, scales = "free") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = label, x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), panel.spacing.x = grid::unit(1.5, "lines"),
        strip.text = element_text(face = "bold", hjust = 0), plot.title.position = "plot")
ggsave(paste0(prefix, "_immune-infiltration.png"), figure, width = 11, height = 4.2, dpi = 200, bg = "white")
