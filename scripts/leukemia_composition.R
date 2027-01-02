#!/usr/bin/env Rscript
# Cell composition of a leukemia (bone marrow or blood) from the read counts of its genes.
#
# The sample is described as a mixture of the normal cells of the reference (59 cell states, see reference/README.md). Their
# proportions are those with the highest likelihood in a multinomial model: that of BayesPrism without its update of the
# reference, solved by iterations as InstaPrism, until they don't change anymore.
# Leukemic cells are not in the reference: they are given the normal cells that they resemble most.

suppressPackageStartupMessages(library(ggplot2))

usage <- "leukemia_composition.R --counts <tsv: gene name, reads> --prefix <prefix> [--label <name in the figure>] [--reference <directory>]"
args  <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("--", name, " needs a value\n", usage, call. = FALSE)
  args[i + 1]
}
counts_file <- option("counts")
prefix      <- option("prefix")
if (is.null(counts_file) || is.null(prefix)) stop(usage, call. = FALSE)
label     <- option("label", prefix)
directory <- option("reference", "/opt/reference")

counts <- read.delim(counts_file, quote = "", check.names = FALSE, colClasses = c("character", "numeric"))
counts <- rowsum(counts[[2]], counts[[1]])[, 1]
if (!any(c("ACTB", "GAPDH", "B2M", "EEF1A1") %in% names(counts))) {
  stop("the first column of ", counts_file, " must have gene names (such as CD3D), not identifiers", call. = FALSE)
}

reference <- as.matrix(read.delim(gzfile(file.path(directory, "reference.tsv.gz")), row.names = 1, check.names = FALSE))
states    <- read.delim(file.path(directory, "cell_states.tsv"))
stopifnot(identical(colnames(reference), states$state))
groups    <- unique(states$group)
# From the immature to the mature cells of each lineage
groups    <- intersect(c("HSC and early progenitors", "Lymphoid progenitors", "B precursors", "B cells", "Plasma cells", "T cells", "NK cells",
                         "Granulocyte-monocyte progenitors", "Promonocytes and monocytes", "Dendritic cells", "Plasmacytoid dendritic cells",
                         "Neutrophils", "Eosinophil/basophil/mast precursors", "Megakaryocytes", "Erythroid cells", "Stromal cells"), groups)
stopifnot(setequal(groups, states$group))

genes <- intersect(rownames(reference), names(counts))
# Proportion of the reads from each cell state
mixture <- function(x, phi) {
  phi  <- sweep(phi, 2, colSums(phi), "/")
  phi  <- pmax(phi, 1e-8)
  phi  <- sweep(phi, 2, colSums(phi), "/")[x > 0, , drop = FALSE]
  x    <- x[x > 0]
  step <- function(p) p * drop(crossprod(phi, x / drop(phi %*% p))) / sum(x)
  p    <- rep(1 / ncol(phi), ncol(phi))
  for (i in 1:1000) {          # SQUAREM: same solution as the simple iterations p <- step(p), much faster
    p1 <- step(p)
    p2 <- step(p1)
    r  <- p1 - p
    v  <- p2 - p1 - r
    if (max(abs(r)) < 1e-7) break
    a  <- -sqrt(sum(r^2) / max(sum(v^2), 1e-30))
    if (a < -1) {
      q  <- pmax(p - 2 * a * r + a^2 * v, 1e-12)
      p2 <- step(q / sum(q))
    }
    p <- p2
  }
  p2 / sum(p2)
}

used <- sum(counts[genes])
# With almost no read of the genes of the reference, no proportion can be given
if (used >= 200) {
  rna   <- mixture(counts[genes], reference[genes, ])
  # The genes of the reference are a part of the RNA of a cell, which changes with the cell state
  rna   <- rna / (colSums(reference[genes, ]) / 1e6)
  rna   <- 100 * rna / sum(rna)
  cells <- rna / states$rna_per_cell
  cells <- 100 * cells / sum(cells)
} else {
  rna <- cells <- rep(NA_real_, nrow(states))
}

options(scipen = 999)        # numbers without exponent (2e+06)
by_group <- function(x) vapply(groups, function(g) sum(x[states$group == g]), 0)
results  <- data.frame(cell_type = groups, percent_rna = round(by_group(rna), 2), percent_cells = round(by_group(cells), 2))
write <- function(x, name) write.table(x, paste0(prefix, name), sep = "\t", quote = FALSE, row.names = FALSE)
write(results, "_cell-composition.tsv")
write(data.frame(cell_type = states$group, cell_state = states$state, percent_rna = round(rna, 2), percent_cells = round(cells, 2)),
      "_cell-states.tsv")
write(data.frame(reads = round(sum(counts)), reads_used = round(used), genes_used = sum(counts[genes] > 0)), "_composition-depth.tsv")

results$cell_type <- factor(results$cell_type, levels = rev(groups))
na <- is.na(results$percent_cells)
figure <- ggplot(results, aes(x = ifelse(na, 0, percent_cells), y = cell_type)) +
  geom_col(fill = "#2a6f97", width = 0.7) +
  geom_text(aes(label = ifelse(na, "not available", format(round(percent_cells, 1), trim = TRUE, drop0trailing = TRUE))), hjust = -0.15, size = 3.2, colour = "grey25") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12)), limits = c(0, if (all(na)) 1 else NA)) +
  labs(title = label, x = "% of cells, by the normal cell type that they resemble most", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), plot.title.position = "plot")
ggsave(paste0(prefix, "_cell-composition.png"), figure, width = 9, height = 4.8, dpi = 200, bg = "white")
