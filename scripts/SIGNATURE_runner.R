#!/usr/bin/env rv

try(detach("rv:rv", unload = TRUE, character.only = TRUE), silent = TRUE)
suppressPackageStartupMessages(library(argparse))


# ---------------------------------------------------------------------------
# CLI definition
# ---------------------------------------------------------------------------

build_parser <- function() {
  parser <- ArgumentParser(
    description = "Run the SIGNATURE classifier (B-ALL and T-ALL models)\n"
  )

  parser$add_argument(
    "-i", "--input",
    nargs = "+",
    required = TRUE,
    help = "One or more gene-level quantification matrix paths (GeneID + read count, TSV)."
  )

  parser$add_argument(
    "-o", "--output",
    required = TRUE,
    help = "Output directory path."
  )

  parser$add_argument(
    "-r", "--resources",
    required = FALSE,
    default = "./resources",
    help = "Path to the resources directory containing B-ALL and T-ALL sub-folders (default: ./resources)."
  )

  parser$add_argument(
    "-t", "--threads",
    required = FALSE,
    type = "integer",
    default = 12L,
    help = "Number of threads to register with MulticoreParam (default: 12)."
  )

  parser$add_argument(
    "-v", "--verbose",
    action = "store_true",
    default = FALSE,
    help = "Enable verbose logging."
  )

  parser
}

# ---------------------------------------------------------------------------
# Argument validation
# ---------------------------------------------------------------------------

validate_args <- function(args) {
  missing_inputs <- args$input[!file.exists(args$input)]
  if (length(missing_inputs) > 0) {
    stop(
      sprintf("Input file(s) not found: %s", paste(missing_inputs, collapse = ", ")),
      call. = FALSE
    )
  }

  if (!dir.exists(args$resources)) {
    stop(
      sprintf("Resources directory not found: %s", args$resources),
      call. = FALSE
    )
  }

  required_resource_paths <- c(
    file.path(args$resources, "B-ALL", "nnet_classifier.rds"),
    file.path(args$resources, "B-ALL", "subtypes.rds"),
    file.path(args$resources, "B-ALL", "reference.raw.counts.tsv"),
    file.path(args$resources, "B-ALL", "reference.clinical.metadata.tsv"),
    file.path(args$resources, "T-ALL", "nnet_classifier.rds"),
    file.path(args$resources, "T-ALL", "subtypes.rds"),
    file.path(args$resources, "T-ALL", "all.readmatrix.tsv"),
    file.path(args$resources, "T-ALL", "metadata_TALL.tsv")
  )

  missing_resources <- required_resource_paths[!file.exists(required_resource_paths)]
  if (length(missing_resources) > 0) {
    stop(
      sprintf("Required resource file(s) not found:\n  %s", paste(missing_resources, collapse = "\n  ")),
      call. = FALSE
    )
  }

  if (!dir.exists(args$output)) {
    dir.create(args$output, recursive = TRUE, showWarnings = FALSE)
  }
}

# ---------------------------------------------------------------------------
# Model / palette configuration (loaded once at startup)
# ---------------------------------------------------------------------------

load_models <- function(resources_dir) {
  ball_dir <- file.path(resources_dir, "B-ALL")
  tall_dir <- file.path(resources_dir, "T-ALL")

  list(
    ball = list(
      model        = readRDS(file.path(ball_dir, "nnet_classifier.rds")),
      subtypes     = readRDS(file.path(ball_dir, "subtypes.rds")),
      ref_counts   = file.path(ball_dir, "reference.raw.counts.tsv"),
      ref_metadata = file.path(ball_dir, "reference.clinical.metadata.tsv")
    ),
    tall = list(
      model        = readRDS(file.path(tall_dir, "nnet_classifier.rds")),
      subtypes     = readRDS(file.path(tall_dir, "subtypes.rds")),
      ref_counts   = file.path(tall_dir, "all.readmatrix.tsv"),
      ref_metadata = file.path(tall_dir, "metadata_TALL.tsv")
    )
  )
}

make_palette <- function() {
  annotated_subtypes <- c(
    "BCR-ABL1_or_like", "DUX4-rearranged", "ETV6-RUNX1_or_like",
    "Hyperdiploidy", "Hypodiploidy", "iAMP21", "IKZF1_N159Y",
    "KMT2A_or_like", "MEF2D_rearrangement", "NUTM1_rearrangement",
    "Others", "PAX5_alteration", "PAX5_P80R", "T-cell", "TCF3-PBX1",
    "ZNF384_or_like", "HOXA", "LMO1/2", "LMO2_LYL1", "NKX2_1",
    "TAL1", "TAL2", "TLX1", "TLX3"
  )
  palette <- c(
    "#e580ff", "#ffaaaa", "#ff7f2a", "#ffd42a", "#aa8800", "#a05a2c",
    "#338000", "#5aa02c", "#71c837", "#2c89a0", "#999999", "#0066ff",
    "#80b3ff", "#80e5ff", "#87decd", "#37c8ab", "#6C6C9D", "#db97ca",
    "#BC80BD", "#b162bd", "#b897bd", "#C9A0DC", "#4B0082", "#9966CC"
  )
  stats::setNames(palette, annotated_subtypes)
}

make_table_theme <- function() {
  gridExtra::ttheme_default(
    core    = list(fg_params = list(cex = 1.0), padding = unit(c(50, 1), "mm")),
    colhead = list(fg_params = list(cex = 1.0)),
    rowhead = list(fg_params = list(cex = 1.0))
  )
}

# ---------------------------------------------------------------------------
# Per-sample helpers
# ---------------------------------------------------------------------------

prepare_sample_count_file <- function(format_counts, sample_index, outdir) {
  k <- sample_index + 1
  tmp <- format_counts[, c(1, k)]
  tmp_path <- file.path(outdir, "tmp_counts.tsv")
  write.table(tmp, file = tmp_path, sep = "\t",
              col.names = FALSE, row.names = FALSE, quote = FALSE)
  tmp_path
}

run_deseq_vst <- function(count_matrix_path, sample_count_path,
                           sample_name, col_data_template, verbose) {
  count_data <- read.csv(count_matrix_path, header = TRUE, sep = "\t",
                         stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)

  col_data <- read.csv(col_data_template$metadata_path, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
  col_data <- col_data[, col_data_template$keep_cols, drop = FALSE]
  col_data <- rbind(
    col_data,
    col_data_template$new_row_fn(sample_name)
  )
  col_data$samplename <- rownames(col_data)

  sample_data <- read.csv(sample_count_path, header = FALSE, row.names = 1,
                          check.names = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(sample_data) <- sample_name

  count_data <- merge(count_data, sample_data, by = "row.names")
  rownames(count_data) <- count_data[, 1]
  count_data <- count_data[, -1]
  count_data <- count_data[, rownames(col_data)]

  suppressMessages(suppressWarnings({
    dds <- DESeqDataSetFromMatrix(countData = count_data,
                                  colData   = col_data,
                                  design    = ~subtypes)
    rld <- vst(dds)
  }))
  list(rld = rld, col_data = col_data, sample_data = sample_data)
}

build_feature_vector <- function(rld, gene_features, sample_data, col_data) {
  use_vec <- assay(rld)[intersect(gene_features, rownames(sample_data)), nrow(col_data)]
  tmp_vec <- rep(0, length(setdiff(gene_features, rownames(sample_data))))
  names(tmp_vec) <- setdiff(gene_features, rownames(sample_data))
  c(use_vec, tmp_vec)
}

run_nnet_prediction <- function(trained_model, feature_vector, col_data) {
  col_data_testing <- col_data[nrow(col_data), , drop = FALSE]
  count_data_testing <- data.frame(t(feature_vector))
  count_data_testing["type"] <- as.factor(col_data_testing$subtype)

  pred_matrix  <- predict(trained_model, count_data_testing)
  prob_matrix  <- t(pred_matrix)
  prob_matrix  <- round(prob_matrix, digits = 2)
  colnames(prob_matrix) <- "Probability"

  tmp_df           <- as.data.frame(prob_matrix)
  predicted_subtype <- rownames(tmp_df[order(-tmp_df$Probability), , drop = FALSE])[1]

  list(prob_matrix = prob_matrix, predicted_subtype = predicted_subtype)
}

write_prediction_table <- function(prob_matrix, sample_name, output_folder, suffix = "nnet") {
  fname <- file.path(output_folder,
                     paste0(sample_name, ".", suffix, ".predictions.tsv"))
  write.table(prob_matrix, file = fname, quote = FALSE,
              row.names = TRUE, sep = "\t", col.names = NA)
}

plot_prediction_results <- function(prob_matrix, sample_name, predicted_subtype,
                                    output_folder, palette, table_theme, suffix = "") {
  # Table PDF
  pdf_table <- file.path(output_folder,
                         paste0(sample_name, suffix, ".class.table.pdf"))
  pdf(pdf_table, width = 10)
  g     <- tableGrob(prob_matrix, theme = table_theme)
  title <- textGrob(
    paste0(sample_name, "\n Neural Network prediction\n*PREDICTED* ", predicted_subtype),
    gp = gpar(fontsize = 12)
  )
  padding <- unit(2, "line")
  g <- gtable_add_rows(g, heights = grobHeight(title) + padding, pos = 0)
  g <- gtable_add_grob(g, list(title), t = 1, l = 1, r = ncol(g))
  grid.arrange(g)
  dev.off()

  # Bar-chart PDF
  pdf_graph <- file.path(output_folder,
                         paste0(sample_name, suffix, ".class.graph.pdf"))
  pdf(pdf_graph, width = 10)
  b <- as.data.frame(prob_matrix)
  b$Subtype <- rownames(b)
  plot_title <- paste0(sample_name,
                       "\n Neural Network prediction\n*PREDICTED* ", predicted_subtype)
  g <- ggplot(b, aes(x = Subtype, y = Probability, fill = Subtype)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 0.8, lty = 2) +
    geom_text(aes(label = round(Probability, 3)), vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = palette) +
    ylim(0, 1) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    ggtitle(plot_title)
  print(g)
  dev.off()
}

# ---------------------------------------------------------------------------
# Per-sample orchestration
# ---------------------------------------------------------------------------

process_sample <- function(sample_name, sample_count_path, models,
                           outdir, palette, table_theme, verbose) {

  if (isTRUE(verbose)) message(sprintf("  Processing sample: %s", sample_name))

  # --- B-ALL ---
  ball_outdir <- file.path(outdir, "B-ALL_model_output_prediction")
  dir.create(ball_outdir, recursive = TRUE, showWarnings = FALSE)

  ball_col_data_cfg <- list(
    metadata_path = models$ball$ref_metadata,
    keep_cols     = c("type", "protocol", "batch", "subtypes"),
    new_row_fn    = function(sn) {
      data.frame(row.names = sn, type = "unknown", protocol = "Total",
                 batch = "CHUSJ", subtypes = "Others")
    }
  )

  ball_vst <- run_deseq_vst(models$ball$ref_counts, sample_count_path,
                             sample_name, ball_col_data_cfg, verbose)

  ball_features <- build_feature_vector(
    ball_vst$rld, models$ball$model$coefnames,
    ball_vst$sample_data, ball_vst$col_data
  )

  ball_pred <- run_nnet_prediction(models$ball$model, ball_features, ball_vst$col_data)

  write_prediction_table(ball_pred$prob_matrix, sample_name, ball_outdir, suffix = "nnet")
  plot_prediction_results(ball_pred$prob_matrix, sample_name,
                          ball_pred$predicted_subtype, ball_outdir,
                          palette, table_theme)

  models$ball$subtypes <- cbind(models$ball$subtypes, ball_pred$prob_matrix)
  colnames(models$ball$subtypes)[ncol(models$ball$subtypes)] <- sample_name

  # --- T-ALL (only when B-ALL top prediction is T-cell) ---
  if (ball_pred$predicted_subtype == "T-cell") {
    if (isTRUE(verbose)) message(sprintf("  T-cell predicted for %s — running T-ALL model.", sample_name))

    tall_outdir <- file.path(outdir, "T-ALL_model_output_prediction")
    dir.create(tall_outdir, recursive = TRUE, showWarnings = FALSE)

    tall_col_data_cfg <- list(
      metadata_path = models$tall$ref_metadata,
      keep_cols     = c("subtypes", "batch", "sample"),
      new_row_fn    = function(sn) {
        data.frame(row.names = sn, batch = "CHUSJ", subtypes = "Others", sample = sn)
      }
    )

    tall_vst <- run_deseq_vst(models$tall$ref_counts, sample_count_path,
                               sample_name, tall_col_data_cfg, verbose)

    tall_features <- build_feature_vector(
      tall_vst$rld, models$tall$model$coefnames,
      tall_vst$sample_data, tall_vst$col_data
    )

    tall_pred <- run_nnet_prediction(models$tall$model, tall_features, tall_vst$col_data)

    write_prediction_table(tall_pred$prob_matrix, sample_name, tall_outdir, suffix = "nnet.T")
    plot_prediction_results(tall_pred$prob_matrix, sample_name,
                            tall_pred$predicted_subtype, tall_outdir,
                            palette, table_theme, suffix = ".T")

    models$tall$subtypes <- cbind(models$tall$subtypes, tall_pred$prob_matrix)
    colnames(models$tall$subtypes)[ncol(models$tall$subtypes)] <- sample_name
  }

  models
}

# ---------------------------------------------------------------------------
# Per-file orchestration
# ---------------------------------------------------------------------------

process_file <- function(input_path, models, outdir, palette, table_theme, verbose) {
  if (isTRUE(verbose)) message(sprintf("Reading: %s", input_path))

  original_counts <- read.csv(input_path, header = TRUE, sep = "\t",
                               stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
  original_counts <- data.frame(original_counts)

  format_counts <- read.csv(input_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  format_counts <- format_counts[-1, ]

  # Round fractional (e.g. Salmon) counts to integers
  count_cols <- colnames(format_counts)[-1]
  format_counts[count_cols] <- sapply(format_counts[count_cols], as.integer)

  # Write the rounded matrix for reference
  fmt_path <- file.path(outdir, "format_counts.tsv")
  write.table(format_counts, file = fmt_path, sep = "\t",
              col.names = FALSE, row.names = FALSE, quote = FALSE)

  for (i in seq_len(ncol(original_counts))) {
    sample_name      <- sample_name <- sub("^X(?=[0-9])", "", colnames(original_counts)[i], perl = TRUE)
    sample_count_path <- prepare_sample_count_file(format_counts, i, outdir)

    models <- tryCatch(
      process_sample(sample_name, sample_count_path, models,
                     outdir, palette, table_theme, verbose),
      error = function(e) {
        warning(sprintf("Skipping sample %s: %s", sample_name, conditionMessage(e)))
        models
      }
    )

    unlink(sample_count_path)
  }

  unlink(fmt_path)
  models
}

# ---------------------------------------------------------------------------
# Final output writers
# ---------------------------------------------------------------------------

write_final_predictions <- function(models, outdir) {
  write.table(
    as.data.frame(models$ball$subtypes),
    file      = file.path(outdir, "SIGNATURE_B_predictions.csv"),
    sep       = ",",
    col.names = NA,
    row.names = TRUE,
    quote     = FALSE
  )

  write.table(
    as.data.frame(models$tall$subtypes),
    file      = file.path(outdir, "SIGNATURE_T_predictions.csv"),
    sep       = ",",
    col.names = NA,
    row.names = TRUE,
    quote     = FALSE
  )
}

# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

main <- function() {
  parser <- build_parser()
  args   <- parser$parse_args()

  validate_args(args)

  suppressPackageStartupMessages({
  library(xml2)
  library(rvest)
  library(argparse)
  library(DESeq2)
  library(grid)
  library(Biobase)
  library(pheatmap)
  library(RColorBrewer)
  library(sva)
  library(limma)
  library(ggplot2)
  library(mygene)
  library(gridExtra)
  library(gtable)
  library(BiocParallel)
  library(Rtsne)
  library(nnet)
})


  set.seed(123456789)
  register(MulticoreParam(args$threads))

  palette     <- make_palette()
  table_theme <- make_table_theme()
  models      <- load_models(args$resources)

  if (isTRUE(args$verbose)) {
    message(sprintf("Processing %d input file(s).", length(args$input)))
  }

  for (input_path in args$input) {
    models <- tryCatch(
      process_file(input_path, models, args$output, palette, table_theme, args$verbose),
      error = function(e) {
        warning(sprintf("Skipping file %s: %s", input_path, conditionMessage(e)))
        models
      }
    )
  }

  write_final_predictions(models, args$output)

  if (isTRUE(args$verbose)) {
    message(sprintf("Predictions done. Results written to: %s", args$output))
  }
}

if (identical(environment(), globalenv())) {
  tryCatch(
    main(),
    error = function(e) {
      message("ERROR: ", conditionMessage(e))
      quit(status = 1)
    }
  )
}