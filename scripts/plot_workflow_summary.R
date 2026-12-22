#!/usr/bin/env Rscript
# plot_workflow_summary.R
# Runs plot_classification_summary.R unchanged, after adding to its `thresholds` table
# the individual ALLcatchR models reported by summarize_workflow_results.py --all-models.
# Same usage as plot_classification_summary.R (--input / --output). For a single sample,
# the plot is also written as PNG next to the PDF, to be included in the HTML report.

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))

extra_thresholds <- data.frame(
  classifier = c("ALLcatchR_ball", "ALLcatchR_tall", "ALLcatchR_bcrabl1"),
  threshold  = c(0.5, 0.5, 0.55)    # ball/tall: as ALLcatchR_subtype; bcrabl1: cutoff used by the package
)

extended <- FALSE
for (e in parse(file.path(script_dir, "plot_classification_summary.R"), encoding = "UTF-8")) {
  eval(e, globalenv())
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("thresholds"))) {
    # Row order is the plotting order: insert next to the other ALLcatchR rows
    pos <- match("ALLcatchR_subtype", thresholds$classifier)
    thresholds <- rbind(thresholds[seq_len(pos), ], extra_thresholds, thresholds[-seq_len(pos), ])
    extended <- TRUE
  }
}
if (!extended) stop("`thresholds` not found in plot_classification_summary.R")

if (length(plots) == 1) {
  png(paste0(sub("\\.pdf$", "", opt$output), ".png"), width = 10, height = 7, units = "in", res = 150, type = "cairo")
  print(plots[[1]])
  invisible(dev.off())
}
