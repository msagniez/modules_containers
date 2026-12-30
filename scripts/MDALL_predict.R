#!/usr/bin/Rscript

usage <- function() {
  cat("Usage: Rscript MDALL_predict.R <input> </full/path/to/output/directory> <mode> [feature_ns]\n")
  cat("\n  input       Required. A quantification file (.tsv), a comma-separated list of such files,")
  cat("\n              or a directory (every .tsv file in it is processed)")
  cat("\n  mode        Required. Prediction method: svm or phenograph")
  cat("\n  feature_ns  Optional, phenograph mode only. Comma-separated integers for PhenoGraph feature counts (variable_n_list).")
  cat("\n              Default: 100,1000,1058")
  cat("\n              Example: 100,200,500,1058\n")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  usage()
  quit(status = 1)
}

quant <- args[1]
outdir <- args[2]
mode <- tolower(args[3])
curdir <- getwd()

if (!mode %in% c("svm", "phenograph")) {
  cat("ERROR: mode must be either 'svm' or 'phenograph' (got '", args[3], "')\n\n", sep = "")
  usage()
  quit(status = 1)
}

#Build the list of samples to process: a directory, a single file, or a comma-separated list of files
input_paths <- trimws(strsplit(quant, ",")[[1]])
input_paths <- input_paths[input_paths != ""]
file_list <- c()
for (p in input_paths) {
  if (dir.exists(p)) {
    file_list <- c(file_list, list.files(path = p, pattern = "\\.tsv$", full.names = TRUE))
  } else if (file.exists(p)) {
    file_list <- c(file_list, p)
  } else {
    cat("ERROR: input not found:", p, "\n")
    quit(status = 1)
  }
}
file_list <- unique(file_list)
if (length(file_list) == 0) {
  cat("ERROR: no .tsv quantification files found in:", quant, "\n")
  quit(status = 1)
}
cat("Found", length(file_list), "quantification file(s) to process\n")

#install Libraries
suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(Rphenograph)
  library(SummarizedExperiment)
  library(umap)
  library(ggrepel)
  library(Rphenograph)
  library(MDALL)
  library(tools)
})

# Parse optional feature_ns (phenograph mode only), fall back to get_PhenoGraphPreds original defaults
if (mode == "svm") {
  if (length(args) >= 4) {
    cat("ERROR: feature_ns is only used in phenograph mode; do not pass it with mode 'svm'\n")
    quit(status = 1)
  }
  cat("Running SVM prediction\n\n")
} else {
  if (length(args) >= 4) {
    feature_ns <- suppressWarnings(as.integer(strsplit(args[4], ",")[[1]]))
    if (length(feature_ns) == 0 || any(is.na(feature_ns))) {
      cat("ERROR: feature_ns must be a comma-separated list of integers (e.g. 100,500,1058)\n")
      quit(status = 1)
    }
  } else {
    feature_ns <- c(100, 1000, 1058)
  }
  cat("Running PhenoGraph with feature counts:", paste(feature_ns, collapse = ", "), "\n\n")
}

# Initialize results matrix (columns depend on the selected mode)
col_prefix <- if (mode == "phenograph") "PhenoGraph" else "svm"
df_results <- data.frame(id = character(), pred = character(), predScore = numeric(), predLabel = character(),
                         stringsAsFactors = FALSE)
names(df_results)[2:4] <- paste0(col_prefix, c("_pred", "_predScore", "_predLabel"))

# Keep track of failed samples
failed_samples <- c()

#Parse through the list of samples
for (file_path in file_list) {
  
  # Wrap entire processing in tryCatch
  tryCatch({
    
    df_count=read_input(file_path,delimiter = "\t",header = F)
    samp_name <- file_path_sans_ext(basename(file_path))
    print(paste("Processing file:", samp_name))
    
    #Normalize with reference data
    df_vst=get_vst_values(obj_in = obj_234_HTSeq, df_count = df_count)
    
    #Get normalized expression values for feature genes
    df_feateure_exp=get_geneExpression(df_vst = df_vst, genes = c("CDX2","CRLF2","NUTM1"))
    
    #Get gene expression box plot
    obj_boxplot=obj_merge(obj_in = obj_1821, df_in = df_vst, assay_name_in = "vst")
    boxplot_name <- paste(outdir,"/",samp_name,"_expression-boxplot.pdf",sep="",collapse=NULL)
    pdf(file = boxplot_name, width = 8, height = 6)
    print(draw_BoxPlot(obj_in = obj_boxplot, group.by = "diag_raw1", features = "CRLF2", highlightLevel = "TestSample", plot_title = "Box Plot of Expression"))
    dev.off()
    
    #Inputation
    set.seed(10)
    df_vst_i=f_imputation(obj_ref = obj_234_HTSeq, df_in = df_vst)
    
    #Add testing sample to reference daTaset for subtype prediction
    obj_=obj_merge(obj_in = obj_1821, df_in = df_vst_i, assay_name_in = "vst")
    
    #Draw UMAP plot
    obj_=run_umap(obj_in = obj_, out_label = "umap", n_neighbors = 10, variable_n = c(1058), feature_panel = "keyFeatures")
    umap_name <- paste(outdir,"/",samp_name,"_umap.pdf",sep="",collapse=NULL)
    pdf(file = umap_name, width = 7, height = 6)
    print(draw_DimPlot(obj_, group.by = "diag_raw", reduction = "umap", highlightLevel = "TestSample"))
    dev.off()
    
    #Run the selected prediction method
    if (mode == "phenograph") {
      df_out <- get_PhenoGraphPreds(obj_in = obj_, feature_panel = "keyFeatures", SampleLevel = "TestSample",
                                    neighbor_k = 10,
                                    variable_n_list = feature_ns
      )
    } else {
      df_out <- get_SVMPreds(models_svm, df_in = df_vst_i)
    }

    df_pred=df_out %>% mutate(N=sprintf("%04d",featureN))

    heatmap_name <- paste(outdir,"/",samp_name,"_prediction-heatmap.pdf",sep="",collapse=NULL)
    pdf(file = heatmap_name, width = 8, height = 6)
    print(gg_tilePlot(df_in = df_pred, x = "N", y = "method", var_col = "pred", x_tick_label_var = "featureN", title = "Prediction Heatmap"))
    dev.off()

    # Save Sample results (same summary functions MD-ALL's get_GEP_pred uses)
    new_row <- data.frame(id = samp_name, stringsAsFactors = FALSE)
    new_row[[paste0(col_prefix, "_pred")]] <- get_pred_result(df_out)
    new_row[[paste0(col_prefix, "_predScore")]] <- get_pred_score(df_out)
    new_row[[paste0(col_prefix, "_predLabel")]] <- get_pred_label(df_out)
    
    # Add the new row to df_listing
    df_results <- rbind(df_results, new_row)
    
    print(paste("Successfully processed:", samp_name))
    
  }, error = function(e) {
    # Error handler - this runs if any error occurs
    samp_name <- file_path_sans_ext(basename(file_path))
    failed_samples <<- c(failed_samples, samp_name)
    cat("ERROR processing", samp_name, ":", conditionMessage(e), "\n")
    cat("Skipping to next sample...\n\n")
    
    # Close any open PDF devices in case error occurred during plotting
    if (dev.cur() > 1) {
      dev.off()
    }
  })
  
}

#Save results as CSV (without row names, with column names; text fields are quoted so commas in labels are safe)
out_name <- paste(outdir,"/","MD-ALL_predictions.csv",sep="",collapse=NULL)
write.csv(df_results, out_name, row.names = FALSE)

# Report on failed samples
if (length(failed_samples) > 0) {
  cat("\n=== PROCESSING SUMMARY ===\n")
  cat("Successfully processed:", nrow(df_results), "samples\n")
  cat("Failed samples (", length(failed_samples), "):\n", sep="")
  cat(paste("  -", failed_samples, collapse="\n"), "\n")
  
  # Optionally save failed samples list
  failed_name <- paste(outdir,"/","failed_samples.txt",sep="",collapse=NULL)
  writeLines(failed_samples, failed_name)
  cat("\nFailed samples list saved to:", failed_name, "\n")
} else {
  cat("\nAll samples processed successfully!\n")
}