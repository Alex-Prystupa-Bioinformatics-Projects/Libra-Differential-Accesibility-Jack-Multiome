#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop(
    paste0(
      "Usage: Rscript scripts/run_libra_job.R <input_rds> <job_key> <output_rds>\n",
      "job_key options: pseudo_d2_fake, pseudo_d6, pseudo_d6_fake, pseudo_d30, ",
      "wilcox_tfidf, lr_tfidf"
    ),
    call. = FALSE
  )
}

input_rds <- args[[1]]
job_key <- args[[2]]
output_rds <- args[[3]]

libra_src <- Sys.getenv("LIBRA_SRC", unset = "")
if (libra_src == "") {
  stop("Please set LIBRA_SRC to your patched Libra source directory.", call. = FALSE)
}

cat("R version:", R.version.string, "\n")
cat("LIBRA_SRC:", libra_src, "\n")
cat("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Working dir:", getwd(), "\n")
cat("Input RDS:", input_rds, "\n")
cat("Job key:", job_key, "\n")
cat("Output RDS:", output_rds, "\n")
cat("Rscript path:", Sys.which("Rscript"), "\n")
cat(".libPaths():\n")
print(.libPaths())

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(dplyr)
  library(DESeq2)
  library(devtools)
})

devtools::load_all(libra_src, quiet = TRUE)
cat("Loaded packages:\n")
cat("  Matrix:", as.character(utils::packageVersion("Matrix")), " @ ", find.package("Matrix"), "\n")
cat("  Seurat:", as.character(utils::packageVersion("Seurat")), "\n")
cat("  DESeq2:", as.character(utils::packageVersion("DESeq2")), "\n")
cat("  devtools:", as.character(utils::packageVersion("devtools")), "\n")
cat("  Libra (source):", as.character(utils::packageVersion("Libra")), "\n")

cell_type_col <- "Annotation_Broad_clean_names"
label_col <- "Condition"

add_fake_replicates <- function(seu, target, cell_type_col) {
  set.seed(1)
  seu@meta.data$orig_ident_pseudo <- as.character(seu@meta.data$orig.ident)
  idx <- which(seu@meta.data$orig.ident == target)

  seu@meta.data$orig_ident_pseudo[idx] <- ave(
    seu@meta.data[[cell_type_col]][idx],
    seu@meta.data[[cell_type_col]][idx],
    FUN = function(x) {
      n <- length(x)
      perm <- sample.int(n)
      half <- floor(n / 2)
      out <- rep(paste0(target, "-fake2"), n)
      out[perm[seq_len(half)]] <- paste0(target, "-fake1")
      out
    }
  )
  seu
}

seu <- readRDS(input_rds)
if (label_col %in% colnames(seu@meta.data)) {
  seu@meta.data[[label_col]] <- factor(seu@meta.data[[label_col]], levels = c("IMQ", "CTRL"))
}
cat("Seurat object loaded.\n")
cat("  Cells:", ncol(seu), "\n")
cat("  Features:", nrow(seu), "\n")
cat("  Meta rows:", nrow(seu@meta.data), "\n")
cat("  Meta has orig.ident:", "orig.ident" %in% colnames(seu@meta.data), "\n")
cat("  Meta has Condition:", label_col %in% colnames(seu@meta.data), "\n")
cat("  Meta has nCount_peaks:", "nCount_peaks" %in% colnames(seu@meta.data), "\n")
if (label_col %in% colnames(seu@meta.data)) {
  cat("Condition counts:\n")
  print(table(seu@meta.data[[label_col]], useNA = "ifany"))
}
if (cell_type_col %in% colnames(seu@meta.data)) {
  cat("Number of cell types:", length(unique(seu@meta.data[[cell_type_col]])), "\n")
}

res <- switch(
  job_key,
  pseudo_d2_fake = {
    seu <- add_fake_replicates(seu, target = "JM97-D2-IMQ", cell_type_col = cell_type_col)
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      replicate_col = "orig_ident_pseudo",
      de_family = "pseudobulk",
      de_method = "DESeq2",
      de_type = "Wald",
      input_type = "scATAC"
    )
  },
  pseudo_d6 = {
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      replicate_col = "orig.ident",
      de_family = "pseudobulk",
      de_method = "DESeq2",
      de_type = "Wald",
      input_type = "scATAC"
    )
  },
  pseudo_d6_fake = {
    seu <- add_fake_replicates(seu, target = "JM85-D6-IMQ", cell_type_col = cell_type_col)
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      replicate_col = "orig_ident_pseudo",
      de_family = "pseudobulk",
      de_method = "DESeq2",
      de_type = "Wald",
      input_type = "scATAC"
    )
  },
  pseudo_d30 = {
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      replicate_col = "orig.ident",
      de_family = "pseudobulk",
      de_method = "DESeq2",
      de_type = "Wald",
      input_type = "scATAC"
    )
  },
  wilcox_tfidf = {
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      de_family = "singlecell",
      de_method = "wilcox",
      normalization = "TFIDF",
      input_type = "scATAC",
      replicate_col = "orig.ident"
    )
  },
  lr_tfidf = {
    run_de(
      seu,
      cell_type_col = cell_type_col,
      label_col = label_col,
      de_family = "singlecell",
      de_method = "LR",
      latent_vars = "nCount_peaks",
      normalization = "TFIDF",
      input_type = "scATAC",
      replicate_col = "orig.ident"
    )
  },
  stop(paste("Unknown job_key:", job_key), call. = FALSE)
)

dir.create(dirname(output_rds), recursive = TRUE, showWarnings = FALSE)
cat("Result rows:", nrow(res), " cols:", ncol(res), "\n")
cat("Result columns:\n")
print(colnames(res))
saveRDS(res, output_rds)
cat("Saved:", output_rds, "\n")
