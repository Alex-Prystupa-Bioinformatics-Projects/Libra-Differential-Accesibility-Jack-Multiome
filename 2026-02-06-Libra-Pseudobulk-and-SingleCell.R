# Source: converted from 2026-02-06-Libra-Pseudobulk.Rmd
# Purpose: Libra pseudobulk + single-cell DA runs for CTRL vs IMQ datasets

# Load Packages
library(Seurat)
library(dplyr)
library(DESeq2)
library(devtools)
library(glue)
devtools::load_all("/Users/aleksandrprystupa/Documents/Libra_scATAC_DE")

# Load Data
seu_obj_CTRL_D2 <- readRDS("../output/Annotated-Analysis/RDS/seu_obj_CTRL_vs_IMQ_D2.RDS")
seu_obj_CTRL_D6 <- readRDS("../output/Annotated-Analysis/RDS/seu_obj_CTRL_vs_IMQ_D6.RDS")
seu_obj_CTRL_D30 <- readRDS("../output/Annotated-Analysis/RDS/seu_obj_CTRL_vs_IMQ_D30.RDS")

# Set label order so positive LFC reflects higher signal in IMQ
seu_obj_CTRL_D2$Condition <- factor(seu_obj_CTRL_D2$Condition, levels = c("IMQ", "CTRL"))
seu_obj_CTRL_D6$Condition <- factor(seu_obj_CTRL_D6$Condition, levels = c("IMQ", "CTRL"))
seu_obj_CTRL_D30$Condition <- factor(seu_obj_CTRL_D30$Condition, levels = c("IMQ", "CTRL"))

# Fake Pseudobulk (for D6)
# Here we split JM85-D6-IMQ into 2 pseudo-samples
set.seed(1)

target <- "JM85-D6-IMQ"

# initialize as character (prevents NA from new factor levels)
seu_obj_CTRL_D6@meta.data$orig_ident_pseudo <- as.character(seu_obj_CTRL_D6@meta.data$orig.ident)

idx <- which(seu_obj_CTRL_D6@meta.data$orig.ident == target)

seu_obj_CTRL_D6@meta.data$orig_ident_pseudo[idx] <- ave(
  seu_obj_CTRL_D6@meta.data$Annotation_Broad_clean_names[idx],
  seu_obj_CTRL_D6@meta.data$Annotation_Broad_clean_names[idx],
  FUN = function(x) {
    n <- length(x)
    perm <- sample.int(n)
    half <- floor(n / 2)
    out <- rep(paste0(target, "-fake2"), n)
    out[perm[seq_len(half)]] <- paste0(target, "-fake1")
    out
  }
)

# quick check
table(seu_obj_CTRL_D6@meta.data$orig_ident_pseudo, useNA = "ifany")

# Fake Pseudobulk (for D2)
# Here we split JM97-D2-IMQ into 2 pseudo-samples
set.seed(1)

target <- "JM97-D2-IMQ"

# initialize as character (prevents NA from new factor levels)
seu_obj_CTRL_D2@meta.data$orig_ident_pseudo <- as.character(seu_obj_CTRL_D2@meta.data$orig.ident)

idx <- which(seu_obj_CTRL_D2@meta.data$orig.ident == target)

seu_obj_CTRL_D2@meta.data$orig_ident_pseudo[idx] <- ave(
  seu_obj_CTRL_D2@meta.data$Annotation_Broad_clean_names[idx],
  seu_obj_CTRL_D2@meta.data$Annotation_Broad_clean_names[idx],
  FUN = function(x) {
    n <- length(x)
    perm <- sample.int(n)
    half <- floor(n / 2)
    out <- rep(paste0(target, "-fake2"), n)
    out[perm[seq_len(half)]] <- paste0(target, "-fake1")
    out
  }
)

# quick check
table(seu_obj_CTRL_D2@meta.data$orig_ident_pseudo, useNA = "ifany")

# Run Libra pseudobulk
# Note: DESeq2 typically reports BH-adjusted values; Libra standardizes p_val_adj with BH in run_de output.
pseudo_bulk_CTRL_vs_D2_fake <- run_de(
  seu_obj_CTRL_D2,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  replicate_col = "orig_ident_pseudo",
  de_family = "pseudobulk",
  de_method = "DESeq2",
  de_type = "Wald",
  input_type = "scATAC"
)

pseudo_bulk_CTRL_vs_D6 <- run_de(
  seu_obj_CTRL_D6,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  replicate_col = "orig.ident",
  de_family = "pseudobulk",
  de_method = "DESeq2",
  de_type = "Wald",
  input_type = "scATAC"
)

pseudo_bulk_CTRL_vs_D6_fake <- run_de(
  seu_obj_CTRL_D6,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  replicate_col = "orig_ident_pseudo",
  de_family = "pseudobulk",
  de_method = "DESeq2",
  de_type = "Wald",
  input_type = "scATAC"
)

pseudo_bulk_CTRL_vs_D30 <- run_de(
  seu_obj_CTRL_D30,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  replicate_col = "orig.ident",
  de_family = "pseudobulk",
  de_method = "DESeq2",
  de_type = "Wald",
  input_type = "scATAC"
)

# Run Libra single-cell DA methods (D2, D6, D30) with TFIDF normalization
# Note: latent_vars is meaningful for LR; Wilcoxon does not model covariates.

wilcox_CTRL_vs_D2 <- run_de(
  seu_obj_CTRL_D2,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "wilcox",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

wilcox_CTRL_vs_D6 <- run_de(
  seu_obj_CTRL_D6,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "wilcox",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

wilcox_CTRL_vs_D30 <- run_de(
  seu_obj_CTRL_D30,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "wilcox",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

LR_CTRL_vs_D2 <- run_de(
  seu_obj_CTRL_D2,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "LR",
  latent_vars = "nCount_peaks",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

LR_CTRL_vs_D6 <- run_de(
  seu_obj_CTRL_D6,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "LR",
  latent_vars = "nCount_peaks",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

LR_CTRL_vs_D30 <- run_de(
  seu_obj_CTRL_D30,
  cell_type_col = "Annotation_Broad_clean_names",
  label_col = "Condition",
  de_family = "singlecell",
  de_method = "LR",
  latent_vars = "nCount_peaks",
  normalization = "TFIDF",
  input_type = "scATAC",
  replicate_col = "orig.ident"
)

# Save outputs
dir.create("output", showWarnings = FALSE, recursive = TRUE)

saveRDS(pseudo_bulk_CTRL_vs_D2_fake, "output/pseudo_bulk_CTRL_vs_D2_fake.rds")
saveRDS(pseudo_bulk_CTRL_vs_D6, "output/pseudo_bulk_CTRL_vs_D6.rds")
saveRDS(pseudo_bulk_CTRL_vs_D6_fake, "output/pseudo_bulk_CTRL_vs_D6_fake.rds")
saveRDS(pseudo_bulk_CTRL_vs_D30, "output/pseudo_bulk_CTRL_vs_D30.rds")

saveRDS(wilcox_CTRL_vs_D2, "output/wilcox_CTRL_vs_D2_tfidf.rds")
saveRDS(wilcox_CTRL_vs_D6, "output/wilcox_CTRL_vs_D6_tfidf.rds")
saveRDS(wilcox_CTRL_vs_D30, "output/wilcox_CTRL_vs_D30_tfidf.rds")

saveRDS(LR_CTRL_vs_D2, "output/LR_CTRL_vs_D2_tfidf.rds")
saveRDS(LR_CTRL_vs_D6, "output/LR_CTRL_vs_D6_tfidf.rds")
saveRDS(LR_CTRL_vs_D30, "output/LR_CTRL_vs_D30_tfidf.rds")
