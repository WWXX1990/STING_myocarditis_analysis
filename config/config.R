# config/config.R

PROJECT_ROOT <- normalizePath(getwd(), mustWork = FALSE)
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")
TABLES_DIR   <- file.path(PROJECT_ROOT, "tables")
LOGS_DIR     <- file.path(PROJECT_ROOT, "logs")
OBJECTS_DIR  <- file.path(PROJECT_ROOT, "objects")

for (dd in c(DATA_DIR, RESULTS_DIR, FIGURES_DIR, TABLES_DIR, LOGS_DIR, OBJECTS_DIR)) {
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
}

PATH_GSE228597_TISSUE_H5AD <- file.path(DATA_DIR, "GSE228597_combined_tissue_data.h5ad")
PATH_GSE227437_RAW         <- file.path(DATA_DIR, "GSE227437_RAW")
PATH_IMVIGOR_TAR           <- file.path(DATA_DIR, "IMvigor210CoreBiologies_1.0.0.tar.gz")
PATH_IMVIGOR_EXTRACT       <- file.path(DATA_DIR, "IMvigor210_extracted")

set.seed(42)

required_cran <- c(
  "ggplot2", "ggpubr", "dplyr", "tidyr", "tibble", "readr", "stringr",
  "patchwork", "ggrepel", "pheatmap", "survival", "survminer", "Matrix"
)

required_bioc <- c(
  "zellkonverter", "SingleCellExperiment", "HDF5Array", "GEOquery",
  "GSVA", "clusterProfiler", "org.Hs.eg.db", "hgu133plus2.db",
  "mogene10sttranscriptcluster.db", "AnnotationDbi", "Biobase"
)

required_other <- c("Seurat", "CellChat", "scTenifoldKnk")

safe_library <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is not installed. Please install it before running this script.", pkg))
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

safe_package_version <- function(pkg) {
  if (pkg == "R") return(paste(R.version$major, R.version$minor, sep = "."))
  if (requireNamespace(pkg, quietly = TRUE)) return(as.character(utils::packageVersion(pkg)))
  return(NA_character_)
}

write_session_info <- function(prefix = "sessionInfo") {
  writeLines(capture.output(sessionInfo()), file.path(LOGS_DIR, paste0(prefix, ".txt")))
}

get_assay_data_compat <- function(obj, assay = "RNA", layer_or_slot = "data") {
  out <- tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = layer_or_slot),
    error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = layer_or_slot)
  )
  out
}

pick_col <- function(metadata, candidates, required = TRUE) {
  hit <- intersect(candidates, colnames(metadata))
  if (length(hit) > 0) return(hit[1])
  if (required) stop("None of these metadata columns were found: ", paste(candidates, collapse = ", "))
  return(NA_character_)
}

run_ssgsea <- function(expr_mat, gene_sets) {
  if (!requireNamespace("GSVA", quietly = TRUE)) stop("GSVA is required.")
  tryCatch(
    {
      param <- GSVA::ssgseaParam(expr_mat, gene_sets)
      GSVA::gsva(param)
    },
    error = function(e) {
      GSVA::gsva(expr_mat, gene_sets, method = "ssgsea", verbose = FALSE)
    }
  )
}

save_pdf_png <- function(plot, filename_base, width, height, dpi = 600) {
  ggplot2::ggsave(file.path(FIGURES_DIR, paste0(filename_base, ".pdf")),
                  plot = plot, width = width, height = height, device = cairo_pdf)
  ggplot2::ggsave(file.path(FIGURES_DIR, paste0(filename_base, ".png")),
                  plot = plot, width = width, height = height, dpi = dpi)
}

GENESETS <- list(
  cardiac_STING_myeloid_human = c("TMEM173", "STING1", "IL1B", "CCL2", "CXCL9", "CXCL10", "MIF"),
  tumor_cytotoxicity_human = c("CD8A", "GZMA", "GZMB", "PRF1", "IFNG"),
  pathogenic_CD8_human = c("CD8A", "GZMB", "CX3CR1", "PRF1", "IFNG", "CXCR3", "NKG7"),
  chemokine_MNP_human = c("CXCL9", "CXCL10", "CCL2", "IL1B", "TNF", "NLRP3", "CD68"),
  STING_activation_ISG_human = c("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "IRF7"),
  GSE35182_STING_chemokine_mouse = c("Ccl2", "Cxcl10", "Cxcl9", "Il1b", "Tmem173", "Mif"),
  GSE227437_myeloid_markers_mouse = c("Cd68", "Adgre1", "Csf1r"),
  GSE227437_Cxcl9_Cxcl10_mouse = c("Cxcl9", "Cxcl10"),
  scTenifold_protected_core = c("TMEM173", "CCL2", "IL1B", "TNF", "NLRP3", "CCL5",
                                "CXCL9", "CXCL10", "CASP1", "GZMB", "PRF1", "IFNG",
                                "NKG7", "CX3CR1", "TCF7", "GNLY", "XBP1", "DDIT3", "ATF4"),
  scTenifold_heatmap_panel = c("CXCL9", "CXCL10", "CCL2", "CCL5", "IL1B", "TNF",
                               "NLRP3", "CASP1", "GZMB", "PRF1", "NKG7", "IFNG", "GNLY"),
  GSE228597_marker_panel = c("NLRP3", "IL1B", "TNF", "IL6", "CXCL9", "CXCL10",
                             "CCL3", "CCL4", "CD80", "CD86", "TMEM173", "CGAS")
)
