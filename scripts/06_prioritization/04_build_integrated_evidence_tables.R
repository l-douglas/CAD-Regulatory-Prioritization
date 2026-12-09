
# =============================================================================
# 04_build_integrated_evidence_tables.R
#
# Purpose:
#   Integrate fine-mapping, endothelial regulatory, and coronary artery eQTL
#   evidence into variant-level and variant-gene-level evidence tables.
#
# Inputs:
#   - variant_regulatory_overlap_summary.tsv
#   - cad_eqtl_association_matches.csv
#
# Outputs:
#   - integrated_variant_evidence.tsv
#   - integrated_variant_gene_evidence.tsv
#
# =============================================================================


# 1. Setup --------------------------------------------------------------------

library(data.table)

project_root <- getwd()

results_table_dir <- file.path(project_root, "results", "tables")
processed_data_dir <- file.path(project_root, "data", "processed")

# Confirm that the script is being run from the project root.
required_directories <- c(
  results_table_dir,
  processed_data_dir
)

if (!all(dir.exists(required_directories))) {
  stop("One or more expected project directories could not be found. ",
       "Run this script from the project root.")
}


# 2. Input paths ---------------------------------------------------------------

regulatory_file <- file.path(
  results_table_dir,
  "variant_regulatory_overlap_summary.tsv"
)

eqtl_file <- file.path(
  results_table_dir,
  "cad_eqtl_association_matches.csv"
)

input_files <- c(regulatory_file, eqtl_file)

if (!all(file.exists(input_files))) {
  stop(
    "Missing input file(s): ",
    paste(input_files[!file.exists(input_files)], collapse = ", ")
  )
}


# 3. Load input tables ---------------------------------------------------------

regulatory <- fread(regulatory_file)
eqtl <- fread(eqtl_file)


# 4. Initial input validation --------------------------------------------------

cat("\nInput dimensions:\n")
cat("Regulatory evidence:", nrow(regulatory), "rows x",
    ncol(regulatory), "columns\n")
cat("eQTL associations:", nrow(eqtl), "rows x",
    ncol(eqtl), "columns\n")

cat("\nRegulatory evidence columns:\n")
print(names(regulatory))

cat("\neQTL association columns:\n")
print(names(eqtl))


# 5. Key validation ------------------------------------------------------------

cat("\nRegulatory variant key:\n")
cat("Unique rsIDs:", uniqueN(regulatory$rsID), "\n")
cat("Missing rsIDs:", sum(is.na(regulatory$rsID)), "\n")

cat("\neQTL association keys:\n")
cat("Unique rsIDs:", uniqueN(eqtl$rsID), "\n")
cat("Unique genes:", uniqueN(eqtl$gene), "\n")
cat("Unique variant-gene pairs:",
    uniqueN(eqtl, by = c("rsID", "gene")), "\n")

cat("Missing rsIDs:", sum(is.na(eqtl$rsID)), "\n")
cat("Missing gene IDs:", sum(is.na(eqtl$gene)), "\n")

# Check for duplicate variant-gene pairs.
duplicate_eqtl_pairs <- eqtl[
  ,
  .N,
  by = .(rsID, gene)
][N > 1]

cat("Duplicate variant-gene pairs:",
    nrow(duplicate_eqtl_pairs), "\n")

if (uniqueN(regulatory$rsID) != nrow(regulatory)) {
  stop("Regulatory table does not contain exactly one row per variant.")
}

cat("PASS: Regulatory table contains one row per variant.\n")


# 6. Summarize eQTL evidence by variant ----------------------------------------

# Primary analysis: BH adjustment across all nonmissing
# CAD-matched meta-analysis p-values (18,417 associations).

eqtl[
  ,
  pval_meta_BH_primary := NA_real_
]

eqtl[
  !is.na(pval.meta),
  pval_meta_BH_primary := p.adjust(
    pval.meta,
    method = "BH"
  )
]

# Sensitivity analysis: BH adjustment across the full
# CAD-matched association family (19,331 records).

eqtl[
  ,
  pval_meta_BH_full_CAD := p.adjust(
    pval.meta,
    method = "BH",
    n = nrow(eqtl)
  )
]

# Summarize association coverage and FDR-supported associations per variant.

eqtl_variant_summary <- eqtl[
  ,
  .(
    eqtl_variant_present = TRUE,
    n_eqtl_genes = uniqueN(gene),
    n_eqtl_fdr_supported_primary = sum(
      pval_meta_BH_primary < 0.05,
      na.rm = TRUE
    ),
    n_eqtl_fdr_supported_full_CAD = sum(
      pval_meta_BH_full_CAD < 0.05,
      na.rm = TRUE
    )
  ),
  by = rsID
]

# Confirm the expected number of unique variants.

cat("\neQTL variant summary:\n")
cat("Unique variants:", nrow(eqtl_variant_summary), "\n")

cat("Primary FDR-supported associations:",
    sum(eqtl_variant_summary$n_eqtl_fdr_supported_primary), "\n")

cat("Full-family sensitivity-supported associations:",
    sum(eqtl_variant_summary$n_eqtl_fdr_supported_full_CAD), "\n")

cat("Variants with at least one primary FDR-supported association:",
    sum(eqtl_variant_summary$n_eqtl_fdr_supported_primary > 0), "\n")

cat("Variants with at least one sensitivity-supported association:",
    sum(eqtl_variant_summary$n_eqtl_fdr_supported_full_CAD > 0), "\n")

# Inspect the distribution of eQTL gene counts per variant.

cat("\nNumber of associated genes per variant:\n")
print(summary(eqtl_variant_summary$n_eqtl_genes))

# Inspect the distribution of primary FDR-supported associations per variant.

cat("\nPrimary FDR-supported associations per variant:\n")
print(table(eqtl_variant_summary$n_eqtl_fdr_supported_primary))

# Inspect the distribution of sensitivity-supported associations per variant.

cat("\nFull-family sensitivity-supported associations per variant:\n")
print(table(eqtl_variant_summary$n_eqtl_fdr_supported_full_CAD))


# 7. Join eQTL summary to regulatory evidence -------------------------------

integrated_variant <- merge(
  regulatory,
  eqtl_variant_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Variants absent from the eQTL dataset have zero associated genes
# and zero FDR-supported associations.
integrated_variant[
  is.na(eqtl_variant_present),
  `:=`(
    eqtl_variant_present = FALSE,
    n_eqtl_genes = 0L,
    n_eqtl_fdr_supported_primary = 0L,
    n_eqtl_fdr_supported_full_CAD = 0L
  )
]

# Confirm that the join preserved one row per CAD variant.
cat("\nIntegrated variant table:\n")
cat("Rows:", nrow(integrated_variant), "\n")
cat("Unique variants:", uniqueN(integrated_variant$rsID), "\n")
cat("Variants represented in eQTL dataset:",
    sum(integrated_variant$eqtl_variant_present), "\n")
cat("Variants absent from eQTL dataset:",
    sum(!integrated_variant$eqtl_variant_present), "\n")

if (
  nrow(integrated_variant) != nrow(regulatory) ||
  uniqueN(integrated_variant$rsID) != nrow(regulatory)
) {
  stop("Variant-level integration did not preserve one row per variant.")
}

cat("PASS: Variant-level integration preserved all CAD variants.\n")

candidate_classes <- c(
  "ATAC-seq only",
  "H3K27ac only",
  "Both ATAC-seq and H3K27ac"
)

regulatory_rsids <- regulatory[
  regulatory_overlap_class %chin% candidate_classes,
  unique(rsID)
]

eqtl_regulatory <- eqtl[
  rsID %chin% regulatory_rsids
]

cat("\nCorrected regulatory-candidate eQTL summary:\n")
cat("Regulatory candidates:", length(regulatory_rsids), "\n")
cat("eQTL association records:", nrow(eqtl_regulatory), "\n")
cat("Unique eQTL variants:", uniqueN(eqtl_regulatory$rsID), "\n")
cat("Unique variant-gene pairs:",
    uniqueN(eqtl_regulatory, by = c("rsID", "gene")), "\n")

cat("\nFull CAD-matched association family:\n")
cat("Records:", nrow(eqtl), "\n")
cat("Nonmissing meta P-values:", sum(!is.na(eqtl$pval.meta)), "\n")
cat("FDR-supported associations:",
    sum(eqtl$pval_meta_BH_all_CAD < 0.05, na.rm = TRUE), "\n")

cat("\nRegulatory-candidate subset:\n")
cat("Records:", nrow(eqtl_regulatory), "\n")
cat("FDR-supported associations:",
    sum(eqtl_regulatory$pval_meta_BH_all_CAD < 0.05, na.rm = TRUE), "\n")
cat("Variants with FDR-supported associations:",
    uniqueN(eqtl_regulatory[
      pval_meta_BH_all_CAD < 0.05,
      rsID
    ]), "\n")0

