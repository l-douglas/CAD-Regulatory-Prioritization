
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

cat("Primary FDR-supported associations:",
    sum(eqtl$pval_meta_BH_primary < 0.05, na.rm = TRUE), "\n")

cat("Full-CAD sensitivity FDR-supported associations:",
    sum(eqtl$pval_meta_BH_full_CAD < 0.05, na.rm = TRUE), "\n")

cat("\nRegulatory-candidate subset:\n")
cat("Records:", nrow(eqtl_regulatory), "\n")

cat("Primary FDR-supported associations:",
    sum(eqtl_regulatory$pval_meta_BH_primary < 0.05, na.rm = TRUE), "\n")

cat("Full-CAD sensitivity FDR-supported associations:",
    sum(eqtl_regulatory$pval_meta_BH_full_CAD < 0.05, na.rm = TRUE), "\n")
cat("Variants with primary FDR-supported associations:",
    uniqueN(eqtl_regulatory[
      pval_meta_BH_primary < 0.05,
      rsID
    ]), "\n")

cat("Variants with full-family sensitivity FDR support:",
    uniqueN(eqtl_regulatory[
      pval_meta_BH_full_CAD < 0.05,
      rsID
    ]), "\n")

# 8. Validate and export integrated variant-level evidence --------------------

cat("\nVariant-level evidence validation:\n")

# Confirm that all CAD credible-set variants are retained.
stopifnot(
  nrow(integrated_variant) == 1514L,
  uniqueN(integrated_variant$rsID) == 1514L,
  !anyNA(integrated_variant$rsID)
)

# Confirm eQTL coverage.
stopifnot(
  sum(integrated_variant$eqtl_variant_present) == 1346L,
  sum(!integrated_variant$eqtl_variant_present) == 168L,
  !anyNA(integrated_variant$eqtl_variant_present)
)

# Confirm that eQTL summary fields are populated for every variant.
stopifnot(
  !anyNA(integrated_variant$n_eqtl_genes),
  !anyNA(integrated_variant$n_eqtl_fdr_supported_primary),
  !anyNA(integrated_variant$n_eqtl_fdr_supported_full_CAD)
)

# Confirm that the FDR-supported association totals agree with
# the full CAD-matched eQTL association family.
stopifnot(
  sum(integrated_variant$n_eqtl_fdr_supported_primary) == 425L,
  sum(integrated_variant$n_eqtl_fdr_supported_full_CAD) == 423L
)

# Confirm regulatory-candidate counts and their FDR-supported associations.
integrated_variant_candidates <- integrated_variant[
  regulatory_overlap_class %chin% candidate_classes
]

stopifnot(
  nrow(integrated_variant_candidates) == 172L,
  sum(integrated_variant_candidates$n_eqtl_fdr_supported_primary) == 46L,
  sum(integrated_variant_candidates$n_eqtl_fdr_supported_full_CAD) == 45L
)

# Report the evidence coverage in the integrated table.
cat("Total CAD variants:", nrow(integrated_variant), "\n")
cat("Variants with eQTL records:",
    sum(integrated_variant$eqtl_variant_present), "\n")
cat("Variants without eQTL records:",
    sum(!integrated_variant$eqtl_variant_present), "\n")
cat("Regulatory candidates:", nrow(integrated_variant_candidates), "\n")

cat("Primary FDR-supported associations:",
    sum(integrated_variant$n_eqtl_fdr_supported_primary), "\n")
cat("Full-CAD sensitivity-supported associations:",
    sum(integrated_variant$n_eqtl_fdr_supported_full_CAD), "\n")

cat("\nRegulatory overlap classes:\n")
print(table(integrated_variant$regulatory_overlap_class, useNA = "ifany"))

cat("\nPASS: Integrated variant-level evidence validation completed.\n")

# Export the complete variant-level evidence table.
variant_evidence_output <- file.path(
  results_table_dir,
  "integrated_variant_evidence.tsv"
)

fwrite(
  integrated_variant,
  variant_evidence_output,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

cat("\nExported variant-level evidence table:\n")
cat(variant_evidence_output, "\n")
cat("Dimensions:", nrow(integrated_variant), "rows x",
    ncol(integrated_variant), "columns\n")

# 9. Build integrated variant-gene evidence table ------------------------------

# Confirm that the fine-mapping fields agree between the
# eQTL association records and the variant-level evidence table.

variant_match_index <- match(
  eqtl_regulatory$rsID,
  integrated_variant$rsID
)

stopifnot(
  !anyNA(variant_match_index),
  isTRUE(all.equal(
    eqtl_regulatory$PPA,
    integrated_variant$PPA[variant_match_index],
    check.attributes = FALSE
  )),
  isTRUE(all.equal(
    eqtl_regulatory$FGWAS_region,
    integrated_variant$FGWAS_region[variant_match_index],
    check.attributes = FALSE
  ))
)

cat("\nPASS: Fine-mapping fields agree between input tables.\n")

# Prepare variant-level context.
# PPA and FGWAS_region are excluded because they are already
# present in the eQTL association records.

variant_context_columns <- setdiff(
  names(integrated_variant),
  c("PPA", "FGWAS_region")
)

variant_context <- integrated_variant[
  ,
  ..variant_context_columns
]

# Join variant-level evidence to the regulatory-candidate
# variant-gene association records.

integrated_variant_gene <- merge(
  eqtl_regulatory,
  variant_context,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

cat("\nIntegrated variant-gene table:\n")
cat("Rows:", nrow(integrated_variant_gene), "\n")
cat("Columns:", ncol(integrated_variant_gene), "\n")
cat("Unique variants:", uniqueN(integrated_variant_gene$rsID), "\n")
cat("Unique genes:", uniqueN(integrated_variant_gene$gene), "\n")
cat("Unique variant-gene pairs:",
    uniqueN(integrated_variant_gene, by = c("rsID", "gene")), "\n")

# Derive FDR-support indicators from adjusted meta-analysis p-values.

integrated_variant_gene[
  ,
  fdr_supported_primary :=
    !is.na(pval_meta_BH_primary) & pval_meta_BH_primary < 0.05
]

integrated_variant_gene[
  ,
  fdr_supported_full_CAD :=
    !is.na(pval_meta_BH_full_CAD) & pval_meta_BH_full_CAD < 0.05
]

cat("\nFDR-supported variant-gene associations:\n")
cat("Primary:",
    sum(integrated_variant_gene$fdr_supported_primary), "\n")
cat("Full-CAD sensitivity:",
    sum(integrated_variant_gene$fdr_supported_full_CAD), "\n")

cat("\nDistinct supported variants:\n")
cat("Primary:",
    uniqueN(integrated_variant_gene[
      fdr_supported_primary == TRUE, rsID
    ]), "\n")
cat("Full-CAD sensitivity:",
    uniqueN(integrated_variant_gene[
      fdr_supported_full_CAD == TRUE, rsID
    ]), "\n")

# 10. Validate integrated variant-gene evidence -------------------------------

cat("\nIntegrated variant-gene validation:\n")

# Confirm dimensions and pair uniqueness.
stopifnot(
  nrow(integrated_variant_gene) == nrow(eqtl_regulatory),
  uniqueN(integrated_variant_gene,
          by = c("rsID", "gene")) == nrow(integrated_variant_gene),
  !anyNA(integrated_variant_gene$rsID),
  !anyNA(integrated_variant_gene$gene)
)

# Confirm all rows represent regulatory candidates with
# observed eQTL associations.
stopifnot(
  all(integrated_variant_gene$eqtl_variant_present),
  all(integrated_variant_gene$regulatory_overlap_class %chin%
        candidate_classes)
)

# Confirm expected FDR-supported association totals.
stopifnot(
  sum(integrated_variant_gene$fdr_supported_primary) == 46L,
  sum(integrated_variant_gene$fdr_supported_full_CAD) == 45L
)

# Confirm expected numbers of distinct FDR-supported variants.
stopifnot(
  uniqueN(integrated_variant_gene[
    fdr_supported_primary == TRUE, rsID
  ]) == 39L,
  uniqueN(integrated_variant_gene[
    fdr_supported_full_CAD == TRUE, rsID
  ]) == 38L
)

cat("PASS: Pair uniqueness and identifiers.\n")
cat("PASS: All rows have regulatory and eQTL evidence.\n")
cat("PASS: Primary and sensitivity FDR totals.\n")

cat("\nFDR-supported variant-gene associations:\n")
cat("Primary:", sum(integrated_variant_gene$fdr_supported_primary), "\n")
cat("Full-CAD sensitivity:",
    sum(integrated_variant_gene$fdr_supported_full_CAD), "\n")

# 11. Export integrated variant-gene evidence -------------------------------

variant_gene_output <- file.path(
  results_table_dir,
  "integrated_variant_gene_evidence.tsv"
)

fwrite(
  integrated_variant_gene,
  variant_gene_output,
  sep = "\t",
  na = "NA"
)

cat("\nExported integrated variant-gene evidence:\n")
cat(variant_gene_output, "\n")

