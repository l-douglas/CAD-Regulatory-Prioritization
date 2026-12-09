# ============================================================
# 02_characterize_eqtl_evidence.R
#
# Purpose:
# Characterize coronary artery eQTL evidence for CAD-associated
# regulatory-overlap variants.
#
# Primary inputs:
#   - cad_eqtl_association_matches.csv
#   - variant_regulatory_overlap_summary.tsv
#
# Primary objectives:
#   1. Characterize eQTL coverage among regulatory candidates.
#   2. Summarize association significance and effect sizes.
#   3. Identify implicated genes and variant-gene relationships.
#   4. Compare evidence across regulatory-overlap classes.
#   5. Examine high-priority candidates in greater detail.
#
# ============================================================

# 1. Load required packages

library(data.table)

# 2. Define project paths

project_root <- normalizePath(".")

results_table_dir <- file.path(
  project_root,
  "results",
  "tables"
)

# 3. Define input files

eqtl_matches_file <- file.path(
  results_table_dir,
  "cad_eqtl_association_matches.csv"
)

regulatory_summary_file <- file.path(
  results_table_dir,
  "variant_regulatory_overlap_summary.tsv"
)

# 4. Validate input files

stopifnot(
  file.exists(eqtl_matches_file),
  file.exists(regulatory_summary_file)
)

# 5. Inspect input schemas

eqtl_header <- fread(
  eqtl_matches_file,
  nrows = 0
)

regulatory_header <- fread(
  regulatory_summary_file,
  nrows = 0
)

cat("\n--- eQTL association table ---\n")
print(names(eqtl_header))

cat("\n--- Regulatory overlap summary ---\n")
print(names(regulatory_header))


# 6. Load input datasets

eqtl_matches <- fread(eqtl_matches_file)

regulatory_summary <- fread(regulatory_summary_file)

# 7. Identify regulatory-overlap candidates

regulatory_candidates <- regulatory_summary[
  regulatory_overlap_class %chin% c(
    "ATAC-seq only",
    "H3K27ac only",
    "Both ATAC-seq and H3K27ac"
  )
]

# 8. Validate input datasets

stopifnot(
  nrow(eqtl_matches) == 19331L,
  uniqueN(eqtl_matches$rsID) == 1346L,
  nrow(regulatory_summary) == 1514L,
  uniqueN(regulatory_summary$rsID) == 1514L,
  nrow(regulatory_candidates) == 172L,
  uniqueN(regulatory_candidates$rsID) == 172L
)

# 9. Extract regulatory-candidate eQTL associations

regulatory_support_cols <- c(
  "rsID",
  "regulatory_overlap_class",
  "n_atac_samples_supported",
  "n_h3k27ac_samples_supported"
)

eqtl_regulatory <- merge(
  eqtl_matches,
  regulatory_candidates[, ..regulatory_support_cols],
  by = "rsID",
  all = FALSE,
  sort = FALSE
)

# 10. Initial reconciliation checks

cat("\n--- eQTL association inventory ---\n")

cat("Total CAD-matched eQTL associations:", nrow(eqtl_matches), "\n")
cat("Unique CAD variants in eQTL data:", uniqueN(eqtl_matches$rsID), "\n")

cat("\n--- Regulatory candidate eQTL coverage ---\n")

cat("Total regulatory candidates:", nrow(regulatory_candidates), "\n")
cat("Regulatory candidates with eQTL associations:",
    uniqueN(eqtl_regulatory$rsID), "\n")
cat("eQTL association records for regulatory candidates:",
    nrow(eqtl_regulatory), "\n")

cat("\n--- Regulatory class distribution ---\n")

print(
  regulatory_candidates[
    ,
    .(n_variants = .N),
    by = regulatory_overlap_class
  ][order(regulatory_overlap_class)]
)

cat("\n--- eQTL associations by regulatory class ---\n")

print(
  eqtl_regulatory[
    ,
    .(
      n_variants = uniqueN(rsID),
      n_associations = .N,
      n_unique_genes = uniqueN(gene)
    ),
    by = regulatory_overlap_class
  ][order(regulatory_overlap_class)]
)

# 11. Validate candidate matching

stopifnot(
  all(eqtl_regulatory$rsID %chin% regulatory_candidates$rsID),
  uniqueN(eqtl_regulatory$rsID) <= nrow(regulatory_candidates)
)


# ============================================================
# 12. Characterize eQTL association data quality
# ============================================================

eqtl_numeric_cols <- c(
  "pval.meta",
  "bhat.meta",
  "se.meta",
  "pval.trc",
  "pval.asc"
)

cat("\n--- eQTL field missingness and validity ---\n")

eqtl_field_qc <- rbindlist(
  lapply(eqtl_numeric_cols, function(field) {
    
    x <- eqtl_regulatory[[field]]
    
    list(
      field = field,
      n_records = length(x),
      n_missing = sum(is.na(x)),
      n_nonmissing = sum(!is.na(x)),
      n_nonfinite = sum(!is.na(x) & !is.finite(x)),
      n_below_zero = sum(x < 0, na.rm = TRUE),
      n_above_one = if (grepl("^pval", field)) {
        sum(x > 1, na.rm = TRUE)
      } else {
        NA_integer_
      }
    )
  })
)

print(eqtl_field_qc)

# ============================================================
# 13. Summarize variant-gene relationship coverage
# ============================================================

cat("\n--- Variant-gene relationship inventory ---\n")

cat(
  "Unique variant-gene pairs:",
  uniqueN(eqtl_regulatory, by = c("rsID", "gene")),
  "\n"
)

cat(
  "Unique Ensembl genes:",
  uniqueN(eqtl_regulatory$gene),
  "\n"
)

cat(
  "Unique gene symbols:",
  uniqueN(eqtl_regulatory$gene_name),
  "\n"
)

cat(
  "Variant-gene pairs with missing gene IDs:",
  sum(is.na(eqtl_regulatory$gene) | eqtl_regulatory$gene == ""),
  "\n"
)

cat("\n--- Duplicate variant-gene pairs ---\n")

variant_gene_counts <- eqtl_regulatory[
  ,
  .(n_records = .N),
  by = .(rsID, gene)
]

duplicate_variant_gene_pairs <- variant_gene_counts[
  n_records > 1
]

if (nrow(duplicate_variant_gene_pairs) > 0) {
  print(
    duplicate_variant_gene_pairs[
      ,
      .(
        n_variant_gene_pairs = .N,
        max_records_per_pair = max(n_records)
      )
    ]
  )
} else {
  cat("No duplicate variant-gene pairs detected.\n")
}

# ============================================================
# 14. Association counts per regulatory candidate
# ============================================================

cat("\n--- Association counts per variant ---\n")

associations_per_variant <- eqtl_regulatory[
  ,
  .(n_associations = .N),
  by = .(rsID, regulatory_overlap_class)
]

print(
  associations_per_variant[
    ,
    .(
      n_variants = .N,
      min_associations = min(n_associations),
      median_associations = median(n_associations),
      mean_associations = mean(n_associations),
      max_associations = max(n_associations)
    ),
    by = regulatory_overlap_class
  ][order(regulatory_overlap_class)]
)

# ============================================================
# 15. Characterize meta-analysis p-value distribution
# ============================================================

meta_pval_summary <- eqtl_regulatory[
  !is.na(pval.meta),
  .(
    n_associations = .N,
    min_p = min(pval.meta),
    q25 = quantile(pval.meta, 0.25),
    median_p = median(pval.meta),
    mean_p = mean(pval.meta),
    q75 = quantile(pval.meta, 0.75),
    max_p = max(pval.meta)
  )
]

cat("\n--- Meta-analysis p-value distribution ---\n")
print(meta_pval_summary)

# Count associations at conventional p-value thresholds

meta_pval_thresholds <- c(
  0.05,
  0.01,
  0.001,
  1e-4,
  1e-5,
  5e-8
)

meta_pval_counts <- rbindlist(
  lapply(meta_pval_thresholds, function(threshold) {
    
    significant <- eqtl_regulatory[
      !is.na(pval.meta) & pval.meta < threshold
    ]
    
    list(
      threshold = threshold,
      n_associations = nrow(significant),
      n_variants = uniqueN(significant$rsID),
      n_genes = uniqueN(significant$gene)
    )
  })
)

cat("\n--- Meta-analysis p-value threshold counts ---\n")
print(meta_pval_counts)


# ============================================================
# 16. Multiple-testing adjustment
# ============================================================

# Primary analysis: all CAD-matched associations with
# nonmissing meta-analysis p-values

eqtl_matches[
  ,
  pval_meta_BH_primary := NA_real_
]

eqtl_matches[
  !is.na(pval.meta),
  pval_meta_BH_primary := p.adjust(
    pval.meta,
    method = "BH"
  )
]

# Sensitivity analysis: full CAD-matched association family
# (19,331 records, including records with missing p-values)

eqtl_matches[
  ,
  pval_meta_BH_full_CAD := p.adjust(
    pval.meta,
    method = "BH",
    n = nrow(eqtl_matches)
  )
]

# Transfer both adjustments to the regulatory subset

eqtl_regulatory <- merge(
  eqtl_regulatory,
  eqtl_matches[
    ,
    .(
      rsID,
      gene,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD
    )
  ],
  by = c("rsID", "gene"),
  all.x = TRUE,
  sort = FALSE
)

# Summarize adjusted significance

fdr_summary <- data.table(
  adjustment_scope = c(
    "All CAD-matched associations: nonmissing p-values",
    "All CAD-matched associations: full family"
  ),
  n_fdr_005 = c(
    sum(eqtl_regulatory$pval_meta_BH_primary < 0.05, na.rm = TRUE),
    sum(eqtl_regulatory$pval_meta_BH_full_CAD < 0.05, na.rm = TRUE)
  ),
  n_variants_fdr_005 = c(
    uniqueN(eqtl_regulatory[
      pval_meta_BH_primary < 0.05,
      rsID
    ]),
    uniqueN(eqtl_regulatory[
      pval_meta_BH_full_CAD < 0.05,
      rsID
    ])
  ),
  n_genes_fdr_005 = c(
    uniqueN(eqtl_regulatory[
      pval_meta_BH_primary < 0.05,
      gene
    ]),
    uniqueN(eqtl_regulatory[
      pval_meta_BH_full_CAD < 0.05,
      gene
    ])
  )
)

cat("\n--- BH-adjusted eQTL evidence ---\n")
print(fdr_summary)


# ============================================================
# 17. FDR-supported associations by regulatory class
# ============================================================

fdr_class_summary <- eqtl_regulatory[
  ,
  .(
    n_associations = sum(
      pval_meta_BH_primary < 0.05,
      na.rm = TRUE
    ),
    n_variants = uniqueN(
      rsID[pval_meta_BH_primary < 0.05]
    ),
    n_genes = uniqueN(
      gene[pval_meta_BH_primary < 0.05]
    )
  ),
  by = regulatory_overlap_class
]

cat("\n--- FDR-supported associations by regulatory class ---\n")
print(fdr_class_summary)

# ============================================================
# 18. Inventory FDR-supported variant-gene relationships
# ============================================================

fdr_supported_pairs <- eqtl_regulatory[
  !is.na(pval_meta_BH_primary) &
    pval_meta_BH_primary < 0.05
][
  order(pval_meta_BH_primary),
  .(
    rsID,
    FGWAS_region,
    PPA,
    gene,
    gene_name,
    pval.meta,
    pval_meta_BH_primary,
    pval_meta_BH_full_CAD,
    bhat.meta,
    se.meta,
    method.meta,
    pval.trc,
    pval.asc,
    regulatory_overlap_class
  )
]

cat("\n--- FDR-supported variant-gene relationships ---\n")
print(fdr_supported_pairs)

# Export for subsequent candidate review

fwrite(
  fdr_supported_pairs,
  file.path(
    results_table_dir,
    "regulatory_candidate_fdr_supported_eqtls.tsv"
  ),
  sep = "\t"
)


# ============================================================
# 19. Reconcile FDR-supported variant counts
# ============================================================

cat("\n--- Overall unique FDR-supported variants ---\n")
cat(
  uniqueN(fdr_supported_pairs$rsID),
  "\n"
)

cat("\n--- Unique variants by regulatory class ---\n")

print(
  unique(
    fdr_supported_pairs[
      ,
      .(rsID, regulatory_overlap_class)
    ]
  )[
    ,
    .(n_variants = .N),
    by = regulatory_overlap_class
  ][order(regulatory_overlap_class)]
)

cat("\n--- Variants appearing in multiple regulatory classes ---\n")

print(
  unique(
    fdr_supported_pairs[
      ,
      .(rsID, regulatory_overlap_class)
    ]
  )[
    ,
    .(n_classes = uniqueN(regulatory_overlap_class)),
    by = rsID
  ][n_classes > 1]
)

cat("\n--- FDR-supported pair validation ---\n")

cat("Primary FDR-supported pairs:",
    nrow(fdr_supported_pairs), "\n")

cat("Unique variant-gene pairs:",
    uniqueN(fdr_supported_pairs, by = c("rsID", "gene")), "\n")

cat("Full-family sensitivity-supported pairs:",
    sum(fdr_supported_pairs$pval_meta_BH_full_CAD < 0.05,
        na.rm = TRUE), "\n")

cat("Pairs failing full-family sensitivity:",
    fdr_supported_pairs[
      pval_meta_BH_full_CAD >= 0.05,
      .(rsID, gene_name, pval_meta_BH_primary,
        pval_meta_BH_full_CAD)
    ] |> nrow(), "\n")

