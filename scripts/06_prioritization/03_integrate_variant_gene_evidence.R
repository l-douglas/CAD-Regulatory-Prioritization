
# ============================================================
# 03_integrate_variant_gene_evidence.R
#
# Purpose:
# Integrate CAD fine-mapping, endothelial regulatory overlap,
# and coronary artery eQTL evidence to characterize
# candidate regulatory variants and variant-gene relationships.
#
# ============================================================

library(data.table)

# ------------------------------------------------------------
# 1. Project paths
# ------------------------------------------------------------

project_root <- getwd()

results_table_dir <- file.path(
  project_root, "results", "tables"
)

processed_data_dir <- file.path(
  project_root, "data", "processed"
)

# Inputs
regulatory_file <- file.path(
  results_table_dir,
  "variant_regulatory_overlap_summary.tsv"
)

eqtl_file <- file.path(
  results_table_dir,
  "cad_eqtl_association_matches.csv"
)

credible_sets_file <- file.path(
  processed_data_dir,
  "credible_sets_clean.csv"
)

fdr_file <- file.path(
  results_table_dir,
  "regulatory_candidate_fdr_supported_eqtls.tsv"
)

# ------------------------------------------------------------
# 2. Load inputs
# ------------------------------------------------------------

required_files <- c(
  regulatory_file,
  eqtl_file,
  credible_sets_file,
  fdr_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "Required input files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

regulatory_summary <- fread(regulatory_file)
eqtl_matches <- fread(eqtl_file)
credible_sets <- fread(credible_sets_file)
fdr_supported <- fread(fdr_file)

cat("--- Input dimensions ---\n")

cat(
  "Regulatory summary:",
  nrow(regulatory_summary), "rows x",
  ncol(regulatory_summary), "columns\n"
)

cat(
  "CAD-matched eQTL associations:",
  nrow(eqtl_matches), "rows x",
  ncol(eqtl_matches), "columns\n"
)

cat(
  "Credible sets:",
  nrow(credible_sets), "rows x",
  ncol(credible_sets), "columns\n"
)

cat(
  "FDR-supported eQTL associations:",
  nrow(fdr_supported), "rows x",
  ncol(fdr_supported), "columns\n"
)

# ------------------------------------------------------------
# 3. Validate required columns
# ------------------------------------------------------------

required_columns <- list(
  regulatory_summary = c(
    "rsID", "PPA", "FGWAS_region",
    "regulatory_overlap_class",
    "n_atac_unique_coordinates",
    "n_h3k27ac_intervals",
    "n_atac_samples_supported",
    "n_h3k27ac_samples_supported"
  ),
  
  eqtl_matches = c(
    "rsID", "gene", "gene_name",
    "pval.meta", "bhat.meta", "se.meta"
  ),
  
  credible_sets = c(
    "rsID", "PPA", "FGWAS_region"
  ),
  
  fdr_supported = c(
    "rsID", "gene", "gene_name",
    "regulatory_overlap_class",
    "PPA",
    "pval.meta",
    "pval_meta_BH_primary",
    "pval_meta_BH_full_CAD",
    "bhat.meta",
    "se.meta"
  )
)

input_tables <- list(
  regulatory_summary = regulatory_summary,
  eqtl_matches = eqtl_matches,
  credible_sets = credible_sets,
  fdr_supported = fdr_supported
)

for (table_name in names(required_columns)) {
  missing_columns <- setdiff(
    required_columns[[table_name]],
    names(input_tables[[table_name]])
  )
  
  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns in ", table_name, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }
}

# ------------------------------------------------------------
# 4. Basic identifier and duplication checks
# ------------------------------------------------------------

stopifnot(
  uniqueN(regulatory_summary$rsID) ==
    nrow(regulatory_summary)
)

stopifnot(
  uniqueN(credible_sets$rsID) ==
    nrow(credible_sets)
)

stopifnot(
  !anyNA(eqtl_matches$rsID),
  !anyNA(eqtl_matches$gene)
)

stopifnot(
  !anyDuplicated(eqtl_matches[, .(rsID, gene)])
)

stopifnot(
  !anyDuplicated(fdr_supported[, .(rsID, gene)])
)

cat("\n--- Identifier checks passed ---\n")

cat(
  "Regulatory variants:",
  uniqueN(regulatory_summary$rsID), "\n"
)

cat(
  "eQTL variants:",
  uniqueN(eqtl_matches$rsID), "\n"
)

cat(
  "eQTL variant-gene pairs:",
  nrow(eqtl_matches), "\n"
)

cat(
  "FDR-supported variant-gene pairs:",
  nrow(fdr_supported), "\n"
)

# ------------------------------------------------------------
# 5. Reproduce and reconcile BH adjustments
# ------------------------------------------------------------

# Primary analysis: BH adjustment across nonmissing meta-analysis
# p-values in the complete CAD-matched association set.

eqtl_matches[
  ,
  pval_meta_BH_primary := NA_real_
]

eqtl_matches[
  !is.na(pval.meta),
  pval_meta_BH_primary :=
    p.adjust(pval.meta, method = "BH")
]

# Sensitivity analysis: retain the full CAD-matched association
# count as the BH adjustment family size.

eqtl_matches[
  ,
  pval_meta_BH_full_CAD :=
    p.adjust(pval.meta, method = "BH", n = .N)
]

# Compare both reproduced adjustments against the saved
# FDR-supported table.

fdr_comparison <- merge(
  fdr_supported[
    ,
    .(
      rsID,
      gene,
      saved_BH_primary = pval_meta_BH_primary,
      saved_BH_full_CAD = pval_meta_BH_full_CAD
    )
  ],
  eqtl_matches[
    ,
    .(
      rsID,
      gene,
      reproduced_BH_primary = pval_meta_BH_primary,
      reproduced_BH_full_CAD = pval_meta_BH_full_CAD
    )
  ],
  by = c("rsID", "gene"),
  all = FALSE
)

if (nrow(fdr_comparison) != nrow(fdr_supported)) {
  stop(
    "Not all FDR-supported associations were found ",
    "in the complete eQTL association table."
  )
}

# Calculate differences for both adjustment methods.

fdr_comparison[
  ,
  absolute_difference_primary :=
    abs(saved_BH_primary - reproduced_BH_primary)
]

fdr_comparison[
  ,
  absolute_difference_full_CAD :=
    abs(saved_BH_full_CAD - reproduced_BH_full_CAD)
]

max_difference_primary <- max(
  fdr_comparison$absolute_difference_primary,
  na.rm = TRUE
)

max_difference_full_CAD <- max(
  fdr_comparison$absolute_difference_full_CAD,
  na.rm = TRUE
)

cat("\n--- BH adjustment reconciliation ---\n")

cat(
  "Matched FDR-supported associations:",
  nrow(fdr_comparison), "\n"
)

cat(
  "Maximum primary BH difference:",
  format(max_difference_primary, scientific = TRUE), "\n"
)

cat(
  "Maximum full-CAD BH difference:",
  format(max_difference_full_CAD, scientific = TRUE), "\n"
)

# Verify that both saved calculations are reproduced.

if (!isTRUE(all.equal(
  fdr_comparison$saved_BH_primary,
  fdr_comparison$reproduced_BH_primary,
  tolerance = 1e-8
))) {
  stop("Reproduced primary BH values do not match saved results.")
}

if (!isTRUE(all.equal(
  fdr_comparison$saved_BH_full_CAD,
  fdr_comparison$reproduced_BH_full_CAD,
  tolerance = 1e-8
))) {
  stop("Reproduced full-CAD BH values do not match saved results.")
}

cat("Both BH adjustments successfully reconciled.\n")

# ------------------------------------------------------------
# 6. Construct variant-level eQTL summaries
# ------------------------------------------------------------

# Identify regulatory candidates.

regulatory_candidate_ids <- regulatory_summary[
  regulatory_overlap_class %chin% c(
    "ATAC-seq only",
    "Both ATAC-seq and H3K27ac",
    "H3K27ac only"
  ),
  unique(rsID)
]

# Summarize all matched eQTL associations by variant.

eqtl_variant_summary <- eqtl_matches[
  ,
  .(
    n_eqtl_associations = .N,
    n_eqtl_genes = uniqueN(gene),
    
    n_meta_p_available = sum(!is.na(pval.meta)),
    n_meta_BH_primary_available =
      sum(!is.na(pval_meta_BH_primary)),
    n_meta_BH_full_CAD_available =
      sum(!is.na(pval_meta_BH_full_CAD)),
    
    best_meta_p = if (all(is.na(pval.meta))) {
      NA_real_
    } else {
      min(pval.meta, na.rm = TRUE)
    },
    
    best_meta_BH_primary =
      if (all(is.na(pval_meta_BH_primary))) {
        NA_real_
      } else {
        min(pval_meta_BH_primary, na.rm = TRUE)
      },
    
    best_meta_BH_full_CAD =
      if (all(is.na(pval_meta_BH_full_CAD))) {
        NA_real_
      } else {
        min(pval_meta_BH_full_CAD, na.rm = TRUE)
      },
    
    # FDR-supported pairs across the complete CAD-matched set.
    
    n_fdr_supported_pairs_primary = sum(
      !is.na(pval_meta_BH_primary) &
        pval_meta_BH_primary < 0.05
    ),
    
    n_fdr_supported_pairs_full_CAD = sum(
      !is.na(pval_meta_BH_full_CAD) &
        pval_meta_BH_full_CAD < 0.05
    )
  ),
  by = rsID
]

# Calculate FDR-supported pairs restricted to regulatory candidates.

eqtl_candidate_fdr_summary <- eqtl_matches[
  rsID %chin% regulatory_candidate_ids,
  .(
    n_regulatory_fdr_supported_pairs_primary = sum(
      !is.na(pval_meta_BH_primary) &
        pval_meta_BH_primary < 0.05
    ),
    
    n_regulatory_fdr_supported_pairs_full_CAD = sum(
      !is.na(pval_meta_BH_full_CAD) &
        pval_meta_BH_full_CAD < 0.05
    )
  ),
  by = rsID
]

# ------------------------------------------------------------
# 7. Add regulatory and genetic evidence
# ------------------------------------------------------------

variant_evidence <- copy(regulatory_summary)

# Add all-CAD eQTL summaries.

variant_evidence <- merge(
  variant_evidence,
  eqtl_variant_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Add regulatory-candidate-specific FDR summaries.

variant_evidence <- merge(
  variant_evidence,
  eqtl_candidate_fdr_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Replace missing association counts with zero.
# Missing best p-values remain NA because no association
# was available from which to calculate them.

count_columns <- c(
  "n_eqtl_associations",
  "n_eqtl_genes",
  "n_meta_p_available",
  "n_meta_BH_primary_available",
  "n_meta_BH_full_CAD_available",
  "n_fdr_supported_pairs_primary",
  "n_fdr_supported_pairs_full_CAD",
  "n_regulatory_fdr_supported_pairs_primary",
  "n_regulatory_fdr_supported_pairs_full_CAD"
)

for (column in count_columns) {
  set(
    variant_evidence,
    which(is.na(variant_evidence[[column]])),
    column,
    0L
  )
}

# Explicit eQTL coverage indicators.

variant_evidence[
  ,
  has_eqtl_association := n_eqtl_associations > 0
]

variant_evidence[
  ,
  has_fdr_supported_eqtl_primary :=
    n_regulatory_fdr_supported_pairs_primary > 0
]

variant_evidence[
  ,
  has_fdr_supported_eqtl_full_CAD :=
    n_regulatory_fdr_supported_pairs_full_CAD > 0
]


# ------------------------------------------------------------
# 8. Validate variant-level integration
# ------------------------------------------------------------

cat("\n--- Integrated variant-level evidence ---\n")

cat("Rows:", nrow(variant_evidence), "\n")
cat("Unique variants:", uniqueN(variant_evidence$rsID), "\n")

cat(
  "Regulatory candidates:",
  sum(variant_evidence$regulatory_overlap_class %chin%
        c("ATAC-seq only",
          "Both ATAC-seq and H3K27ac",
          "H3K27ac only")),
  "\n"
)

cat(
  "Variants with eQTL associations:",
  sum(variant_evidence$has_eqtl_association), "\n"
)

cat(
  "Variants without eQTL associations:",
  sum(!variant_evidence$has_eqtl_association), "\n"
)

cat("\n--- FDR-supported eQTL evidence ---\n")

cat(
  "Variants with primary FDR support across all CAD:",
  sum(variant_evidence$n_fdr_supported_pairs_primary > 0),
  "\n"
)

cat(
  "Variants with full-CAD sensitivity FDR support:",
  sum(variant_evidence$n_fdr_supported_pairs_full_CAD > 0),
  "\n"
)

cat(
  "Regulatory candidates with primary FDR support:",
  sum(variant_evidence$has_fdr_supported_eqtl_primary),
  "\n"
)

cat(
  "Regulatory candidates with full-CAD sensitivity FDR support:",
  sum(variant_evidence$has_fdr_supported_eqtl_full_CAD),
  "\n"
)

cat(
  "Primary FDR-supported pairs across all CAD:",
  sum(variant_evidence$n_fdr_supported_pairs_primary),
  "\n"
)

cat(
  "Full-CAD sensitivity FDR-supported pairs across all CAD:",
  sum(variant_evidence$n_fdr_supported_pairs_full_CAD),
  "\n"
)

cat(
  "Primary FDR-supported pairs among regulatory candidates:",
  sum(variant_evidence$n_regulatory_fdr_supported_pairs_primary),
  "\n"
)

cat(
  "Full-CAD sensitivity FDR-supported pairs among regulatory candidates:",
  sum(variant_evidence$n_regulatory_fdr_supported_pairs_full_CAD),
  "\n"
)


# ------------------------------------------------------------
# 9. Validation checks
# ------------------------------------------------------------

stopifnot(
  nrow(variant_evidence) == 1514L,
  uniqueN(variant_evidence$rsID) == 1514L,
  
  sum(variant_evidence$n_eqtl_associations) ==
    nrow(eqtl_matches),
  
  # All CAD-matched associations
  sum(variant_evidence$n_fdr_supported_pairs_primary) == 425L,
  sum(variant_evidence$n_fdr_supported_pairs_full_CAD) == 423L,
  
  # Regulatory-candidate associations
  sum(variant_evidence$n_regulatory_fdr_supported_pairs_primary) ==
    46L,
  
  sum(variant_evidence$n_regulatory_fdr_supported_pairs_full_CAD) ==
    45L,
  
  # Unique regulatory-candidate variants
  sum(variant_evidence$has_fdr_supported_eqtl_primary) == 39L,
  sum(variant_evidence$has_fdr_supported_eqtl_full_CAD) == 38L
)

cat("\nVariant-level integration checks passed.\n")

# ------------------------------------------------------------
# 10. Construct variant-gene evidence table
# ------------------------------------------------------------

# Start with all eQTL associations belonging to regulatory
# candidate variants.
variant_gene_evidence <- eqtl_matches[
  rsID %chin% regulatory_candidate_ids
]

# Add regulatory and fine-mapping annotations.
variant_gene_evidence <- merge(
  variant_gene_evidence,
  regulatory_summary[
    ,
    .(
      rsID,
      FGWAS_region,
      PPA,
      regulatory_overlap_class,
      n_atac_unique_coordinates,
      n_h3k27ac_intervals,
      n_atac_samples_supported,
      n_h3k27ac_samples_supported
    )
  ],
  by = "rsID",
  all.x = TRUE,
  suffixes = c("", "_regulatory"),
  sort = FALSE
)

# Check whether the regulatory annotations were successfully
# incorporated.
if (anyNA(variant_gene_evidence$regulatory_overlap_class)) {
  stop("Some variant-gene pairs lack regulatory annotations.")
}

# Add explicit FDR-support indicators.
variant_gene_evidence[
  ,
  fdr_supported_primary :=
    !is.na(pval_meta_BH_primary) &
    pval_meta_BH_primary < 0.05
]

variant_gene_evidence[
  ,
  fdr_supported_full_CAD :=
    !is.na(pval_meta_BH_full_CAD) &
    pval_meta_BH_full_CAD < 0.05
]

# ------------------------------------------------------------
# 11. Validate variant-gene evidence
# ------------------------------------------------------------

cat("\n--- Variant-gene evidence ---\n")

cat(
  "Total variant-gene pairs:",
  nrow(variant_gene_evidence), "\n"
)

cat(
  "Unique variants:",
  uniqueN(variant_gene_evidence$rsID), "\n"
)

cat(
  "Unique genes:",
  uniqueN(variant_gene_evidence$gene), "\n"
)

cat(
  "Primary FDR-supported pairs:",
  sum(variant_gene_evidence$fdr_supported_primary),
  "\n"
)

cat(
  "Variants with primary FDR-supported pairs:",
  uniqueN(
    variant_gene_evidence[
      fdr_supported_primary == TRUE, rsID
    ]
  ),
  "\n"
)

cat(
  "Full-CAD sensitivity FDR-supported pairs:",
  sum(variant_gene_evidence$fdr_supported_full_CAD),
  "\n"
)

cat(
  "Variants with full-CAD sensitivity FDR-supported pairs:",
  uniqueN(
    variant_gene_evidence[
      fdr_supported_full_CAD == TRUE, rsID
    ]
  ),
  "\n"
)

cat("\n--- Variant-gene pairs by regulatory class ---\n")

variant_gene_class_summary <- variant_gene_evidence[
  ,
  .(
    n_associations = .N,
    n_variants = uniqueN(rsID),
    n_genes = uniqueN(gene),
    n_fdr_supported_pairs_primary =
      sum(fdr_supported_primary),
    n_fdr_supported_variants_primary =
      uniqueN(rsID[fdr_supported_primary == TRUE]),
    n_fdr_supported_pairs_full_CAD =
      sum(fdr_supported_full_CAD),
    n_fdr_supported_variants_full_CAD =
      uniqueN(rsID[fdr_supported_full_CAD == TRUE])
  ),
  by = regulatory_overlap_class
][order(regulatory_overlap_class)]

print(variant_gene_class_summary)

# ------------------------------------------------------------
# 12. Reconciliation checks
# ------------------------------------------------------------

stopifnot(
  nrow(variant_gene_evidence) == 2666L,
  uniqueN(variant_gene_evidence$rsID) == 152L,
  uniqueN(variant_gene_evidence$gene) == 983L,
  !anyDuplicated(variant_gene_evidence[, .(rsID, gene)]),
  sum(variant_gene_evidence$fdr_supported_primary) == 46L,
  uniqueN(
    variant_gene_evidence[
      fdr_supported_primary == TRUE, rsID
    ]
  ) == 39L,
  sum(variant_gene_evidence$fdr_supported_full_CAD) == 45L,
  uniqueN(
    variant_gene_evidence[
      fdr_supported_full_CAD == TRUE, rsID
    ]
  ) == 38L
)


cat("\nVariant-gene evidence checks passed.\n")


# ------------------------------------------------------------
# 13. Identify high-priority FGWAS regions
# ------------------------------------------------------------

# Identify regions containing at least one regulatory
# candidate with PPA >= 0.50.

priority_regions <- variant_evidence[
  regulatory_overlap_class %chin% c(
    "ATAC-seq only",
    "Both ATAC-seq and H3K27ac",
    "H3K27ac only"
  ) &
    !is.na(FGWAS_region) &
    PPA >= 0.50,
  unique(FGWAS_region)
]

# Include ALL regulatory candidates in those regions,
# not just variants with PPA >= 0.50.

high_priority_regional_candidates <- variant_evidence[
  FGWAS_region %chin% priority_regions &
    regulatory_overlap_class %chin% c(
      "ATAC-seq only",
      "Both ATAC-seq and H3K27ac",
      "H3K27ac only"
    )
]


high_priority_ids <- unique(high_priority_regional_candidates$rsID)

cat("\n--- High-priority regional candidate set ---\n")

cat(
  "Regions:",
  length(priority_regions), "\n"
)

cat(
  "Regulatory candidates:",
  nrow(high_priority_regional_candidates), "\n"
)

cat(
  "Candidates with PPA >= 0.50:",
  sum(high_priority_regional_candidates$PPA >= 0.50),
  "\n"
)

# ------------------------------------------------------------
# 14. Characterize regional candidates
# ------------------------------------------------------------

regional_candidate_summary <- high_priority_regional_candidates[
  ,
  .(
    PPA = PPA,
    regulatory_overlap_class = regulatory_overlap_class,
    
    n_atac_unique_coordinates = n_atac_unique_coordinates,
    n_h3k27ac_intervals = n_h3k27ac_intervals,
    
    n_atac_samples_supported = n_atac_samples_supported,
    n_h3k27ac_samples_supported = n_h3k27ac_samples_supported,
    
    n_eqtl_associations = n_eqtl_associations,
    n_eqtl_genes = n_eqtl_genes,
    
    best_meta_p = best_meta_p,
    best_meta_BH_primary = best_meta_BH_primary,
    best_meta_BH_full_CAD = best_meta_BH_full_CAD,
    
    n_fdr_supported_pairs_primary =
      n_fdr_supported_pairs_primary,
    
    n_fdr_supported_pairs_full_CAD =
      n_fdr_supported_pairs_full_CAD
  ),
  by = .(rsID, FGWAS_region)
]

# ------------------------------------------------------------
# 15. Add supported gene identities
# ------------------------------------------------------------

regional_supported_genes <- variant_gene_evidence[
  rsID %chin% high_priority_regional_candidates$rsID &
    fdr_supported_primary == TRUE,
  .(
    fdr_supported_genes_primary =
      paste(sort(unique(gene_name)), collapse = "; ")
  ),
  by = rsID
]

regional_candidate_summary <- merge(
  regional_candidate_summary,
  regional_supported_genes,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)


# ------------------------------------------------------------
# 16. Compare with remaining regulatory candidates
# ------------------------------------------------------------

regional_candidate_comparison <- copy(
  variant_evidence[
    regulatory_overlap_class %chin% c(
      "ATAC-seq only",
      "Both ATAC-seq and H3K27ac",
      "H3K27ac only"
    )
  ]
)

regional_candidate_comparison[
  ,
  candidate_group := fifelse(
    rsID %chin% high_priority_ids,
    "High-priority regional candidates",
    "Other regulatory candidates"
  )
]

regional_candidate_comparison <- regional_candidate_comparison[
  ,
  .(
    n_variants = .N,
    median_PPA = median(PPA, na.rm = TRUE),
    mean_PPA = mean(PPA, na.rm = TRUE),
    n_with_eqtl = sum(has_eqtl_association),
    n_with_fdr_eqtl_primary =
      sum(has_fdr_supported_eqtl_primary),
    n_with_fdr_eqtl_full_CAD =
      sum(has_fdr_supported_eqtl_full_CAD),
    median_eqtl_associations =
      median(n_eqtl_associations, na.rm = TRUE)
  ),
  by = candidate_group
]

regional_candidate_comparison[
  ,
  proportion_with_eqtl := n_with_eqtl / n_variants
]

regional_candidate_comparison[
  ,
  proportion_with_fdr_eqtl_primary :=
    n_with_fdr_eqtl_primary / n_variants
]

regional_candidate_comparison[
  ,
  proportion_with_fdr_eqtl_full_CAD :=
    n_with_fdr_eqtl_full_CAD / n_variants
]


# ------------------------------------------------------------
# 17. Validation
# ------------------------------------------------------------

stopifnot(
  length(priority_regions) == 11L,
  nrow(high_priority_regional_candidates) == 18L,
  uniqueN(high_priority_regional_candidates$rsID) == 18L,
  length(high_priority_ids) == 18L,
  sum(high_priority_regional_candidates$PPA >= 0.50) == 11L,
  nrow(regional_candidate_summary) == 18L
)

cat("\nRegional candidate characterization checks passed.\n")

# ------------------------------------------------------------
# 18. Inspect high-priority regional candidates
# ------------------------------------------------------------

regional_candidate_summary[
  order(-PPA),
  .(
    rsID,
    FGWAS_region,
    PPA,
    regulatory_overlap_class,
    n_atac_unique_coordinates,
    n_h3k27ac_intervals,
    n_atac_samples_supported,
    n_h3k27ac_samples_supported,
    n_eqtl_associations,
    n_eqtl_genes,
    best_meta_p,
    best_meta_BH_primary,
    best_meta_BH_full_CAD,
    n_fdr_supported_pairs_primary,
    n_fdr_supported_pairs_full_CAD,
    fdr_supported_genes_primary
  )
] |> print()

# ------------------------------------------------------------
# 19. Inspect FDR-supported variant-gene relationships
# ------------------------------------------------------------

regional_supported_variant_genes <- variant_gene_evidence[
  rsID %chin% high_priority_ids &
    fdr_supported_primary == TRUE,
  .(
    rsID,
    FGWAS_region,
    PPA,
    regulatory_overlap_class,
    gene,
    gene_name,
    pval.meta,
    pval_meta_BH_primary,
    pval_meta_BH_full_CAD,
    fdr_supported_full_CAD,
    bhat.meta,
    se.meta
  )
][order(pval_meta_BH_primary, -PPA)]

print(regional_supported_variant_genes)

# ------------------------------------------------------------
# 20. Inspect strongest nominal eQTL associations
# ------------------------------------------------------------

regional_nominal_eqtls <- variant_gene_evidence[
  rsID %chin% high_priority_ids &
    !is.na(pval.meta) &
    pval.meta < 0.05 &
    fdr_supported_primary == FALSE,
  .(
    rsID,
    FGWAS_region,
    PPA,
    regulatory_overlap_class,
    gene,
    gene_name,
    pval.meta,
    pval_meta_BH_primary,
    pval_meta_BH_full_CAD,
    fdr_supported_full_CAD,
    bhat.meta,
    se.meta
  )
][order(pval.meta)]

print(regional_nominal_eqtls)


# ------------------------------------------------------------
# 21. Inspect focal variant and candidate-gene eQTL evidence
# ------------------------------------------------------------

focal_variant_eqtls <- eqtl_matches[
  rsID == "rs7246865"
]

cat("\n--- All eQTL associations for rs7246865 ---\n")
cat("Total associations:", nrow(focal_variant_eqtls), "\n")
cat("Unique genes:", uniqueN(focal_variant_eqtls$gene), "\n")

print(
  focal_variant_eqtls[
    order(pval.meta),
    .(
      gene,
      gene_name,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      bhat.meta,
      se.meta,
      pval.trc,
      pval.asc
    )
  ]
)

cat("\n--- Specific candidate-gene associations ---\n")

print(
  focal_variant_eqtls[
    gene_name %chin% c("MYO9B", "AC020908.3"),
    .(
      rsID,
      gene,
      gene_name,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      bhat.meta,
      se.meta,
      pval.trc,
      pval.asc
    )
  ]
)


# ------------------------------------------------------------
# 22. Inspect regional GWAS and colocalization input schemas
# ------------------------------------------------------------

regional_gwas_file <- file.path(
  project_root,
  "data",
  "interim",
  "regional_gwas_eqtl",
  "regional_gwas_eqtl_associations.tsv"
)

coloc_ready_file <- file.path(
  project_root,
  "data",
  "interim",
  "colocalization",
  "coloc_ready_associations.tsv"
)

# Verify that both files exist before reading.

stopifnot(file.exists(regional_gwas_file))
stopifnot(file.exists(coloc_ready_file))

# Read headers only.

regional_gwas_header <- fread(
  regional_gwas_file,
  nrows = 0
)

coloc_ready_header <- fread(
  coloc_ready_file,
  nrows = 0
)

cat("\n--- Regional GWAS/eQTL association columns ---\n")
print(names(regional_gwas_header))

cat("\n--- Colocalization-ready association columns ---\n")
print(names(coloc_ready_header))


# Locate the existing colocalization pilot outputs
coloc_summary_file <- file.path(
  project_root, "results", "tables", "coloc_candidate_summary.tsv"
)

coloc_qc_file <- file.path(
  project_root, "results", "tables", "coloc_candidate_qc.tsv"
)

coloc_sensitivity_file <- file.path(
  project_root, "results", "tables", "coloc_prior_sensitivity.tsv"
)

stopifnot(
  file.exists(coloc_summary_file),
  file.exists(coloc_qc_file),
  file.exists(coloc_sensitivity_file)
)

# Read the relatively small output tables
coloc_summary <- fread(coloc_summary_file)
coloc_qc <- fread(coloc_qc_file)
coloc_sensitivity <- fread(coloc_sensitivity_file)

# Inspect dimensions and column names
cat("\n--- Colocalization candidate summary ---\n")
print(dim(coloc_summary))
print(names(coloc_summary))
print(coloc_summary)

cat("\n--- Colocalization QC ---\n")
print(dim(coloc_qc))
print(names(coloc_qc))
print(coloc_qc)

cat("\n--- Prior sensitivity analysis ---\n")
print(dim(coloc_sensitivity))
print(names(coloc_sensitivity))
print(coloc_sensitivity)


# Columns needed for the initial region 1064 inspection
region_columns <- c(
  "rsID",
  "MarkerName",
  "FGWAS_region",
  "CHR",
  "BP",
  "gene",
  "gene_name",
  "pval.trc",
  "pval.asc",
  "pval.meta",
  "bhat.meta",
  "se.meta"
)

# Read only the required columns
region_1064_data <- fread(
  regional_gwas_file,
  select = region_columns
)[FGWAS_region == 1064]

# Define the two gene hypotheses
target_genes <- c(
  "ENSG00000099331",  # MYO9B
  "ENSG00000269066"   # AC020908.3
)

# Summarize gene representation in region 1064
cat("\n--- Target gene representation in region 1064 ---\n")

print(
  region_1064_data[
    gene %chin% target_genes,
    .(
      gene_name = first(gene_name),
      n_records = .N,
      n_gwas_variants = uniqueN(MarkerName),
      n_rsids = uniqueN(rsID)
    ),
    by = gene
  ]
)

# Check whether rs7246865 is represented
cat("\n--- rs7246865 in region 1064 ---\n")

print(
  region_1064_data[
    rsID == "rs7246865",
    .(
      rsID,
      MarkerName,
      FGWAS_region,
      CHR,
      BP,
      gene,
      gene_name,
      pval.trc,
      pval.asc,
      pval.meta
    )
  ]
)

# Inspect all available records for the two genes
cat("\n--- Target gene associations in region 1064 ---\n")

print(
  region_1064_data[
    gene %chin% target_genes
  ][
    order(gene, pval.meta),
    .(
      gene,
      gene_name,
      rsID,
      MarkerName,
      pval.trc,
      pval.asc,
      pval.meta,
      bhat.meta,
      se.meta
    )
  ]
)

