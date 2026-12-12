# ============================================================
# 05_prioritize_regulatory_candidates.R
#
# Purpose:
# Characterize and prioritize CAD regulatory variant
# candidates using integrated genetic, regulatory, and
# coronary artery eQTL evidence.
#
# ============================================================


# ------------------------------------------------------------
# Section 1. Setup
# ------------------------------------------------------------

library(data.table)

# Project root
project_root <- getwd()

# Project directories
results_table_dir <- file.path(
  project_root,
  "results",
  "tables"
)

processed_data_dir <- file.path(
  project_root,
  "data",
  "processed"
)

# Verify directories
stopifnot(
  dir.exists(results_table_dir),
  dir.exists(processed_data_dir)
)

cat("Project root:", project_root, "\n")
cat("Results table directory:", results_table_dir, "\n")
cat("Processed data directory:", processed_data_dir, "\n")

# ------------------------------------------------------------
# Section 2. Input paths
# ------------------------------------------------------------

variant_evidence_file <- file.path(
  results_table_dir,
  "integrated_variant_evidence.tsv"
)

variant_gene_evidence_file <- file.path(
  results_table_dir,
  "integrated_variant_gene_evidence.tsv"
)

# Verify input files
stopifnot(
  file.exists(variant_evidence_file),
  file.exists(variant_gene_evidence_file)
)

cat("\nInput files verified:\n")
cat(basename(variant_evidence_file), "\n")
cat(basename(variant_gene_evidence_file), "\n")

# ------------------------------------------------------------
# Section 3. Load integrated evidence
# ------------------------------------------------------------

variant_evidence <- fread(variant_evidence_file)

variant_gene_evidence <- fread(variant_gene_evidence_file)

# Inspect dimensions
cat("Variant-level evidence:\n")
cat("Rows:", nrow(variant_evidence), "\n")
cat("Columns:", ncol(variant_evidence), "\n\n")

cat("Variant-gene evidence:\n")
cat("Rows:", nrow(variant_gene_evidence), "\n")
cat("Columns:", ncol(variant_gene_evidence), "\n\n")

# Inspect column names
cat("Variant-level columns:\n")
print(names(variant_evidence))

cat("\nVariant-gene columns:\n")
print(names(variant_gene_evidence))

# ------------------------------------------------------------
# Section 4. Basic input validation
# ------------------------------------------------------------

# Required columns
required_variant_columns <- c(
  "rsID",
  "FGWAS_region",
  "PPA",
  "regulatory_overlap_class",
  "n_atac_group0_samples",
  "n_atac_group1_samples",
  "n_h3k27ac_group0_samples",
  "n_h3k27ac_group1_samples"
)

required_variant_gene_columns <- c(
  "rsID",
  "gene",
  "gene_name",
  "pval.meta",
  "pval_meta_BH_primary",
  "pval_meta_BH_full_CAD",
  "fdr_supported_primary",
  "fdr_supported_full_CAD"
)

stopifnot(
  all(required_variant_columns %in% names(variant_evidence)),
  all(required_variant_gene_columns %in% names(variant_gene_evidence))
)

# Check variant-level identifiers
cat("Variant-level validation:\n")
cat("Unique rsIDs:", uniqueN(variant_evidence$rsID), "\n")
cat("Missing rsIDs:", sum(is.na(variant_evidence$rsID)), "\n")

# Check variant-gene identifiers
cat("\nVariant-gene validation:\n")
cat("Unique rsIDs:", uniqueN(variant_gene_evidence$rsID), "\n")
cat("Unique genes:", uniqueN(variant_gene_evidence$gene), "\n")
cat(
  "Unique variant-gene pairs:",
  uniqueN(variant_gene_evidence, by = c("rsID", "gene")),
  "\n"
)

cat(
  "Missing rsIDs:",
  sum(is.na(variant_gene_evidence$rsID)),
  "\n"
)
cat(
  "Missing gene IDs:",
  sum(is.na(variant_gene_evidence$gene)),
  "\n"
)

# Verify one row per variant in the variant-level table
stopifnot(
  uniqueN(variant_evidence$rsID) == nrow(variant_evidence)
)

# Verify one row per variant-gene pair
stopifnot(
  uniqueN(variant_gene_evidence, by = c("rsID", "gene")) ==
    nrow(variant_gene_evidence)
)

cat("\nBasic input validation passed.\n")

# ------------------------------------------------------------
# Section 5. Define regulatory candidate subsets
# ------------------------------------------------------------

# Require overlap with both regulatory assays
# and support in both ATAC-seq sample groups.
# H3K27ac support is required in at least one group.

broad_regulatory_candidates <- variant_evidence[
  regulatory_overlap_class == "Both ATAC-seq and H3K27ac" &
    n_atac_group0_samples > 0 &
    n_atac_group1_samples > 0 &
    (
      n_h3k27ac_group0_samples > 0 |
        n_h3k27ac_group1_samples > 0
    )
]

# Expanded prioritization subset: PPA >= 0.10
expanded_candidates <- broad_regulatory_candidates[
  PPA >= 0.10
]

# Higher-PPA subset: PPA >= 0.40
higher_ppa_candidates <- broad_regulatory_candidates[
  PPA >= 0.40
]

# Summarize candidate counts
candidate_subset_summary <- data.table(
  candidate_subset = c(
    "Broad regulatory subset",
    "Expanded prioritization subset",
    "Higher-PPA subset"
  ),
  ppa_threshold = c(
    "No additional threshold",
    ">= 0.10",
    ">= 0.40"
  ),
  n_variants = c(
    nrow(broad_regulatory_candidates),
    nrow(expanded_candidates),
    nrow(higher_ppa_candidates)
  )
)

print(candidate_subset_summary)

# ------------------------------------------------------------
# Section 6. Validate candidate subsets
# ------------------------------------------------------------

stopifnot(
  nrow(broad_regulatory_candidates) == 60,
  nrow(expanded_candidates) == 20,
  nrow(higher_ppa_candidates) == 6
)

stopifnot(
  all(expanded_candidates$rsID %chin%
        broad_regulatory_candidates$rsID),
  all(higher_ppa_candidates$rsID %chin%
        expanded_candidates$rsID)
)

stopifnot(
  uniqueN(broad_regulatory_candidates$rsID) ==
    nrow(broad_regulatory_candidates),
  uniqueN(expanded_candidates$rsID) ==
    nrow(expanded_candidates),
  uniqueN(higher_ppa_candidates$rsID) ==
    nrow(higher_ppa_candidates)
)

cat("Candidate subset validation passed.\n")

# ------------------------------------------------------------
# Section 7. Characterize PPA distributions
# ------------------------------------------------------------

ppa_breaks <- c(-Inf, 0.10, 0.40, 0.50, Inf)

ppa_labels <- c(
  "<0.10",
  "0.10–<0.40",
  "0.40–<0.50",
  ">=0.50"
)

summarize_ppa <- function(data, subset_name) {
  
  result <- data[
    ,
    .(
      n_variants = .N
    ),
    by = .(
      PPA_category = cut(
        PPA,
        breaks = ppa_breaks,
        labels = ppa_labels,
        right = FALSE
      )
    )
  ]
  
  # Ensure all categories are represented
  result <- merge(
    data.table(PPA_category = factor(
      ppa_labels,
      levels = ppa_labels
    )),
    result,
    by = "PPA_category",
    all.x = TRUE,
    sort = FALSE
  )
  
  result[is.na(n_variants), n_variants := 0L]
  
  result[
    ,
    percentage := round(
      100 * n_variants / nrow(data),
      1
    )
  ]
  
  result[, candidate_subset := subset_name]
  
  result[]
}

ppa_distribution <- rbindlist(list(
  summarize_ppa(
    broad_regulatory_candidates,
    "Broad regulatory subset"
  ),
  summarize_ppa(
    expanded_candidates,
    "Expanded prioritization subset"
  ),
  summarize_ppa(
    higher_ppa_candidates,
    "Higher-PPA subset"
  )
))

setcolorder(
  ppa_distribution,
  c(
    "candidate_subset",
    "PPA_category",
    "n_variants",
    "percentage"
  )
)

print(ppa_distribution)

# ------------------------------------------------------------
# Section 8. Overall PPA statistics
# ------------------------------------------------------------

ppa_summary <- rbindlist(list(
  broad_regulatory_candidates[
    ,
    .(
      candidate_subset = "Broad regulatory subset",
      n_variants = .N,
      minimum = min(PPA),
      median = median(PPA),
      mean = mean(PPA),
      maximum = max(PPA),
      n_ppa_ge_0.10 = sum(PPA >= 0.10),
      n_ppa_ge_0.40 = sum(PPA >= 0.40),
      n_ppa_ge_0.50 = sum(PPA >= 0.50)
    )
  ],
  expanded_candidates[
    ,
    .(
      candidate_subset = "Expanded prioritization subset",
      n_variants = .N,
      minimum = min(PPA),
      median = median(PPA),
      mean = mean(PPA),
      maximum = max(PPA),
      n_ppa_ge_0.10 = sum(PPA >= 0.10),
      n_ppa_ge_0.40 = sum(PPA >= 0.40),
      n_ppa_ge_0.50 = sum(PPA >= 0.50)
    )
  ],
  higher_ppa_candidates[
    ,
    .(
      candidate_subset = "Higher-PPA subset",
      n_variants = .N,
      minimum = min(PPA),
      median = median(PPA),
      mean = mean(PPA),
      maximum = max(PPA),
      n_ppa_ge_0.10 = sum(PPA >= 0.10),
      n_ppa_ge_0.40 = sum(PPA >= 0.40),
      n_ppa_ge_0.50 = sum(PPA >= 0.50)
    )
  ]
))

print(ppa_summary)

# -------------------------------------------------------------------------
# 9. Inspect higher-PPA candidate evidence
# -------------------------------------------------------------------------

higher_ppa_candidate_summary <- higher_ppa_candidates[
  ,
  .(
    rsID,
    FGWAS_region,
    PPA,
    n_atac_group0_samples,
    n_atac_group1_samples,
    n_h3k27ac_group0_samples,
    n_h3k27ac_group1_samples
  )
][order(-PPA)]

print(higher_ppa_candidate_summary)

# -------------------------------------------------------------------------
# 10. Summarize eQTL evidence across expanded candidates
# -------------------------------------------------------------------------

# Summarize the available eQTL associations for each candidate variant.
eqtl_candidate_summary <- variant_gene_evidence[
  rsID %chin% expanded_candidates$rsID,
  .(
    n_eqtl_associations = .N,
    n_eqtl_genes = uniqueN(gene_name),
    n_meta_p_available = sum(!is.na(pval.meta)),
    
    best_meta_p = if (all(is.na(pval.meta))) {
      NA_real_
    } else {
      min(pval.meta, na.rm = TRUE)
    },
    
    best_meta_BH_primary = if (all(is.na(pval_meta_BH_primary))) {
      NA_real_
    } else {
      min(pval_meta_BH_primary, na.rm = TRUE)
    },
    
    best_meta_BH_full_CAD = if (all(is.na(pval_meta_BH_full_CAD))) {
      NA_real_
    } else {
      min(pval_meta_BH_full_CAD, na.rm = TRUE)
    },
    
    n_nominal_p05_pairs =
      sum(!is.na(pval.meta) & pval.meta < 0.05),
    
    n_fdr_supported_pairs_primary =
      sum(fdr_supported_primary, na.rm = TRUE),
    
    n_fdr_supported_pairs_full_CAD =
      sum(fdr_supported_full_CAD, na.rm = TRUE)
  ),
  by = rsID
]

# Retain all 20 candidates, including those without eQTL associations.
candidate_eqtl_summary <- merge(
  expanded_candidates[
    ,
    .(
      rsID,
      FGWAS_region,
      PPA,
      n_atac_group0_samples,
      n_atac_group1_samples,
      n_h3k27ac_group0_samples,
      n_h3k27ac_group1_samples
    )
  ],
  eqtl_candidate_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Replace missing association counts with zero for candidates
# without any matching eQTL records.
count_columns <- c(
  "n_eqtl_associations",
  "n_eqtl_genes",
  "n_meta_p_available",
  "n_nominal_p05_pairs",
  "n_fdr_supported_pairs_primary",
  "n_fdr_supported_pairs_full_CAD"
)

candidate_eqtl_summary[
  ,
  (count_columns) := lapply(.SD, function(x) {
    x[is.na(x)] <- 0L
    x
  }),
  .SDcols = count_columns
]

setorder(candidate_eqtl_summary, -PPA)

print(candidate_eqtl_summary)

# -------------------------------------------------------------------------
# 11. Inspect FDR-supported variant-gene associations
# -------------------------------------------------------------------------

fdr_supported_candidate_pairs <- variant_gene_evidence[
  rsID %chin% expanded_candidates$rsID &
    fdr_supported_primary == TRUE
][
  order(pval_meta_BH_primary, pval.meta)
]

print(
  fdr_supported_candidate_pairs[
    ,
    .(
      rsID,
      gene,
      gene_name,
      PPA,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      fdr_supported_full_CAD,
      bhat.meta,
      se.meta
    )
  ]
)

# -------------------------------------------------------------------------
# 12. Summarize FDR-supported genes
# -------------------------------------------------------------------------

fdr_gene_summary <- fdr_supported_candidate_pairs[
  ,
  .(
    n_supported_variants = uniqueN(rsID),
    variants = paste(sort(unique(rsID)), collapse = "; "),
    best_meta_p = min(pval.meta),
    best_meta_BH_primary = min(pval_meta_BH_primary),
    passes_full_CAD = all(fdr_supported_full_CAD)
  ),
  by = .(gene, gene_name)
][order(best_meta_BH_primary)]

print(fdr_gene_summary)

cat(
  "\nTotal supported variant-gene pairs:",
  nrow(fdr_supported_candidate_pairs),
  "\nDistinct genes:",
  uniqueN(fdr_supported_candidate_pairs$gene),
  "\nDistinct variants:",
  uniqueN(fdr_supported_candidate_pairs$rsID),
  "\n"
)


# ------------------------------------------------------------
# Section 13. Define evidence categories for prioritization
# ------------------------------------------------------------

# Genetic evidence:
# Strong:   PPA >= 0.50
# Moderate: PPA >= 0.10 and < 0.50
# Weak:     PPA < 0.10
#
# These thresholds are operational categories for the
# focused candidate set, not universal biological cutoffs.

# Endothelial regulatory evidence:
# Strong:   Both ATAC-seq and H3K27ac overlap, with support
#           in both sample groups for both assays.
# Moderate: Both assays overlap, with ATAC-seq support in
#           both groups and H3K27ac support in one group.
# Weak:     Regulatory overlap is present, but does not
#           meet the sample-group support criteria above.
# None:     No overlap with either assay.
#
# Target-gene evidence:
# Strong:   Meta-analysis p-value passes primary BH FDR < 0.05.
# Moderate: Meta-analysis p-value < 0.05 but does not pass
#           primary BH FDR.
# Weak:     Association is available but p-value >= 0.05.
# Unavailable: No matching association or no usable
#              meta-analysis p-value.
#
# Final variant-gene tiers will be assigned using the
# convergence of these three evidence fields. No additive
# numerical score will be used.



# ------------------------------------------------------------
# Section 14. Classify variant-level evidence
# ------------------------------------------------------------

# Start with the 20 expanded candidates and retain the
# underlying measurements used to assess genetic and
# endothelial regulatory evidence.

candidate_variant_evidence <- expanded_candidates[
  ,
  .(
    rsID,
    FGWAS_region,
    PPA,
    n_atac_group0_samples,
    n_atac_group1_samples,
    n_h3k27ac_group0_samples,
    n_h3k27ac_group1_samples
  )
]

# ------------------------------------------------------------
# 14.1. Classify genetic evidence
# ------------------------------------------------------------

candidate_variant_evidence[
  ,
  genetic_evidence := fcase(
    PPA >= 0.50, "Strong",
    PPA >= 0.10, "Moderate",
    default = "Not Evaluated"
  )
]

# ------------------------------------------------------------
# 14.2. Classify endothelial regulatory evidence
# ------------------------------------------------------------

candidate_variant_evidence[
  ,
  regulatory_evidence := fcase(
    n_atac_group0_samples > 0 &
      n_atac_group1_samples > 0 &
      n_h3k27ac_group0_samples > 0 &
      n_h3k27ac_group1_samples > 0,
    "Strong",
    
    n_atac_group0_samples > 0 &
      n_atac_group1_samples > 0 &
      (
        n_h3k27ac_group0_samples > 0 |
          n_h3k27ac_group1_samples > 0
      ),
    "Moderate",
    
    default = "Weak"
  )
]

# ------------------------------------------------------------
# 14.3. Inspect component-level classifications
# ------------------------------------------------------------

candidate_variant_evidence <- candidate_variant_evidence[
  order(-PPA)
]

print(candidate_variant_evidence)

# Summarize evidence category counts
genetic_evidence_summary <- candidate_variant_evidence[
  ,
  .(n_variants = .N),
  by = genetic_evidence
][order(
  factor(
    genetic_evidence,
    levels = c("Strong", "Moderate", "Weak")
  )
)]

regulatory_evidence_summary <- candidate_variant_evidence[
  ,
  .(n_variants = .N),
  by = regulatory_evidence
][order(
  factor(
    regulatory_evidence,
    levels = c("Strong", "Moderate", "Weak")
  )
)]

cat("\nGenetic evidence summary:\n")
print(genetic_evidence_summary)

cat("\nEndothelial regulatory evidence summary:\n")
print(regulatory_evidence_summary)

# ------------------------------------------------------------
# 14.4. Validate classifications
# ------------------------------------------------------------

stopifnot(
  nrow(candidate_variant_evidence) == 20,
  uniqueN(candidate_variant_evidence$rsID) == 20,
  !anyNA(candidate_variant_evidence$genetic_evidence),
  !anyNA(candidate_variant_evidence$regulatory_evidence),
  all(candidate_variant_evidence$genetic_evidence %chin%
        c("Strong", "Moderate", "Weak")),
  all(candidate_variant_evidence$regulatory_evidence %chin%
        c("Strong", "Moderate", "Weak"))
)

cat("\nVariant-level evidence classification passed validation.\n")

# ------------------------------------------------------------
# Section 15. Classify target-gene evidence
# ------------------------------------------------------------

# Retain variant-gene associations corresponding to the
# 20 focused regulatory candidates.

candidate_variant_gene_evidence <- variant_gene_evidence[
  rsID %chin% expanded_candidates$rsID
]

# ------------------------------------------------------------
# 15.1. Classify target-gene evidence
# ------------------------------------------------------------

candidate_variant_gene_evidence[
  ,
  target_gene_evidence := fcase(
    fdr_supported_primary == TRUE,
    "Strong",
    
    !is.na(pval.meta) & pval.meta < 0.05,
    "Moderate",
    
    !is.na(pval.meta) & pval.meta >= 0.05,
    "Weak",
    
    default = "Unavailable"
  )
]

# ------------------------------------------------------------
# 15.2. Inspect classified variant-gene pairs
# ------------------------------------------------------------

candidate_variant_gene_evidence <- candidate_variant_gene_evidence[
  order(
    factor(
      target_gene_evidence,
      levels = c("Strong", "Moderate", "Weak", "Unavailable")
    ),
    pval.meta,
    rsID,
    gene_name
  )
]

print(
  candidate_variant_gene_evidence[
    ,
    .(
      rsID,
      gene_name,
      PPA,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      fdr_supported_primary,
      fdr_supported_full_CAD,
      target_gene_evidence
    )
  ]
)

# ------------------------------------------------------------
# 15.3. Summarize target-gene evidence
# ------------------------------------------------------------

target_gene_evidence_summary <- candidate_variant_gene_evidence[
  ,
  .(
    n_pairs = .N,
    n_variants = uniqueN(rsID),
    n_genes = uniqueN(gene_name)
  ),
  by = target_gene_evidence
][order(
  factor(
    target_gene_evidence,
    levels = c("Strong", "Moderate", "Weak", "Unavailable")
  )
)]

cat("\nTarget-gene evidence summary:\n")
print(target_gene_evidence_summary)

# ------------------------------------------------------------
# 15.4. Summarize full-family FDR sensitivity
# ------------------------------------------------------------

fdr_sensitivity_summary <- candidate_variant_gene_evidence[
  fdr_supported_primary == TRUE,
  .(
    n_primary_FDR_pairs = .N,
    n_full_CAD_FDR_pairs = sum(fdr_supported_full_CAD),
    n_primary_only_pairs = sum(!fdr_supported_full_CAD)
  )
]

cat("\nFDR sensitivity summary:\n")
print(fdr_sensitivity_summary)

# ------------------------------------------------------------
# 15.5. Validate classifications
# ------------------------------------------------------------

stopifnot(
  nrow(candidate_variant_gene_evidence) == 410,
  uniqueN(
    candidate_variant_gene_evidence[, .(rsID, gene)]
  ) == 410,
  !anyNA(candidate_variant_gene_evidence$target_gene_evidence),
  sum(candidate_variant_gene_evidence$target_gene_evidence == "Strong") == 8,
  sum(candidate_variant_gene_evidence$target_gene_evidence == "Moderate") == 27,
  sum(candidate_variant_gene_evidence$target_gene_evidence == "Weak") == 349,
  sum(candidate_variant_gene_evidence$target_gene_evidence == "Unavailable") == 26
)

cat("\nTarget-gene evidence classification passed validation.\n")


# ------------------------------------------------------------
# Section 16. Integrate evidence across the 35 supported
# variant-gene pairs
# ------------------------------------------------------------

# Retain pairs with either FDR-supported or nominally
# significant coronary artery eQTL evidence.

supported_variant_gene_pairs <- candidate_variant_gene_evidence[
  target_gene_evidence %chin% c("Strong", "Moderate")
]

# ------------------------------------------------------------
# 16.1. Join variant-level evidence classifications
# ------------------------------------------------------------

variant_level_classifications <- candidate_variant_evidence[
  ,
  .(
    rsID,
    genetic_evidence,
    regulatory_evidence
  )
]

supported_variant_gene_pairs <- merge(
  supported_variant_gene_pairs,
  variant_level_classifications,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------
# 16.2. Organize and inspect the integrated evidence
# ------------------------------------------------------------

supported_variant_gene_pairs <- supported_variant_gene_pairs[
  order(
    factor(
      target_gene_evidence,
      levels = c("Strong", "Moderate")
    ),
    factor(
      genetic_evidence,
      levels = c("Strong", "Moderate", "Weak")
    ),
    factor(
      regulatory_evidence,
      levels = c("Strong", "Moderate", "Weak")
    ),
    pval.meta
  )
]

print(
  supported_variant_gene_pairs[
    ,
    .(
      rsID,
      gene_name,
      PPA,
      genetic_evidence,
      regulatory_evidence,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      target_gene_evidence
    )
  ]
)

# ------------------------------------------------------------
# 16.3. Summarize combinations of evidence
# ------------------------------------------------------------

evidence_convergence_summary <- supported_variant_gene_pairs[
  ,
  .(
    n_pairs = .N,
    n_variants = uniqueN(rsID),
    n_genes = uniqueN(gene_name)
  ),
  by = .(
    genetic_evidence,
    regulatory_evidence,
    target_gene_evidence
  )
][order(
  factor(
    target_gene_evidence,
    levels = c("Strong", "Moderate")
  ),
  factor(
    genetic_evidence,
    levels = c("Strong", "Moderate", "Weak")
  ),
  factor(
    regulatory_evidence,
    levels = c("Strong", "Moderate", "Weak")
  )
)]

cat("\nEvidence convergence summary:\n")
print(evidence_convergence_summary)

# ------------------------------------------------------------
# 16.4. Compare primary and full-family FDR support
# ------------------------------------------------------------

cat("\nFull-family sensitivity among integrated pairs:\n")

print(
  supported_variant_gene_pairs[
    target_gene_evidence == "Strong",
    .(
      n_primary_FDR_pairs = .N,
      n_full_CAD_FDR_pairs = sum(fdr_supported_full_CAD),
      n_primary_only_pairs = sum(!fdr_supported_full_CAD)
    )
  ]
)

# ------------------------------------------------------------
# 16.5. Validate integrated evidence
# ------------------------------------------------------------

stopifnot(
  nrow(supported_variant_gene_pairs) == 35,
  uniqueN(
    supported_variant_gene_pairs[, .(rsID, gene)]
  ) == 35,
  !anyNA(supported_variant_gene_pairs$genetic_evidence),
  !anyNA(supported_variant_gene_pairs$regulatory_evidence),
  all(
    supported_variant_gene_pairs$target_gene_evidence %chin%
      c("Strong", "Moderate")
  )
)

cat("\nIntegrated evidence classification passed validation.\n")

# ------------------------------------------------------------
# Section 17. Assign preliminary prioritization tiers
# ------------------------------------------------------------

# The initial integrated prioritization is based on the
# convergence of genetic, endothelial regulatory, and
# target-gene evidence.
#
# Strong candidates:
#   rs12817989 - FGD6
#   rs34655914 - FHL3
#   rs17293632 - AC012568.1
#   rs17293632 - AC016355.1
#
# The rs7246865 - AC020908.3 association is retained as
# Moderate because it does not pass the full-family FDR
# sensitivity analysis, despite passing primary FDR.
#
# These are preliminary tiers, prior to targeted
# colocalization refinement.

# ------------------------------------------------------------
# 17.1. Initialize prioritization fields
# ------------------------------------------------------------

supported_variant_gene_pairs[
  ,
  `:=`(
    prioritization_tier = "Moderate",
    prioritization_note = "Meaningful evidence across multiple dimensions; insufficient convergence for Strong classification."
  )
]

# ------------------------------------------------------------
# 17.2. Assign Strong candidates
# ------------------------------------------------------------

strong_candidate_pairs <- data.table(
  rsID = c(
    "rs12817989",
    "rs34655914",
    "rs17293632",
    "rs17293632"
  ),
  gene_name = c(
    "FGD6",
    "FHL3",
    "AC012568.1",
    "AC016355.1"
  )
)

supported_variant_gene_pairs[
  strong_candidate_pairs,
  on = .(rsID, gene_name),
  `:=`(
    prioritization_tier = "Strong",
    prioritization_note = "Convergent genetic, endothelial regulatory, and FDR-supported target-gene evidence; passes full-family FDR sensitivity."
  )
]

# ------------------------------------------------------------
# 17.3. Annotate borderline candidate
# ------------------------------------------------------------

supported_variant_gene_pairs[
  rsID == "rs7246865" & gene_name == "AC020908.3",
  prioritization_note :=
    "Strong genetic and primary FDR-supported target-gene evidence with Moderate regulatory support; does not pass full-family FDR sensitivity."
]

# ------------------------------------------------------------
# 17.4. Inspect preliminary prioritization
# ------------------------------------------------------------

supported_variant_gene_pairs <- supported_variant_gene_pairs[
  order(
    factor(
      prioritization_tier,
      levels = c("Strong", "Moderate")
    ),
    factor(
      target_gene_evidence,
      levels = c("Strong", "Moderate")
    ),
    pval.meta
  )
]

print(
  supported_variant_gene_pairs[
    ,
    .(
      rsID,
      gene_name,
      PPA,
      genetic_evidence,
      regulatory_evidence,
      target_gene_evidence,
      pval.meta,
      pval_meta_BH_primary,
      pval_meta_BH_full_CAD,
      prioritization_tier,
      prioritization_note
    )
  ]
)

# ------------------------------------------------------------
# 17.5. Summarize preliminary prioritization
# ------------------------------------------------------------

preliminary_tier_summary <- supported_variant_gene_pairs[
  ,
  .(
    n_pairs = .N,
    n_variants = uniqueN(rsID),
    n_genes = uniqueN(gene_name)
  ),
  by = prioritization_tier
][order(
  factor(
    prioritization_tier,
    levels = c("Strong", "Moderate")
  )
)]

cat("\nPreliminary prioritization summary:\n")
print(preliminary_tier_summary)

# ------------------------------------------------------------
# 17.6. Validate preliminary assignments
# ------------------------------------------------------------

stopifnot(
  nrow(supported_variant_gene_pairs) == 35,
  sum(supported_variant_gene_pairs$prioritization_tier == "Strong") == 4,
  sum(supported_variant_gene_pairs$prioritization_tier == "Moderate") == 31,
  all(
    supported_variant_gene_pairs[
      prioritization_tier == "Strong",
      gene_name
    ] %chin% c("FGD6", "FHL3", "AC012568.1", "AC016355.1")
  ),
  sum(
    supported_variant_gene_pairs$rsID == "rs7246865" &
      supported_variant_gene_pairs$gene_name == "AC020908.3" &
      supported_variant_gene_pairs$prioritization_tier == "Moderate"
  ) == 1
)

cat("\nPreliminary prioritization passed validation.\n")

# ------------------------------------------------------------
# Section 18. Classify remaining variant-gene pairs
# ------------------------------------------------------------

# Retain pairs without nominally significant meta-analysis
# evidence. This includes nonsignificant and unavailable
# meta-analysis results.

remaining_variant_gene_pairs <- candidate_variant_gene_evidence[
  target_gene_evidence %chin% c("Weak", "Unavailable")
]

# ------------------------------------------------------------
# 18.1. Join variant-level evidence classifications
# ------------------------------------------------------------

variant_level_classifications <- candidate_variant_evidence[
  ,
  .(
    rsID,
    genetic_evidence,
    regulatory_evidence
  )
]

remaining_variant_gene_pairs <- merge(
  remaining_variant_gene_pairs,
  variant_level_classifications,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------
# 18.2. Count evidence dimensions with available evidence
# ------------------------------------------------------------

remaining_variant_gene_pairs[
  ,
  n_supported_dimensions :=
    as.integer(!is.na(genetic_evidence)) +
    as.integer(!is.na(regulatory_evidence)) +
    as.integer(target_gene_evidence != "Unavailable")
]

# ------------------------------------------------------------
# 18.3. Assign Weak or Limited Evidence
# ------------------------------------------------------------

remaining_variant_gene_pairs[
  ,
  prioritization_tier := fcase(
    n_supported_dimensions >= 2,
    "Weak",
    
    default = "Limited Evidence"
  )
]

# ------------------------------------------------------------
# 18.4. Preserve target-gene evidence availability
# ------------------------------------------------------------

remaining_variant_gene_pairs[
  ,
  target_gene_evidence_status := fcase(
    target_gene_evidence == "Weak",
    "Association available; meta-analysis p-value >= 0.05",
    
    target_gene_evidence == "Unavailable",
    "Meta-analysis p-value unavailable",
    
    default = "Other"
  )
]

# ------------------------------------------------------------
# 18.5. Inspect classified pairs
# ------------------------------------------------------------

remaining_variant_gene_pairs <- remaining_variant_gene_pairs[
  order(
    factor(
      prioritization_tier,
      levels = c("Weak", "Limited Evidence")
    ),
    factor(
      target_gene_evidence,
      levels = c("Weak", "Unavailable")
    ),
    pval.meta,
    rsID,
    gene_name
  )
]

print(
  remaining_variant_gene_pairs[
    ,
    .(
      rsID,
      gene_name,
      PPA,
      genetic_evidence,
      regulatory_evidence,
      target_gene_evidence,
      target_gene_evidence_status,
      n_supported_dimensions,
      prioritization_tier
    )
  ]
)

# ------------------------------------------------------------
# 18.6. Summarize remaining prioritization
# ------------------------------------------------------------

remaining_tier_summary <- remaining_variant_gene_pairs[
  ,
  .(
    n_pairs = .N,
    n_variants = uniqueN(rsID),
    n_genes = uniqueN(gene_name)
  ),
  by = prioritization_tier
]

cat("\nRemaining-pair prioritization summary:\n")
print(remaining_tier_summary)

# Summarize target-gene evidence availability by tier
remaining_evidence_availability <- remaining_variant_gene_pairs[
  ,
  .(
    n_pairs = .N,
    n_variants = uniqueN(rsID)
  ),
  by = .(
    prioritization_tier,
    target_gene_evidence_status
  )
]

cat("\nTarget-gene evidence availability:\n")
print(remaining_evidence_availability)

# ------------------------------------------------------------
# 18.7. Validate classifications
# ------------------------------------------------------------

stopifnot(
  nrow(remaining_variant_gene_pairs) == 375,
  uniqueN(
    remaining_variant_gene_pairs[, .(rsID, gene)]
  ) == 375,
  sum(remaining_variant_gene_pairs$target_gene_evidence == "Weak") == 349,
  sum(remaining_variant_gene_pairs$target_gene_evidence == "Unavailable") == 26,
  sum(remaining_variant_gene_pairs$prioritization_tier == "Weak") +
    sum(remaining_variant_gene_pairs$prioritization_tier == "Limited Evidence") == 375,
  all(remaining_variant_gene_pairs$n_supported_dimensions >= 2)
)

cat("\nRemaining-pair prioritization passed validation.\n")

# ------------------------------------------------------------
# Section 19. Build consolidated prioritization table
# ------------------------------------------------------------

# 19.1. Combine previously classified and remaining pairs

prioritization_table <- rbindlist(
  list(
    copy(supported_variant_gene_pairs),
    copy(remaining_variant_gene_pairs)
  ),
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------
# 19.2. Add consistent target-gene evidence status
# ------------------------------------------------------------

prioritization_table[
  ,
  target_gene_evidence_status := fcase(
    target_gene_evidence == "Strong",
    "Primary BH FDR-supported association",
    
    target_gene_evidence == "Moderate",
    "Nominally significant association; not primary BH FDR-supported",
    
    target_gene_evidence == "Weak",
    "Association available; meta-analysis p-value >= 0.05",
    
    target_gene_evidence == "Unavailable",
    "Meta-analysis p-value unavailable",
    
    default = "Not classified"
  )
]

# ------------------------------------------------------------
# 19.3. Add rationale for remaining pairs
# ------------------------------------------------------------

prioritization_table[
  is.na(prioritization_note),
  prioritization_note := fcase(
    target_gene_evidence == "Weak",
    paste(
      "Limited target-gene association evidence;",
      "genetic and endothelial regulatory evidence",
      "remain supportive."
    ),
    
    target_gene_evidence == "Unavailable",
    paste(
      "Target-gene evidence unavailable;",
      "genetic and endothelial regulatory evidence",
      "remain supportive."
    ),
    
    default = "Evidence requires further review."
  )
]

# ------------------------------------------------------------
# 19.4. Define evidence profiles
# ------------------------------------------------------------

prioritization_table[
  ,
  evidence_profile := paste(
    genetic_evidence,
    regulatory_evidence,
    target_gene_evidence,
    sep = " | "
  )
]

# ------------------------------------------------------------
# 19.5. Order by tier and group by evidence profile
# ------------------------------------------------------------

prioritization_table[
  ,
  tier_order := factor(
    prioritization_tier,
    levels = c(
      "Strong",
      "Moderate",
      "Weak",
      "Limited Evidence"
    )
  )
]

setorder(
  prioritization_table,
  tier_order,
  evidence_profile,
  rsID,
  gene_name
)

# ------------------------------------------------------------
# 19.6. Select final reporting columns
# ------------------------------------------------------------

prioritization_table <- prioritization_table[
  ,
  .(
    prioritization_tier,
    evidence_profile,
    rsID,
    gene,
    gene_name,
    FGWAS_region,
    PPA,
    genetic_evidence,
    regulatory_evidence,
    target_gene_evidence,
    target_gene_evidence_status,
    pval.meta,
    pval_meta_BH_primary,
    pval_meta_BH_full_CAD,
    fdr_supported_primary,
    fdr_supported_full_CAD,
    prioritization_note
  )
]

# ------------------------------------------------------------
# 19.7. Summarize final prioritization
# ------------------------------------------------------------

cat("\nFinal prioritization tier summary:\n")

print(
  prioritization_table[
    ,
    .(
      n_pairs = .N,
      n_variants = uniqueN(rsID),
      n_genes = uniqueN(gene_name)
    ),
    by = prioritization_tier
  ]
)

cat("\nEvidence profile summary:\n")

print(
  prioritization_table[
    ,
    .(
      n_pairs = .N,
      n_variants = uniqueN(rsID),
      n_genes = uniqueN(gene_name)
    ),
    by = .(prioritization_tier, evidence_profile)
  ]
)

# ------------------------------------------------------------
# 19.8. Validate consolidated table
# ------------------------------------------------------------

stopifnot(
  nrow(prioritization_table) == 410,
  uniqueN(prioritization_table[, .(rsID, gene)]) == 410,
  sum(prioritization_table$prioritization_tier == "Strong") == 4,
  sum(prioritization_table$prioritization_tier == "Moderate") == 31,
  sum(prioritization_table$prioritization_tier == "Weak") == 375,
  sum(prioritization_table$prioritization_tier == "Limited Evidence") == 0,
  !anyNA(prioritization_table$prioritization_tier),
  !anyNA(prioritization_table$evidence_profile)
)

cat("\nConsolidated prioritization table passed validation.\n")

# ------------------------------------------------------------
# 19.9. Export final table
# ------------------------------------------------------------

fwrite(
  prioritization_table,
  file.path(
    results_table_dir,
    "regulatory_variant_gene_prioritization.tsv"
  ),
  sep = "\t",
  na = "NA"
)

cat("\nExported regulatory_variant_gene_prioritization.tsv\n")

