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

