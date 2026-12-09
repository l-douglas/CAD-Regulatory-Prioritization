
# ============================================================
# Script 07: Characterize fine-mapping evidence
# ============================================================

library(data.table)

# ------------------------------------------------------------
# 1. Load inputs
# ------------------------------------------------------------

project_root <- normalizePath(getwd(), mustWork = TRUE)

credible_sets <- fread(
  file.path(
    project_root,
    "data",
    "processed",
    "credible_sets_clean.csv"
  )
)

regulatory_summary <- fread(
  file.path(
    project_root,
    "results",
    "tables",
    "variant_regulatory_overlap_summary.tsv"
  )
)

# ------------------------------------------------------------
# 2. Validate inputs
# ------------------------------------------------------------

stopifnot(
  all(c("rsID", "PPA", "FGWAS_region") %in% names(credible_sets)),
  all(c("rsID", "regulatory_overlap_class") %in%
        names(regulatory_summary)),
  uniqueN(credible_sets$rsID) == nrow(credible_sets),
  uniqueN(regulatory_summary$rsID) == nrow(regulatory_summary),
  nrow(credible_sets) == 1514L,
  nrow(regulatory_summary) == 1514L,
  !anyNA(credible_sets$PPA),
  all(credible_sets$PPA >= 0 & credible_sets$PPA <= 1)
)

# ------------------------------------------------------------
# 3. Construct joined analysis table
# ------------------------------------------------------------

ppa_analysis <- merge(
  credible_sets[, .(rsID, PPA, FGWAS_region)],
  regulatory_summary[, .(rsID, regulatory_overlap_class)],
  by = "rsID",
  all = TRUE
)

stopifnot(
  nrow(ppa_analysis) == 1514L,
  !anyNA(ppa_analysis$PPA),
  !anyNA(ppa_analysis$regulatory_overlap_class)
)

# ------------------------------------------------------------
# 4. Verify PPA values against regulatory summary
# ------------------------------------------------------------

if ("PPA" %in% names(regulatory_summary)) {
  
  ppa_check <- merge(
    credible_sets[, .(rsID, PPA)],
    regulatory_summary[, .(rsID, PPA)],
    by = "rsID",
    suffixes = c("_source", "_summary")
  )
  
  stopifnot(
    all(
      ppa_check$PPA_source == ppa_check$PPA_summary
    )
  )
  
  cat("PPA consistency between source and summary: PASS\n")
  
} else {
  cat("PPA consistency check skipped: summary does not contain PPA.\n")
}

# ------------------------------------------------------------
# 5. Overall PPA distribution
# ------------------------------------------------------------

cat("\n--- Overall PPA distribution ---\n")

print(
  ppa_analysis[
    ,
    .(
      n_variants = .N,
      min_PPA = min(PPA),
      q25_PPA = quantile(PPA, 0.25),
      median_PPA = median(PPA),
      mean_PPA = mean(PPA),
      q75_PPA = quantile(PPA, 0.75),
      max_PPA = max(PPA)
    )
  ]
)

# ------------------------------------------------------------
# 6. PPA distribution by regulatory overlap class
# ------------------------------------------------------------

cat("\n--- PPA distribution by regulatory overlap class ---\n")

ppa_by_regulatory_class <- ppa_analysis[
  ,
  .(
    n_variants = .N,
    min_PPA = min(PPA),
    q25_PPA = quantile(PPA, 0.25),
    median_PPA = median(PPA),
    mean_PPA = mean(PPA),
    q75_PPA = quantile(PPA, 0.75),
    max_PPA = max(PPA),
    n_PPA_ge_0.10 = sum(PPA >= 0.10),
    n_PPA_ge_0.50 = sum(PPA >= 0.50),
    n_PPA_ge_0.80 = sum(PPA >= 0.80)
  ),
  by = regulatory_overlap_class
][order(regulatory_overlap_class)]

print(ppa_by_regulatory_class)

# ------------------------------------------------------------
# 7. PPA threshold counts among regulatory candidates
# ------------------------------------------------------------

cat("\n--- PPA threshold counts among regulatory candidates ---\n")

ppa_threshold_counts <- ppa_analysis[
  regulatory_overlap_class != "Neither dataset" &
    regulatory_overlap_class != "Not evaluated",
  .(
    n_variants = .N,
    PPA_ge_0.10 = sum(PPA >= 0.10),
    PPA_ge_0.50 = sum(PPA >= 0.50),
    PPA_ge_0.80 = sum(PPA >= 0.80)
  )
]

print(ppa_threshold_counts)

cat("\nFine-mapping characterization completed.\n")


# ============================================================
# Section 2: Fine-mapping evidence by FGWAS region
# ============================================================

# ------------------------------------------------------------
# 2A. Define regulatory candidate subset
# ------------------------------------------------------------

regulatory_candidates <- ppa_analysis[
  regulatory_overlap_class %chin% c(
    "ATAC-seq only",
    "H3K27ac only",
    "Both ATAC-seq and H3K27ac"
  )
]

# ------------------------------------------------------------
# 2B. Summarize all fine-mapped variants by region
# ------------------------------------------------------------

regional_finemapping_summary <- ppa_analysis[
  !is.na(FGWAS_region),
  .(
    n_credible_set_variants = .N,
    max_PPA_all_variants = max(PPA),
    median_PPA_all_variants = median(PPA)
  ),
  by = FGWAS_region
]

# ------------------------------------------------------------
# 2C. Summarize regulatory candidates by region
# ------------------------------------------------------------

regional_regulatory_summary <- regulatory_candidates[
  !is.na(FGWAS_region),
  .(
    n_regulatory_variants = .N,
    
    n_atac_only = sum(
      regulatory_overlap_class == "ATAC-seq only"
    ),
    
    n_h3k27ac_only = sum(
      regulatory_overlap_class == "H3K27ac only"
    ),
    
    n_both_datasets = sum(
      regulatory_overlap_class ==
        "Both ATAC-seq and H3K27ac"
    ),
    
    median_PPA_regulatory = median(PPA),
    mean_PPA_regulatory = mean(PPA),
    max_PPA_regulatory = max(PPA),
    
    n_PPA_ge_0.10 = sum(PPA >= 0.10),
    n_PPA_ge_0.50 = sum(PPA >= 0.50),
    n_PPA_ge_0.80 = sum(PPA >= 0.80)
  ),
  by = FGWAS_region
]

# ------------------------------------------------------------
# 2D. Combine regional summaries
# ------------------------------------------------------------

regional_finemapping_summary <- merge(
  regional_finemapping_summary,
  regional_regulatory_summary,
  by = "FGWAS_region",
  all.x = TRUE
)

# Replace missing regulatory counts with zero
regulatory_count_cols <- c(
  "n_regulatory_variants",
  "n_atac_only",
  "n_h3k27ac_only",
  "n_both_datasets",
  "n_PPA_ge_0.10",
  "n_PPA_ge_0.50",
  "n_PPA_ge_0.80"
)

for (column in regulatory_count_cols) {
  set(
    regional_finemapping_summary,
    which(is.na(regional_finemapping_summary[[column]])),
    column,
    0L
  )
}

# ------------------------------------------------------------
# 2E. Identify regions with high-PPA regulatory candidates
# ------------------------------------------------------------

regional_finemapping_summary[
  ,
  has_PPA_ge_0.50_candidate := n_PPA_ge_0.50 > 0
]

regional_finemapping_summary[
  ,
  has_PPA_ge_0.80_candidate := n_PPA_ge_0.80 > 0
]

# Sort by strongest regulatory candidate
setorder(
  regional_finemapping_summary,
  -max_PPA_regulatory,
  -n_regulatory_variants
)

# ------------------------------------------------------------
# 2F. Regional overview
# ------------------------------------------------------------

cat("\n--- Regional fine-mapping overview ---\n")

cat(
  "FGWAS regions represented in fine-mapping data:",
  nrow(regional_finemapping_summary), "\n"
)

cat(
  "Regions containing regulatory-overlap variants:",
  sum(regional_finemapping_summary$n_regulatory_variants > 0),
  "\n"
)

cat(
  "Regions containing PPA >= 0.50 regulatory candidates:",
  sum(regional_finemapping_summary$has_PPA_ge_0.50_candidate),
  "\n"
)

cat(
  "Regions containing PPA >= 0.80 regulatory candidates:",
  sum(regional_finemapping_summary$has_PPA_ge_0.80_candidate),
  "\n"
)

cat("\n--- Regions with strongest regulatory candidates ---\n")

print(
  regional_finemapping_summary[
    n_regulatory_variants > 0,
    .(
      FGWAS_region,
      n_credible_set_variants,
      n_regulatory_variants,
      n_both_datasets,
      median_PPA_regulatory,
      max_PPA_regulatory,
      n_PPA_ge_0.50,
      n_PPA_ge_0.80
    )
  ][1:min(15L, .N)]
)

# ------------------------------------------------------------
# 2G. Reconciliation
# ------------------------------------------------------------

stopifnot(
  sum(regional_finemapping_summary$n_regulatory_variants) ==
    nrow(regulatory_candidates),
  sum(regional_finemapping_summary$n_PPA_ge_0.50) ==
    sum(regulatory_candidates$PPA >= 0.50),
  sum(regional_finemapping_summary$n_PPA_ge_0.80) ==
    sum(regulatory_candidates$PPA >= 0.80)
)

cat("\nRegional fine-mapping characterization completed.\n")


# ------------------------------------------------------------
# 3. Inspect high-PPA regulatory candidates and their regional context
# ------------------------------------------------------------

# Add sample-level regulatory support to fine-mapping analysis

regulatory_support_cols <- c(
  "rsID",
  "n_atac_interval_records",
  "n_atac_unique_coordinates",
  "GSM6431135",
  "GSM6431136",
  "GSM6431137",
  "GSM6431150",
  "GSM6431151",
  "GSM6431152",
  "n_atac_group0_samples",
  "n_atac_group1_samples",
  "n_atac_samples_supported",
  "n_h3k27ac_intervals",
  "GSM6431172",
  "GSM6431173",
  "GSM6431184",
  "GSM6431185",
  "n_h3k27ac_group0_samples",
  "n_h3k27ac_group1_samples",
  "n_h3k27ac_samples_supported"
)

ppa_analysis <- merge(
  ppa_analysis,
  regulatory_summary[, ..regulatory_support_cols],
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Validate the join
stopifnot(
  nrow(ppa_analysis) == 1514L,
  uniqueN(ppa_analysis$rsID) == 1514L,
  !anyNA(ppa_analysis$PPA)
)

# Identify regions containing at least one regulatory candidate with PPA >= 0.50
high_ppa_regions <- regional_finemapping_summary[
  n_PPA_ge_0.50 > 0,
  FGWAS_region
]

# Extract all regulatory candidates from those regions
high_ppa_regional_candidates <- ppa_analysis[
  FGWAS_region %in% high_ppa_regions &
    regulatory_overlap_class %chin% c(
      "ATAC-seq only",
      "H3K27ac only",
      "Both ATAC-seq and H3K27ac"
    )
]

# Order by region and descending PPA
setorder(
  high_ppa_regional_candidates,
  FGWAS_region,
  -PPA
)

# Select fields for inspection
candidate_inspection <- high_ppa_regional_candidates[
  ,
  .(
    FGWAS_region,
    rsID,
    PPA,
    regulatory_overlap_class,
    n_atac_samples_supported,
    n_h3k27ac_samples_supported,
    n_atac_interval_records,
    n_atac_unique_coordinates,
    n_h3k27ac_intervals
  )
]

print(candidate_inspection, nrows = Inf)