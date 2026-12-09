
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
    "regulatory_overlap_class", "PPA",
    "pval.meta", "pval_meta_BH_all_CAD",
    "bhat.meta", "se.meta"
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
# 5. Reproduce full-CAD BH adjustment
# ------------------------------------------------------------

eqtl_matches[
  ,
  pval_meta_BH_all_CAD :=
    p.adjust(pval.meta, method = "BH")
]

# Compare reproduced adjusted values against the saved
# FDR-supported table.

fdr_comparison <- merge(
  fdr_supported[
    ,
    .(rsID, gene, saved_BH = pval_meta_BH_all_CAD)
  ],
  eqtl_matches[
    ,
    .(rsID, gene, reproduced_BH = pval_meta_BH_all_CAD)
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

fdr_comparison[
  ,
  absolute_difference :=
    abs(saved_BH - reproduced_BH)
]

max_bh_difference <- max(
  fdr_comparison$absolute_difference,
  na.rm = TRUE
)

cat("\n--- BH adjustment reconciliation ---\n")
cat(
  "Matched FDR-supported associations:",
  nrow(fdr_comparison), "\n"
)

cat(
  "Maximum absolute difference:",
  format(max_bh_difference, scientific = TRUE), "\n"
)

if (!isTRUE(all.equal(
  fdr_comparison$saved_BH,
  fdr_comparison$reproduced_BH,
  tolerance = 1e-8
))) {
  stop(
    "Reproduced BH values do not match the saved ",
    "FDR-supported results."
  )
}

cat("BH adjustment successfully reconciled.\n")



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
    n_meta_BH_available = sum(!is.na(pval_meta_BH_all_CAD)),
    
    best_meta_p = if (all(is.na(pval.meta))) {
      NA_real_
    } else {
      min(pval.meta, na.rm = TRUE)
    },
    
    best_meta_BH = if (all(is.na(pval_meta_BH_all_CAD))) {
      NA_real_
    } else {
      min(pval_meta_BH_all_CAD, na.rm = TRUE)
    },
    
    # FDR-supported pairs across the complete CAD-matched set.
    n_fdr_supported_pairs_all_cad = sum(
      !is.na(pval_meta_BH_all_CAD) &
        pval_meta_BH_all_CAD < 0.05
    )
  ),
  by = rsID
]

# Calculate FDR-supported pairs restricted to regulatory candidates.
eqtl_candidate_fdr_summary <- eqtl_matches[
  rsID %chin% regulatory_candidate_ids &
    !is.na(pval_meta_BH_all_CAD) &
    pval_meta_BH_all_CAD < 0.05,
  .(
    n_fdr_supported_pairs = .N
  ),
  by = rsID
]

# ------------------------------------------------------------
# 7. Add regulatory and genetic evidence
# ------------------------------------------------------------

variant_evidence <- copy(regulatory_summary)

variant_evidence <- merge(
  variant_evidence,
  eqtl_variant_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

variant_evidence <- merge(
  variant_evidence,
  eqtl_candidate_fdr_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

# Replace missing association counts with zero.
count_columns <- c(
  "n_eqtl_associations",
  "n_eqtl_genes",
  "n_meta_p_available",
  "n_meta_BH_available",
  "n_fdr_supported_pairs_all_cad",
  "n_fdr_supported_pairs"
)

for (column in count_columns) {
  set(
    variant_evidence,
    which(is.na(variant_evidence[[column]])),
    column,
    0L
  )
}

# Explicit coverage indicators.
variant_evidence[
  ,
  has_eqtl_association := n_eqtl_associations > 0
]

variant_evidence[
  ,
  has_fdr_supported_eqtl := n_fdr_supported_pairs > 0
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

cat(
  "Variants with FDR-supported associations across all CAD:",
  sum(variant_evidence$n_fdr_supported_pairs_all_cad > 0),
  "\n"
)

cat(
  "Regulatory candidates with FDR-supported associations:",
  sum(variant_evidence$has_fdr_supported_eqtl), "\n"
)

cat(
  "FDR-supported pairs across all CAD:",
  sum(variant_evidence$n_fdr_supported_pairs_all_cad), "\n"
)

cat(
  "FDR-supported pairs among regulatory candidates:",
  sum(variant_evidence$n_fdr_supported_pairs), "\n"
)

# ------------------------------------------------------------
# 9. Validation checks
# ------------------------------------------------------------

stopifnot(
  nrow(variant_evidence) == 1514L,
  uniqueN(variant_evidence$rsID) == 1514L,
  sum(variant_evidence$n_eqtl_associations) ==
    nrow(eqtl_matches),
  sum(variant_evidence$n_fdr_supported_pairs_all_cad) == 425L,
  sum(variant_evidence$n_fdr_supported_pairs) ==
    nrow(fdr_supported),
  sum(variant_evidence$has_fdr_supported_eqtl) ==
    uniqueN(fdr_supported$rsID)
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

# Add explicit FDR-support indicator.
variant_gene_evidence[
  ,
  fdr_supported := !is.na(pval_meta_BH_all_CAD) &
    pval_meta_BH_all_CAD < 0.05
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
  "FDR-supported pairs:",
  sum(variant_gene_evidence$fdr_supported), "\n"
)

cat(
  "Variants with FDR-supported pairs:",
  uniqueN(
    variant_gene_evidence[fdr_supported == TRUE, rsID]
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
    n_fdr_supported_pairs = sum(fdr_supported),
    n_fdr_supported_variants = uniqueN(
      rsID[fdr_supported == TRUE]
    )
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
  sum(variant_gene_evidence$fdr_supported) == 46L,
  uniqueN(
    variant_gene_evidence[fdr_supported == TRUE, rsID]
  ) == 39L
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
    best_meta_BH = best_meta_BH,
    
    n_fdr_supported_pairs = n_fdr_supported_pairs
  ),
  by = .(rsID, FGWAS_region)
]

# ------------------------------------------------------------
# 15. Add supported gene identities
# ------------------------------------------------------------

regional_supported_genes <- variant_gene_evidence[
  rsID %chin% high_priority_regional_candidates$rsID &
    fdr_supported == TRUE,
  .(
    fdr_supported_genes = paste(
      sort(unique(gene_name)),
      collapse = "; "
    )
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

# Assign candidates to comparison groups before summarizing.

regional_candidate_comparison[
  ,
  candidate_group := fifelse(
    rsID %chin% high_priority_ids,
    "Priority regions",
    "Other regulatory candidates"
  )
]

# Summarize each group.

regional_candidate_comparison <- regional_candidate_comparison[
  ,
  .(
    n_variants = .N,
    
    median_PPA = median(PPA, na.rm = TRUE),
    mean_PPA = mean(PPA, na.rm = TRUE),
    
    n_with_eqtl = sum(has_eqtl_association),
    n_with_fdr_eqtl = sum(has_fdr_supported_eqtl),
    
    median_eqtl_associations = median(
      n_eqtl_associations,
      na.rm = TRUE
    )
  ),
  by = candidate_group
]

# Calculate proportions.

regional_candidate_comparison[
  ,
  proportion_with_eqtl :=
    n_with_eqtl / n_variants
]

regional_candidate_comparison[
  ,
  proportion_with_fdr_eqtl :=
    n_with_fdr_eqtl / n_variants
]

cat("\n--- Regional candidate comparison ---\n")
print(regional_candidate_comparison)


# ------------------------------------------------------------
# 17. Validation
# ------------------------------------------------------------

stopifnot(
  length(priority_regions) == 11L,
  nrow(high_priority_regional_candidates) == 18L,
  uniqueN(high_priority_regional_candidates$rsID) == 18L,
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
    best_meta_BH,
    n_fdr_supported_pairs,
    fdr_supported_genes
  )
] |> print()

# ------------------------------------------------------------
# 19. Inspect FDR-supported variant-gene relationships
# ------------------------------------------------------------

regional_supported_variant_genes <- variant_gene_evidence[
  rsID %chin% high_priority_ids &
    fdr_supported == TRUE,
  .(
    rsID,
    FGWAS_region,
    PPA,
    regulatory_overlap_class,
    gene,
    gene_name,
    pval.meta,
    pval_meta_BH_all_CAD,
    bhat.meta,
    se.meta
  )
][
  order(pval_meta_BH_all_CAD, -PPA)
]

cat("\n--- FDR-supported variant-gene relationships ---\n")
print(regional_supported_variant_genes)

cat(
  "\nUnique supported variants:",
  uniqueN(regional_supported_variant_genes$rsID)
)

cat(
  "\nUnique supported genes:",
  uniqueN(regional_supported_variant_genes$gene)
)

# ------------------------------------------------------------
# 20. Inspect strongest nominal eQTL associations
# ------------------------------------------------------------

regional_nominal_eqtls <- variant_gene_evidence[
  rsID %chin% high_priority_ids &
    !is.na(pval.meta) &
    fdr_supported == FALSE,
  .(
    rsID,
    FGWAS_region,
    PPA,
    regulatory_overlap_class,
    gene,
    gene_name,
    pval.meta,
    pval_meta_BH_all_CAD,
    bhat.meta,
    se.meta
  )
][
  order(pval.meta)
]

cat("\n--- Strongest nominal eQTL associations without FDR support ---\n")
print(head(regional_nominal_eqtls, 20))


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

