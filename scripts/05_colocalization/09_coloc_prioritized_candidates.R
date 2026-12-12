# -------------------------------------------------------------------------
# Section 1. Import prioritized variant-gene evidence
# -------------------------------------------------------------------------

library(data.table)

project_root <- getwd()

results_table_dir <- file.path(
  project_root, "results", "tables"
)

prioritization_file <- file.path(
  results_table_dir,
  "regulatory_variant_gene_prioritization.tsv"
)

stopifnot(file.exists(prioritization_file))

prioritization <- fread(prioritization_file)

# Confirm required fields
required_columns <- c(
  "prioritization_tier",
  "rsID",
  "gene",
  "gene_name",
  "FGWAS_region",
  "fdr_supported_primary",
  "fdr_supported_full_CAD"
)

stopifnot(
  all(required_columns %in% names(prioritization))
)

# -------------------------------------------------------------------------
# Section 2. Define focused colocalization targets
# -------------------------------------------------------------------------

target_gene_regions <- data.table(
  gene_name = c(
    "FGD6", "FHL3", "AC012568.1",
    "AC016355.1", "HLA-C", "LIPA",
    "AC020908.3"
  ),
  region_id = c(
    540, 34, 792, 792, 2011, 284, 1064
  ),
  analysis_role = c(
    "Primary", "Primary", "Primary",
    "Primary", "Primary", "Primary",
    "Exploratory"
  )
)

candidate_targets <- prioritization[
  gene_name %chin% target_gene_regions$gene_name &
    FGWAS_region %in% target_gene_regions$region_id,
  .(
    gene_id = first(gene),
    prioritization_tier = first(prioritization_tier),
    n_fdr_pairs = .N,
    n_variants = uniqueN(rsID),
    n_full_CAD_fdr_pairs = sum(fdr_supported_full_CAD)
  ),
  by = .(gene_name, FGWAS_region)
]

setnames(candidate_targets, "FGWAS_region", "region_id")

candidate_targets <- merge(
  candidate_targets,
  target_gene_regions,
  by = c("gene_name", "region_id"),
  all.x = TRUE,
  sort = FALSE
)

setorder(candidate_targets, region_id, gene_name)

candidate_targets[]

# -------------------------------------------------------------------------
# Section 3. Load colocalization input datasets
# -------------------------------------------------------------------------

gwas_file <- file.path(
  project_root,
  "data", "interim",
  "aragam_regional_gwas",
  "aragam_cad_gwas_regional_associations.csv"
)

eqtl_file <- file.path(
  project_root,
  "data", "interim",
  "colocalization",
  "coloc_ready_associations.tsv"
)

# Confirm input files exist
stopifnot(
  file.exists(gwas_file),
  file.exists(eqtl_file)
)

# Load datasets
gwas_data <- fread(gwas_file)

eqtl_data <- fread(eqtl_file)

# Inspect dimensions
cat("\nGWAS dataset dimensions:\n")
print(dim(gwas_data))

cat("\neQTL dataset dimensions:\n")
print(dim(eqtl_data))

# Inspect column names
cat("\nGWAS columns:\n")
print(names(gwas_data))

cat("\neQTL columns:\n")
print(names(eqtl_data))

# Inspect representative records
cat("\nGWAS preview:\n")
print(head(gwas_data, 3))

cat("\neQTL preview:\n")
print(head(eqtl_data, 3))

# -------------------------------------------------------------------------
# Section 4. Audit GWAS and eQTL coverage for candidate targets
# -------------------------------------------------------------------------

candidate_input_audit <- rbindlist(
  lapply(seq_len(nrow(candidate_targets)), function(i) {
    
    target <- candidate_targets[i]
    
    # Extract regional GWAS records
    gwas_subset <- gwas_data[
      FGWAS_region == target$region_id
    ]
    
    # Extract gene-specific eQTL records in the expected region
    eqtl_subset <- eqtl_data[
      gene == target$gene_id &
        FGWAS_region == target$region_id
    ]
    
    # Unique variant identifiers
    gwas_variants <- unique(gwas_subset$MarkerName)
    eqtl_variants <- unique(eqtl_subset$MarkerName)
    
    # Shared variants
    shared_variants <- intersect(
      gwas_variants,
      eqtl_variants
    )
    
    # Selected-statistics validity
    valid_eqtl <- eqtl_subset[
      selected_stats_valid == TRUE
    ]
    
    data.table(
      gene_name = target$gene_name,
      gene_id = target$gene_id,
      region_id = target$region_id,
      analysis_role = target$analysis_role,
      
      n_gwas_records = nrow(gwas_subset),
      n_gwas_variants = length(gwas_variants),
      
      n_eqtl_records = nrow(eqtl_subset),
      n_eqtl_variants = length(eqtl_variants),
      
      n_shared_variants = length(shared_variants),
      
      n_eqtl_valid_records = nrow(valid_eqtl),
      n_eqtl_invalid_records =
        nrow(eqtl_subset) - nrow(valid_eqtl)
    )
  })
)

candidate_input_audit[]


# -------------------------------------------------------------------------
# Section 5. Audit variant-level QC for colocalization inputs
# -------------------------------------------------------------------------

candidate_variant_qc <- rbindlist(
  lapply(seq_len(nrow(candidate_targets)), function(i) {
    
    target <- candidate_targets[i]
    
    # Extract regional GWAS and gene-specific eQTL records
    gwas_subset <- gwas_data[
      FGWAS_region == target$region_id
    ]
    
    eqtl_subset <- eqtl_data[
      gene == target$gene_id &
        FGWAS_region == target$region_id
    ]
    
    # Identify valid allele frequencies
    gwas_freq_valid <- is.finite(gwas_subset$Freq1) &
      gwas_subset$Freq1 >= 0 &
      gwas_subset$Freq1 <= 1
    
    eqtl_freq_valid <- is.finite(eqtl_subset$Freq1) &
      eqtl_subset$Freq1 >= 0 &
      eqtl_subset$Freq1 <= 1
    
    # Calculate MAF for valid frequencies
    gwas_maf <- rep(NA_real_, nrow(gwas_subset))
    eqtl_maf <- rep(NA_real_, nrow(eqtl_subset))
    
    gwas_maf[gwas_freq_valid] <- pmin(
      gwas_subset$Freq1[gwas_freq_valid],
      1 - gwas_subset$Freq1[gwas_freq_valid]
    )
    
    eqtl_maf[eqtl_freq_valid] <- pmin(
      eqtl_subset$Freq1[eqtl_freq_valid],
      1 - eqtl_subset$Freq1[eqtl_freq_valid]
    )
    
    # Identify usable variant identifiers
    gwas_usable <- unique(
      gwas_subset$MarkerName[
        gwas_freq_valid & gwas_maf > 0
      ]
    )
    
    eqtl_usable <- unique(
      eqtl_subset$MarkerName[
        eqtl_freq_valid & eqtl_maf > 0 &
          eqtl_subset$selected_stats_valid == TRUE
      ]
    )
    
    # Count duplicated marker records
    gwas_duplicate_records <- sum(
      duplicated(gwas_subset$MarkerName)
    )
    
    eqtl_duplicate_records <- sum(
      duplicated(eqtl_subset$MarkerName)
    )
    
    # Statistical validity checks
    eqtl_stats_finite <- is.finite(eqtl_subset$selected_beta) &
      is.finite(eqtl_subset$selected_se) &
      eqtl_subset$selected_se > 0
    
    gwas_stats_finite <- is.finite(gwas_subset$Effect) &
      is.finite(gwas_subset$StdErr) &
      gwas_subset$StdErr > 0
    
    # Shared variants after frequency and eQTL-statistics filtering
    shared_usable <- intersect(
      gwas_usable,
      eqtl_usable
    )
    
    data.table(
      gene_name = target$gene_name,
      region_id = target$region_id,
      
      n_gwas_invalid_freq = sum(!gwas_freq_valid),
      n_gwas_zero_maf = sum(gwas_freq_valid & gwas_maf == 0),
      n_gwas_invalid_stats = sum(!gwas_stats_finite),
      
      n_eqtl_invalid_freq = sum(!eqtl_freq_valid),
      n_eqtl_zero_maf = sum(eqtl_freq_valid & eqtl_maf == 0),
      n_eqtl_invalid_selected_stats =
        sum(eqtl_subset$selected_stats_valid != TRUE, na.rm = TRUE),
      n_eqtl_nonfinite_selected_stats =
        sum(!eqtl_stats_finite),
      
      n_gwas_duplicate_records = gwas_duplicate_records,
      n_eqtl_duplicate_records = eqtl_duplicate_records,
      
      n_gwas_usable_variants = length(gwas_usable),
      n_eqtl_usable_variants = length(eqtl_usable),
      n_shared_usable_variants = length(shared_usable)
    )
  })
)

candidate_variant_qc[]

# -------------------------------------------------------------------------
# Section 6. Audit marker allele representation
# -------------------------------------------------------------------------

candidate_allele_qc <- rbindlist(
  lapply(seq_len(nrow(candidate_targets)), function(i) {
    
    target <- candidate_targets[i]
    
    gwas_subset <- gwas_data[
      FGWAS_region == target$region_id
    ]
    
    # Split marker identifiers into position and alleles
    marker_parts <- tstrsplit(
      gwas_subset$MarkerName,
      "_",
      fixed = TRUE
    )
    
    # Validate marker structure for each record
    marker_structure_valid <-
      !is.na(marker_parts[[1]]) &
      !is.na(marker_parts[[2]]) &
      !is.na(marker_parts[[3]]) &
      nzchar(marker_parts[[1]]) &
      nzchar(marker_parts[[2]]) &
      nzchar(marker_parts[[3]])
    
    # Extract encoded alleles
    marker_allele1 <- toupper(marker_parts[[2]])
    marker_allele2 <- toupper(marker_parts[[3]])
    
    gwas_allele1 <- toupper(gwas_subset$Allele1)
    gwas_allele2 <- toupper(gwas_subset$Allele2)
    
    # Compare unordered allele pairs
    marker_pair <- paste(
      pmin(marker_allele1, marker_allele2),
      pmax(marker_allele1, marker_allele2),
      sep = "/"
    )
    
    gwas_pair <- paste(
      pmin(gwas_allele1, gwas_allele2),
      pmax(gwas_allele1, gwas_allele2),
      sep = "/"
    )
    
    allele_pair_match <- marker_structure_valid &
      !is.na(marker_pair) &
      !is.na(gwas_pair) &
      marker_pair == gwas_pair
    
    data.table(
      gene_name = target$gene_name,
      region_id = target$region_id,
      n_gwas_variants = nrow(gwas_subset),
      n_valid_marker_structures = sum(marker_structure_valid),
      n_invalid_marker_structures = sum(!marker_structure_valid),
      n_allele_pair_matches = sum(allele_pair_match),
      n_allele_pair_mismatches = sum(
        marker_structure_valid & !allele_pair_match,
        na.rm = TRUE
      )
    )
  })
)

candidate_allele_qc[]


# -------------------------------------------------------------------------
# Section 6B. Identify zero-MAF LIPA variant
# -------------------------------------------------------------------------

lipa_zero_maf <- gwas_data[
  FGWAS_region == 284 &
    is.finite(Freq1) &
    (Freq1 == 0 | Freq1 == 1),
  .(
    FGWAS_region,
    MarkerName,
    CHR,
    BP,
    Allele1,
    Allele2,
    Freq1,
    Effect,
    StdErr,
    `P-value`
  )
]

lipa_zero_maf[]

# -------------------------------------------------------------------------
# Section 7. Compare allele frequencies across GWAS and eQTL datasets
# -------------------------------------------------------------------------

candidate_frequency_qc <- rbindlist(
  lapply(seq_len(nrow(candidate_targets)), function(i) {
    
    target <- candidate_targets[i]
    
    gwas_subset <- gwas_data[
      FGWAS_region == target$region_id,
      .(MarkerName, gwas_Freq1 = Freq1)
    ]
    
    eqtl_subset <- eqtl_data[
      gene == target$gene_id &
        FGWAS_region == target$region_id,
      .(MarkerName, eqtl_Freq1 = Freq1)
    ]
    
    # Match shared variants
    frequency_comparison <- merge(
      gwas_subset,
      eqtl_subset,
      by = "MarkerName",
      all = FALSE
    )
    
    # Calculate absolute frequency differences
    frequency_comparison[
      ,
      absolute_frequency_difference :=
        abs(gwas_Freq1 - eqtl_Freq1)
    ]
    
    data.table(
      gene_name = target$gene_name,
      region_id = target$region_id,
      n_shared_variants = nrow(frequency_comparison),
      n_frequency_missing = sum(
        !is.finite(frequency_comparison$gwas_Freq1) |
          !is.finite(frequency_comparison$eqtl_Freq1)
      ),
      n_frequency_exact_matches = sum(
        frequency_comparison$absolute_frequency_difference == 0,
        na.rm = TRUE
      ),
      n_frequency_differences_gt_0.001 = sum(
        frequency_comparison$absolute_frequency_difference > 0.001,
        na.rm = TRUE
      ),
      max_absolute_frequency_difference = max(
        frequency_comparison$absolute_frequency_difference,
        na.rm = TRUE
      )
    )
  })
)

candidate_frequency_qc[]



# ============================================================
# 8. REUSABLE CANDIDATE COLOCALIZATION FUNCTION
# ============================================================

run_candidate_coloc <- function(
    gene_name,
    gene_id,
    region_id,
    prioritization_tier,
    analysis_role,
    gwas_data,
    eqtl_data,
    gwas_n = 1165690,
    eqtl_n = 138,
    case_fraction = 0.1557,
    p1 = 1e-4,
    p2 = 1e-4,
    p12 = 1e-5
) {
  
  # Extract candidate-specific associations
  gwas_region <- data.table::copy(
    gwas_data[FGWAS_region == region_id]
  )
  
  eqtl_target <- data.table::copy(
    eqtl_data[
      FGWAS_region == region_id &
        gene == gene_id
    ]
  )
  
  if (nrow(gwas_region) == 0 || nrow(eqtl_target) == 0) {
    stop("Missing GWAS or eQTL records for ", gene_name)
  }
  
  # Verify gene annotation
  observed_names <- unique(eqtl_target$gene_name)
  
  if (
    length(observed_names) != 1 ||
    observed_names != gene_name
  ) {
    stop("Gene annotation mismatch for ", gene_name)
  }
  
  # Validate variant identifiers
  if (
    anyNA(gwas_region$MarkerName) ||
    anyNA(eqtl_target$MarkerName) ||
    anyDuplicated(gwas_region$MarkerName) ||
    anyDuplicated(eqtl_target$MarkerName)
  ) {
    stop("Missing or duplicate variant identifiers for ", gene_name)
  }
  
  # Validate allele frequencies and calculate MAF
  if (
    anyNA(gwas_region$Freq1) ||
    anyNA(eqtl_target$Freq1) ||
    any(!is.finite(gwas_region$Freq1)) ||
    any(!is.finite(eqtl_target$Freq1)) ||
    any(gwas_region$Freq1 < 0 | gwas_region$Freq1 > 1) ||
    any(eqtl_target$Freq1 < 0 | eqtl_target$Freq1 > 1)
  ) {
    stop("Invalid allele frequencies for ", gene_name)
  }
  
  gwas_region[, MAF := pmin(Freq1, 1 - Freq1)]
  eqtl_target[, MAF := pmin(Freq1, 1 - Freq1)]
  
  gwas_zero_maf <- gwas_region[MAF == 0, .N]
  eqtl_zero_maf <- eqtl_target[MAF == 0, .N]
  
  gwas_valid <- gwas_region[MAF > 0]
  eqtl_valid <- eqtl_target[MAF > 0]
  

  # Identify and align shared variants
  shared_variants <- intersect(
    gwas_valid$MarkerName,
    eqtl_valid$MarkerName
  )
  
  if (length(shared_variants) == 0) {
    stop("No shared variants available for ", gene_name)
  }
  
  gwas_shared <- gwas_valid[
    MarkerName %chin% shared_variants
  ]
  
  eqtl_shared <- eqtl_valid[
    MarkerName %chin% shared_variants
  ]
  
  data.table::setorder(gwas_shared, MarkerName)
  data.table::setorder(eqtl_shared, MarkerName)
  
  if (!identical(
    gwas_shared$MarkerName,
    eqtl_shared$MarkerName
  )) {
    stop("Variant ordering mismatch for ", gene_name)
  }
  
  # Verify allele frequencies agree across datasets
  if (!isTRUE(all.equal(
    gwas_shared$Freq1,
    eqtl_shared$Freq1,
    tolerance = 1e-10
  ))) {
    stop("Allele frequency mismatch for ", gene_name)
  }
  
  # Validate GWAS and eQTL association statistics
  if (
    any(!is.finite(gwas_shared$Effect)) ||
    any(!is.finite(gwas_shared$StdErr)) ||
    any(gwas_shared$StdErr <= 0)
  ) {
    stop("Invalid GWAS effect estimates or standard errors for ", gene_name)
  }
  
  if (
    anyNA(eqtl_shared$selected_stats_valid) ||
    !all(eqtl_shared$selected_stats_valid) ||
    any(!is.finite(eqtl_shared$selected_beta)) ||
    any(!is.finite(eqtl_shared$selected_se)) ||
    any(eqtl_shared$selected_se <= 0)
  ) {
    stop("Invalid selected eQTL statistics for ", gene_name)
  }
  

  # Check GWAS allele representation
  marker_parts <- data.table::tstrsplit(
    gwas_shared$MarkerName,
    "_",
    fixed = TRUE
  )
  
  if (
    length(marker_parts) != 3 ||
    any(lengths(marker_parts) != nrow(gwas_shared))
  ) {
    stop("Unexpected MarkerName structure for ", gene_name)
  }
  
  allele_check <- data.table::data.table(
    Marker_Allele1 = toupper(marker_parts[[2]]),
    Marker_Allele2 = toupper(marker_parts[[3]]),
    GWAS_Allele1 = toupper(gwas_shared$Allele1),
    GWAS_Allele2 = toupper(gwas_shared$Allele2)
  )
  
  allele_check[, exact_match :=
                 Marker_Allele1 == GWAS_Allele1 &
                 Marker_Allele2 == GWAS_Allele2
  ]
  
  allele_check[, reversed_match :=
                 Marker_Allele1 == GWAS_Allele2 &
                 Marker_Allele2 == GWAS_Allele1
  ]
  
  allele_check[, allele_pair_match :=
                 exact_match | reversed_match
  ]
  
  if (
    anyNA(allele_check$allele_pair_match) ||
    !all(allele_check$allele_pair_match)
  ) {
    stop("Unmatched GWAS allele pairs for ", gene_name)
  }
  

  # Construct coloc input datasets
  gwas_coloc <- list(
    snp = gwas_shared$MarkerName,
    beta = gwas_shared$Effect,
    varbeta = gwas_shared$StdErr^2,
    MAF = gwas_shared$MAF,
    N = gwas_n,
    type = "cc",
    s = case_fraction
  )
  
  eqtl_coloc <- list(
    snp = eqtl_shared$MarkerName,
    beta = eqtl_shared$selected_beta,
    varbeta = eqtl_shared$selected_se^2,
    MAF = eqtl_shared$MAF,
    N = eqtl_n,
    type = "quant"
  )
  
  # Final input validation
  if (
    !identical(gwas_coloc$snp, eqtl_coloc$snp) ||
    any(!is.finite(gwas_coloc$beta)) ||
    any(!is.finite(gwas_coloc$varbeta)) ||
    any(!is.finite(eqtl_coloc$beta)) ||
    any(!is.finite(eqtl_coloc$varbeta)) ||
    any(gwas_coloc$varbeta <= 0) ||
    any(eqtl_coloc$varbeta <= 0) ||
    any(!is.finite(gwas_coloc$MAF)) ||
    any(!is.finite(eqtl_coloc$MAF))
  ) {
    stop("Invalid colocalization input datasets for ", gene_name)
  }
  
  # Run colocalization
  coloc_result <- coloc::coloc.abf(
    dataset1 = gwas_coloc,
    dataset2 = eqtl_coloc,
    p1 = p1,
    p2 = p2,
    p12 = p12
  )
  
  # Return results and diagnostics
  list(
    candidate = gene_name,
    gene_id = gene_id,
    region = region_id,
    prioritization_tier = prioritization_tier,
    analysis_role = analysis_role,
    
    priors = list(
      p1 = p1,
      p2 = p2,
      p12 = p12
    ),
    
    qc = list(
      gwas_variants = nrow(gwas_region),
      eqtl_variants = nrow(eqtl_target),
      gwas_zero_maf = gwas_zero_maf,
      eqtl_zero_maf = eqtl_zero_maf,
      gwas_retained = nrow(gwas_valid),
      eqtl_retained = nrow(eqtl_valid),
      shared_variants = length(shared_variants),
      exact_allele_matches = sum(allele_check$exact_match),
      reversed_allele_matches = sum(allele_check$reversed_match),
      unmatched_alleles = sum(!allele_check$allele_pair_match)
    ),
    
    coloc_summary = coloc_result$summary,
    coloc_result = coloc_result
  )
}

# Test FGD6, region 540
fgd6_result <- run_candidate_coloc(
  gene_name = "FGD6",
  gene_id = "ENSG00000180263",
  region_id = 540,
  prioritization_tier = "Strong",
  analysis_role = "Primary",
  gwas_data = gwas_data,
  eqtl_data = eqtl_data
)

names(fgd6_result)
fgd6_result$coloc_summary

head(fgd6_result$coloc_result$results)

# Run remaining candidates
# Exclude FGD6, which has already been tested.
remaining_targets <- candidate_targets[
  !(gene_name == "FGD6" & region_id == 540)
]

# Run the remaining candidate analyses.
focused_coloc_results <- setNames(
  lapply(seq_len(nrow(remaining_targets)), function(i) {
    
    target <- remaining_targets[i]
    
    run_candidate_coloc(
      gene_name = target$gene_name,
      gene_id = target$gene_id,
      region_id = target$region_id,
      prioritization_tier = target$prioritization_tier,
      analysis_role = target$analysis_role,
      gwas_data = gwas_data,
      eqtl_data = eqtl_data
    )
  }),
  remaining_targets$gene_name
)

names(focused_coloc_results)

for (gene in names(focused_coloc_results)) {
  
  cat("\nCandidate:", gene, "\n")
  
  print(focused_coloc_results[[gene]]$qc)
  
  print(focused_coloc_results[[gene]]$coloc_summary)
}

# ------------------------------------------------------------
# Section 9: Colocalization prior sensitivity analysis
# ------------------------------------------------------------

p12_values <- c(1e-6, 1e-5, 5e-5)

sensitivity_rows <- list()
row_index <- 1L

for (i in seq_len(nrow(candidate_targets))) {
  
  target <- candidate_targets[i]
  
  for (p12_value in p12_values) {
    
    cat(
      "\nRunning:", target$gene_name,
      "| Region:", target$region_id,
      "| p12:", p12_value, "\n"
    )
    
    result <- run_candidate_coloc(
      gene_name = target$gene_name,
      gene_id = target$gene_id,
      region_id = target$region_id,
      prioritization_tier = target$prioritization_tier,
      analysis_role = target$analysis_role,
      gwas_data = gwas_data,
      eqtl_data = eqtl_data,
      p12 = p12_value
    )
    
    summary <- result$coloc_summary
    
    sensitivity_rows[[row_index]] <- data.table::data.table(
      candidate = result$candidate,
      gene_id = result$gene_id,
      region_id = result$region,
      prioritization_tier = result$prioritization_tier,
      analysis_role = result$analysis_role,
      p1 = result$priors$p1,
      p2 = result$priors$p2,
      p12 = result$priors$p12,
      nsnps = summary["nsnps"],
      PP.H0.abf = summary["PP.H0.abf"],
      PP.H1.abf = summary["PP.H1.abf"],
      PP.H2.abf = summary["PP.H2.abf"],
      PP.H3.abf = summary["PP.H3.abf"],
      PP.H4.abf = summary["PP.H4.abf"]
    )
    
    row_index <- row_index + 1L
  }
}

focused_coloc_sensitivity <- data.table::rbindlist(
  sensitivity_rows,
  use.names = TRUE
)

data.table::setorder(
  focused_coloc_sensitivity,
  region_id,
  candidate,
  p12
)

dim(focused_coloc_sensitivity)

focused_coloc_sensitivity[
  ,
  .(
    candidate,
    region_id,
    p12,
    nsnps,
    PP.H1.abf,
    PP.H3.abf,
    PP.H4.abf
  )
]

# Combine the separately tested FGD6 result with the six remaining candidates.
focused_coloc_results <- c(
  list(FGD6 = fgd6_result),
  focused_coloc_results
)

# Confirm all seven candidates are present.
names(focused_coloc_results)

stopifnot(
  length(focused_coloc_results) == 7L,
  setequal(
    names(focused_coloc_results),
    candidate_targets$gene_name
  )
)

# Primary colocalization summary.
focused_coloc_candidate_summary <- data.table::rbindlist(
  lapply(focused_coloc_results, function(x) {
    
    s <- x$coloc_summary
    
    data.table::data.table(
      candidate = x$candidate,
      gene_id = x$gene_id,
      region_id = x$region,
      prioritization_tier = x$prioritization_tier,
      analysis_role = x$analysis_role,
      p1 = x$priors$p1,
      p2 = x$priors$p2,
      p12 = x$priors$p12,
      nsnps = as.integer(s["nsnps"]),
      PP.H0.abf = as.numeric(s["PP.H0.abf"]),
      PP.H1.abf = as.numeric(s["PP.H1.abf"]),
      PP.H2.abf = as.numeric(s["PP.H2.abf"]),
      PP.H3.abf = as.numeric(s["PP.H3.abf"]),
      PP.H4.abf = as.numeric(s["PP.H4.abf"])
    )
  }),
  use.names = TRUE
)

# Primary colocalization QC.
focused_coloc_candidate_qc <- data.table::rbindlist(
  lapply(focused_coloc_results, function(x) {
    
    data.table::as.data.table(x$qc)[
      ,
      `:=`(
        candidate = x$candidate,
        gene_id = x$gene_id,
        region_id = x$region,
        prioritization_tier = x$prioritization_tier,
        analysis_role = x$analysis_role
      )
    ]
  }),
  use.names = TRUE,
  fill = TRUE
)

data.table::setcolorder(
  focused_coloc_candidate_qc,
  c(
    "candidate", "gene_id", "region_id",
    "prioritization_tier", "analysis_role",
    setdiff(names(focused_coloc_candidate_qc),
            c("candidate", "gene_id", "region_id",
              "prioritization_tier", "analysis_role"))
  )
)

data.table::setorder(focused_coloc_candidate_summary, region_id, candidate)
data.table::setorder(focused_coloc_candidate_qc, region_id, candidate)

focused_coloc_input_audit <- data.table::rbindlist(
  lapply(seq_len(nrow(candidate_targets)), function(i) {
    
    target <- candidate_targets[i]
    
    gwas_sub <- gwas_data[
      FGWAS_region == target$region_id
    ]
    
    eqtl_sub <- eqtl_data[
      FGWAS_region == target$region_id &
        gene == target$gene_id
    ]
    
    shared <- intersect(
      unique(gwas_sub$MarkerName),
      unique(eqtl_sub$MarkerName)
    )
    
    data.table::data.table(
      candidate = target$gene_name,
      gene_id = target$gene_id,
      region_id = target$region_id,
      prioritization_tier = target$prioritization_tier,
      analysis_role = target$analysis_role,
      n_gwas_records = nrow(gwas_sub),
      n_gwas_variants = data.table::uniqueN(gwas_sub$MarkerName),
      n_eqtl_records = nrow(eqtl_sub),
      n_eqtl_variants = data.table::uniqueN(eqtl_sub$MarkerName),
      n_shared_variants = length(shared),
      n_eqtl_valid_records = sum(
        eqtl_sub$selected_stats_valid %in% TRUE,
        na.rm = TRUE
      ),
      n_eqtl_invalid_records = sum(
        is.na(eqtl_sub$selected_stats_valid) |
          !eqtl_sub$selected_stats_valid,
        na.rm = TRUE
      )
    )
  }),
  use.names = TRUE
)

data.table::setorder(focused_coloc_input_audit, region_id, candidate)

# Expected dimensions and candidate coverage.
stopifnot(
  nrow(focused_coloc_candidate_summary) == 7L,
  nrow(focused_coloc_candidate_qc) == 7L,
  nrow(focused_coloc_input_audit) == 7L,
  nrow(focused_coloc_sensitivity) == 21L,
  setequal(
    focused_coloc_candidate_summary$candidate,
    candidate_targets$gene_name
  )
)

# Confirm the primary analysis uses the standard priors.
stopifnot(
  all(focused_coloc_candidate_summary$p1 == 1e-4),
  all(focused_coloc_candidate_summary$p2 == 1e-4),
  all(focused_coloc_candidate_summary$p12 == 1e-5)
)

# Confirm posterior probabilities sum to approximately one.
primary_posterior_sum <- rowSums(
  focused_coloc_candidate_summary[
    ,
    .(PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)
  ]
)

sensitivity_posterior_sum <- rowSums(
  focused_coloc_sensitivity[
    ,
    .(PP.H0.abf, PP.H1.abf, PP.H2.abf, PP.H3.abf, PP.H4.abf)
  ]
)

stopifnot(
  all(abs(primary_posterior_sum - 1) < 1e-6),
  all(abs(sensitivity_posterior_sum - 1) < 1e-6)
)

# Confirm primary shared-variant counts agree with QC.
stopifnot(
  all(
    focused_coloc_candidate_summary$nsnps ==
      focused_coloc_candidate_qc$shared_variants
  )
)

# Confirm the sensitivity analysis includes all three prior settings
# for each candidate.
stopifnot(
  all(
    focused_coloc_sensitivity[
      ,
      .N,
      by = candidate
    ]$N == 3L
  ),
  setequal(
    unique(focused_coloc_sensitivity$p12),
    c(1e-6, 1e-5, 5e-5)
  )
)

# Confirm allele-pair checks passed for every primary analysis.
stopifnot(
  all(focused_coloc_candidate_qc$unmatched_alleles == 0),
  all(
    focused_coloc_candidate_qc$exact_allele_matches +
      focused_coloc_candidate_qc$reversed_allele_matches ==
      focused_coloc_candidate_qc$shared_variants
  )
)

# Confirm the reconstructed input audit agrees with the earlier
# expected shared-variant counts.
expected_shared <- c(
  FHL3 = 2012L,
  LIPA = 1972L,
  FGD6 = 2822L,
  `AC012568.1` = 2208L,
  `AC016355.1` = 1054L,
  `AC020908.3` = 2500L,
  `HLA-C` = 8781L
)

stopifnot(
  all(
    focused_coloc_input_audit$n_shared_variants ==
      expected_shared[focused_coloc_input_audit$candidate]
  )
)

cat("All focused colocalization consistency checks passed.\n")

# Combine primary variant-level results across all seven candidates.
focused_coloc_variant_results <- data.table::rbindlist(
  lapply(focused_coloc_results, function(x) {
    
    variant_results <- data.table::as.data.table(
      x$coloc_result$results
    )
    
    variant_results[
      ,
      `:=`(
        candidate = x$candidate,
        gene_id = x$gene_id,
        region_id = x$region,
        prioritization_tier = x$prioritization_tier,
        analysis_role = x$analysis_role
      )
    ]
    
    variant_results
  }),
  use.names = TRUE,
  fill = TRUE
)

# Put candidate identifiers first.
data.table::setcolorder(
  focused_coloc_variant_results,
  c(
    "candidate", "gene_id", "region_id",
    "prioritization_tier", "analysis_role",
    setdiff(
      names(focused_coloc_variant_results),
      c("candidate", "gene_id", "region_id",
        "prioritization_tier", "analysis_role")
    )
  )
)

# Export all focused colocalization outputs.
data.table::fwrite(
  focused_coloc_candidate_summary,
  file.path(results_table_dir, "focused_coloc_candidate_summary.tsv"),
  sep = "\t"
)

data.table::fwrite(
  focused_coloc_sensitivity,
  file.path(results_table_dir, "focused_coloc_prior_sensitivity.tsv"),
  sep = "\t"
)

data.table::fwrite(
  focused_coloc_candidate_qc,
  file.path(results_table_dir, "focused_coloc_candidate_qc.tsv"),
  sep = "\t"
)

data.table::fwrite(
  focused_coloc_input_audit,
  file.path(results_table_dir, "focused_coloc_input_audit.tsv"),
  sep = "\t"
)

data.table::fwrite(
  focused_coloc_variant_results,
  file.path(results_table_dir, "focused_coloc_variant_results.tsv"),
  sep = "\t"
)

exported_files <- file.path(
  results_table_dir,
  c(
    "focused_coloc_candidate_summary.tsv",
    "focused_coloc_prior_sensitivity.tsv",
    "focused_coloc_candidate_qc.tsv",
    "focused_coloc_input_audit.tsv",
    "focused_coloc_variant_results.tsv"
  )
)

export_check <- data.table::data.table(
  file = basename(exported_files),
  exists = file.exists(exported_files),
  size_bytes = ifelse(
    file.exists(exported_files),
    file.info(exported_files)$size,
    NA_real_
  )
)

print(export_check)

stopifnot(
  all(export_check$exists),
  all(export_check$size_bytes > 0)
)

