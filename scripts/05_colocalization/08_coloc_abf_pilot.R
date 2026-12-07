
# ============================================================
# 08_coloc_abf_pilot.R
#
# Purpose:
#   Conduct an exploratory coloc.abf pilot analysis for
#   CAD-associated TCF21 (FGWAS region 2108).
#
# Study:
#   Integrative Computational Framework for Prioritizing
#   Noncoding Regulatory Variants in Coronary Artery Disease
#
# Author: Luke Douglas
# ============================================================


# ============================================================
# 1. CONFIGURATION
# ============================================================

# Project configuration
project_root <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

# Analysis identifiers
target_region <- "2108"
target_gene <- "ENSG00000118526"
target_gene_name <- "TCF21"

# Sample sizes
gwas_n <- 1165690
eqtl_n <- 138

# Colocalization priors
prior_p1 <- 1e-4
prior_p2 <- 1e-4
prior_p12 <- 1e-5

# Input files
gwas_file <- file.path(
  project_root,
  "data/interim/aragam_regional_gwas",
  "aragam_cad_gwas_regional_associations.csv"
)

eqtl_file <- file.path(
  project_root,
  "data/interim/colocalization",
  "coloc_ready_associations.tsv"
)

region_file <- file.path(
  project_root,
  "data/processed",
  "fine_mapped_regions_clean.csv"
)

# Output directories
interim_dir <- file.path(
  project_root,
  "data/interim/colocalization"
)

results_table_dir <- file.path(
  project_root,
  "results/tables"
)

results_figure_dir <- file.path(
  project_root,
  "results/figures"
)



# ============================================================
# 1B. DEPENDENCY AND FILESYSTEM VALIDATION
# ============================================================

# Required R packages
required_packages <- c(
  "data.table",
  "coloc"
)

# Load required packages
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

# Check package availability
missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

message("Package dependencies verified.")

# Validate input files
input_files <- c(
  gwas_file,
  eqtl_file,
  region_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop(
    "Required input files not found:\n",
    paste(missing_files, collapse = "\n"),
    call. = FALSE
  )
}

message("Input files verified.")

# Create output directories if necessary
output_directories <- c(
  interim_dir,
  results_table_dir,
  results_figure_dir
)

for (directory in output_directories) {
  if (!dir.exists(directory)) {
    dir.create(
      directory,
      recursive = TRUE,
      showWarnings = FALSE
    )
  }
}

# Verify output directories are writable
unwritable_directories <- output_directories[
  !vapply(
    output_directories,
    file.access,
    integer(1),
    mode = 2
  ) == 0
]

if (length(unwritable_directories) > 0) {
  stop(
    "Output directories are not writable:\n",
    paste(unwritable_directories, collapse = "\n"),
    call. = FALSE
  )
}

message("Output directories verified.")



# ============================================================
# 2. LOAD INPUT DATASETS
# ============================================================

# Load regional GWAS associations
message("Loading regional GWAS associations...")

gwas_data <- data.table::fread(
  gwas_file,
  data.table = TRUE
)

# Load colocalization-ready eQTL associations
message("Loading Hodonsky coronary eQTL associations...")

eqtl_data <- data.table::fread(
  eqtl_file,
  sep = "\t",
  data.table = TRUE
)

# Load fine-mapped region metadata
message("Loading fine-mapped region metadata...")

region_data <- data.table::fread(
  region_file,
  data.table = TRUE
)

# Report dataset dimensions
message("\nInput dataset dimensions:")

message(
  "GWAS: ",
  format(nrow(gwas_data), big.mark = ","),
  " rows x ",
  ncol(gwas_data),
  " columns"
)

message(
  "eQTL: ",
  format(nrow(eqtl_data), big.mark = ","),
  " rows x ",
  ncol(eqtl_data),
  " columns"
)

message(
  "Fine-mapped regions: ",
  format(nrow(region_data), big.mark = ","),
  " rows x ",
  ncol(region_data),
  " columns"
)

# Report column names
message("\nGWAS columns:")
print(names(gwas_data))

message("\neQTL columns:")
print(names(eqtl_data))

message("\nRegion metadata columns:")
print(names(region_data))



# ============================================================
# 3. EXTRACT TARGET REGION AND GENE
# ============================================================

# Extract fine-mapped region metadata
target_region_info <- region_data[
  FGWAS_region == as.numeric(target_region)
]

# Confirm exactly one region metadata record
if (nrow(target_region_info) != 1) {
  stop(
    "Expected exactly one metadata record for region ",
    target_region,
    "; found ",
    nrow(target_region_info),
    call. = FALSE
  )
}

# Extract regional GWAS associations
gwas_region <- gwas_data[
  FGWAS_region == as.numeric(target_region)
]

# Extract target gene's eQTL associations within the region
eqtl_target <- eqtl_data[
  FGWAS_region == as.numeric(target_region) &
    gene == target_gene
]

# Confirm that both datasets contain records
if (nrow(gwas_region) == 0) {
  stop("No GWAS associations found for target region.")
}

if (nrow(eqtl_target) == 0) {
  stop("No eQTL associations found for target gene and region.")
}

# Validate gene identity
observed_gene_names <- unique(eqtl_target$gene_name)

if (
  length(observed_gene_names) != 1 ||
  observed_gene_names != target_gene_name
) {
  stop(
    "Target gene identifier/name mismatch. Observed gene name(s): ",
    paste(observed_gene_names, collapse = ", "),
    call. = FALSE
  )
}

# Extract genomic boundaries
region_chr <- target_region_info$Chr
region_start <- target_region_info$Region_start
region_end <- target_region_info$Region_end

# Report extraction summary
message("\nTarget region and gene extracted successfully.")

message(
  "Region: ", target_region,
  " | Chromosome: ", region_chr,
  " | Coordinates: ",
  format(region_start, big.mark = ","),
  "-",
  format(region_end, big.mark = ",")
)

message(
  "Locus name: ",
  target_region_info$LocusName
)

message(
  "Lead variant: ",
  target_region_info$Lead_variant_rsID
)

message(
  "GWAS associations: ",
  format(nrow(gwas_region), big.mark = ",")
)

message(
  "Unique GWAS variants: ",
  format(uniqueN(gwas_region$MarkerName), big.mark = ",")
)

message(
  "TCF21 eQTL associations: ",
  format(nrow(eqtl_target), big.mark = ",")
)

message(
  "Unique TCF21 eQTL variants: ",
  format(uniqueN(eqtl_target$MarkerName), big.mark = ",")
)

message(
  "Target gene: ",
  observed_gene_names
)



# ============================================================
# 4. MAF CALCULATION AND VARIANT HARMONIZATION
# ============================================================

# Derive minor allele frequency from Aragam Freq1
gwas_region[, MAF := pmin(Freq1, 1 - Freq1)]

eqtl_target[, MAF := pmin(Freq1, 1 - Freq1)]

# Identify zero-MAF variants
gwas_zero_maf <- gwas_region[MAF == 0]
eqtl_zero_maf <- eqtl_target[MAF == 0]

message("\nMAF filtering:")
message("GWAS zero-MAF variants: ", nrow(gwas_zero_maf))
message("eQTL zero-MAF variants: ", nrow(eqtl_zero_maf))

# Exclude zero-MAF variants
gwas_valid <- gwas_region[MAF > 0]
eqtl_valid <- eqtl_target[MAF > 0]

# Identify shared variants
shared_variants <- intersect(
  gwas_valid$MarkerName,
  eqtl_valid$MarkerName
)

# Restrict both datasets to shared variants
gwas_shared <- gwas_valid[
  MarkerName %in% shared_variants
]

eqtl_shared <- eqtl_valid[
  MarkerName %in% shared_variants
]

# Sort both datasets by variant identifier
setorder(gwas_shared, MarkerName)
setorder(eqtl_shared, MarkerName)

# Validate variant uniqueness
if (anyDuplicated(gwas_shared$MarkerName)) {
  stop("Duplicate GWAS variant identifiers detected.")
}

if (anyDuplicated(eqtl_shared$MarkerName)) {
  stop("Duplicate eQTL variant identifiers detected.")
}

# Validate identical variant sets and ordering
if (!identical(
  gwas_shared$MarkerName,
  eqtl_shared$MarkerName
)) {
  stop("GWAS and eQTL variant sets or ordering do not match.")
}

# Report harmonization results
message("\nVariant harmonization completed.")

message(
  "GWAS variants retained: ",
  format(nrow(gwas_valid), big.mark = ",")
)

message(
  "eQTL variants retained: ",
  format(nrow(eqtl_valid), big.mark = ",")
)

message(
  "Shared variants: ",
  format(length(shared_variants), big.mark = ",")
)

message(
  "GWAS variants excluded: ",
  format(nrow(gwas_zero_maf), big.mark = ",")
)

message(
  "eQTL variants excluded: ",
  format(nrow(eqtl_zero_maf), big.mark = ",")
)

message("Variant identifiers are unique and consistently ordered.")


# ============================================================
# 5. CONSTRUCT COLOC INPUT DATASETS
# ============================================================

gwas_coloc <- list(
  snp = gwas_shared$MarkerName,
  beta = gwas_shared$Effect,
  varbeta = gwas_shared$StdErr^2,
  MAF = gwas_shared$MAF,
  N = gwas_n,
  type = "cc",
  s = 0.1557
)

eqtl_coloc <- list(
  snp = eqtl_shared$MarkerName,
  beta = eqtl_shared$selected_beta,
  varbeta = eqtl_shared$selected_se^2,
  MAF = eqtl_shared$MAF,
  N = eqtl_n,
  type = "quant"
)

# Confirm required fields and dimensions
stopifnot(
  length(gwas_coloc$snp) == length(eqtl_coloc$snp),
  identical(gwas_coloc$snp, eqtl_coloc$snp),
  all(is.finite(gwas_coloc$beta)),
  all(is.finite(gwas_coloc$varbeta)),
  all(is.finite(eqtl_coloc$beta)),
  all(is.finite(eqtl_coloc$varbeta)),
  all(gwas_coloc$varbeta > 0),
  all(eqtl_coloc$varbeta > 0),
  all(is.finite(gwas_coloc$MAF)),
  all(is.finite(eqtl_coloc$MAF))
)

cat("GWAS coloc variants:", length(gwas_coloc$snp), "\n")
cat("eQTL coloc variants:", length(eqtl_coloc$snp), "\n")
cat("GWAS beta/variance fields valid:",
    all(is.finite(gwas_coloc$beta)) &&
      all(is.finite(gwas_coloc$varbeta)), "\n")
cat("eQTL beta/variance fields valid:",
    all(is.finite(eqtl_coloc$beta)) &&
      all(is.finite(eqtl_coloc$varbeta)), "\n")

# ============================================================
# 6. CHECK GWAS ALLELE REPRESENTATION
# ============================================================

marker_parts <- tstrsplit(gwas_shared$MarkerName, "_", fixed = TRUE)

allele_check <- data.table::data.table(
  MarkerName = gwas_shared$MarkerName,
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

allele_check[, allele_pair_match := exact_match | reversed_match]

cat("Allele representation checks (case-insensitive):\n")
cat("Exact matches:", sum(allele_check$exact_match), "\n")
cat("Reversed matches:", sum(allele_check$reversed_match), "\n")
cat("Unmatched allele pairs:", sum(!allele_check$allele_pair_match), "\n")

stopifnot(
  nrow(allele_check) == length(gwas_shared$MarkerName),
  all(allele_check$allele_pair_match)
)

# Normalize allele representation to uppercase
allele_check[, `:=`(
  GWAS_Allele1 = toupper(GWAS_Allele1),
  GWAS_Allele2 = toupper(GWAS_Allele2)
)]

# Recalculate allele-pair matches
allele_check[, exact_match :=
               Marker_Allele1 == GWAS_Allele1 &
               Marker_Allele2 == GWAS_Allele2
]

allele_check[, reversed_match :=
               Marker_Allele1 == GWAS_Allele2 &
               Marker_Allele2 == GWAS_Allele1
]

allele_check[, allele_pair_match := exact_match | reversed_match]

cat("Allele representation checks after case normalization:\n")
cat("Exact matches:", sum(allele_check$exact_match), "\n")
cat("Reversed matches:", sum(allele_check$reversed_match), "\n")
cat("Unmatched allele pairs:", sum(!allele_check$allele_pair_match), "\n")

if (any(!allele_check$allele_pair_match)) {
  print(head(allele_check[allele_pair_match == FALSE], 10))
}


# ============================================================
# 7. RUN coloc.abf()
# ============================================================

coloc_result <- coloc::coloc.abf(
  dataset1 = gwas_coloc,
  dataset2 = eqtl_coloc,
  p1 = prior_p1,
  p2 = prior_p2,
  p12 = prior_p12
)

# Display summary results
print(coloc_result$summary)


# ============================================================
# 8. ADDITIONAL CANDIDATE CONFIGURATION
# ============================================================

candidate_targets <- data.table::data.table(
  gene_name = c("JUND", "PTX3", "ITGA2"),
  target_region = c(1066, 1590, 1862),
  target_gene = c(
    "ENSG00000130522",
    "ENSG00000163661",
    "ENSG00000164171"
  )
)

# Verify FGWAS region and gene mappings
candidate_validation <- merge(
  candidate_targets,
  region_data[, .(FGWAS_region, LocusName, Chr)],
  by.x = "target_region",
  by.y = "FGWAS_region",
  all.x = TRUE
)

print(candidate_validation)

# Verify that each gene has corresponding eQTL records
for (i in seq_len(nrow(candidate_targets))) {
  
  candidate <- candidate_targets[i]
  
  n_eqtl <- eqtl_data[
    FGWAS_region == candidate$target_region &
      gene == candidate$target_gene,
    .N
  ]
  
  cat(
    candidate$gene_name,
    "- eQTL records:",
    n_eqtl,
    "\n"
  )
}

# Verify gene annotations within each candidate region

for (i in seq_len(nrow(candidate_targets))) {
  
  candidate <- candidate_targets[i]
  
  gene_check <- eqtl_data[
    FGWAS_region == candidate$target_region &
      gene == candidate$target_gene,
    .(gene, gene_name)
  ][, unique(.SD)]
  
  cat("\nCandidate:", candidate$gene_name, "\n")
  cat("Expected Ensembl ID:", candidate$target_gene, "\n")
  print(gene_check)
}

# ============================================================
# 9. REUSABLE CANDIDATE COLOCALIZATION FUNCTION
# ============================================================

run_candidate_coloc <- function(
    gene_name,
    gene_id,
    region_id,
    gwas_data,
    eqtl_data,
    gwas_n = 1165690,
    eqtl_n = 138,
    case_fraction = 0.1557,
    p1 = 1e-4,
    p2 = 1e-4,
    p12 = 1e-5
) {
  
  # 1. Extract candidate-specific associations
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
  
  if (length(observed_names) != 1 ||
      observed_names != gene_name) {
    stop("Gene annotation mismatch for ", gene_name)
  }
  
  # 2. Check variant identifier uniqueness
  if (anyDuplicated(gwas_region$MarkerName) ||
      anyDuplicated(eqtl_target$MarkerName)) {
    stop("Duplicate variant identifiers detected for ", gene_name)
  }
  
  # 3. Calculate MAF and remove zero-MAF variants
  gwas_region[, MAF := pmin(Freq1, 1 - Freq1)]
  eqtl_target[, MAF := pmin(Freq1, 1 - Freq1)]
  
  gwas_zero_maf <- gwas_region[MAF == 0, .N]
  eqtl_zero_maf <- eqtl_target[MAF == 0, .N]
  
  gwas_valid <- gwas_region[MAF > 0]
  eqtl_valid <- eqtl_target[MAF > 0]
  
  # 4. Identify shared variants
  shared_variants <- intersect(
    gwas_valid$MarkerName,
    eqtl_valid$MarkerName
  )
  
  if (length(shared_variants) == 0) {
    stop("No shared variants available for ", gene_name)
  }
  
  gwas_shared <- gwas_valid[
    MarkerName %in% shared_variants
  ]
  
  eqtl_shared <- eqtl_valid[
    MarkerName %in% shared_variants
  ]
  
  data.table::setorder(gwas_shared, MarkerName)
  data.table::setorder(eqtl_shared, MarkerName)
  
  if (!identical(
    gwas_shared$MarkerName,
    eqtl_shared$MarkerName
  )) {
    stop("Variant ordering mismatch for ", gene_name)
  }
  
  # 5. Check selected eQTL statistics
  if (!all(eqtl_shared$selected_stats_valid)) {
    stop("Invalid selected eQTL statistics for ", gene_name)
  }
  
  # 6. Check allele-pair consistency
  marker_parts <- data.table::tstrsplit(
    gwas_shared$MarkerName,
    "_",
    fixed = TRUE
  )
  
  if (length(marker_parts) != 3) {
    stop("Unexpected MarkerName format for ", gene_name)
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
  
  if (!all(allele_check$allele_pair_match)) {
    stop("Unmatched allele pairs detected for ", gene_name)
  }
  
  # 7. Construct coloc datasets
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
  
  # Validate numerical inputs
  if (!all(is.finite(gwas_coloc$beta)) ||
      !all(is.finite(gwas_coloc$varbeta)) ||
      !all(is.finite(eqtl_coloc$beta)) ||
      !all(is.finite(eqtl_coloc$varbeta)) ||
      any(gwas_coloc$varbeta <= 0) ||
      any(eqtl_coloc$varbeta <= 0)) {
    stop("Invalid coloc input statistics for ", gene_name)
  }
  
  # 8. Run colocalization
  coloc_result <- coloc::coloc.abf(
    dataset1 = gwas_coloc,
    dataset2 = eqtl_coloc,
    p1 = p1,
    p2 = p2,
    p12 = p12
  )
  
  # 9. Return results and diagnostics
  list(
    candidate = gene_name,
    gene_id = gene_id,
    region = region_id,
    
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


# ============================================================
# 10. TEST REUSABLE FUNCTION WITH JUND
# ============================================================

jund_result <- run_candidate_coloc(
  gene_name = "JUND",
  gene_id = "ENSG00000130522",
  region_id = 1066,
  gwas_data = gwas_data,
  eqtl_data = eqtl_data
)

print(jund_result$qc)
print(jund_result$coloc_summary)

# ============================================================
# 11. TEST REUSABLE FUNCTION WITH PTX3
# ============================================================

ptx3_result <- run_candidate_coloc(
  gene_name = "PTX3",
  gene_id = "ENSG00000163661",
  region_id = 1590,
  gwas_data = gwas_data,
  eqtl_data = eqtl_data
)

print(ptx3_result$qc)
print(ptx3_result$coloc_summary)

# ============================================================
# 12. TEST REUSABLE FUNCTION WITH ITGA2
# ============================================================

itga2_result <- run_candidate_coloc(
  gene_name = "ITGA2",
  gene_id = "ENSG00000164171",
  region_id = 1862,
  gwas_data = gwas_data,
  eqtl_data = eqtl_data
)

print(itga2_result$qc)
print(itga2_result$coloc_summary)


# ============================================================
# 13. INVESTIGATE ALTERNATIVE PRIORS
# ============================================================

# Candidate definitions
candidates <- data.frame(
  gene_name = c("TCF21", "JUND", "PTX3", "ITGA2"),
  gene_id = c(
    "ENSG00000118526",
    "ENSG00000130522",
    "ENSG00000163661",
    "ENSG00000164171"
  ),
  region_id = c(2108, 1066, 1590, 1862)
)

# Shared-variant prior sensitivity grid
p12_values <- c(1e-6, 1e-5, 5e-5)

# Store sensitivity results
sensitivity_results <- list()

for (i in seq_len(nrow(candidates))) {
  
  for (p12 in p12_values) {
    
    gene <- candidates[i, ]
    
    result_name <- paste(
      gene$gene_name,
      format(p12, scientific = TRUE),
      sep = "_"
    )
    
    sensitivity_results[[result_name]] <- run_candidate_coloc(
      gene_name = gene$gene_name,
      gene_id = gene$gene_id,
      region_id = gene$region_id,
      gwas_data = gwas_data,
      eqtl_data = eqtl_data,
      p1 = 1e-4,
      p2 = 1e-4,
      p12 = p12
    )
  }
}

# Extract posterior probabilities into comparison table

sensitivity_summary <- do.call(
  rbind,
  lapply(names(sensitivity_results), function(x) {
    
    result <- sensitivity_results[[x]]
    parts <- strsplit(x, "_", fixed = TRUE)[[1]]
    
    data.frame(
      candidate = parts[1],
      p12 = parts[2],
      PP_H1 = unname(result$coloc_summary["PP.H1.abf"]),
      PP_H2 = unname(result$coloc_summary["PP.H2.abf"]),
      PP_H3 = unname(result$coloc_summary["PP.H3.abf"]),
      PP_H4 = unname(result$coloc_summary["PP.H4.abf"])
    )
  })
)

print(sensitivity_summary)


# ============================================================
# 14. EXPORT COLOCALIZATION RESULTS AND QC
# ============================================================

# Extract a standardized result row from each sensitivity-analysis object
extract_coloc_row <- function(x) {
  
  posterior <- x$coloc_summary
  priors <- x$coloc_result$priors
  
  data.frame(
    candidate = x$candidate,
    gene_id = x$gene_id,
    region_id = x$region,
    nsnps = unname(posterior["nsnps"]),
    p1 = unname(priors["p1"]),
    p2 = unname(priors["p2"]),
    p12 = unname(priors["p12"]),
    PP_H0 = unname(posterior["PP.H0.abf"]),
    PP_H1 = unname(posterior["PP.H1.abf"]),
    PP_H2 = unname(posterior["PP.H2.abf"]),
    PP_H3 = unname(posterior["PP.H3.abf"]),
    PP_H4 = unname(posterior["PP.H4.abf"]),
    stringsAsFactors = FALSE
  )
}

# Build complete sensitivity table
coloc_prior_sensitivity <- data.table::rbindlist(
  lapply(sensitivity_results, extract_coloc_row)
)

# Identify results using the primary prior configuration
primary_prior_results <- coloc_prior_sensitivity[
  abs(p12 - prior_p12) < 1e-12
]

# Validate one result per candidate
if (
  nrow(primary_prior_results) != nrow(candidates) ||
  anyDuplicated(primary_prior_results$candidate) > 0 ||
  length(setdiff(candidates$gene_name, primary_prior_results$candidate)) > 0
) {
  stop(
    "Primary-prior results do not contain exactly one row per candidate.",
    call. = FALSE
  )
}

# Order candidates consistently with the candidate definition
primary_prior_results[, candidate_order := match(
  candidate, candidates$gene_name
)]

data.table::setorder(primary_prior_results, candidate_order)

coloc_candidate_summary <- primary_prior_results[
  , !"candidate_order"
]

# Build candidate-level QC table
coloc_candidate_qc <- data.table::rbindlist(
  lapply(sensitivity_results[
    match(
      paste(
        candidates$gene_name,
        format(prior_p12, scientific = TRUE),
        sep = "_"
      ),
      names(sensitivity_results)
    )
  ], function(x) {
    
    qc <- x$qc
    
    data.frame(
      candidate = x$candidate,
      gene_id = x$gene_id,
      region_id = x$region,
      gwas_variants = qc$gwas_variants,
      eqtl_variants = qc$eqtl_variants,
      gwas_zero_maf = qc$gwas_zero_maf,
      eqtl_zero_maf = qc$eqtl_zero_maf,
      gwas_retained = qc$gwas_retained,
      eqtl_retained = qc$eqtl_retained,
      shared_variants = qc$shared_variants,
      exact_allele_matches = qc$exact_allele_matches,
      reversed_allele_matches = qc$reversed_allele_matches,
      unmatched_alleles = qc$unmatched_alleles,
      stringsAsFactors = FALSE
    )
  })
)

# Identify the sensitivity-analysis objects using the primary prior
expected_candidates <- candidates$gene_name

primary_sensitivity_objects <- lapply(expected_candidates, function(g) {
  
  matches <- Filter(function(x) {
    identical(x$candidate, g) &&
      abs(unname(x$coloc_result$priors["p12"]) - prior_p12) < 1e-12
  }, sensitivity_results)
  
  if (length(matches) != 1) {
    stop(
      paste("Expected exactly one primary-prior result for", g),
      call. = FALSE
    )
  }
  
  matches[[1]]
})

names(primary_sensitivity_objects) <- expected_candidates

# Confirm QC and colocalization shared-variant counts agree
qc_check <- merge(
  coloc_candidate_summary[
    , .(candidate, nsnps)
  ],
  coloc_candidate_qc[
    , .(candidate, shared_variants)
  ],
  by = "candidate"
)

if (
  nrow(qc_check) != nrow(candidates) ||
  anyDuplicated(qc_check$candidate) > 0 ||
  !setequal(qc_check$candidate, candidates$gene_name) ||
  anyNA(qc_check$nsnps) ||
  anyNA(qc_check$shared_variants) ||
  any(qc_check$nsnps != qc_check$shared_variants)
) {
  stop(
    "QC shared-variant counts do not agree with colocalization results.",
    call. = FALSE
  )
}

# Order sensitivity results by candidate and prior
coloc_prior_sensitivity[, candidate_order := match(
  candidate, candidates$gene_name
)]

data.table::setorder(
  coloc_prior_sensitivity,
  candidate_order,
  p12
)

coloc_prior_sensitivity[, candidate_order := NULL]

# Export tables
dir.create(
  results_table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

data.table::fwrite(
  coloc_candidate_summary,
  file.path(results_table_dir, "coloc_candidate_summary.tsv"),
  sep = "\t"
)

data.table::fwrite(
  coloc_prior_sensitivity,
  file.path(results_table_dir, "coloc_prior_sensitivity.tsv"),
  sep = "\t"
)

data.table::fwrite(
  coloc_candidate_qc,
  file.path(results_table_dir, "coloc_candidate_qc.tsv"),
  sep = "\t"
)

message("Colocalization results and QC tables exported successfully.")
