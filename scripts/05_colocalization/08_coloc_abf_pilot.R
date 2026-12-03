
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

