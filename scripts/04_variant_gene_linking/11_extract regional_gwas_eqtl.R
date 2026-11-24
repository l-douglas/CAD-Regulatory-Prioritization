# 11_extract_regional_gwas_eqtl.R
#
# Purpose:
#   Integrate the full regional CAD GWAS variant set with
#   Hodonsky et al. (2024) coronary artery eQTL summary statistics.
#
# Inputs:
#   - Aragam regional GWAS associations
#   - Regional GWAS-to-dbSNP mapping tables
#   - Chromosome-specific Hodonsky mixQTL summary statistics
#
# Outputs:
#   - Regional GWAS-to-eQTL identifier mapping
#   - Regional eQTL association records
#   - Integration QC summaries


# ------------------------------------------------------------
# 1. Load packages and define paths
# ------------------------------------------------------------

library(data.table)

project_dir <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

if (!file.exists(file.path(project_dir, "renv.lock"))) {
  stop("Please run this script from the project root directory.")
}

# Input directories and files

gwas_file <- file.path(
  project_dir,
  "data/interim/aragam_regional_gwas",
  "aragam_cad_gwas_regional_associations.csv"
)

mapping_file <- file.path(
  project_dir,
  "data/interim/dbsnp_mapping",
  "regional_gwas_dbsnp_mapping_long.tsv"
)

eqtl_dir <- file.path(
  project_dir,
  "data/external/hodonsky_2024",
  "UVA_coronary_mixQTL_sumstats_by_chromosome"
)

# Output directory

output_dir <- file.path(
  project_dir,
  "data/interim/regional_gwas_eqtl"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 2. Load and validate GWAS and dbSNP mapping data
# ------------------------------------------------------------

# Load regional GWAS associations
regional_gwas <- fread(gwas_file)

# Load long-format dbSNP mapping
dbsnp_mapping <- fread(mapping_file)

# Required columns

required_gwas_columns <- c(
  "FGWAS_region",
  "MarkerName",
  "CHR",
  "BP",
  "Allele1",
  "Allele2",
  "Effect",
  "StdErr",
  "P-value"
)

required_mapping_columns <- c(
  "MarkerName",
  "CHR",
  "BP",
  "Allele1",
  "Allele2",
  "rsID",
  "REF",
  "ALT",
  "VC"
)

# Validate input structures

if (!all(required_gwas_columns %in% names(regional_gwas))) {
  stop("Unexpected regional GWAS column structure.")
}

if (!all(required_mapping_columns %in% names(dbsnp_mapping))) {
  stop("Unexpected dbSNP mapping column structure.")
}

# Standardize allele capitalization

regional_gwas[
  ,
  `:=`(
    Allele1 = toupper(Allele1),
    Allele2 = toupper(Allele2)
  )
]

dbsnp_mapping[
  ,
  `:=`(
    Allele1 = toupper(Allele1),
    Allele2 = toupper(Allele2),
    REF = toupper(REF),
    ALT = toupper(ALT)
  )
]

# Basic input summaries

cat("\nRegional GWAS data\n")
cat("-----------------\n")
cat("Regional association records:", nrow(regional_gwas), "\n")
cat("Unique GWAS variants:", uniqueN(regional_gwas$MarkerName), "\n")
cat("Unique CAD regions:", uniqueN(regional_gwas$FGWAS_region), "\n")

cat("\ndbSNP mapping data\n")
cat("------------------\n")
cat("Mapping records:", nrow(dbsnp_mapping), "\n")
cat("Unique GWAS variants mapped:", uniqueN(dbsnp_mapping$MarkerName), "\n")
cat("Unique rsIDs:", uniqueN(dbsnp_mapping$rsID), "\n")

# Check for missing essential identifiers

cat("\nMissing identifier checks\n")
cat("-------------------------\n")

cat(
  "GWAS records missing MarkerName:",
  regional_gwas[is.na(MarkerName), .N],
  "\n"
)

cat(
  "Mapping records missing rsID:",
  dbsnp_mapping[is.na(rsID) | rsID == "", .N],
  "\n"
)

# Verify that mapping records refer to existing GWAS variants

unmatched_mapping_variants <- setdiff(
  unique(dbsnp_mapping$MarkerName),
  unique(regional_gwas$MarkerName)
)

cat(
  "Mapping variants absent from regional GWAS:",
  length(unmatched_mapping_variants),
  "\n"
)


# ------------------------------------------------------------
# Step 3: Join regional GWAS records to dbSNP mappings
# ------------------------------------------------------------

# Keep only the dbSNP fields needed for downstream integration.
# GWAS coordinates and alleles are already retained in regional_gwas.
dbsnp_mapping_subset <- dbsnp_mapping[
  ,
  .(MarkerName, rsID, REF, ALT, VC)
]

# Join by MarkerName, retaining every regional GWAS record.
# Multiple rsIDs per GWAS variant are intentionally preserved.
regional_gwas_dbsnp <- merge(
  regional_gwas,
  dbsnp_mapping_subset,
  by = "MarkerName",
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)

# Summarize mapping coverage.
cat("\nRegional GWAS-to-dbSNP mapping:\n")
cat("Joined records:", nrow(regional_gwas_dbsnp), "\n")
cat(
  "Records with an rsID:",
  sum(!is.na(regional_gwas_dbsnp$rsID)),
  "\n"
)
cat(
  "Records without an rsID:",
  sum(is.na(regional_gwas_dbsnp$rsID)),
  "\n"
)
cat(
  "Unique GWAS variants with an rsID:",
  uniqueN(regional_gwas_dbsnp[!is.na(rsID), MarkerName]),
  "\n"
)
cat(
  "Unique GWAS variants without an rsID:",
  uniqueN(regional_gwas_dbsnp[is.na(rsID), MarkerName]),
  "\n"
)

# Summarize the number of rsIDs associated with each GWAS variant.
mapping_multiplicity <- regional_gwas_dbsnp[
  !is.na(rsID),
  .(n_unique_rsIDs = uniqueN(rsID)),
  by = MarkerName
]

cat("\nMapping multiplicity among matched variants:\n")
print(mapping_multiplicity[, .N, by = n_unique_rsIDs][order(n_unique_rsIDs)])

# Save the complete regional GWAS-to-dbSNP mapping.
fwrite(
  regional_gwas_dbsnp,
  file.path(output_dir, "regional_gwas_dbsnp_mapping.tsv"),
  sep = "\t"
)


# ------------------------------------------------------------
# Step 4: Prepare rsID lookup set for Hodonsky eQTL extraction
# ------------------------------------------------------------

target_rsids <- unique(
  regional_gwas_dbsnp[!is.na(rsID), rsID]
)

cat("\nHodonsky eQTL lookup set:\n")
cat("Unique rsIDs to search:", length(target_rsids), "\n")
cat("Missing rsIDs:", sum(is.na(target_rsids)), "\n")

# Save the lookup set for reproducibility and inspection.
fwrite(
  data.table(rsID = sort(target_rsids)),
  file.path(output_dir, "regional_gwas_target_rsids.tsv"),
  sep = "\t"
)


# ------------------------------------------------------------
# Step 5: Set up chromosome-specific eQTL extraction
# ------------------------------------------------------------

eqtl_columns <- c(
  "gene",
  "gene_name",
  "variant",
  "pval.trc",
  "stat.trc",
  "stat_type.trc",
  "bhat.trc",
  "se.trc",
  "pval.asc",
  "stat.asc",
  "stat_type.asc",
  "bhat.asc",
  "se.asc",
  "pval.meta",
  "stat.meta",
  "bhat.meta",
  "se.meta",
  "method.meta"
)

eqtl_files <- file.path(
  eqtl_dir,
  paste0("chr", 1:22, "_mixQTL_UVA_coronary_sumstats.tsv.gz")
)

missing_eqtl_files <- eqtl_files[!file.exists(eqtl_files)]

if (length(missing_eqtl_files) > 0) {
  stop(
    "Missing Hodonsky chromosome files:\n",
    paste(missing_eqtl_files, collapse = "\n")
  )
}

cat("\nHodonsky chromosome files found:", length(eqtl_files), "\n")

# Inspect the first file's header without loading its full contents.
eqtl_header <- names(
  fread(
    eqtl_files[1],
    nrows = 0
  )
)

missing_eqtl_columns <- setdiff(eqtl_columns, eqtl_header)

if (length(missing_eqtl_columns) > 0) {
  stop(
    "Missing expected eQTL columns:\n",
    paste(missing_eqtl_columns, collapse = ", ")
  )
}

cat("All expected eQTL columns are present.\n")


# ------------------------------------------------------------
# Step 6: Test eQTL extraction on chromosome 1
# ------------------------------------------------------------

chr1_eqtl <- fread(
  eqtl_files[1],
  select = eqtl_columns
)

cat("\nChromosome 1 extraction test:\n")
cat("Total eQTL records read:", nrow(chr1_eqtl), "\n")
cat("Unique eQTL rsIDs:", uniqueN(chr1_eqtl$variant), "\n")

chr1_matches <- chr1_eqtl[variant %chin% target_rsids]

chr1_matches[, eqtl_file_chr := 1L]

cat("Matching eQTL records:", nrow(chr1_matches), "\n")
cat("Unique matching rsIDs:", uniqueN(chr1_matches$variant), "\n")
cat("Unique matching genes:", uniqueN(chr1_matches$gene), "\n")

# Inspect a few matched records.
print(head(chr1_matches, 3))


# ------------------------------------------------------------
# Step 7: Extract matching eQTL records across chromosomes
# ------------------------------------------------------------

eqtl_matches_by_chr <- vector("list", length(eqtl_files))

for (i in seq_along(eqtl_files)) {
  
  chr_num <- i
  
  cat("\nProcessing chromosome", chr_num, "...\n")
  
  eqtl_chr <- fread(
    eqtl_files[i],
    select = eqtl_columns
  )
  
  matches_chr <- eqtl_chr[variant %chin% target_rsids]
  
  matches_chr[, eqtl_file_chr := chr_num]
  
  eqtl_matches_by_chr[[i]] <- matches_chr
  
  cat("  Records read:", nrow(eqtl_chr), "\n")
  cat("  Matching records:", nrow(matches_chr), "\n")
  cat("  Unique matching rsIDs:", uniqueN(matches_chr$variant), "\n")
  
  rm(eqtl_chr, matches_chr)
}

# Combine chromosome-specific matches.
regional_eqtl_matches <- rbindlist(
  eqtl_matches_by_chr,
  use.names = TRUE
)

cat("\nCombined regional eQTL extraction:\n")
cat("Total matching records:", nrow(regional_eqtl_matches), "\n")
cat("Unique matching rsIDs:", uniqueN(regional_eqtl_matches$variant), "\n")
cat("Unique matching genes:", uniqueN(regional_eqtl_matches$gene), "\n")
cat("Chromosomes represented:", uniqueN(regional_eqtl_matches$eqtl_file_chr), "\n")


# ------------------------------------------------------------
# Step 8: Validate extracted eQTL records
# ------------------------------------------------------------

# Check whether any rsIDs appear in multiple chromosome files.
rsid_chromosome_check <- regional_eqtl_matches[
  ,
  .(n_chromosomes = uniqueN(eqtl_file_chr)),
  by = variant
]

cat("\nrsID chromosome consistency:\n")
cat(
  "rsIDs appearing in multiple chromosome files:",
  sum(rsid_chromosome_check$n_chromosomes > 1),
  "\n"
)

# Check uniqueness of gene-variant associations.
gene_variant_duplicates <- regional_eqtl_matches[
  ,
  .N,
  by = .(gene, variant)
][N > 1]

cat("\nGene-variant pair uniqueness:\n")
cat("Total gene-variant pairs:",
    uniqueN(regional_eqtl_matches[, .(gene, variant)]), "\n")
cat("Duplicated gene-variant pairs:", nrow(gene_variant_duplicates), "\n")
cat(
  "Records belonging to duplicated pairs:",
  sum(gene_variant_duplicates$N),
  "\n"
)

# Inspect duplicate pairs if present.
if (nrow(gene_variant_duplicates) > 0) {
  print(head(gene_variant_duplicates, 10))
}


# ------------------------------------------------------------
# Step 9: Join regional GWAS and eQTL associations
# ------------------------------------------------------------

regional_gwas_eqtl <- merge(
  regional_gwas_dbsnp[!is.na(rsID)],
  regional_eqtl_matches,
  by.x = "rsID",
  by.y = "variant",
  all = FALSE,
  allow.cartesian = TRUE,
  sort = FALSE
)

cat("\nIntegrated regional GWAS-eQTL associations:\n")
cat("Total association records:", nrow(regional_gwas_eqtl), "\n")
cat("Unique GWAS variants:", uniqueN(regional_gwas_eqtl$MarkerName), "\n")
cat("Unique rsIDs:", uniqueN(regional_gwas_eqtl$rsID), "\n")
cat("Unique genes:", uniqueN(regional_gwas_eqtl$gene), "\n")
cat("FGWAS regions represented:", uniqueN(regional_gwas_eqtl$FGWAS_region), "\n")
cat("Chromosome files represented:", uniqueN(regional_gwas_eqtl$eqtl_file_chr), "\n")

# Save the integrated association table.
fwrite(
  regional_gwas_eqtl,
  file.path(output_dir, "regional_gwas_eqtl_associations.tsv"),
  sep = "\t"
)


# ------------------------------------------------------------
# Step 11: Check chromosome consistency
# ------------------------------------------------------------

regional_gwas_eqtl[
  ,
  chromosome_match := as.character(CHR) ==
    as.character(eqtl_file_chr)
]

chromosome_qc <- regional_gwas_eqtl[
  ,
  .(
    n_records = .N,
    n_matching = sum(chromosome_match),
    n_mismatching = sum(!chromosome_match),
    n_unique_variants = uniqueN(MarkerName)
  )
]

cat("\nChromosome consistency:\n")
print(chromosome_qc)

# Inspect any mismatching records.
chromosome_mismatches <- regional_gwas_eqtl[
  chromosome_match == FALSE,
  .(
    MarkerName,
    CHR,
    BP,
    rsID,
    eqtl_file_chr,
    gene,
    gene_name
  )
]

cat("\nChromosome-mismatching records:", nrow(chromosome_mismatches), "\n")

if (nrow(chromosome_mismatches) > 0) {
  print(head(chromosome_mismatches, 10))
}


