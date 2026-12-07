# 10_map_regional_gwas_to_dbsnp.R
#
# Map Aragam regional GWAS variants to dbSNP rsIDs.
# Reference assembly: GRCh37.p13

library(data.table)

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

project_dir <- getwd()

required_inputs <- c(
  file.path(
    project_dir,
    "data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv"
  ),
  file.path(
    project_dir,
    "data/interim/dbsnp_mapping/regional_gwas_dbsnp_records.tsv"
  )
)

if (!all(file.exists(required_inputs))) {
  stop(
    "Project directory or required input files could not be located. ",
    "Set the working directory to the project root and verify that both inputs exist."
  )
}

gwas_file <- file.path(
  project_dir,
  "data/interim/aragam_regional_gwas",
  "aragam_cad_gwas_regional_associations.csv"
)

dbsnp_dir <- file.path(
  project_dir,
  "data/external/dbsnp_grch37"
)

output_dir <- file.path(
  project_dir,
  "data/interim/dbsnp_mapping"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load regional GWAS data
# ------------------------------------------------------------

regional_gwas <- fread(gwas_file)

# ------------------------------------------------------------
# 3. Define chromosome accession mapping
# ------------------------------------------------------------

chromosome_accessions <- data.table(
  CHR = 1:22,
  accession = c(
    "NC_000001.10",
    "NC_000002.11",
    "NC_000003.11",
    "NC_000004.11",
    "NC_000005.9",
    "NC_000006.11",
    "NC_000007.13",
    "NC_000008.10",
    "NC_000009.11",
    "NC_000010.10",
    "NC_000011.9",
    "NC_000012.11",
    "NC_000013.10",
    "NC_000014.8",
    "NC_000015.9",
    "NC_000016.9",
    "NC_000017.10",
    "NC_000018.9",
    "NC_000019.9",
    "NC_000020.10",
    "NC_000021.8",
    "NC_000022.10"
  )
)

stopifnot(
  nrow(chromosome_accessions) == 22,
  uniqueN(chromosome_accessions$CHR) == 22,
  uniqueN(chromosome_accessions$accession) == 22
)

# ------------------------------------------------------------
# 4. Generate unique chromosome-position combinations
# ------------------------------------------------------------

positions <- unique(
  regional_gwas[, .(CHR, BP)]
)

positions <- merge(
  positions,
  chromosome_accessions,
  by = "CHR"
)

setorder(positions, CHR, BP)

cat("Unique GWAS positions:", nrow(positions), "\n")

# ------------------------------------------------------------
# 5. Write dbSNP position lookup file
# ------------------------------------------------------------

positions_file <- file.path(
  output_dir,
  "regional_gwas_positions.tsv"
)

fwrite(
  positions[, .(accession, BP)],
  positions_file,
  sep = "\t",
  col.names = FALSE
)

cat("Position lookup written:", positions_file, "\n")

# ------------------------------------------------------------
# 6. Generate one-base BED intervals
# ------------------------------------------------------------

positions <- fread(
  positions_file,
  col.names = c("accession", "BP")
)

# BED coordinates are zero-based, half-open.
# A one-base interval for VCF position BP is [BP - 1, BP).
positions_bed <- positions[
  ,
  .(
    accession,
    start = BP - 1L,
    end = BP
  )
]

stopifnot(
  all(positions_bed$start >= 0),
  all(positions_bed$end - positions_bed$start == 1)
)

bed_file <- file.path(
  output_dir,
  "regional_gwas_positions.bed"
)

fwrite(
  positions_bed,
  bed_file,
  sep = "\t",
  col.names = FALSE
)

cat("BED intervals:", nrow(positions_bed), "\n")
cat("BED file:", bed_file, "\n")

# ------------------------------------------------------------
# 7. Import and inspect dbSNP records
# ------------------------------------------------------------

dbsnp_file <- file.path(
  output_dir,
  "regional_gwas_dbsnp_records.tsv"
)

dbsnp <- fread(
  dbsnp_file,
  sep = "\t",
  header = FALSE,
  col.names = c(
    "accession",
    "BP",
    "rsID",
    "REF",
    "ALT",
    "VC"
  )
)

# ------------------------------------------------------------
# 8. Basic dbSNP retrieval QC
# ------------------------------------------------------------

cat("Total dbSNP records:", nrow(dbsnp), "\n")

cat(
  "Unique genomic positions:",
  uniqueN(dbsnp, by = c("accession", "BP")),
  "\n"
)

cat(
  "Unique rsIDs:",
  uniqueN(dbsnp[rsID != "."], by = "rsID"),
  "\n"
)

cat(
  "Records without rsIDs:",
  dbsnp[rsID == ".", .N],
  "\n"
)

# Variation class distribution
print(
  dbsnp[, .N, by = VC][order(-N)]
)

# Number of records per genomic position
position_counts <- dbsnp[
  ,
  .(n_records = .N),
  by = .(accession, BP)
]

print(summary(position_counts$n_records))

# Number of records with multiple alternate alleles
dbsnp[
  ,
  .(n_alternate_alleles = lengths(strsplit(ALT, ",", fixed = TRUE)))
][
  ,
  .N,
  by = n_alternate_alleles
][order(n_alternate_alleles)]

# 8. Expand dbSNP alternate alleles

# Split comma-separated ALT alleles into individual records.
dbsnp_expanded <- dbsnp[
  ,
  .(ALT = unlist(strsplit(ALT, ",", fixed = TRUE))),
  by = .(accession, BP, rsID, REF, VC)
]

# Standardize allele capitalization.
dbsnp_expanded[, REF := toupper(REF)]
dbsnp_expanded[, ALT := toupper(ALT)]

cat(
  "Expanded dbSNP allele records:",
  nrow(dbsnp_expanded),
  "\n"
)

cat(
  "Unique dbSNP rsIDs:",
  uniqueN(dbsnp_expanded$rsID),
  "\n"
)

# Check for duplicate candidate allele records.
cat(
  "Duplicate position/allele/rsID combinations:",
  dbsnp_expanded[
    ,
    .N,
    by = .(accession, BP, rsID, REF, ALT)
  ][N > 1, .N],
  "\n"
)

# Inspect a few expanded records.
print(dbsnp_expanded[1:10])

# Chromosome-to-RefSeq accession mapping (GRCh37)

chr_accessions <- data.table(
  chromosome = 1:22,
  accession = c(
    "NC_000001.10",
    "NC_000002.11",
    "NC_000003.11",
    "NC_000004.11",
    "NC_000005.9",
    "NC_000006.11",
    "NC_000007.13",
    "NC_000008.10",
    "NC_000009.11",
    "NC_000010.10",
    "NC_000011.9",
    "NC_000012.11",
    "NC_000013.10",
    "NC_000014.8",
    "NC_000015.9",
    "NC_000016.9",
    "NC_000017.10",
    "NC_000018.9",
    "NC_000019.9",
    "NC_000020.10",
    "NC_000021.8",
    "NC_000022.10"
  )
)


# 9. Prepare unique regional GWAS variants

regional_gwas <- fread(
  file.path(
    project_dir,
    "data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv"
  )
)

# Keep one record per unique GWAS variant.
gwas_variants <- unique(
  regional_gwas[
    ,
    .(MarkerName, CHR, BP, Allele1, Allele2)
  ]
)

# Standardize allele capitalization.
gwas_variants[, Allele1 := toupper(Allele1)]
gwas_variants[, Allele2 := toupper(Allele2)]

cat("Unique GWAS variants:", nrow(gwas_variants), "\n")

# Add the corresponding RefSeq chromosome accession.
gwas_variants <- merge(
  gwas_variants,
  chr_accessions,
  by.x = "CHR",
  by.y = "chromosome",
  all.x = TRUE
)

# Check chromosome accession mapping.
cat(
  "GWAS variants without chromosome accession:",
  gwas_variants[is.na(accession), .N],
  "\n"
)

# 10. Identify dbSNP records at GWAS variant positions

position_matches <- merge(
  gwas_variants,
  unique(dbsnp_expanded[, .(accession, BP)]),
  by = c("accession", "BP"),
  all = FALSE
)

cat(
  "GWAS variants with a dbSNP record at their position:",
  uniqueN(position_matches$MarkerName),
  "\n"
)

cat(
  "GWAS variants without a dbSNP record at their position:",
  nrow(gwas_variants) - uniqueN(position_matches$MarkerName),
  "\n"
)


# 11. Match GWAS variants to dbSNP alleles

# Join by chromosome accession and position.
candidate_matches <- merge(
  gwas_variants,
  dbsnp_expanded,
  by = c("accession", "BP"),
  allow.cartesian = TRUE
)

# Retain exact allele-pair matches, allowing reversed orientation.
allele_matches <- candidate_matches[
  (
    Allele1 == REF & Allele2 == ALT
  ) |
    (
      Allele2 == REF & Allele1 == ALT
    )
]

cat(
  "GWAS variants with exact allele matches:",
  uniqueN(allele_matches$MarkerName),
  "\n"
)

cat(
  "Total exact allele-match records:",
  nrow(allele_matches),
  "\n"
)

cat(
  "GWAS variants without exact allele matches:",
  nrow(gwas_variants) - uniqueN(allele_matches$MarkerName),
  "\n"
)


# 12. Assess mapping multiplicity

mapping_counts <- allele_matches[
  ,
  .(
    n_matches = .N,
    n_unique_rsIDs = uniqueN(rsID)
  ),
  by = MarkerName
]

# Distribution of matching records per GWAS variant.
print(
  mapping_counts[
    ,
    .N,
    by = n_matches
  ][order(n_matches)]
)

# Distribution of unique rsIDs per GWAS variant.
print(
  mapping_counts[
    ,
    .N,
    by = n_unique_rsIDs
  ][order(n_unique_rsIDs)]
)

# Number of variants with multiple unique rsIDs.
cat(
  "Variants with multiple unique rsIDs:",
  mapping_counts[n_unique_rsIDs > 1, .N],
  "\n"
)

# Inspect examples with multiple unique rsIDs.
ambiguous_matches <- allele_matches[
  MarkerName %in% mapping_counts[n_unique_rsIDs > 1, MarkerName]
]

print(ambiguous_matches[1:20])


# 13. Characterize multiple-rsID mappings

ambiguous_summary <- ambiguous_matches[
  ,
  .(
    n_rsIDs = uniqueN(rsID),
    variation_classes = paste(
      sort(unique(VC)),
      collapse = ";"
    ),
    allele_lengths = paste(
      sort(unique(
        nchar(c(Allele1, Allele2))
      )),
      collapse = ";"
    ),
    allele_pairs = paste(
      unique(paste(REF, ALT, sep = "/")),
      collapse = ";"
    )
  ),
  by = MarkerName
]

# Distribution by variation class.
print(
  ambiguous_matches[
    ,
    .N,
    by = VC
  ][order(-N)]
)

# Inspect whether REF/ALT orientations are reversed.
print(ambiguous_summary[1:20])


# 14. Inspect multiple-rsID SNV mappings

ambiguous_snvs <- ambiguous_matches[
  MarkerName %in% ambiguous_summary[
    grepl("SNV", variation_classes),
    MarkerName
  ] & VC == "SNV"
]

print(ambiguous_snvs[1:30])


# 15. Validate multiple-rsID mappings

ambiguous_allele_check <- ambiguous_matches[
  ,
  .(
    n_allele_pairs = uniqueN(
      paste(
        pmin(REF, ALT),
        pmax(REF, ALT),
        sep = "/"
      )
    )
  ),
  by = MarkerName
]

cat(
  "Ambiguous variants with one unique allele pair:",
  ambiguous_allele_check[n_allele_pairs == 1, .N],
  "\n"
)

cat(
  "Ambiguous variants with multiple allele pairs:",
  ambiguous_allele_check[n_allele_pairs > 1, .N],
  "\n"
)


# 16. Construct final GWAS-to-dbSNP mapping tables

# Long table: retain every exact match.
dbsnp_mapping_long <- unique(
  allele_matches[
    ,
    .(
      MarkerName,
      CHR,
      BP,
      Allele1,
      Allele2,
      rsID,
      REF,
      ALT,
      VC
    )
  ]
)

# Summary table: one row per unique GWAS variant.
dbsnp_mapping_summary <- dbsnp_mapping_long[
  ,
  .(
    n_matching_records = .N,
    n_unique_rsIDs = uniqueN(rsID),
    rsIDs = paste(
      sort(unique(rsID)),
      collapse = ";"
    )
  ),
  by = MarkerName
]

# Add variants that had no exact allele match.
dbsnp_mapping_summary <- merge(
  gwas_variants[
    ,
    .(MarkerName, CHR, BP, Allele1, Allele2)
  ],
  dbsnp_mapping_summary,
  by = "MarkerName",
  all.x = TRUE
)

# Classify every GWAS variant.
dbsnp_mapping_summary[
  ,
  mapping_status := fcase(
    is.na(n_unique_rsIDs), "unmatched",
    n_unique_rsIDs == 1, "unique",
    n_unique_rsIDs > 1, "multiple"
  )
]

# Replace missing match counts with zero.
dbsnp_mapping_summary[
  is.na(n_matching_records),
  `:=`(
    n_matching_records = 0L,
    n_unique_rsIDs = 0L,
    rsIDs = NA_character_
  )
]

# Verify final accounting.
print(
  dbsnp_mapping_summary[
    ,
    .N,
    by = mapping_status
  ][order(mapping_status)]
)

cat(
  "Total unique GWAS variants:",
  nrow(dbsnp_mapping_summary),
  "\n"
)

cat(
  "Long mapping records:",
  nrow(dbsnp_mapping_long),
  "\n"
)

# Save outputs.
fwrite(
  dbsnp_mapping_long,
  file.path(
    output_dir,
    "regional_gwas_dbsnp_mapping_long.tsv"
  ),
  sep = "\t"
)

fwrite(
  dbsnp_mapping_summary,
  file.path(
    output_dir,
    "regional_gwas_dbsnp_mapping_summary.tsv"
  ),
  sep = "\t"
)