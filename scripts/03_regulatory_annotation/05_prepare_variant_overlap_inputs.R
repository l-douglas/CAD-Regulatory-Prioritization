
# ============================================================
# 05_prepare_variant_overlap_inputs.R
#
# Purpose:
# Classify CAD credible-set variants for overlap with TeloHAEC
# ATAC-seq and H3k27ac consensus intervals.
#
# Genome assembly: GRCh37
# Regulatory interval coordinates: one-based, closed
# ============================================================


processed_dir <- file.path(
  project_root,
  "data",
  "processed"
)

# Load primary-chromosome variant mappings
variant_mappings_primary <- read.csv(
  file.path(processed_dir, "variant_mappings_grch37_primary.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Confirm dimensions and columns
dim(variant_mappings_primary)
names(variant_mappings_primary)

# Inspect available allele representations
head(
  variant_mappings_primary[
    ,
    c("rsID", "REF", "ALT", "Allele_string",
      "Start", "End", "Mapping_status")
  ],
  15
)

# Availability of allele information
data.frame(
  Total_variants = nrow(variant_mappings_primary),
  REF_populated = sum(
    !is.na(variant_mappings_primary$REF) &
      variant_mappings_primary$REF != ""
  ),
  ALT_populated = sum(
    !is.na(variant_mappings_primary$ALT) &
      variant_mappings_primary$ALT != ""
  ),
  Allele_string_populated = sum(
    !is.na(variant_mappings_primary$Allele_string) &
      variant_mappings_primary$Allele_string != ""
  )
)

# Mapping source breakdown
table(
  variant_mappings_primary$Mapping_status,
  useNA = "ifany"
)

# Extract non-empty allele strings
allele_strings <- variant_mappings_primary$Allele_string

allele_strings <- allele_strings[
  !is.na(allele_strings) & allele_strings != ""
]

# Count alleles per variant
allele_parts <- strsplit(allele_strings, "/", fixed = TRUE)

n_alleles <- lengths(allele_parts)

# Summarize allele counts
table(n_alleles)

# Most frequent allele strings
head(
  sort(table(allele_strings), decreasing = TRUE),
  25
)

# Identify variable-length allele representations
variable_length <- vapply(
  allele_parts,
  function(x) {
    allele_lengths <- ifelse(x == "-", 0L, nchar(x))
    length(unique(allele_lengths)) > 1
  },
  logical(1)
)

# Display examples
head(
  data.frame(
    Allele_string = allele_strings[variable_length],
    stringsAsFactors = FALSE
  ),
  20
)

# Calculate allele lengths, treating "-" as an empty allele
allele_length_summary <- data.frame(
  Allele_string = allele_strings,
  n_alleles = n_alleles,
  length_variable = vapply(
    allele_parts,
    function(x) {
      lengths <- ifelse(x == "-", 0L, nchar(x))
      length(unique(lengths)) > 1
    },
    logical(1)
  ),
  has_empty_allele = vapply(
    allele_parts,
    function(x) any(x == "-"),
    logical(1)
  )
)

# Overall classification counts
table(allele_length_summary$length_variable)

# Cross-tabulate length variability and empty alleles
with(
  allele_length_summary,
  table(length_variable, has_empty_allele)
)


# ------------------------------------------------------------
# Classify variants and prepare overlap coordinates
# ------------------------------------------------------------

variant_annotation <- as.data.frame(variant_mappings_primary)

# Preserve original coordinates explicitly
variant_annotation$Start_original <- variant_annotation$Start
variant_annotation$End_original <- variant_annotation$End

# Helper: parse an allele string, treating "-" as an empty allele
parse_alleles <- function(x) {
  
  if (is.na(x) || x == "") {
    return(character(0))
  }
  
  strsplit(x, "/", fixed = TRUE)[[1]]
}

allele_length <- function(x) {
  ifelse(x == "-", 0L, nchar(x))
}

# Initialize annotation fields
variant_annotation$n_alleles <- NA_integer_
variant_annotation$is_multiallelic <- NA
variant_annotation$has_empty_allele <- NA
variant_annotation$allele_length_variable <- NA
variant_annotation$variant_class <- "Unresolved"
variant_annotation$classification_basis <- "Unavailable"
variant_annotation$allele_representation <- "Unavailable"

variant_annotation$reference_allele <- NA_character_
variant_annotation$alternate_alleles <- NA_character_

# Classify alleles using the first allele as the reference allele
for (i in seq_len(nrow(variant_annotation))) {
  
  allele_string <- variant_annotation$Allele_string[i]
  
  if (!is.na(allele_string) && allele_string != "") {
    
    alleles <- parse_alleles(allele_string)
    basis <- "Allele_string"
    
  } else {
    
    ref <- variant_annotation$REF[i]
    alt <- variant_annotation$ALT[i]
    
    if (is.na(ref) || ref == "" ||
        is.na(alt) || alt == "") {
      next
    }
    
    # Support comma-separated alternate alleles
    alleles <- c(ref, strsplit(alt, ",", fixed = TRUE)[[1]])
    basis <- "REF_ALT"
  }
  
  if (length(alleles) < 2) {
    next
  }
  
  lengths <- allele_length(alleles)
  ref_length <- lengths[1]
  alt_lengths <- lengths[-1]
  
  variant_annotation$n_alleles[i] <- length(alleles)
  variant_annotation$is_multiallelic[i] <- length(alleles) > 2
  variant_annotation$has_empty_allele[i] <- any(alleles == "-")
  variant_annotation$allele_length_variable[i] <-
    length(unique(lengths)) > 1
  
  variant_annotation$classification_basis[i] <- basis
  variant_annotation$reference_allele[i] <- alleles[1]
  variant_annotation$alternate_alleles[i] <-
    paste(alleles[-1], collapse = "/")
  
  if (all(alt_lengths == ref_length)) {
    
    if (ref_length == 1) {
      variant_annotation$variant_class[i] <- "SNP"
    } else {
      variant_annotation$variant_class[i] <- "MNV"
    }
    
  } else if (all(alt_lengths > ref_length)) {
    
    variant_annotation$variant_class[i] <- "Insertion"
    
  } else if (all(alt_lengths < ref_length)) {
    
    variant_annotation$variant_class[i] <- "Deletion"
    
  } else {
    
    variant_annotation$variant_class[i] <- "Complex_length_variable"
  }
  
  variant_annotation$allele_representation[i] <-
    if (basis == "Allele_string") {
      "Ensembl allele string"
    } else {
      "Explicit REF/ALT"
    }
}

# ------------------------------------------------------------
# Initialize overlap-coordinate fields
# ------------------------------------------------------------

variant_annotation$overlap_start <- NA_real_
variant_annotation$overlap_end <- NA_real_
variant_annotation$overlap_method <- "Unresolved"
variant_annotation$overlap_ready <- FALSE

# SNPs: conventional one-base reference position
is_snp <- variant_annotation$variant_class == "SNP" &
  !is.na(variant_annotation$Start_original) &
  variant_annotation$Start_original == variant_annotation$End_original

variant_annotation$overlap_start[is_snp] <-
  variant_annotation$Start_original[is_snp]

variant_annotation$overlap_end[is_snp] <-
  variant_annotation$End_original[is_snp]

variant_annotation$overlap_method[is_snp] <- "Single_base"
variant_annotation$overlap_ready[is_snp] <- TRUE

# MNVs: retain the mapped reference span when valid
is_mnv <- variant_annotation$variant_class == "MNV" &
  !is.na(variant_annotation$Start_original) &
  !is.na(variant_annotation$End_original) &
  variant_annotation$Start_original <= variant_annotation$End_original

variant_annotation$overlap_start[is_mnv] <-
  variant_annotation$Start_original[is_mnv]

variant_annotation$overlap_end[is_mnv] <-
  variant_annotation$End_original[is_mnv]

variant_annotation$overlap_method[is_mnv] <- "Reference_span"
variant_annotation$overlap_ready[is_mnv] <- TRUE

# Insertions: represent Start = End + 1 as a breakpoint.
# These coordinates are boundaries, not ordinary reference bases.
is_insertion_breakpoint <-
  variant_annotation$variant_class == "Insertion" &
  !is.na(variant_annotation$Start_original) &
  !is.na(variant_annotation$End_original) &
  variant_annotation$Start_original ==
  variant_annotation$End_original + 1

variant_annotation$overlap_start[is_insertion_breakpoint] <-
  variant_annotation$Start_original[is_insertion_breakpoint]

variant_annotation$overlap_end[is_insertion_breakpoint] <-
  variant_annotation$Start_original[is_insertion_breakpoint]

variant_annotation$overlap_method[is_insertion_breakpoint] <-
  "Insertion_breakpoint"

variant_annotation$overlap_ready[is_insertion_breakpoint] <- TRUE

# Deletions: use the mapped reference span only when its width
# agrees with the reference allele length.
is_deletion_candidate <-
  variant_annotation$variant_class == "Deletion" &
  !is.na(variant_annotation$Start_original) &
  !is.na(variant_annotation$End_original) &
  variant_annotation$Start_original <= variant_annotation$End_original

deletion_width <- with(
  variant_annotation,
  End_original - Start_original + 1
)

reference_width <- nchar(variant_annotation$reference_allele)

is_deletion <- is_deletion_candidate &
  deletion_width == reference_width

variant_annotation$overlap_start[is_deletion] <-
  variant_annotation$Start_original[is_deletion]

variant_annotation$overlap_end[is_deletion] <-
  variant_annotation$End_original[is_deletion]

variant_annotation$overlap_method[is_deletion] <-
  "Deletion_reference_span"

variant_annotation$overlap_ready[is_deletion] <- TRUE

# Explicit insertion breakpoint coordinates
variant_annotation$breakpoint_left <- NA_real_
variant_annotation$breakpoint_right <- NA_real_

# ------------------------------------------------------------
# Unanchored insertions: Start == End + 1
# ------------------------------------------------------------

is_unanchored_insertion <-
  variant_annotation$variant_class == "Insertion" &
  variant_annotation$Start_original ==
  variant_annotation$End_original + 1 &
  variant_annotation$reference_allele == "-"

variant_annotation$breakpoint_left[is_unanchored_insertion] <-
  variant_annotation$End_original[is_unanchored_insertion]

variant_annotation$breakpoint_right[is_unanchored_insertion] <-
  variant_annotation$Start_original[is_unanchored_insertion]

variant_annotation$overlap_method[is_unanchored_insertion] <-
  "Unanchored_insertion_breakpoint"

variant_annotation$overlap_ready[is_unanchored_insertion] <- TRUE

# ------------------------------------------------------------
# Anchored insertions: reference span followed by inserted sequence
# ------------------------------------------------------------

is_anchored_insertion <-
  variant_annotation$variant_class == "Insertion" &
  variant_annotation$Start_original <=
  variant_annotation$End_original &
  !is.na(variant_annotation$reference_allele) &
  variant_annotation$reference_allele != "-"

# Confirm reference allele length matches the mapped span
reference_span <- 
  variant_annotation$End_original -
  variant_annotation$Start_original + 1

reference_length <- nchar(
  variant_annotation$reference_allele
)

reference_span_matches <-
  reference_span == reference_length

# Confirm every alternate allele begins with the reference allele
alternate_prefix_matches <- vapply(
  seq_len(nrow(variant_annotation)),
  function(i) {
    if (!is_anchored_insertion[i]) return(FALSE)
    
    ref <- variant_annotation$reference_allele[i]
    alts <- strsplit(
      variant_annotation$alternate_alleles[i],
      "/",
      fixed = TRUE
    )[[1]]
    
    length(alts) > 0 && all(startsWith(alts, ref))
  },
  logical(1)
)

is_valid_anchored_insertion <-
  is_anchored_insertion &
  reference_span_matches &
  alternate_prefix_matches

# Breakpoint is immediately after the reference span
variant_annotation$breakpoint_left[is_valid_anchored_insertion] <-
  variant_annotation$End_original[is_valid_anchored_insertion]

variant_annotation$breakpoint_right[is_valid_anchored_insertion] <-
  variant_annotation$End_original[is_valid_anchored_insertion] + 1

variant_annotation$overlap_method[is_valid_anchored_insertion] <-
  "Anchored_insertion_breakpoint"

variant_annotation$overlap_ready[is_valid_anchored_insertion] <- TRUE


# ------------------------------------------------------------
# Final variant classification and overlap-readiness QC
# ------------------------------------------------------------

cat("\n--- Variant classification ---\n")
print(table(variant_annotation$variant_class, useNA = "ifany"))

cat("\n--- Overlap readiness by variant class ---\n")
print(
  with(
    variant_annotation,
    table(variant_class, overlap_ready, useNA = "ifany")
  )
)

cat("\n--- Overlap methods ---\n")
print(table(variant_annotation$overlap_method, useNA = "ifany"))

cat("\n--- Total variant count ---\n")
print(nrow(variant_annotation))

cat("\n--- Overlap-ready variants ---\n")
print(sum(variant_annotation$overlap_ready))

cat("\n--- Unresolved variants ---\n")
print(sum(!variant_annotation$overlap_ready))

# ------------------------------------------------------------
# Insertion breakpoint QC
# ------------------------------------------------------------

insertion_variants <- variant_annotation[
  variant_annotation$variant_class == "Insertion",
  c(
    "rsID",
    "Chromosome",
    "Start_original",
    "End_original",
    "reference_allele",
    "alternate_alleles",
    "breakpoint_left",
    "breakpoint_right",
    "overlap_method",
    "overlap_ready"
  )
]

cat("\n--- Insertion breakpoint counts ---\n")
print(table(insertion_variants$overlap_method, useNA = "ifany"))

cat("\n--- Insertion readiness ---\n")
print(table(insertion_variants$overlap_ready, useNA = "ifany"))

cat("\n--- All insertion records ---\n")
print(insertion_variants)

# ------------------------------------------------------------
# SNP coordinate QC
# ------------------------------------------------------------

snp_variants <- variant_annotation[
  variant_annotation$variant_class == "SNP",
]

cat("\n--- SNP coordinate checks ---\n")

print(
  c(
    total_snps = nrow(snp_variants),
    valid_single_base = sum(
      snp_variants$overlap_start == snp_variants$overlap_end,
      na.rm = TRUE
    ),
    missing_overlap_coordinates = sum(
      is.na(snp_variants$overlap_start) |
        is.na(snp_variants$overlap_end)
    )
  )
)

# ------------------------------------------------------------
# Deletion coordinate QC
# ------------------------------------------------------------

deletion_variants <- variant_annotation[
  variant_annotation$variant_class == "Deletion",
]

cat("\n--- Deletion coordinate checks ---\n")
print(
  deletion_variants[
    ,
    c(
      "rsID",
      "Start_original",
      "End_original",
      "reference_allele",
      "overlap_start",
      "overlap_end",
      "overlap_method",
      "overlap_ready"
    )
  ]
)

# ------------------------------------------------------------
# Unresolved variant QC
# ------------------------------------------------------------

unresolved_variants <- variant_annotation[
  !variant_annotation$overlap_ready,
  c(
    "rsID",
    "Chromosome",
    "Start_original",
    "End_original",
    "Allele_string",
    "variant_class",
    "classification_basis",
    "overlap_method"
  )
]

cat("\n--- Unresolved variant count ---\n")
print(nrow(unresolved_variants))

cat("\n--- Unresolved variant classes ---\n")
print(table(unresolved_variants$variant_class, useNA = "ifany"))

cat("\n--- Unresolved records ---\n")
print(unresolved_variants)


# ------------------------------------------------------------
# General coordinate QC
# ------------------------------------------------------------

cat("\n--- Missing chromosome values ---\n")
print(sum(is.na(variant_annotation$Chromosome)))

cat("\n--- Chromosome labels ---\n")
print(sort(unique(variant_annotation$Chromosome)))

cat("\n--- Missing original coordinates ---\n")
print(
  sum(
    is.na(variant_annotation$Start_original) |
      is.na(variant_annotation$End_original)
  )
)

cat("\n--- Missing overlap coordinates among ready variants ---\n")
print(
  sum(
    variant_annotation$overlap_ready &
      (
        is.na(variant_annotation$overlap_start) |
          is.na(variant_annotation$overlap_end)
      )
  )
)

cat("\n--- Missing insertion breakpoint coordinates ---\n")
print(
  sum(
    variant_annotation$variant_class == "Insertion" &
      (
        is.na(variant_annotation$breakpoint_left) |
          is.na(variant_annotation$breakpoint_right)
      )
  )
)

# SNPs and deletions should have ordinary overlap coordinates
interval_ready <- variant_annotation$overlap_ready &
  variant_annotation$variant_class %in% c("SNP", "Deletion")

cat(
  "Missing interval coordinates among SNPs/deletions:",
  sum(
    interval_ready &
      (is.na(variant_annotation$overlap_start) |
         is.na(variant_annotation$overlap_end))
  ),
  "\n"
)

# Insertions should have breakpoint coordinates
insertion_ready <- variant_annotation$overlap_ready &
  variant_annotation$variant_class == "Insertion"

cat(
  "Missing breakpoint coordinates among insertions:",
  sum(
    insertion_ready &
      (is.na(variant_annotation$breakpoint_left) |
         is.na(variant_annotation$breakpoint_right))
  ),
  "\n"
)


# ------------------------------------------------------------
# Final validation and output
# ------------------------------------------------------------

stopifnot(
  nrow(variant_annotation) == 1514,
  !anyDuplicated(variant_annotation$rsID),
  all(variant_annotation$Assembly == "GRCh37"),
  all(variant_annotation$Assembly_verified),
  sum(variant_annotation$overlap_ready) == 1504,
  sum(variant_annotation$variant_class == "SNP") == 1471,
  sum(variant_annotation$variant_class == "Insertion") == 32,
  sum(variant_annotation$variant_class == "Deletion") == 1,
  sum(variant_annotation$variant_class ==
        "Complex_length_variable") == 10
)

# Method-specific coordinate validation
interval_ready <- variant_annotation$overlap_ready &
  variant_annotation$variant_class %in% c("SNP", "Deletion")

insertion_ready <- variant_annotation$overlap_ready &
  variant_annotation$variant_class == "Insertion"

stopifnot(
  !any(
    is.na(variant_annotation$overlap_start[interval_ready]) |
      is.na(variant_annotation$overlap_end[interval_ready])
  ),
  !any(
    is.na(variant_annotation$breakpoint_left[insertion_ready]) |
      is.na(variant_annotation$breakpoint_right[insertion_ready])
  ),
  all(
    variant_annotation$breakpoint_right[insertion_ready] ==
      variant_annotation$breakpoint_left[insertion_ready] + 1
  )
)

# Export primary annotation table
write.table(
  variant_annotation,
  file.path(processed_dir, "variant_overlap_input.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

message("Variant overlap input validation passed.")

