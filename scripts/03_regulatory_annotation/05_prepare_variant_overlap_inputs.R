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
# Prepare standardized variant annotations
# ------------------------------------------------------------

variant_annotation <- as.data.frame(variant_mappings_primary)

# Helper: convert allele strings to lengths, treating "-" as empty
get_allele_lengths <- function(x) {
  alleles <- strsplit(x, "/", fixed = TRUE)[[1]]
  ifelse(alleles == "-", 0L, nchar(alleles))
}

# Initialize annotation columns
variant_annotation$n_alleles <- NA_integer_
variant_annotation$is_multiallelic <- NA
variant_annotation$has_empty_allele <- NA
variant_annotation$allele_length_variable <- NA
variant_annotation$variant_class <- NA_character_
variant_annotation$classification_basis <- NA_character_

for (i in seq_len(nrow(variant_annotation))) {
  
  ref <- variant_annotation$REF[i]
  alt <- variant_annotation$ALT[i]
  allele_string <- variant_annotation$Allele_string[i]
  
  # Prefer explicit REF/ALT when both are available
  if (!is.na(ref) && ref != "" &&
      !is.na(alt) && alt != "") {
    
    alleles <- c(ref, alt)
    lengths <- nchar(alleles)
    
    variant_annotation$classification_basis[i] <- "REF_ALT"
    
    variant_annotation$n_alleles[i] <- 2L
    variant_annotation$is_multiallelic[i] <- FALSE
    variant_annotation$has_empty_allele[i] <- FALSE
    variant_annotation$allele_length_variable[i] <-
      length(unique(lengths)) > 1
    
    if (lengths[1] == lengths[2]) {
      variant_annotation$variant_class[i] <-
        if (lengths[1] == 1) "SNP" else "MNV"
    } else if (lengths[2] > lengths[1]) {
      variant_annotation$variant_class[i] <- "Insertion"
    } else {
      variant_annotation$variant_class[i] <- "Deletion"
    }
    
  } else if (!is.na(allele_string) && allele_string != "") {
    
    alleles <- strsplit(allele_string, "/", fixed = TRUE)[[1]]
    lengths <- ifelse(alleles == "-", 0L, nchar(alleles))
    
    variant_annotation$classification_basis[i] <-
      "Allele_string"
    
    variant_annotation$n_alleles[i] <- length(alleles)
    variant_annotation$is_multiallelic[i] <-
      length(alleles) > 2
    variant_annotation$has_empty_allele[i] <-
      any(alleles == "-")
    variant_annotation$allele_length_variable[i] <-
      length(unique(lengths)) > 1
    
    if (length(unique(lengths)) > 1) {
      variant_annotation$variant_class[i] <-
        "Length-variable"
    } else if (lengths[1] == 1) {
      variant_annotation$variant_class[i] <- "SNP"
    } else {
      variant_annotation$variant_class[i] <-
        "Equal-length multibase"
    }
  }
}

# Inspect classification results
table(variant_annotation$variant_class, useNA = "ifany")

table(
  variant_annotation$variant_class,
  variant_annotation$classification_basis,
  useNA = "ifany"
)

# Check multiallelic and length-variable counts
table(variant_annotation$is_multiallelic, useNA = "ifany")
table(variant_annotation$allele_length_variable, useNA = "ifany")

# Inspect all length-variable variants
variant_annotation[
  variant_annotation$variant_class == "Length-variable",
  c(
    "rsID",
    "Chromosome",
    "Start",
    "End",
    "Allele_string",
    "n_alleles",
    "is_multiallelic",
    "has_empty_allele",
    "classification_basis"
  )
]

# Add a more detailed allele representation category
variant_annotation$allele_representation <- NA_character_

for (i in seq_len(nrow(variant_annotation))) {
  
  if (variant_annotation$classification_basis[i] == "REF_ALT") {
    
    variant_annotation$allele_representation[i] <- "Explicit REF/ALT"
    
  } else if (variant_annotation$has_empty_allele[i]) {
    
    variant_annotation$allele_representation[i] <-
      "Allele string with empty allele"
    
  } else if (variant_annotation$allele_length_variable[i]) {
    
    variant_annotation$allele_representation[i] <-
      "Allele string with variable lengths"
    
  } else {
    
    variant_annotation$allele_representation[i] <-
      "Allele string with equal lengths"
  }
}

# Summarize representation categories
table(variant_annotation$allele_representation)

# Summarize coordinate relationships for length-variable variants
with(
  variant_annotation[
    variant_annotation$variant_class %in%
      c("Insertion", "Length-variable"),
  ],
  table(End - Start)
)

# Correct classification of equal-length allele strings
for (i in seq_len(nrow(variant_annotation))) {
  
  if (variant_annotation$classification_basis[i] ==
      "Allele_string" &&
      !variant_annotation$allele_length_variable[i]) {
    
    alleles <- strsplit(
      variant_annotation$Allele_string[i],
      "/",
      fixed = TRUE
    )[[1]]
    
    allele_lengths <- ifelse(
      alleles == "-",
      0L,
      nchar(alleles)
    )
    
    if (all(allele_lengths == 1)) {
      variant_annotation$variant_class[i] <- "SNP"
    } else {
      variant_annotation$variant_class[i] <-
        "Equal-length multibase"
    }
  }
}

# Recheck classifications
table(variant_annotation$variant_class, useNA = "ifany")

# Examine allele lengths among equal-length allele strings
equal_length_variants <- variant_annotation[
  variant_annotation$classification_basis == "Allele_string" &
    !variant_annotation$allele_length_variable,
]

equal_allele_lengths <- unlist(
  lapply(
    strsplit(equal_length_variants$Allele_string, "/", fixed = TRUE),
    function(x) ifelse(x == "-", 0L, nchar(x))
  )
)

table(equal_allele_lengths)

# ------------------------------------------------------------
# Validate variant annotation table
# ------------------------------------------------------------

stopifnot(
  nrow(variant_annotation) == 1514,
  !anyDuplicated(variant_annotation$rsID),
  !anyNA(variant_annotation$variant_class),
  !anyNA(variant_annotation$classification_basis),
  sum(variant_annotation$variant_class == "SNP") == 1471,
  sum(variant_annotation$variant_class == "Insertion") == 20,
  sum(variant_annotation$variant_class == "Length-variable") == 23
)

# Confirm all variants retain GRCh37 coordinates
stopifnot(
  all(variant_annotation$Assembly == "GRCh37"),
  all(variant_annotation$Assembly_verified)
)

# Confirm original mapping records are retained
stopifnot(
  identical(
    variant_annotation$rsID,
    as.data.frame(variant_mappings_primary)$rsID
  )
)

message("Variant annotation validation passed.")

write.csv(
  variant_annotation,
  file.path(processed_dir, "variant_overlap_input.csv"),
  row.names = FALSE
)

