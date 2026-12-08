
# ============================================================
# 06_annotate_regulatory_overlaps.R
#
# Purpose:
# Annotate CAD credible-set variants for overlap with
# TeloHAEC ATAC-seq and H3K27ac consensus intervals.
#
# Genome assembly: GRCh37
# Regulatory interval coordinates: one-based, closed
# ============================================================


# ------------------------------------------------------------
# 1. Project setup and input loading
# ------------------------------------------------------------

# Identify project root
project_root <- normalizePath(
  file.path(getwd()),
  mustWork = TRUE
)

# Define input and output directories
processed_dir <- file.path(
  project_root,
  "data",
  "processed"
)

results_table_dir <- file.path(
  project_root,
  "results",
  "tables"
)

# Load required packages
required_packages <- c("data.table")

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
    "Missing required packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

library(data.table)


# ------------------------------------------------------------
# Load prepared variant annotations
# ------------------------------------------------------------

variant_annotation <- fread(
  file.path(
    processed_dir,
    "variant_overlap_input.tsv"
  )
)


# ------------------------------------------------------------
# Load regulatory consensus intervals
# ------------------------------------------------------------

atac_intervals <- fread(
  file.path(
    processed_dir,
    "atac_consensus_intervals.tsv"
  )
)

h3k27ac_intervals <- fread(
  file.path(
    processed_dir,
    "h3k27ac_consensus_intervals.tsv"
  )
)


# ------------------------------------------------------------
# Initial input inspection
# ------------------------------------------------------------

cat("\n--- Input dimensions ---\n")

cat(
  "Variant annotations:",
  nrow(variant_annotation), "rows;",
  ncol(variant_annotation), "columns\n"
)

cat(
  "ATAC-seq intervals:",
  nrow(atac_intervals), "rows;",
  ncol(atac_intervals), "columns\n"
)

cat(
  "H3K27ac intervals:",
  nrow(h3k27ac_intervals), "rows;",
  ncol(h3k27ac_intervals), "columns\n"
)

cat("\n--- Variant annotation columns ---\n")
print(names(variant_annotation))

cat("\n--- ATAC-seq columns ---\n")
print(names(atac_intervals))

cat("\n--- H3K27ac columns ---\n")
print(names(h3k27ac_intervals))



# ------------------------------------------------------------
# 2. Input validation
# ------------------------------------------------------------

# Required columns
required_variant_cols <- c(
  "rsID",
  "Assembly",
  "Chromosome",
  "Start",
  "End",
  "PPA",
  "variant_class",
  "overlap_start",
  "overlap_end",
  "overlap_method",
  "overlap_ready",
  "breakpoint_left",
  "breakpoint_right"
)

required_atac_cols <- c(
  "consensus_region_id",
  "chromosome",
  "genomic_start",
  "genomic_end",
  "interval_width",
  "n_samples",
  "group0_samples",
  "group1_samples",
  "GSM6431135",
  "GSM6431136",
  "GSM6431137",
  "GSM6431150",
  "GSM6431151",
  "GSM6431152"
)

required_h3k27ac_cols <- c(
  "seqnames",
  "start",
  "end",
  "width",
  "GSM6431172",
  "GSM6431173",
  "GSM6431184",
  "GSM6431185",
  "group0_support",
  "group1_support",
  "total_support"
)

# Check required columns
check_required_columns <- function(data, required, label) {
  missing <- setdiff(required, names(data))
  
  if (length(missing) > 0) {
    stop(
      label,
      " is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
  
  cat(label, ": all required columns present.\n")
}

cat("\n--- Required column checks ---\n")

check_required_columns(
  variant_annotation,
  required_variant_cols,
  "Variant annotations"
)

check_required_columns(
  atac_intervals,
  required_atac_cols,
  "ATAC-seq intervals"
)

check_required_columns(
  h3k27ac_intervals,
  required_h3k27ac_cols,
  "H3K27ac intervals"
)

# Genome assembly checks
cat("\n--- Genome assembly checks ---\n")

print(table(variant_annotation$Assembly, useNA = "ifany"))

if (!all(variant_annotation$Assembly == "GRCh37")) {
  stop("Variant annotations contain unexpected genome assemblies.")
}

# Coordinate and identifier checks
cat("\n--- Variant annotation checks ---\n")

cat(
  "Missing variant identifiers:",
  sum(is.na(variant_annotation$rsID) |
        variant_annotation$rsID == ""),
  "\n"
)

cat(
  "Missing chromosomes:",
  sum(is.na(variant_annotation$Chromosome)),
  "\n"
)

cat(
  "Overlap-ready variants:",
  sum(variant_annotation$overlap_ready, na.rm = TRUE),
  "\n"
)

cat(
  "Unresolved variants:",
  sum(!variant_annotation$overlap_ready, na.rm = TRUE),
  "\n"
)

cat("\nVariant classes:\n")
print(table(variant_annotation$variant_class, useNA = "ifany"))

cat("\nOverlap methods:\n")
print(table(variant_annotation$overlap_method, useNA = "ifany"))

# Regulatory interval coordinate checks
cat("\n--- ATAC-seq coordinate checks ---\n")

cat(
  "Missing chromosome values:",
  sum(is.na(atac_intervals$chromosome)),
  "\n"
)

cat(
  "Missing start/end coordinates:",
  sum(is.na(atac_intervals$genomic_start) |
        is.na(atac_intervals$genomic_end)),
  "\n"
)

cat(
  "Invalid intervals (start > end):",
  sum(atac_intervals$genomic_start > atac_intervals$genomic_end,
      na.rm = TRUE),
  "\n"
)

cat(
  "Width discrepancies:",
  sum(
    atac_intervals$interval_width !=
      (atac_intervals$genomic_end - atac_intervals$genomic_start + 1),
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Duplicated consensus region IDs:",
  sum(duplicated(atac_intervals$consensus_region_id)),
  "\n"
)

cat("\n--- H3K27ac coordinate checks ---\n")

cat(
  "Missing chromosome values:",
  sum(is.na(h3k27ac_intervals$seqnames)),
  "\n"
)

cat(
  "Missing start/end coordinates:",
  sum(is.na(h3k27ac_intervals$start) |
        is.na(h3k27ac_intervals$end)),
  "\n"
)

cat(
  "Invalid intervals (start > end):",
  sum(h3k27ac_intervals$start > h3k27ac_intervals$end,
      na.rm = TRUE),
  "\n"
)

cat(
  "Width discrepancies:",
  sum(
    h3k27ac_intervals$width !=
      (h3k27ac_intervals$end - h3k27ac_intervals$start + 1),
    na.rm = TRUE
  ),
  "\n"
)

# Chromosome naming checks
cat("\n--- Chromosome naming ---\n")

cat("ATAC-seq chromosome labels:\n")
print(sort(unique(atac_intervals$chromosome)))

cat("\nH3K27ac chromosome labels:\n")
print(sort(unique(h3k27ac_intervals$seqnames)))

cat("\nVariant chromosome labels:\n")
print(sort(unique(variant_annotation$Chromosome)))

cat("\nInput validation diagnostics complete.\n")



# ------------------------------------------------------------
# 3. Variant–ATAC-seq overlap annotation
# ------------------------------------------------------------

# Work with copies so the original input tables remain unchanged
atac_dt <- copy(atac_intervals)
variant_dt <- copy(variant_annotation)

# Standardize variant chromosome labels in a new field
variant_dt[, variant_chromosome := paste0("chr", Chromosome)]

# Prepare a common variant table for overlap matching
atac_variant_input <- variant_dt[
  overlap_ready == TRUE,
  .(
    rsID,
    variant_class,
    overlap_method,
    PPA,
    variant_chromosome,
    overlap_start,
    overlap_end,
    breakpoint_left,
    breakpoint_right
  )
]

# Separate ordinary reference-interval variants from insertions
ordinary_variants <- atac_variant_input[
  overlap_method %chin% c(
    "Single_base",
    "Deletion_reference_span"
  )
]

insertion_variants <- atac_variant_input[
  overlap_method %chin% c(
    "Anchored_insertion_breakpoint",
    "Unanchored_insertion_breakpoint"
  )
]


# ------------------------------------------------------------
# 3A. SNP and deletion overlaps
# ------------------------------------------------------------

# A match occurs when the variant reference interval and
# ATAC interval share at least one reference base.

ordinary_atac_matches <- atac_dt[
  ordinary_variants,
  on = .(
    chromosome = variant_chromosome,
    genomic_start <= overlap_end,
    genomic_end >= overlap_start
  ),
  nomatch = 0L,
  allow.cartesian = TRUE,
  .(
    rsID = i.rsID,
    variant_class = i.variant_class,
    overlap_method = i.overlap_method,
    PPA = i.PPA,
    variant_chromosome = i.variant_chromosome,
    overlap_start = i.overlap_start,
    overlap_end = i.overlap_end,
    breakpoint_left = i.breakpoint_left,
    breakpoint_right = i.breakpoint_right,
    consensus_region_id,
    component_id,
    chromosome,
    genomic_start,
    genomic_end,
    interval_width,
    n_peaks,
    n_samples,
    n_prep_groups,
    group0_samples,
    group1_samples,
    GSM6431135,
    GSM6431136,
    GSM6431137,
    GSM6431150,
    GSM6431151,
    GSM6431152,
    supporting_samples,
    summit_span
  )
]


# ------------------------------------------------------------
# 3B. Insertion breakpoint overlaps
# ------------------------------------------------------------

# An insertion breakpoint is considered inside an ATAC interval
# only when BOTH flanking reference bases are contained within
# that interval:
#
# genomic_start <= breakpoint_left
# genomic_end   >= breakpoint_right

insertion_atac_matches <- atac_dt[
  insertion_variants,
  on = .(
    chromosome = variant_chromosome,
    genomic_start <= breakpoint_left,
    genomic_end >= breakpoint_right
  ),
  nomatch = 0L,
  allow.cartesian = TRUE,
  .(
    rsID = i.rsID,
    variant_class = i.variant_class,
    overlap_method = i.overlap_method,
    PPA = i.PPA,
    variant_chromosome = i.variant_chromosome,
    overlap_start = i.overlap_start,
    overlap_end = i.overlap_end,
    breakpoint_left = i.breakpoint_left,
    breakpoint_right = i.breakpoint_right,
    consensus_region_id,
    component_id,
    chromosome,
    genomic_start,
    genomic_end,
    interval_width,
    n_peaks,
    n_samples,
    n_prep_groups,
    group0_samples,
    group1_samples,
    GSM6431135,
    GSM6431136,
    GSM6431137,
    GSM6431150,
    GSM6431151,
    GSM6431152,
    supporting_samples,
    summit_span
  )
]


# ------------------------------------------------------------
# 3C. Combine ATAC overlap results
# ------------------------------------------------------------

atac_matches <- rbindlist(
  list(
    ordinary_atac_matches,
    insertion_atac_matches
  ),
  use.names = TRUE,
  fill = TRUE
)

# Sort for easier inspection
setorder(
  atac_matches,
  rsID,
  chromosome,
  genomic_start,
  genomic_end,
  consensus_region_id
)

# ------------------------------------------------------------
# 3D. Initial overlap diagnostics
# ------------------------------------------------------------

cat("\n--- ATAC-seq overlap results ---\n")

cat(
  "Total variant–interval matches:",
  nrow(atac_matches),
  "\n"
)

cat(
  "Variants with at least one ATAC overlap:",
  uniqueN(atac_matches$rsID),
  "\n"
)

cat(
  "Variants without an ATAC overlap among evaluated variants:",
  length(setdiff(
    atac_variant_input$rsID,
    unique(atac_matches$rsID)
  )),
  "\n"
)

cat("\nMatches by variant class:\n")
print(
  atac_matches[
    ,
    .(
      n_variants = uniqueN(rsID),
      n_interval_matches = .N
    ),
    by = variant_class
  ]
)

cat("\nMatches by overlap method:\n")
print(
  atac_matches[
    ,
    .(
      n_variants = uniqueN(rsID),
      n_interval_matches = .N
    ),
    by = overlap_method
  ]
)

cat("\nATAC interval matches per variant:\n")
print(
  atac_matches[
    ,
    .(n_intervals = uniqueN(consensus_region_id)),
    by = rsID
  ][
    ,
    summary(n_intervals)
  ]
)

cat("\nATAC-seq overlap annotation complete.\n")



# ------------------------------------------------------------
# 4. Variant–H3K27ac overlap annotation
# ------------------------------------------------------------

# Work with a copy of the H3K27ac intervals
h3k27ac_dt <- copy(h3k27ac_intervals)

# Prepare variant annotations independently
h3_variant_dt <- copy(variant_annotation)

h3_variant_dt[
  ,
  variant_chromosome := paste0("chr", Chromosome)
]

h3_variant_input <- h3_variant_dt[
  overlap_ready == TRUE,
  .(
    rsID,
    variant_class,
    overlap_method,
    PPA,
    variant_chromosome,
    overlap_start,
    overlap_end,
    breakpoint_left,
    breakpoint_right
  )
]

# Separate ordinary reference-interval variants from insertions
h3_ordinary_variants <- h3_variant_input[
  overlap_method %chin% c(
    "Single_base",
    "Deletion_reference_span"
  )
]

h3_insertion_variants <- h3_variant_input[
  overlap_method %chin% c(
    "Anchored_insertion_breakpoint",
    "Unanchored_insertion_breakpoint"
  )
]

# ------------------------------------------------------------
# 4A. SNP and deletion overlaps
# ------------------------------------------------------------

ordinary_h3k27ac_matches <- h3k27ac_dt[
  h3_ordinary_variants,
  on = .(
    seqnames = variant_chromosome,
    start <= overlap_end,
    end >= overlap_start
  ),
  nomatch = 0L,
  allow.cartesian = TRUE,
  .(
    rsID = i.rsID,
    variant_class = i.variant_class,
    overlap_method = i.overlap_method,
    PPA = i.PPA,
    variant_chromosome = i.variant_chromosome,
    overlap_start = i.overlap_start,
    overlap_end = i.overlap_end,
    breakpoint_left = i.breakpoint_left,
    breakpoint_right = i.breakpoint_right,
    seqnames,
    start,
    end,
    width,
    strand,
    GSM6431172,
    GSM6431173,
    GSM6431184,
    GSM6431185,
    group0_support,
    group1_support,
    total_support,
    support_pattern
  )
]

# ------------------------------------------------------------
# 4B. Insertion breakpoint overlaps
# ------------------------------------------------------------

insertion_h3k27ac_matches <- h3k27ac_dt[
  h3_insertion_variants,
  on = .(
    seqnames = variant_chromosome,
    start <= breakpoint_left,
    end >= breakpoint_right
  ),
  nomatch = 0L,
  allow.cartesian = TRUE,
  .(
    rsID = i.rsID,
    variant_class = i.variant_class,
    overlap_method = i.overlap_method,
    PPA = i.PPA,
    variant_chromosome = i.variant_chromosome,
    overlap_start = i.overlap_start,
    overlap_end = i.overlap_end,
    breakpoint_left = i.breakpoint_left,
    breakpoint_right = i.breakpoint_right,
    seqnames,
    start,
    end,
    width,
    strand,
    GSM6431172,
    GSM6431173,
    GSM6431184,
    GSM6431185,
    group0_support,
    group1_support,
    total_support,
    support_pattern
  )
]

# ------------------------------------------------------------
# 4C. Combine H3K27ac overlap results
# ------------------------------------------------------------

h3k27ac_matches <- rbindlist(
  list(
    ordinary_h3k27ac_matches,
    insertion_h3k27ac_matches
  ),
  use.names = TRUE,
  fill = TRUE
)

setorder(
  h3k27ac_matches,
  rsID,
  seqnames,
  start,
  end
)

# ------------------------------------------------------------
# 4D. Initial overlap diagnostics
# ------------------------------------------------------------

cat("\n--- H3K27ac overlap results ---\n")

cat(
  "Total variant–interval matches:",
  nrow(h3k27ac_matches),
  "\n"
)

cat(
  "Variants with at least one H3K27ac overlap:",
  uniqueN(h3k27ac_matches$rsID),
  "\n"
)

cat(
  "Variants without an H3K27ac overlap among evaluated variants:",
  length(setdiff(
    h3_variant_input$rsID,
    unique(h3k27ac_matches$rsID)
  )),
  "\n"
)

cat("\nMatches by variant class:\n")

print(
  h3k27ac_matches[
    ,
    .(
      n_variants = uniqueN(rsID),
      n_interval_matches = .N
    ),
    by = variant_class
  ]
)

cat("\nMatches by overlap method:\n")

print(
  h3k27ac_matches[
    ,
    .(
      n_variants = uniqueN(rsID),
      n_interval_matches = .N
    ),
    by = overlap_method
  ]
)

cat("\nH3K27ac interval matches per variant:\n")

print(
  h3k27ac_matches[
    ,
    .(
      n_intervals = uniqueN(
        paste(seqnames, start, end, sep = ":")
      )
    ),
    by = rsID
  ][
    ,
    summary(n_intervals)
  ]
)

cat("\nH3K27ac overlap annotation complete.\n")


# ------------------------------------------------------------
# 5. Cross-dataset overlap comparison
# ------------------------------------------------------------

atac_variant_ids <- unique(atac_matches$rsID)
h3k27ac_variant_ids <- unique(h3k27ac_matches$rsID)

cat("\n--- Cross-dataset overlap comparison ---\n")

cat(
  "ATAC-seq only:",
  length(setdiff(atac_variant_ids, h3k27ac_variant_ids)),
  "\n"
)

cat(
  "H3K27ac only:",
  length(setdiff(h3k27ac_variant_ids, atac_variant_ids)),
  "\n"
)

cat(
  "Both datasets:",
  length(intersect(atac_variant_ids, h3k27ac_variant_ids)),
  "\n"
)

cat(
  "Neither dataset:",
  length(setdiff(
    variant_annotation[
      overlap_ready == TRUE,
      rsID
    ],
    union(atac_variant_ids, h3k27ac_variant_ids)
  )),
  "\n"
)


# ------------------------------------------------------------
# 6. Unified variant-level regulatory overlap summary
# ------------------------------------------------------------

# ------------------------------------------------------------
# 6A. Summarize ATAC-seq evidence by variant
# ------------------------------------------------------------

atac_sample_cols <- c(
  "GSM6431135",
  "GSM6431136",
  "GSM6431137",
  "GSM6431150",
  "GSM6431151",
  "GSM6431152"
)

# Count matched records and distinct genomic coordinates.
# For each sample, count support at most once per variant.

atac_variant_summary <- atac_matches[
  ,
  c(
    list(
      n_atac_interval_records = .N,
      n_atac_unique_coordinates = uniqueN(
        paste(
          chromosome,
          genomic_start,
          genomic_end,
          sep = ":"
        )
      )
    ),
    lapply(
      .SD,
      function(x) as.integer(any(x == 1, na.rm = TRUE))
    )
  ),
  by = rsID,
  .SDcols = atac_sample_cols
]

# Summarize support across the two preparation groups

atac_group0_cols <- atac_sample_cols[1:3]
atac_group1_cols <- atac_sample_cols[4:6]

atac_variant_summary[
  ,
  n_atac_group0_samples := rowSums(
    as.matrix(.SD)
  ),
  .SDcols = atac_group0_cols
]

atac_variant_summary[
  ,
  n_atac_group1_samples := rowSums(
    as.matrix(.SD)
  ),
  .SDcols = atac_group1_cols
]

atac_variant_summary[
  ,
  n_atac_samples_supported :=
    n_atac_group0_samples + n_atac_group1_samples
]

# ------------------------------------------------------------
# 6B. Summarize H3K27ac evidence by variant
# ------------------------------------------------------------

h3k27ac_sample_cols <- c(
  "GSM6431172",
  "GSM6431173",
  "GSM6431184",
  "GSM6431185"
)

h3k27ac_variant_summary <- h3k27ac_matches[
  ,
  c(
    list(
      n_h3k27ac_intervals = .N
    ),
    lapply(
      .SD,
      function(x) as.integer(any(x == 1, na.rm = TRUE))
    )
  ),
  by = rsID,
  .SDcols = h3k27ac_sample_cols
]

# Summarize support across the two preparation groups

h3k27ac_group0_cols <- h3k27ac_sample_cols[1:2]
h3k27ac_group1_cols <- h3k27ac_sample_cols[3:4]

h3k27ac_variant_summary[
  ,
  n_h3k27ac_group0_samples := rowSums(
    as.matrix(.SD)
  ),
  .SDcols = h3k27ac_group0_cols
]

h3k27ac_variant_summary[
  ,
  n_h3k27ac_group1_samples := rowSums(
    as.matrix(.SD)
  ),
  .SDcols = h3k27ac_group1_cols
]

h3k27ac_variant_summary[
  ,
  n_h3k27ac_samples_supported :=
    n_h3k27ac_group0_samples + n_h3k27ac_group1_samples
]

# ------------------------------------------------------------
# 6C. Combine evidence with all variant annotations
# ------------------------------------------------------------

# Retain all 1,514 variants, including unresolved variants.

variant_regulatory_summary <- copy(variant_annotation)

variant_regulatory_summary <- merge(
  variant_regulatory_summary,
  atac_variant_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)

variant_regulatory_summary <- merge(
  variant_regulatory_summary,
  h3k27ac_variant_summary,
  by = "rsID",
  all.x = TRUE,
  sort = FALSE
)


# Restore the original variant ordering
variant_regulatory_summary[
  ,
  original_order := match(rsID, variant_annotation$rsID)
]

setorder(variant_regulatory_summary, original_order)

variant_regulatory_summary[
  ,
  original_order := NULL
]

# ------------------------------------------------------------
# 6D. Distinguish zero overlap from not evaluated
# ------------------------------------------------------------

# Set missing overlap counts to zero only for variants
# that were successfully evaluated.

count_cols <- c(
  "n_atac_interval_records",
  "n_atac_unique_coordinates",
  "n_atac_group0_samples",
  "n_atac_group1_samples",
  "n_atac_samples_supported",
  "n_h3k27ac_intervals",
  "n_h3k27ac_group0_samples",
  "n_h3k27ac_group1_samples",
  "n_h3k27ac_samples_supported"
)

for (column in count_cols) {
  set(
    variant_regulatory_summary,
    i = which(variant_regulatory_summary$overlap_ready == TRUE &
                is.na(variant_regulatory_summary[[column]])),
    j = column,
    value = 0L
  )
}

# Set individual sample-support indicators to zero for
# evaluated variants without a match.

sample_summary_cols <- c(
  atac_sample_cols,
  h3k27ac_sample_cols
)

for (column in sample_summary_cols) {
  set(
    variant_regulatory_summary,
    i = which(variant_regulatory_summary$overlap_ready == TRUE &
                is.na(variant_regulatory_summary[[column]])),
    j = column,
    value = 0L
  )
}

# Dataset-specific overlap indicators
variant_regulatory_summary[
  ,
  atac_overlap := fifelse(
    overlap_ready,
    n_atac_interval_records > 0,
    NA
  )
]

variant_regulatory_summary[
  ,
  h3k27ac_overlap := fifelse(
    overlap_ready,
    n_h3k27ac_intervals > 0,
    NA
  )
]

# Combined regulatory overlap classification
variant_regulatory_summary[
  ,
  regulatory_overlap_class := fcase(
    !overlap_ready,
    "Not evaluated",
    
    atac_overlap & h3k27ac_overlap,
    "Both ATAC-seq and H3K27ac",
    
    atac_overlap & !h3k27ac_overlap,
    "ATAC-seq only",
    
    !atac_overlap & h3k27ac_overlap,
    "H3K27ac only",
    
    default = "Neither dataset"
  )
]

# ------------------------------------------------------------
# 6E. Summary diagnostics
# ------------------------------------------------------------

cat("\n--- Unified variant-level summary ---\n")

cat(
  "Total variants:",
  nrow(variant_regulatory_summary),
  "\n"
)

cat(
  "Unique variant identifiers:",
  uniqueN(variant_regulatory_summary$rsID),
  "\n"
)

cat("\nRegulatory overlap classification:\n")

print(
  variant_regulatory_summary[
    ,
    .(n_variants = .N),
    by = regulatory_overlap_class
  ][order(regulatory_overlap_class)]
)

cat("\nATAC-seq evidence summary:\n")

print(
  summary(
    variant_regulatory_summary[
      overlap_ready == TRUE,
      n_atac_unique_coordinates
    ]
  )
)

cat("\nH3K27ac evidence summary:\n")

print(
  summary(
    variant_regulatory_summary[
      overlap_ready == TRUE,
      n_h3k27ac_intervals
    ]
  )
)

cat("\nVariant-level regulatory summary construction complete.\n")


# ============================================================
# Section 6F: Final unified summary QC
# ============================================================

cat("\n--- Unified summary integrity ---\n")

stopifnot(
  nrow(variant_regulatory_summary) == 1514L,
  uniqueN(variant_regulatory_summary$rsID) == 1514L
)

cat("Row count and unique variant identifiers: PASS\n")


# ------------------------------------------------------------
# Classification reconciliation
# ------------------------------------------------------------

classification_counts <- variant_regulatory_summary[
  ,
  .N,
  by = regulatory_overlap_class
][order(regulatory_overlap_class)]

print(classification_counts)

stopifnot(
  sum(classification_counts$N) == 1514L
)


# ------------------------------------------------------------
# Missing-value handling
# ------------------------------------------------------------

stopifnot(
  all(
    !is.na(
      variant_regulatory_summary[
        overlap_ready == TRUE,
        atac_overlap
      ]
    )
  ),
  all(
    !is.na(
      variant_regulatory_summary[
        overlap_ready == TRUE,
        h3k27ac_overlap
      ]
    )
  ),
  all(
    is.na(
      variant_regulatory_summary[
        overlap_ready == FALSE,
        atac_overlap
      ]
    )
  ),
  all(
    is.na(
      variant_regulatory_summary[
        overlap_ready == FALSE,
        h3k27ac_overlap
      ]
    )
  )
)

cat("Overlap readiness and missing-value handling: PASS\n")


# ------------------------------------------------------------
# Sample-support consistency
# ------------------------------------------------------------

atac_sample_support_check <- variant_regulatory_summary[
  overlap_ready == TRUE,
  n_atac_samples_supported ==
    rowSums(as.matrix(.SD)),
  .SDcols = atac_sample_cols
]

h3k27ac_sample_support_check <- variant_regulatory_summary[
  overlap_ready == TRUE,
  n_h3k27ac_samples_supported ==
    rowSums(as.matrix(.SD)),
  .SDcols = h3k27ac_sample_cols
]

stopifnot(
  all(atac_sample_support_check),
  all(h3k27ac_sample_support_check)
)

cat("Per-sample support consistency: PASS\n")


# ------------------------------------------------------------
# Interval-level reconciliation
# ------------------------------------------------------------

atac_unique_variants <- unique(atac_matches$rsID)
h3k27ac_unique_variants <- unique(h3k27ac_matches$rsID)

stopifnot(
  length(atac_unique_variants) == 119L,
  length(h3k27ac_unique_variants) == 116L,
  sum(variant_regulatory_summary$atac_overlap, na.rm = TRUE) == 119L,
  sum(variant_regulatory_summary$h3k27ac_overlap, na.rm = TRUE) == 116L
)

cat("Interval-level and variant-level overlap reconciliation: PASS\n")


# ------------------------------------------------------------
# Final QC status
# ------------------------------------------------------------

cat("\nAll final unified summary QC checks passed.\n")


# ============================================================
# Section 7: Output generation and export validation
# ============================================================

# ------------------------------------------------------------
# 7A. Define output paths
# ------------------------------------------------------------

output_files <- list(
  atac_matches = file.path(
    results_table_dir,
    "variant_atac_interval_overlaps.tsv"
  ),
  h3k27ac_matches = file.path(
    results_table_dir,
    "variant_h3k27ac_interval_overlaps.tsv"
  ),
  variant_summary = file.path(
    results_table_dir,
    "variant_regulatory_overlap_summary.tsv"
  ),
  qc_summary = file.path(
    results_table_dir,
    "regulatory_overlap_qc.tsv"
  )
)

# Ensure output directory exists
if (!dir.exists(results_table_dir)) {
  dir.create(
    results_table_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# ------------------------------------------------------------
# 7B. Construct QC summary
# ------------------------------------------------------------

classification_counts <- variant_regulatory_summary[
  ,
  .N,
  by = regulatory_overlap_class
]

# Retrieve classification counts
get_class_count <- function(class_name) {
  result <- classification_counts[
    regulatory_overlap_class == class_name,
    N
  ]
  
  if (length(result) == 0L) {
    return(0L)
  }
  
  as.integer(result)
}

# Core observed values
qc_summary <- data.table(
  metric = c(
    "Total CAD variants",
    "Unique variant identifiers",
    "Overlap-ready variants",
    "Unresolved variants",
    "ATAC-seq interval match records",
    "Variants with ATAC-seq overlap",
    "H3K27ac interval match records",
    "Variants with H3K27ac overlap",
    "Variants overlapping both datasets",
    "Variants overlapping ATAC-seq only",
    "Variants overlapping H3K27ac only",
    "Variants overlapping neither dataset",
    "Variants not evaluated"
  ),
  
  observed = as.character(c(
    nrow(variant_regulatory_summary),
    uniqueN(variant_regulatory_summary$rsID),
    sum(variant_regulatory_summary$overlap_ready),
    sum(!variant_regulatory_summary$overlap_ready),
    nrow(atac_matches),
    uniqueN(atac_matches$rsID),
    nrow(h3k27ac_matches),
    uniqueN(h3k27ac_matches$rsID),
    get_class_count("Both ATAC-seq and H3K27ac"),
    get_class_count("ATAC-seq only"),
    get_class_count("H3K27ac only"),
    get_class_count("Neither dataset"),
    get_class_count("Not evaluated")
  )),
  
  expected = c(
    "1514",
    "1514",
    "1504",
    "10",
    "214",
    "119",
    "116",
    "116",
    "63",
    "56",
    "53",
    "1332",
    "10"
  )
)

qc_summary[
  ,
  status := fifelse(
    observed == expected,
    "PASS",
    "CHECK"
  )
]


# ------------------------------------------------------------
# 7C. Write output tables
# ------------------------------------------------------------

fwrite(
  atac_matches,
  output_files$atac_matches,
  sep = "\t",
  na = "NA"
)

fwrite(
  h3k27ac_matches,
  output_files$h3k27ac_matches,
  sep = "\t",
  na = "NA"
)

fwrite(
  variant_regulatory_summary,
  output_files$variant_summary,
  sep = "\t",
  na = "NA"
)

fwrite(
  qc_summary,
  output_files$qc_summary,
  sep = "\t",
  na = "NA"
)

cat("\nOutput tables written.\n")


# ------------------------------------------------------------
# 7D. Validate exported files
# ------------------------------------------------------------

export_validation <- data.table(
  output = names(output_files),
  file = unlist(output_files, use.names = FALSE)
)

export_validation[
  ,
  file_exists := file.exists(file)
]

export_validation[
  ,
  file_size_bytes := ifelse(
    file_exists,
    file.info(file)$size,
    NA_real_
  )
]

export_validation[
  ,
  status := fifelse(
    file_exists & file_size_bytes > 0,
    "PASS",
    "FAIL"
  )
]

print(export_validation)

# Confirm all four files were successfully written
stopifnot(
  all(export_validation$status == "PASS")
)


# ------------------------------------------------------------
# 7E. Validate exported record counts
# ------------------------------------------------------------

expected_rows <- c(
  nrow(atac_matches),
  nrow(h3k27ac_matches),
  nrow(variant_regulatory_summary),
  nrow(qc_summary)
)

# Read back exported tables and compare record counts
actual_exported_rows <- c(
  nrow(fread(output_files$atac_matches, sep = "\t")),
  nrow(fread(output_files$h3k27ac_matches, sep = "\t")),
  nrow(fread(output_files$variant_summary, sep = "\t")),
  nrow(fread(output_files$qc_summary, sep = "\t"))
)

record_validation <- data.table(
  output = names(output_files),
  expected_rows = expected_rows,
  exported_rows = actual_exported_rows
)

record_validation[
  ,
  status := fifelse(
    expected_rows == exported_rows,
    "PASS",
    "FAIL"
  )
]

cat("\nExported record-count validation:\n")
print(record_validation)

stopifnot(
  all(record_validation$status == "PASS")
)


# ------------------------------------------------------------
# 7F. Final export status
# ------------------------------------------------------------

cat("\nAll output tables were successfully written and validated.\n")
cat("Output directory:", results_table_dir, "\n")

