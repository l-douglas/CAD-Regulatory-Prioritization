# 02_coloc_input_audit.R
#
# Audit statistical inputs for CAD GWAS-eQTL colocalization.
# This script does not perform colocalization yet.

library(data.table)

project_dir <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

if (!file.exists(file.path(project_dir, "renv.lock"))) {
  stop("Project root not detected.")
}

integrated_file <- file.path(
  project_dir,
  "data/interim/regional_gwas_eqtl",
  "regional_gwas_eqtl_associations.tsv"
)

output_dir <- file.path(
  project_dir,
  "data/interim/colocalization"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(integrated_file)) {
  stop("Integrated GWAS-eQTL file not found.")
}

cat("Colocalization input audit\n")
cat("Integrated file:", integrated_file, "\n")
cat("Output directory:", output_dir, "\n")


# ------------------------------------------------------------
# Step 2: Audit statistical fields for colocalization
# ------------------------------------------------------------

audit_columns <- c(
  "FGWAS_region",
  "MarkerName",
  "CHR",
  "BP",
  "rsID",
  "Effect",
  "StdErr",
  "P-value",
  "Freq1",
  "Cases",
  "Effective_Cases",
  "N",
  "gene",
  "gene_name",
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

coloc_data <- fread(
  integrated_file,
  select = audit_columns
)

# Confirm that all requested fields were loaded.
if (!all(audit_columns %in% names(coloc_data))) {
  stop("One or more expected audit columns are missing.")
}

cat("\nLoaded integrated association records:", nrow(coloc_data), "\n")

# ------------------------------------------------------------
# Missingness of key statistical fields
# ------------------------------------------------------------

fields_to_audit <- c(
  "Effect",
  "StdErr",
  "P-value",
  "Freq1",
  "Cases",
  "Effective_Cases",
  "N",
  "bhat.trc",
  "se.trc",
  "pval.trc",
  "bhat.asc",
  "se.asc",
  "pval.asc",
  "bhat.meta",
  "se.meta",
  "pval.meta",
  "method.meta"
)

field_missingness <- data.table(
  field = fields_to_audit,
  n_missing = vapply(
    fields_to_audit,
    function(x) sum(is.na(coloc_data[[x]])),
    numeric(1)
  )
)

field_missingness[, percent_missing :=
                    100 * n_missing / nrow(coloc_data)
]

cat("\nMissingness of statistical fields:\n")
print(field_missingness)

# ------------------------------------------------------------
# Check validity of GWAS beta, SE, p-value, and allele frequency
# ------------------------------------------------------------

gwas_qc <- coloc_data[
  ,
  .(
    n_records = .N,
    n_missing_beta = sum(is.na(Effect)),
    n_missing_se = sum(is.na(StdErr)),
    n_nonpositive_se = sum(StdErr <= 0, na.rm = TRUE),
    n_invalid_p = sum(
      `P-value` < 0 | `P-value` > 1,
      na.rm = TRUE
    ),
    n_invalid_freq = sum(
      Freq1 < 0 | Freq1 > 1,
      na.rm = TRUE
    )
  )
]

cat("\nGWAS statistical QC:\n")
print(gwas_qc)

# ------------------------------------------------------------
# Summarize the mixQTL method used for each association
# ------------------------------------------------------------

# Count unique gene-rsID associations rather than expanded
# GWAS mapping records.
eqtl_method_summary <- unique(
  coloc_data[
    ,
    .(gene, rsID, method.meta)
  ]
)[
  ,
  .N,
  by = method.meta
]

cat("\nHodonsky method.meta distribution:\n")
print(eqtl_method_summary)

# ------------------------------------------------------------
# Check method-specific effect estimates and SEs
# ------------------------------------------------------------

eqtl_statistical_qc <- coloc_data[
  ,
  .(
    n_records = .N,
    n_missing_meta_beta = sum(is.na(bhat.meta)),
    n_missing_meta_se = sum(is.na(se.meta)),
    n_nonpositive_meta_se = sum(se.meta <= 0, na.rm = TRUE),
    n_missing_trc_beta = sum(is.na(bhat.trc)),
    n_missing_trc_se = sum(is.na(se.trc)),
    n_missing_asc_beta = sum(is.na(bhat.asc)),
    n_missing_asc_se = sum(is.na(se.asc))
  )
]

cat("\nHodonsky effect-estimate QC:\n")
print(eqtl_statistical_qc)

# ------------------------------------------------------------
# Calculate the published CAD case fraction
# ------------------------------------------------------------

cad_cases <- 181522
cad_total_n <- 1165690

cad_case_fraction <- cad_cases / cad_total_n

cat("\nAragam CAD case fraction:\n")
cat("Cases:", cad_cases, "\n")
cat("Total participants:", cad_total_n, "\n")
cat("Case fraction s:", round(cad_case_fraction, 6), "\n")



# ------------------------------------------------------------
# Step 3: Record-level audit of missing meta and source fields
# ------------------------------------------------------------

# Define missingness explicitly for each statistical field.
coloc_data[
  ,
  `:=`(
    missing_meta_beta = is.na(bhat.meta),
    missing_meta_se   = is.na(se.meta),
    missing_meta_p    = is.na(pval.meta),
    
    missing_asc_beta  = is.na(bhat.asc),
    missing_asc_se    = is.na(se.asc),
    missing_asc_p     = is.na(pval.asc),
    
    missing_trc_beta  = is.na(bhat.trc),
    missing_trc_se    = is.na(se.trc),
    missing_trc_p     = is.na(pval.trc)
  )
]

# First, summarize missingness by the recorded selected method.
missingness_by_method <- coloc_data[
  ,
  .(
    n_records = .N,
    
    missing_meta_beta = sum(missing_meta_beta),
    missing_meta_se   = sum(missing_meta_se),
    missing_meta_p    = sum(missing_meta_p),
    
    missing_asc_beta  = sum(missing_asc_beta),
    missing_asc_se    = sum(missing_asc_se),
    missing_asc_p     = sum(missing_asc_p),
    
    missing_trc_beta  = sum(missing_trc_beta),
    missing_trc_se    = sum(missing_trc_se),
    missing_trc_p     = sum(missing_trc_p)
  ),
  by = method.meta
]

cat("\nMissingness by method.meta:\n")
print(missingness_by_method)


# ------------------------------------------------------------
# Step 3A: Inspect ASC/TRC records with missing meta fields
# ------------------------------------------------------------

asc_trc_missing_meta <- coloc_data[
  !is.na(method.meta) &
    method.meta %chin% c("asc", "trc") &
    (
      is.na(bhat.meta) |
        is.na(se.meta) |
        is.na(pval.meta)
    )
]

cat(
  "\nASC/TRC records with one or more missing meta fields:",
  nrow(asc_trc_missing_meta),
  "\n"
)

# Count whether the corresponding selected source fields are present.
asc_trc_source_audit <- asc_trc_missing_meta[
  ,
  .(
    n_records = .N,
    
    missing_meta_beta = sum(is.na(bhat.meta)),
    missing_meta_se   = sum(is.na(se.meta)),
    missing_meta_p    = sum(is.na(pval.meta)),
    
    missing_selected_source_beta = sum(
      if (method.meta[1] == "asc") {
        is.na(bhat.asc)
      } else {
        is.na(bhat.trc)
      }
    ),
    
    missing_selected_source_se = sum(
      if (method.meta[1] == "asc") {
        is.na(se.asc)
      } else {
        is.na(se.trc)
      }
    ),
    
    missing_selected_source_p = sum(
      if (method.meta[1] == "asc") {
        is.na(pval.asc)
      } else {
        is.na(pval.trc)
      }
    )
  ),
  by = method.meta
]

cat("\nSource-field completeness among ASC/TRC records with missing meta fields:\n")
print(asc_trc_source_audit)


# ------------------------------------------------------------
# Step 3B: Display actual records for direct inspection
# ------------------------------------------------------------

record_inspection <- asc_trc_missing_meta[
  ,
  .(
    FGWAS_region,
    MarkerName,
    CHR,
    BP,
    rsID,
    gene,
    gene_name,
    method.meta,
    
    bhat.meta,
    se.meta,
    pval.meta,
    
    bhat.asc,
    se.asc,
    pval.asc,
    
    bhat.trc,
    se.trc,
    pval.trc
  )
]

cat("\nFirst 20 ASC/TRC records with missing meta fields:\n")
print(record_inspection[1:min(20, .N)])



# ------------------------------------------------------------
# Trace one missing TRC association to the original source file
# ------------------------------------------------------------

source_file <- file.path(
  project_dir,
  "data/external/hodonsky_2024",
  "UVA_coronary_mixQTL_sumstats_by_chromosome",
  "chr1_mixQTL_UVA_coronary_sumstats.tsv.gz"
)

stopifnot(file.exists(source_file))

# Read only the fields needed for this investigation.
source_chr1 <- fread(
  source_file,
  select = c(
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
)

# Locate the exact gene–variant association.
source_record <- source_chr1[
  gene == "ENSG00000225905" &
    variant == "rs2206307"
]

cat("Matching source records:", nrow(source_record), "\n")

print(source_record)


# ------------------------------------------------------------
# Identify ASC/TRC associations with missing selected statistics
# ------------------------------------------------------------

missing_selected_records <- coloc_data[
  !is.na(method.meta) &
    method.meta %chin% c("asc", "trc") &
    (
      is.na(bhat.meta) |
        is.na(se.meta) |
        is.na(pval.meta)
    ),
  .(
    gene,
    gene_name,
    rsID,
    CHR,
    method.meta,
    missing_meta_beta = is.na(bhat.meta),
    missing_meta_se = is.na(se.meta),
    missing_meta_p = is.na(pval.meta)
  )
]

# Retain unique gene–variant–method associations.
missing_selected_records <- unique(
  missing_selected_records,
  by = c("gene", "rsID", "method.meta")
)

cat(
  "Unique affected gene-rsID-method associations:",
  nrow(missing_selected_records),
  "\n"
)

cat("\nAffected associations by method:\n")
print(missing_selected_records[, .N, by = method.meta])


# ------------------------------------------------------------
# Compare affected associations with original Hodonsky files
# ------------------------------------------------------------

source_dir <- file.path(
  project_dir,
  "data/external/hodonsky_2024",
  "UVA_coronary_mixQTL_sumstats_by_chromosome"
)

source_audit_results <- vector("list", 22L)

for (chr in 1:22) {
  
  source_file <- file.path(
    source_dir,
    sprintf("chr%d_mixQTL_UVA_coronary_sumstats.tsv.gz", chr)
  )
  
  if (!file.exists(source_file)) {
    stop("Missing source file: ", source_file)
  }
  
  # Affected associations on this chromosome.
  chr_targets <- missing_selected_records[CHR == chr]
  
  # Read the source chromosome file.
  source_chr <- fread(
    source_file,
    select = c(
      "gene",
      "variant",
      "method.meta",
      "bhat.asc",
      "se.asc",
      "pval.asc",
      "bhat.trc",
      "se.trc",
      "pval.trc"
    )
  )
  
  # Match source records to affected gene-rsID associations.
  matched <- merge(
    chr_targets,
    source_chr,
    by.x = c("gene", "rsID", "method.meta"),
    by.y = c("gene", "variant", "method.meta"),
    all.x = TRUE
  )
  
  # Determine which source fields are relevant to the selected method.
  matched[
    ,
    `:=`(
      source_beta = fifelse(
        method.meta == "asc", bhat.asc, bhat.trc
      ),
      source_se = fifelse(
        method.meta == "asc", se.asc, se.trc
      ),
      source_p = fifelse(
        method.meta == "asc", pval.asc, pval.trc
      )
    )
  ]
  
  source_audit_results[[chr]] <- matched[
    ,
    .(
      chromosome = chr,
      n_target_associations = .N,
      n_source_matches = sum(!is.na(method.meta)),
      n_all_source_stats_missing = sum(
        is.na(source_beta) &
          is.na(source_se) &
          is.na(source_p)
      ),
      n_any_source_stat_present = sum(
        !is.na(source_beta) |
          !is.na(source_se) |
          !is.na(source_p)
      )
    )
  ]
  
  rm(source_chr, matched)
}

source_audit_summary <- rbindlist(source_audit_results)

cat("\nSource-level audit by chromosome:\n")
print(source_audit_summary)

cat("\nOverall source-level audit:\n")
print(
  source_audit_summary[
    ,
    lapply(.SD, sum),
    .SDcols = c(
      "n_target_associations",
      "n_source_matches",
      "n_all_source_stats_missing",
      "n_any_source_stat_present"
    )
  ]
)


# ------------------------------------------------------------
# Step 4: Construct selected mixQTL association statistics
# ------------------------------------------------------------

# Select the association statistics corresponding to method.meta.
# "meta" uses the meta-analysis fields;
# "asc" and "trc" use their respective source fields.

coloc_data[
  ,
  selected_beta := fcase(
    method.meta == "meta", bhat.meta,
    method.meta == "asc",  bhat.asc,
    method.meta == "trc",  bhat.trc,
    default = NA_real_
  )
]

coloc_data[
  ,
  selected_se := fcase(
    method.meta == "meta", se.meta,
    method.meta == "asc",  se.asc,
    method.meta == "trc",  se.trc,
    default = NA_real_
  )
]

coloc_data[
  ,
  selected_p := fcase(
    method.meta == "meta", pval.meta,
    method.meta == "asc",  pval.asc,
    method.meta == "trc",  pval.trc,
    default = NA_real_
  )
]

# Confirm the selected fields were constructed.
cat("\nSelected association statistics constructed.\n")

cat("\nSelected-statistics missingness by method:\n")

print(
  coloc_data[
    ,
    .(
      n_records = .N,
      missing_beta = sum(is.na(selected_beta)),
      missing_se = sum(is.na(selected_se)),
      missing_p = sum(is.na(selected_p))
    ),
    by = method.meta
  ]
)


# ------------------------------------------------------------
# Step 5: Final selected-statistics QC and eligibility
# ------------------------------------------------------------

# Identify records with complete, valid selected eQTL statistics.
coloc_data[
  ,
  selected_stats_valid :=
    is.finite(selected_beta) &
    is.finite(selected_se) &
    selected_se > 0 &
    is.finite(selected_p) &
    selected_p >= 0 &
    selected_p <= 1
]

# Summarize selected-statistics completeness by method.
selected_stats_qc <- coloc_data[
  ,
  .(
    n_records = .N,
    n_valid_selected_results = sum(selected_stats_valid),
    n_missing_or_invalid = sum(!selected_stats_valid)
  ),
  by = method.meta
]

selected_stats_qc[
  ,
  percent_valid :=
    100 * n_valid_selected_results / n_records
]

cat("\nFinal selected-statistics QC by method:\n")
print(selected_stats_qc)

# Overall eligibility summary.
overall_selected_stats_qc <- coloc_data[
  ,
  .(
    n_integrated_records = .N,
    n_valid_selected_results = sum(selected_stats_valid),
    n_missing_or_invalid = sum(!selected_stats_valid)
  )
]

overall_selected_stats_qc[
  ,
  percent_valid :=
    100 * n_valid_selected_results / n_integrated_records
]

cat("\nOverall selected-statistics QC:\n")
print(overall_selected_stats_qc)

# Save the QC summaries.
fwrite(
  selected_stats_qc,
  file.path(output_dir, "selected_eqtl_statistics_qc_by_method.tsv"),
  sep = "\t"
)

fwrite(
  overall_selected_stats_qc,
  file.path(output_dir, "selected_eqtl_statistics_qc_overall.tsv"),
  sep = "\t"
)

# Retain records with valid selected eQTL statistics.
coloc_ready_data <- coloc_data[
  selected_stats_valid == TRUE
]

cat(
  "\nRecords retained for subsequent colocalization preparation:",
  nrow(coloc_ready_data),
  "\n"
)

# Save the eligible integrated records.
fwrite(
  coloc_ready_data,
  file.path(output_dir, "coloc_ready_associations.tsv"),
  sep = "\t"
)

