# =============================================================================
# Test: NCBI dbSNP bulk VCF rsID annotation (GRCh37)
#
# Purpose:
#   Test NCBI's bulk VCF annotation endpoint on a small, auditable subset of
#   existing one-to-many GWAS/dbSNP mappings before replacing the per-rsID API
#   resolution in Script 03.
#
# This is a TEST ONLY. It does not modify the original mapping file, the
# existing Variation API cache, or Script 03 outputs. All test outputs are
# written to a dedicated subdirectory.
#
# Run from the project root.
# =============================================================================

library(data.table)

project_root <- normalizePath(".", mustWork = TRUE)

mapping_file <- file.path(
  project_root,
  "data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv"
)

if (!file.exists(mapping_file)) {
  stop("Mapping input not found: ", mapping_file)
}

mapping_audit_dir <- file.path(
  project_root,
  "data/interim/colocalization/variant_mapping"
)

if (!dir.exists(mapping_audit_dir)) {
  stop(
    "Mapping audit directory not found. Run Script 03 through its mapping ",
    "inventory sections first."
  )
}

# Use a separate output location. Existing API cache and audit files remain
# untouched.
test_output_dir <- file.path(
  mapping_audit_dir,
  "bulk_vcf_annotation_test_100_markers"
)
dir.create(
  test_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

mapping_data <- fread(mapping_file)
required_columns <- c(
  "MarkerName", "CHR", "BP", "Allele1", "Allele2", "rsID", "REF", "ALT"
)
missing_columns <- setdiff(required_columns, names(mapping_data))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

# Identify one-to-many markers from the source mapping, independently of
# outputs from the interrupted candidate-resolution pass.
marker_counts <- mapping_data[
  !is.na(MarkerName) & !is.na(rsID),
  .(n_rsIDs = uniqueN(rsID)),
  by = MarkerName
]
one_to_many_markers <- marker_counts[n_rsIDs > 1, MarkerName]

known_marker <- "10:11336960_C_CTT"
if (!known_marker %chin% one_to_many_markers) {
  stop("Known validation marker is not present in current one-to-many input.")
}

# Select a moderate deterministic panel in addition to the manually inspected
# marker. This targets roughly 200 candidate VCF rows (actual count depends on
# distinct allele representations). Sampling is reproducible; the known marker
# is always included. The previous 8-marker test is preserved in its own folder.
set.seed(20261201)
remaining_markers <- setdiff(one_to_many_markers, known_marker)
additional_n <- min(99L, length(remaining_markers))
selected_markers <- c(
  known_marker,
  if (additional_n > 0L) sample(remaining_markers, additional_n)
)

selected_mapping <- mapping_data[
  MarkerName %chin% selected_markers &
    !is.na(rsID) & !is.na(REF) & !is.na(ALT) &
    REF != ALT & !is.na(CHR) & !is.na(BP)
]

if (nrow(selected_mapping) == 0L) {
  stop("No usable candidate records found for the selected test markers.")
}

# One VCF row per unique position/REF/ALT representation. Retain the source
# candidate rsIDs and markers alongside each input row for the comparison.
vcf_test_rows <- selected_mapping[
  ,
  .(
    candidate_rsIDs = paste(sort(unique(rsID)), collapse = ";"),
    source_markers = paste(sort(unique(MarkerName)), collapse = ";"),
    n_source_records = .N
  ),
  by = .(CHR, BP, REF, ALT)
]
setorder(vcf_test_rows, CHR, BP, REF, ALT)
vcf_test_rows[, test_row_id := sprintf("BULKTEST%04d", .I)]

# Build valid VCF input. Mapping REF/ALT fields are the GRCh37 allele
# representations already present in the audited mapping table.
vcf_file <- file.path(test_output_dir, "bulk_annotation_test_input.vcf")
vcf_lines <- c(
  "##fileformat=VCFv4.2",
  "##reference=GCF_000001405.25",
  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
  vcf_test_rows[, paste(
    CHR, BP, ".", REF, ALT, ".", "PASS", ".", sep = "\t"
  )]
)
writeLines(vcf_lines, vcf_file, useBytes = TRUE)

# NCBI endpoint documents a maximum of 50,000 VCF rows per request.
# This test is intentionally much smaller and sends one POST.
endpoint <- paste0(
  "https://api.ncbi.nlm.nih.gov/variation/v0/vcf/file/set_rsids",
  "?assembly=GCF_000001405.25"
)

curl_executable <- Sys.which("curl")
if (!nzchar(curl_executable)) {
  stop("curl executable was not found. Install curl or run this test elsewhere.")
}

response_file <- file.path(test_output_dir, "bulk_annotation_test_response.vcf")
status_file <- file.path(test_output_dir, "bulk_annotation_http_status.txt")

# --fail causes non-2xx responses to return an error; -w captures the HTTP
# status separately. The response body is retained for manual/API auditing.
# Quote arguments containing spaces so curl receives the header and file
# reference as single command-line arguments. Use the quoting convention for
# the current R platform (the project is normally run under WSL/Linux).
quote_type <- if (.Platform$OS.type == "windows") "cmd" else "sh"

header_arg <- shQuote(
  "Content-Type: text/plain; charset=utf-8",
  type = quote_type
)

vcf_path <- normalizePath(
  vcf_file,
  winslash = "/",
  mustWork = TRUE
)

data_arg <- shQuote(
  paste0("@", vcf_path),
  type = quote_type
)

curl_args <- c(
  "--silent", "--show-error", "--fail",
  "--request", "POST",
  "--header", header_arg,
  "--data-binary", data_arg,
  "--output", response_file,
  "--write-out", "%{http_code}",
  endpoint
)
http_status <- system2(
  curl_executable,
  args = curl_args,
  stdout = TRUE,
  stderr = TRUE
)

# system2 may include stderr text if curl fails; record the captured output.
writeLines(as.character(http_status), status_file)

if (!file.exists(response_file) || file.info(response_file)$size == 0) {
  stop(
    "NCBI bulk endpoint returned no response body. See: ",
    status_file
  )
}

response_lines <- readLines(response_file, warn = FALSE)
response_data_lines <- response_lines[!startsWith(response_lines, "#")]
response_fields <- strsplit(response_data_lines, "\t", fixed = FALSE)

if (length(response_fields) != nrow(vcf_test_rows)) {
  warning(
    "Response VCF row count differs from request: request=",
    nrow(vcf_test_rows), ", response=", length(response_fields),
    ". Inspect raw response before interpreting results."
  )
}

# Parse the returned ID column. NCBI may return multiple IDs in a field;
# retain the raw value and normalize common separators for comparison.
parsed_response <- rbindlist(lapply(seq_along(response_fields), function(i) {
  fields <- response_fields[[i]]
  data.table(
    response_row = i,
    returned_CHROM = if (length(fields) >= 1L) fields[1] else NA_character_,
    returned_POS = if (length(fields) >= 2L) fields[2] else NA_character_,
    returned_ID = if (length(fields) >= 3L) fields[3] else NA_character_,
    returned_REF = if (length(fields) >= 4L) fields[4] else NA_character_,
    returned_ALT = if (length(fields) >= 5L) fields[5] else NA_character_
  )
}), fill = TRUE)

if (nrow(parsed_response) > 0L) {
  parsed_response[, test_row_id := vcf_test_rows$test_row_id[response_row]]
  parsed_response[, candidate_rsIDs := vcf_test_rows$candidate_rsIDs[response_row]]
  parsed_response[, source_markers := vcf_test_rows$source_markers[response_row]]
  parsed_response[, row_identity_match :=
    as.character(returned_CHROM) == as.character(vcf_test_rows$CHR[response_row]) &
      as.character(returned_POS) == as.character(vcf_test_rows$BP[response_row]) &
      toupper(returned_REF) == toupper(vcf_test_rows$REF[response_row]) &
      toupper(returned_ALT) == toupper(vcf_test_rows$ALT[response_row])
  ]
  parsed_response[, returned_rsIDs := vapply(returned_ID, function(x) {
    if (is.na(x) || x == "." || !nzchar(x)) return("")
    ids <- unlist(strsplit(x, "[,;]", perl = TRUE))
    paste(sort(unique(trimws(ids))), collapse = ";")
  }, character(1))]

  parsed_response[, candidate_ids_found_in_bulk := vapply(
    seq_len(.N), function(i) {
      expected <- unlist(strsplit(candidate_rsIDs[i], ";", fixed = TRUE))
      returned <- unlist(strsplit(returned_rsIDs[i], ";", fixed = TRUE))
      paste(intersect(expected, returned), collapse = ";")
    }, character(1)
  )]
  parsed_response[, all_source_candidates_returned := vapply(
    seq_len(.N), function(i) {
      expected <- unlist(strsplit(candidate_rsIDs[i], ";", fixed = TRUE))
      returned <- unlist(strsplit(returned_rsIDs[i], ";", fixed = TRUE))
      length(expected) > 0L && all(expected %chin% returned)
    }, logical(1)
  )]
}

fwrite(
  vcf_test_rows,
  file.path(test_output_dir, "bulk_annotation_test_input_manifest.tsv"),
  sep = "\t"
)
fwrite(
  parsed_response,
  file.path(test_output_dir, "bulk_annotation_test_comparison.tsv"),
  sep = "\t"
)

cat("\nBulk VCF annotation test completed.\n")
cat("Selected markers: ", length(selected_markers), "\n", sep = "")
cat("Submitted unique VCF rows: ", nrow(vcf_test_rows), "\n", sep = "")
cat("HTTP status output: ", paste(http_status, collapse = " "), "\n", sep = "")
cat("Response VCF rows: ", nrow(parsed_response), "\n", sep = "")
cat("Output directory: ", test_output_dir, "\n", sep = "")
print(parsed_response[, .(
  test_row_id,
  source_markers,
  candidate_rsIDs,
  returned_ID,
  candidate_ids_found_in_bulk,
  row_identity_match,
  all_source_candidates_returned
)])
