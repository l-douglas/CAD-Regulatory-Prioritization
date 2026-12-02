# =============================================================================
# Script 04: Resumable bulk dbSNP VCF annotation for one-to-many GWAS mappings
#
# Purpose:
#   Submit unique GRCh37 CHR/POS/REF/ALT rows from the audited one-to-many
#   mapping table to NCBI's bulk VCF set_rsids endpoint. Preserve all source
#   candidates and produce an auditable row-level comparison.
#
# Important interpretation:
#   This annotates VCF representations with dbSNP rsIDs. It does NOT, by
#   itself, prove that one rsID is preferable when multiple candidates are
#   returned for the same representation. Ambiguous candidate sets remain.
#
# Safety / reproducibility:
#   * Never edits the source mapping file or Script 03.
#   * Uses a separate production output directory.
#   * Writes one input/response/parsed file per batch.
#   * Completed batches are validated and reused on rerun.
#   * Failed or incomplete batches are retried on rerun.
#   * Keeps the raw VCF response for auditing.
#
# Run from the project root in RStudio/WSL.
# =============================================================================

library(data.table)

project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)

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
    "Mapping audit directory not found. Run Script 03's mapping audit ",
    "sections first."
  )
}

# This script's outputs are isolated from the earlier API cache and test runs.
output_dir <- file.path(
  mapping_audit_dir,
  "bulk_vcf_annotation_production"
)
batch_dir <- file.path(output_dir, "batches")
dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)

# Conservative batch size. The API's documented upper limit is much higher;
# 1,000 rows keeps each request manageable and each checkpoint small.
batch_size <- 1000L
max_retries <- 3L
retry_wait_seconds <- 8

endpoint <- paste0(
  "https://api.ncbi.nlm.nih.gov/variation/v0/vcf/file/set_rsids",
  "?assembly=GCF_000001405.25"
)
curl_executable <- Sys.which("curl")
if (!nzchar(curl_executable)) stop("curl executable not found.")

# ---------------------------------------------------------------------------
# 1. Load and validate source candidate records
# ---------------------------------------------------------------------------

mapping_data <- fread(mapping_file)

required_columns <- c(
  "MarkerName", "CHR", "BP", "Allele1", "Allele2",
  "rsID", "REF", "ALT"
)
missing_columns <- setdiff(required_columns, names(mapping_data))
if (length(missing_columns)) {
  stop("Missing mapping columns: ", paste(missing_columns, collapse = ", "))
}

mapping_data[, `:=`(
  MarkerName = as.character(MarkerName),
  rsID = as.character(rsID),
  REF = toupper(as.character(REF)),
  ALT = toupper(as.character(ALT))
)]

# Define one-to-many markers from the original source table, not from any
# previous candidate-resolution output.
marker_counts <- mapping_data[
  !is.na(MarkerName) & nzchar(MarkerName) & !is.na(rsID) & nzchar(rsID),
  .(n_candidate_rsIDs = uniqueN(rsID)),
  by = MarkerName
]
one_to_many_markers <- marker_counts[n_candidate_rsIDs > 1L, MarkerName]

source_candidates <- unique(mapping_data[
  MarkerName %chin% one_to_many_markers &
    !is.na(rsID) & nzchar(rsID) &
    !is.na(CHR) & !is.na(BP) &
    !is.na(REF) & nzchar(REF) &
    !is.na(ALT) & nzchar(ALT) &
    REF != ALT,
  .(MarkerName, CHR, BP, Allele1, Allele2, rsID, REF, ALT)
])

if (nrow(source_candidates) == 0L) {
  stop("No usable one-to-many candidate rows found.")
}

# A row represents a unique submitted VCF allele. Retain a complete link back
# to every MarkerName and candidate rsID that contributed this representation.
vcf_manifest <- source_candidates[
  ,
  .(
    source_markers = paste(sort(unique(MarkerName)), collapse = ";"),
    source_candidate_rsIDs = paste(sort(unique(rsID)), collapse = ";"),
    n_source_marker_rsID_pairs = uniqueN(paste(MarkerName, rsID, sep = "|"))
  ),
  by = .(CHR, BP, REF, ALT)
]
setorder(vcf_manifest, CHR, BP, REF, ALT)
vcf_manifest[, batch_row_id := sprintf("CADMAP%07d", .I)]
vcf_manifest[, batch_id := ceiling(.I / batch_size)]
vcf_manifest[, row_in_batch := ((.I - 1L) %% batch_size) + 1L]

fwrite(
  vcf_manifest,
  file.path(output_dir, "production_vcf_input_manifest.tsv"),
  sep = "\t"
)

# ---------------------------------------------------------------------------
# 2. Helpers: input VCF writer, HTTP request, and response parser
# ---------------------------------------------------------------------------

write_batch_vcf <- function(batch_table, path) {
  vcf_lines <- c(
    "##fileformat=VCFv4.2",
    "##reference=GCF_000001405.25",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    batch_table[, paste(
      CHR, BP, ".", REF, ALT, ".", "PASS", ".", sep = "\t"
    )]
  )
  writeLines(vcf_lines, path, useBytes = TRUE)
}

submit_vcf_batch <- function(vcf_path, response_path, status_path) {
  quote_type <- if (.Platform$OS.type == "windows") "cmd" else "sh"
  header_arg <- shQuote(
    "Content-Type: text/plain; charset=utf-8",
    type = quote_type
  )
  normalized_vcf <- normalizePath(
    vcf_path, winslash = "/", mustWork = TRUE
  )
  data_arg <- shQuote(paste0("@", normalized_vcf), type = quote_type)

  args <- c(
    "--silent", "--show-error", "--fail",
    "--request", "POST",
    "--header", header_arg,
    "--data-binary", data_arg,
    "--output", response_path,
    "--write-out", "%{http_code}",
    endpoint
  )

  captured <- system2(
    curl_executable,
    args = args,
    stdout = TRUE,
    stderr = TRUE
  )
  writeLines(as.character(captured), status_path)

  # curl's --write-out status is emitted to stdout; in a successful call the
  # last captured line should be the HTTP status. Also verify response body.
  status_candidates <- grep(
    "^[0-9]{3}$", as.character(captured), value = TRUE
  )
  http_status <- if (length(status_candidates)) {
    tail(status_candidates, 1L)
  } else {
    NA_character_
  }

  list(
    http_status = http_status,
    body_exists = file.exists(response_path) &&
      file.info(response_path)$size > 0
  )
}

parse_response_vcf <- function(response_path) {
  lines <- readLines(response_path, warn = FALSE)
  data_lines <- lines[!startsWith(lines, "#")]
  if (!length(data_lines)) return(data.table())

  fields <- strsplit(data_lines, "\t", fixed = TRUE)
  rbindlist(lapply(seq_along(fields), function(i) {
    f <- fields[[i]]
    data.table(
      response_row = i,
      returned_CHROM = if (length(f) >= 1L) f[1] else NA_character_,
      returned_POS = if (length(f) >= 2L) f[2] else NA_character_,
      returned_ID = if (length(f) >= 3L) f[3] else NA_character_,
      returned_REF = if (length(f) >= 4L) f[4] else NA_character_,
      returned_ALT = if (length(f) >= 5L) f[5] else NA_character_
    )
  }), fill = TRUE)
}

normalize_returned_ids <- function(x) {
  if (is.na(x) || !nzchar(x) || x == ".") return("")
  ids <- unlist(strsplit(x, "[,;]", perl = TRUE))
  ids <- trimws(ids)
  ids <- ids[grepl("^rs[0-9]+$", ids, ignore.case = TRUE)]
  paste(sort(unique(tolower(ids))), collapse = ";")
}

# ---------------------------------------------------------------------------
# 3. Process batches; skip only validated completed checkpoints
# ---------------------------------------------------------------------------

batch_ids <- sort(unique(vcf_manifest$batch_id))
batch_log <- list()

for (b in batch_ids) {
  this_batch <- vcf_manifest[batch_id == b]
  batch_label <- sprintf("batch_%05d", b)

  input_vcf <- file.path(batch_dir, paste0(batch_label, "_input.vcf"))
  response_vcf <- file.path(batch_dir, paste0(batch_label, "_response.vcf"))
  status_file <- file.path(batch_dir, paste0(batch_label, "_curl_status.txt"))
  parsed_file <- file.path(batch_dir, paste0(batch_label, "_parsed.tsv"))
  done_file <- file.path(batch_dir, paste0(batch_label, "_DONE.txt"))

  # A checkpoint is reusable only if the marker exists, the parsed output is
  # present, and its row count agrees with the current batch manifest.
  if (file.exists(done_file) && file.exists(parsed_file)) {
    cached <- tryCatch(fread(parsed_file), error = function(e) NULL)
    checkpoint_valid <- !is.null(cached) &&
      nrow(cached) == nrow(this_batch) &&
      all(c("batch_row_id", "row_identity_match") %in% names(cached)) &&
      identical(as.character(cached$batch_row_id),
               as.character(this_batch$batch_row_id)) &&
      all(cached$row_identity_match %in% TRUE)
    if (checkpoint_valid) {
      message("Skipping validated ", batch_label, " (already complete).")
      batch_log[[length(batch_log) + 1L]] <- data.table(
        batch_id = b, n_input_rows = nrow(this_batch),
        n_response_rows = nrow(cached), status = "reused_checkpoint"
      )
      next
    }
  }

  message(
    "Batch ", b, " / ", length(batch_ids),
    " — submitting ", nrow(this_batch), " VCF rows."
  )
  write_batch_vcf(this_batch, input_vcf)

  success <- FALSE
  final_status <- NA_character_
  parsed <- data.table()

  for (attempt in seq_len(max_retries)) {
    # Remove stale response before a new attempt so an old body cannot be
    # mistaken for a successful response.
    if (file.exists(response_vcf)) unlink(response_vcf)

    request <- tryCatch(
      submit_vcf_batch(input_vcf, response_vcf, status_file),
      error = function(e) {
        message("curl execution error: ", conditionMessage(e))
        list(http_status = NA_character_, body_exists = FALSE)
      }
    )
    final_status <- request$http_status

    if (identical(final_status, "200") && request$body_exists) {
      parsed <- parse_response_vcf(response_vcf)

      if (nrow(parsed) == nrow(this_batch)) {
        # Bind by response row order, then verify genomic identity rather
        # than trusting order alone.
        parsed[, `:=`(
          batch_id = b,
          batch_row_id = this_batch$batch_row_id[response_row],
          source_markers = this_batch$source_markers[response_row],
          source_candidate_rsIDs =
            this_batch$source_candidate_rsIDs[response_row]
        )]

        parsed[, row_identity_match :=
          as.character(returned_CHROM) == as.character(this_batch$CHR[response_row]) &
          as.character(returned_POS) == as.character(this_batch$BP[response_row]) &
          toupper(returned_REF) == toupper(this_batch$REF[response_row]) &
          toupper(returned_ALT) == toupper(this_batch$ALT[response_row])
        ]
        parsed[, returned_rsIDs := vapply(
          returned_ID, normalize_returned_ids, character(1)
        )]

        # Candidate coverage is measured, not used to silently remove rows.
        parsed[, source_candidates_found := vapply(seq_len(.N), function(i) {
          expected <- tolower(unlist(strsplit(
            source_candidate_rsIDs[i], ";", fixed = TRUE
          )))
          returned <- unlist(strsplit(returned_rsIDs[i], ";", fixed = TRUE))
          paste(intersect(expected, returned), collapse = ";")
        }, character(1))]

        parsed[, all_source_candidates_returned := vapply(seq_len(.N), function(i) {
          expected <- tolower(unlist(strsplit(
            source_candidate_rsIDs[i], ";", fixed = TRUE
          )))
          returned <- unlist(strsplit(returned_rsIDs[i], ";", fixed = TRUE))
          length(expected) > 0L && all(expected %chin% returned)
        }, logical(1))]

        fwrite(parsed, parsed_file, sep = "\t")
        success <- TRUE
        break
      } else {
        message(
          "Response row count mismatch for ", batch_label,
          ": expected ", nrow(this_batch), ", received ", nrow(parsed),
          ". Retaining raw response; will retry."
        )
      }
    } else {
      message(
        "Request attempt ", attempt, " failed; HTTP status=",
        ifelse(is.na(final_status), "unavailable", final_status)
      )
    }

    if (attempt < max_retries) Sys.sleep(retry_wait_seconds * attempt)
  }

  if (success) {
    writeLines(
      paste0(
        "completed_utc=", format(Sys.time(), tz = "UTC", usetz = TRUE),
        "\nhttp_status=", final_status,
        "\ninput_rows=", nrow(this_batch),
        "\nresponse_rows=", nrow(parsed)
      ),
      done_file
    )
    batch_status <- "completed"
  } else {
    # No DONE marker: this batch will be retried on the next script run.
    batch_status <- "failed_or_incomplete"
    warning(
      batch_label, " did not complete validation. Rerun the script to retry."
    )
  }

  batch_log[[length(batch_log) + 1L]] <- data.table(
    batch_id = b,
    n_input_rows = nrow(this_batch),
    n_response_rows = nrow(parsed),
    http_status = final_status,
    status = batch_status
  )

  # Gentle pacing between successful batches.
  Sys.sleep(1.5)
}

batch_status_table <- rbindlist(batch_log, fill = TRUE)
fwrite(
  batch_status_table,
  file.path(output_dir, "batch_run_status.tsv"),
  sep = "\t"
)

# ---------------------------------------------------------------------------
# 4. Aggregate completed batches and produce candidate-level comparison
# ---------------------------------------------------------------------------

parsed_files <- list.files(
  batch_dir,
  pattern = "_parsed\\.tsv$",
  full.names = TRUE
)
if (!length(parsed_files)) {
  stop("No parsed batch results are available.")
}

bulk_results <- rbindlist(
  lapply(parsed_files, function(f) fread(f)),
  fill = TRUE
)

# Keep only rows whose returned genomic identity agrees with the submitted
# manifest. Disagreements remain in the raw/parsed audit files.
bulk_results[, row_identity_match := as.logical(row_identity_match)]
valid_bulk_results <- bulk_results[row_identity_match %in% TRUE]

fwrite(
  bulk_results,
  file.path(output_dir, "bulk_annotation_all_parsed_rows.tsv"),
  sep = "\t"
)
fwrite(
  valid_bulk_results,
  file.path(output_dir, "bulk_annotation_identity_validated.tsv"),
  sep = "\t"
)

# Explode source marker-candidate pairs and link each to its submitted allele
# representation. A candidate may be associated with more than one VCF row;
# retain all such links rather than selecting one arbitrarily.
candidate_links <- source_candidates[
  ,
  .(MarkerName, rsID, CHR, BP, REF, ALT)
]
candidate_links <- merge(
  candidate_links,
  vcf_manifest[
    ,
    .(CHR, BP, REF, ALT, batch_row_id, source_markers,
      source_candidate_rsIDs)
  ],
  by = c("CHR", "BP", "REF", "ALT"),
  all.x = TRUE
)

candidate_links <- merge(
  candidate_links,
  valid_bulk_results[
    ,
    .(batch_row_id, returned_ID, returned_rsIDs,
      source_candidates_found, row_identity_match)
  ],
  by = "batch_row_id",
  all.x = TRUE
)

candidate_links[, candidate_rsID_returned :=
  vapply(seq_len(.N), function(i) {
    # Missing/unvalidated responses remain NA rather than being counted as
    # candidates absent from dbSNP annotation.
    if (is.na(returned_rsIDs[i]) ||
        !isTRUE(row_identity_match[i])) return(NA)
    ids <- unlist(strsplit(returned_rsIDs[i], ";", fixed = TRUE))
    tolower(rsID[i]) %chin% ids
  }, logical(1))
]

fwrite(
  candidate_links,
  file.path(output_dir, "candidate_rsID_bulk_annotation_comparison.tsv"),
  sep = "\t"
)

# Marker-level audit: this is annotation coverage, not a claim of unique
# biological identity. Candidate sets remain intact for downstream review.
marker_summary <- candidate_links[
  ,
  .(
    n_source_candidates = uniqueN(rsID),
    n_candidates_returned = uniqueN(rsID[candidate_rsID_returned %in% TRUE]),
    n_candidates_not_returned = uniqueN(rsID[candidate_rsID_returned %in% FALSE]),
    n_candidates_without_valid_response =
      uniqueN(rsID[is.na(candidate_rsID_returned)]),
    source_candidate_rsIDs = paste(sort(unique(rsID)), collapse = ";"),
    returned_candidate_rsIDs = paste(
      sort(unique(rsID[candidate_rsID_returned %in% TRUE])),
      collapse = ";"
    )
  ),
  by = MarkerName
]

marker_summary[, bulk_annotation_status := fcase(
  n_candidates_without_valid_response > 0L, "incomplete_or_unvalidated_response",
  n_candidates_returned == n_source_candidates, "all_candidates_annotated",
  n_candidates_returned == 0L, "no_source_candidates_annotated",
  default = "partial_candidate_annotation"
)]

fwrite(
  marker_summary,
  file.path(output_dir, "marker_level_bulk_annotation_summary.tsv"),
  sep = "\t"
)

cat("\\nBulk dbSNP annotation workflow finished.\\n")
cat("One-to-many markers: ", length(one_to_many_markers), "\\n", sep = "")
cat("Unique VCF allele rows: ", nrow(vcf_manifest), "\\n", sep = "")
cat("Batch count: ", length(batch_ids), "\\n", sep = "")
cat("Output directory: ", output_dir, "\\n", sep = "")
cat("Check batch_run_status.tsv for failed/incomplete batches.\\n")
cat(
  "Interpretation: bulk annotation reports rsID coverage for each submitted ",
  "VCF representation; it does not force a unique choice among equivalent ",
  "or ambiguous candidate rsIDs.\\n",
  sep = ""
)
