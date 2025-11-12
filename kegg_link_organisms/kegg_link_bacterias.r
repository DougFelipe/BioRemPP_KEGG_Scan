#' =============================================================================
#' Title: KEGG Bacteria — Fetch KO Links in Batches (with Failure Logging)
#'
#' Purpose
#' -------
#' Programmatically retrieve **KEGG Orthology (KO) links** for all bacterial
#' organisms listed in a KEGG-derived table, downloading results **in batches**
#' to be courteous to the KEGG REST API and to enable robust checkpointing and
#' failure logging.
#'
#' Inputs
#' ------
#' - `kegg_bacteria.tsv` **or** `kegg_bacteria.csv` in the working directory.
#'   The file must contain the original KEGG organism columns:
#'     * `T_number`, `org_code`, `name`, `taxonomy`
#' - (Fallback) An in-memory object `kegg_df` with the same columns; if present,
#'   bacterial rows are selected via `grepl("Bacteria", taxonomy)`.
#'
#' External Service
#' ----------------
#' - KEGG REST API endpoint used per organism:
#'   `https://rest.kegg.jp/link/ko/{org_code}`
#'   (returns pairs of `<org:gene>` and `ko:<KXXXXX>`).
#'
#' Outputs
#' -------
#' - Per-batch data files in `./bacteria_batches/`:
#'     * `batch_0001.tsv` and `batch_0001.csv`, `batch_0002.*`, …
#'     * Schema: `org_code | gene | ko` (KO without the `ko:` prefix)
#' - Failure logs:
#'     * `./bacteria_batches/batch_0001_failures.tsv` (per-batch)
#'     * `./bacteria_batches/failures_master.log`    (append-only master log)
#'
#' Core Parameters
#' ---------------
#' - `BATCH_SIZE` (default 200): maximum number of `org_code`s per batch.
#' - `OUTPUT_DIR`: output directory for batches and logs.
#' - `options(timeout = 300)`: network timeout (seconds) for remote reads.
#'
#' Methods (Overview)
#' ------------------
#' 1) Load the bacterial organism table (TSV/CSV or `kegg_df` fallback).
#' 2) Split the sorted `org_code` vector into contiguous batches of size
#'    `BATCH_SIZE`.
#' 3) For each organism in a batch:
#'    - Query KEGG REST (`/link/ko/{org}`) using a **retry** helper.
#'    - On success, parse into `org_code | gene | ko`.
#'    - On failure (or empty response), record an entry in both the per-batch
#'      failure TSV and the master log file.
#'    - Sleep briefly (`Sys.sleep(0.4)`) to respect the remote service.
#' 4) Save each batch to `.tsv` and `.csv`. If the batch TSV already exists, it
#'    is **skipped** (checkpointing).
#'
#' Reproducibility & Good Citizenship
#' ----------------------------------
#' - All outputs are UTF-8 and written without row names.
#' - Batching, retries, and throttling are implemented to reduce load on KEGG.
#' - This script **does not** deduplicate across batches; aggregation/merging
#'   can be performed in downstream steps if needed.
#'
#' Minimal Usage
#' -------------
#' - Place `kegg_bacteria.tsv` in the working directory and run:
#'   `source("kegg_bacteria_ko_batches.R")`
#' =============================================================================

options(timeout = 300)

# ---------------------------- Configuration -----------------------------------
BATCH_SIZE <- 200
OUTPUT_DIR <- "bacteria_batches"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

MASTER_LOG <- file.path(OUTPUT_DIR, "failures_master.log")

# ------------------------------ Utilities -------------------------------------
# Timestamp in a compact, sortable format
timestamp_str <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# Append a single line to the master failure log (append-only)
append_master_log <- function(org, batch_tag, reason) {
  msg <- sprintf("[%s] %s | %s | %s\n", timestamp_str(), batch_tag, org, reason)
  cat(msg, file = MASTER_LOG, append = TRUE)
}

# Robust reader for KEGG link endpoint with retries
# Returns a 2-column data.frame (V1, V2) or an empty data.frame on failure.
read_kegg_link <- function(url, max_attempts = 3, sleep_between = 1) {
  attempt <- 1
  while (attempt <= max_attempts) {
    res <- try(
      read.delim(
        file = url,
        header = FALSE,
        sep = "\t",
        quote = "",
        stringsAsFactors = FALSE,
        fileEncoding = "UTF-8",
        fill = TRUE
      ),
      silent = TRUE
    )
    if (!inherits(res, "try-error")) return(res)
    Sys.sleep(sleep_between)
    attempt <- attempt + 1
  }
  # Return empty on persistent failure
  data.frame(V1 = character(0), V2 = character(0), stringsAsFactors = FALSE)
}

# Split indices (1..n) into contiguous chunks of given size
chunk_indices <- function(n, size) split(seq_len(n), ceiling(seq_len(n) / size))

# Save a single batch (TSV + CSV) with a consistent schema
save_batch <- function(df, batch_id, out_dir = OUTPUT_DIR) {
  batch_tag <- sprintf("batch_%04d", batch_id)
  out_tsv   <- file.path(out_dir, paste0(batch_tag, ".tsv"))
  out_csv   <- file.path(out_dir, paste0(batch_tag, ".csv"))
  write.table(df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(df, out_csv, row.names = FALSE, fileEncoding = "UTF-8")
  message(sprintf("Saved %s (%d rows).", basename(out_tsv), nrow(df)))
}

# Save failures for a batch, if any
save_batch_failures <- function(fails_df, batch_id, out_dir = OUTPUT_DIR) {
  if (nrow(fails_df) == 0) return(invisible(NULL))
  batch_tag <- sprintf("batch_%04d", batch_id)
  out_fail  <- file.path(out_dir, paste0(batch_tag, "_failures.tsv"))
  write.table(fails_df, out_fail, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
  message(sprintf("Saved %s (%d failures).", basename(out_fail), nrow(fails_df)))
}

# --------------------------- Load Bacteria List -------------------------------
bact_files <- c("kegg_bacteria.tsv", "kegg_bacteria.csv")

if (file.exists(bact_files[1])) {
  kegg_bacteria <- read.delim(
    bact_files[1], header = TRUE, sep = "\t", quote = "",
    stringsAsFactors = FALSE, fileEncoding = "UTF-8"
  )
} else if (file.exists(bact_files[2])) {
  kegg_bacteria <- read.csv(
    bact_files[2], header = TRUE,
    stringsAsFactors = FALSE, fileEncoding = "UTF-8"
  )
} else if (exists("kegg_df")) {
  # Fallback: filter from in-memory KEGG organism table
  kegg_bacteria <- kegg_df[grepl("Bacteria", kegg_df$taxonomy, perl = TRUE),
                           c("T_number", "org_code", "name", "taxonomy"), drop = FALSE]
} else {
  stop("Bacteria list not found. Provide 'kegg_bacteria.tsv' (or '.csv') or an in-memory 'kegg_df'.")
}

stopifnot("org_code" %in% names(kegg_bacteria))
org_codes <- sort(unique(kegg_bacteria$org_code))
n_org     <- length(org_codes)
message(sprintf("Found %d Bacteria org_code(s).", n_org))

# ---------------------------- Batch Iteration ---------------------------------
base_link   <- "https://rest.kegg.jp/link/ko/"
idx_batches <- chunk_indices(n_org, BATCH_SIZE)

for (b in seq_along(idx_batches)) {
  batch_tag <- sprintf("batch_%04d", b)
  out_tsv   <- file.path(OUTPUT_DIR, paste0(batch_tag, ".tsv"))

  # Checkpoint: skip if this batch was already completed (TSV exists)
  if (file.exists(out_tsv)) {
    message(sprintf("[%s] Exists. Skipping.", batch_tag))
    next
  }

  idxs  <- idx_batches[[b]]
  orgs  <- org_codes[idxs]
  message(sprintf("[%s] Processing %d org_code(s): %s ...",
                  batch_tag, length(orgs),
                  paste(head(orgs, 5), collapse = ", ")))

  batch_list <- vector("list", length(orgs))
  fails_list <- vector("list", length(orgs))
  nf <- 0

  for (i in seq_along(orgs)) {
    org <- orgs[i]
    url <- paste0(base_link, org)
    message(sprintf("  - (%d/%d in %s) %s", i, length(orgs), batch_tag, org))

    df <- read_kegg_link(url, max_attempts = 3, sleep_between = 1)

    if (nrow(df) > 0) {
      # KEGG returns two columns: "<org:gene>" and "ko:<KXXXXX>"
      names(df) <- c("gene", "ko_entry")
      df$org_code <- org
      df$ko <- sub("^ko:", "", df$ko_entry)
      batch_list[[i]] <- df[, c("org_code", "gene", "ko")]
    } else {
      # Record failure: empty or failed response after retries
      nf <- nf + 1
      reason <- "empty_or_failed_response"
      append_master_log(org, batch_tag, reason)
      fails_list[[nf]] <- data.frame(
        timestamp = timestamp_str(),
        batch     = batch_tag,
        org_code  = org,
        reason    = reason,
        stringsAsFactors = FALSE
      )
      # Keep an empty chunk for structural consistency
      batch_list[[i]] <- data.frame(
        org_code = character(0),
        gene     = character(0),
        ko       = character(0),
        stringsAsFactors = FALSE
      )
    }

    # Gentle rate limiting for KEGG
    Sys.sleep(0.4)
  }

  # Bind this batch and save
  batch_df <- do.call(rbind, batch_list)
  save_batch(batch_df, batch_id = b, out_dir = OUTPUT_DIR)

  # Save per-batch failures (if any)
  if (nf > 0) {
    batch_fails_df <- do.call(rbind, fails_list[seq_len(nf)])
    save_batch_failures(batch_fails_df, batch_id = b, out_dir = OUTPUT_DIR)
  } else {
    message(sprintf("[%s] No failures.", batch_tag))
  }
}

message("Done. Batch files are in: ", normalizePath(OUTPUT_DIR))
message("Master failure log:        ", normalizePath(MASTER_LOG))
