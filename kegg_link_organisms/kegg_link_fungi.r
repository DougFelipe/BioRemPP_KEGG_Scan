#' =============================================================================
#' Title: KEGG Fungi — Build KO Dataset in a Single Pass (with Logging)
#'
#' Purpose
#' -------
#' Programmatically retrieve **KEGG Orthology (KO) links** for all fungal
#' organisms listed in a KEGG-derived table, producing a single, tidy dataset
#' with minimal schema for downstream analyses (e.g., KO richness, network
#' mapping). The script performs robust I/O, retries on transient network
#' errors, and logs failures for traceability.
#'
#' Inputs
#' ------
#' - `kegg_fungi.tsv` **or** `kegg_fungi.csv` in the working directory
#'   containing the original KEGG organism columns:
#'     * `T_number`, `org_code`, `name`, `taxonomy`
#' - (Fallback) An in-memory object `kegg_df` with the same columns; if present,
#'   fungal rows are selected via `grepl("Fungi", taxonomy)`.
#'
#' External Service
#' ----------------
#' - KEGG REST API endpoint used per organism:
#'   `https://rest.kegg.jp/link/ko/{org_code}`
#'   Returns pairs: `<org:gene>` and `ko:<KXXXXX>`.
#'
#' Outputs (exactly two files in a clean folder)
#' ---------------------------------------------
#' - `./fungi_ko_export/all_ko_fungi.tsv`
#'     * **Schema**: `org_code | gene | ko`
#'       - `org_code`: KEGG organism code (e.g., "sce")
#'       - `gene`    : full gene entry (e.g., "sce:YAL001C")
#'       - `ko`      : KO identifier **without** the `ko:` prefix (e.g., "K00844")
#' - `./fungi_ko_export/all_ko_fungi_failures.log`
#'     * Append-only log with timestamps for organisms that failed to fetch.
#'
#' Key Parameters
#' --------------
#' - `options(timeout = 300)` : network timeout (seconds) for remote reads.
#' - `read_kegg_link(max_attempts = 3, sleep_between = 1)`: retry policy.
#' - `Sys.sleep(0.5)` between requests to be polite with the KEGG servers.
#'
#' Methods (Overview)
#' ------------------
#' 1) Load the fungi organism list (TSV/CSV or `kegg_df` fallback) and extract
#'    unique `org_code`s.
#' 2) For each `org_code`, query KEGG REST `/link/ko/{org}` with retries.
#' 3) On success, parse into compact schema (`org_code | gene | ko`).
#' 4) On failure or empty response, append a line to the failure log.
#' 5) Bind results across all organisms and write the final TSV (UTF-8).
#'
#' Reproducibility & Quality Notes
#' -------------------------------
#' - Outputs are UTF-8, tab-delimited, with no row names.
#' - Failures are timestamped and preserved; re-running the script will recreate
#'   the output folder to ensure only the two target files exist (data + log).
#' - No deduplication beyond what KEGG returns; downstream QC may aggregate if
#'   needed.
#'
#' Minimal Usage
#' -------------
#' - Place `kegg_fungi.tsv` in the working directory and run:
#'     source("kegg_fungi_ko_singlepass.R")
#' =============================================================================

options(timeout = 300)

# ------------------------------- Configuration --------------------------------
OUTPUT_DIR <- "fungi_ko_export"                             # clean export folder
DATA_FILE  <- file.path(OUTPUT_DIR, "all_ko_fungi.tsv")     # final dataset
LOG_FILE   <- file.path(OUTPUT_DIR, "all_ko_fungi_failures.log")  # failure log

# Create a fresh folder with only the two target files (data + log).
# If you prefer to KEEP old files, comment the unlink() line below.
if (dir.exists(OUTPUT_DIR)) {
  unlink(OUTPUT_DIR, recursive = TRUE, force = TRUE)        # <- reset folder
}
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------- Helpers -----------------------------------
# Compact timestamp for log messages
timestamp_str <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# Append a single line to the failure log (append-only)
log_line <- function(text) {
  cat(sprintf("[%s] %s\n", timestamp_str(), text), file = LOG_FILE, append = TRUE)
}

# Robust reader for a KEGG link endpoint with retries.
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
    if (!inherits(res, "try-error")) return(res)  # success path
    Sys.sleep(sleep_between)                       # back-off before retry
    attempt <- attempt + 1
  }
  # Return empty on persistent failure; caller handles logging
  data.frame(V1 = character(0), V2 = character(0), stringsAsFactors = FALSE)
}

# ----------------------------- Load Fungi List --------------------------------
# Prefer TSV, then CSV; fall back to an in-memory 'kegg_df' if available.
fungi_files <- c("kegg_fungi.tsv", "kegg_fungi.csv")

if (file.exists(fungi_files[1])) {
  kegg_fungi <- read.delim(
    fungi_files[1], header = TRUE, sep = "\t", quote = "",
    stringsAsFactors = FALSE, fileEncoding = "UTF-8"
  )
} else if (file.exists(fungi_files[2])) {
  kegg_fungi <- read.csv(
    fungi_files[2], header = TRUE,
    stringsAsFactors = FALSE, fileEncoding = "UTF-8"
  )
} else if (exists("kegg_df")) {
  # Fallback from in-memory data
  kegg_fungi <- kegg_df[grepl("Fungi", kegg_df$taxonomy, perl = TRUE),
                        c("T_number", "org_code", "name", "taxonomy"), drop = FALSE]
} else {
  stop("Fungi list not found. Provide 'kegg_fungi.tsv' (or '.csv') or an in-memory 'kegg_df'.")
}

# Minimal schema validation
stopifnot("org_code" %in% names(kegg_fungi))

org_codes <- sort(unique(kegg_fungi$org_code))
n_org     <- length(org_codes)
message(sprintf("Found %d Fungi org_code(s).", n_org))
log_line(sprintf("Start — %d fungi org_code(s).", n_org))

# --------------------------- Iterate and Fetch -------------------------------
base_link <- "https://rest.kegg.jp/link/ko/"
all_list  <- vector("list", length(org_codes))  # per-organism result chunks
n_fail    <- 0L

for (i in seq_along(org_codes)) {
  org <- org_codes[i]
  url <- paste0(base_link, org)
  message(sprintf("(%d/%d) %s", i, n_org, org))

  # Try to retrieve KO links with retries
  df <- read_kegg_link(url, max_attempts = 3, sleep_between = 1)

  if (nrow(df) > 0) {
    # KEGG returns two columns: <org:gene> \t ko:<KXXXXX>
    names(df) <- c("gene", "ko_entry")
    df$org_code <- org
    df$ko <- sub("^ko:", "", df$ko_entry)   # strip the "ko:" prefix

    # Keep a compact schema for downstream tasks
    all_list[[i]] <- df[, c("org_code", "gene", "ko")]
  } else {
    # Record organism-level failure; keep an empty chunk to preserve structure
    n_fail <- n_fail + 1L
    log_line(sprintf("FAIL %s — empty_or_failed_response", org))
    all_list[[i]] <- data.frame(
      org_code = character(0),
      gene     = character(0),
      ko       = character(0),
      stringsAsFactors = FALSE
    )
  }

  # Gentle rate limiting to respect KEGG servers
  Sys.sleep(0.5)
}

# ------------------------------ Save Outputs ---------------------------------
# Bind per-organism chunks into a single data.frame
all_ko_fungi <- do.call(rbind, all_list)
message(sprintf("Total rows collected: %d", nrow(all_ko_fungi)))

# Primary export: tab-delimited, UTF-8, no row names
write.table(
  all_ko_fungi,
  file = DATA_FILE,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Final summary in the log
log_line(sprintf("Done — rows: %d; failures: %d", nrow(all_ko_fungi), n_fail))

# User-facing summary with absolute paths for provenance
message("Export folder: ", normalizePath(OUTPUT_DIR))
message("Data file:     ", normalizePath(DATA_FILE))
message("Log file:      ", normalizePath(LOG_FILE))
