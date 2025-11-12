#' =============================================================================
#' Title: KEGG Organisms → Data Frame (no extra columns) + Save as TSV/CSV
#'
#' Objective
#' ---------
#' Retrieve the official KEGG organisms list from the REST endpoint and load it
#' into an R data frame **without adding extra columns**, preserving exactly the
#' four canonical fields:
#'   1) `T_number`
#'   2) `org_code`
#'   3) `name`
#'   4) `taxonomy`
#'
#' The script performs minimal validation and persists the table to disk in UTF-8
#' as TSV (default) and, optionally, CSV.
#'
#' Input
#' -----
#' - Remote resource (TSV): https://rest.kegg.jp/list/organism
#'
#' Output
#' ------
#' - `kegg_organisms.tsv`  (UTF-8, tab-delimited, no row names, no quotes)
#' - Optionally: `kegg_organisms.csv` (UTF-8, comma-delimited)
#'
#' Methods (Summary)
#' -----------------
#' 1) Read the TSV directly from the KEGG REST URL using `read.delim`.
#' 2) Assign the exact column names expected by downstream pipelines.
#' 3) Sanity-check column presence and basic structure.
#' 4) Save the data frame to `kegg_organisms.tsv` (and optionally CSV).
#'
#' Reproducibility Notes
#' ---------------------
#' - The endpoint content is maintained by KEGG and may update over time.
#' - The script avoids adding derived columns to ensure downstream compatibility.
#' - All I/O uses UTF-8 encoding.
#' =============================================================================

# ------------------------------- Parameters ----------------------------------
kegg_url      <- "https://rest.kegg.jp/list/organism"
out_tsv       <- "kegg_organisms.tsv"
write_csv_too <- FALSE  # set TRUE to also write CSV alongside TSV
out_csv       <- "kegg_organisms.csv"

# ------------------------------- Acquisition ---------------------------------
# Read KEGG organisms as a 4-column TSV. We do not create any extra columns.
kegg_df <- read.delim(
  file               = kegg_url,
  header             = FALSE,
  sep                = "\t",
  quote              = "",
  stringsAsFactors   = FALSE,
  fileEncoding       = "UTF-8",
  col.names          = c("T_number", "org_code", "name", "taxonomy"),
  check.names        = FALSE
)

# ------------------------------- Validation ----------------------------------
# 1) Ensure the columns are exactly as expected
required_cols <- c("T_number", "org_code", "name", "taxonomy")
missing_cols  <- setdiff(required_cols, names(kegg_df))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "),
       "\nAvailable columns: ", paste(names(kegg_df), collapse = ", "))
}

# 2) Quick structural checks (for log/debugging)
message(sprintf("✓ Loaded KEGG organisms: %d rows, %d columns.", nrow(kegg_df), ncol(kegg_df)))
message("Columns: ", paste(names(kegg_df), collapse = ", "))

# ------------------------------- Persistence ---------------------------------
# Write TSV (UTF-8, tab-delimited, no quotes, no row names)
write.table(
  kegg_df,
  file           = out_tsv,
  sep            = "\t",
  quote          = FALSE,
  row.names      = FALSE,
  fileEncoding   = "UTF-8"
)
message("✓ TSV saved: ", normalizePath(out_tsv, winslash = "/", mustWork = FALSE))

# (Optional) Write CSV (UTF-8)
if (isTRUE(write_csv_too)) {
  write.csv(
    kegg_df,
    file         = out_csv,
    row.names    = FALSE,
    fileEncoding = "UTF-8",
    na           = ""
  )
  message("✓ CSV saved: ", normalizePath(out_csv, winslash = "/", mustWork = FALSE))
}

# ------------------------------- Epilogue ------------------------------------
# Inline inspection helpers (uncomment for ad-hoc QC):
# str(kegg_df)       # compact structure
# head(kegg_df, 10)  # first 10 rows for a quick glance
