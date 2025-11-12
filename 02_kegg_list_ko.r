#' =============================================================================
#' Title: KEGG KO Catalog → Data Frame (no extra columns) + Save as TSV/CSV
#'
#' Objective
#' ---------
#' Retrieve the official KEGG KO (KEGG Orthology) catalog from the REST
#' endpoint and load it into an R data frame **without adding extra columns**,
#' preserving exactly the two canonical fields:
#'   1) `entry`      (e.g., "ko:K00001")
#'   2) `definition` (KO description)
#'
#' Inputs
#' ------
#' - Remote resource (TSV): https://rest.kegg.jp/list/ko
#'
#' Outputs
#' -------
#' - `kegg_ko_list.tsv`  (UTF-8, tab-delimited, no row names, no quotes)
#' - Optionally: `kegg_ko_list.csv` (UTF-8, comma-delimited)
#'
#' Methods (Summary)
#' -----------------
#' 1) Download and parse the KO list via `read.delim` directly from the URL.
#' 2) Assign the exact column names (`entry`, `definition`) expected downstream.
#' 3) Validate the schema (fail fast if unexpected).
#' 4) Persist the table as TSV (default) and optionally as CSV.
#'
#' Reproducibility Notes
#' ---------------------
#' - The KEGG REST content may change over time as the database evolves.
#' - No derived columns are created to ensure compatibility with downstream
#'   pipelines. (If needed, uncomment the example to extract the K-number.)
#' - All file I/O uses UTF-8 encoding.
#' =============================================================================

# ------------------------------- Parameters ----------------------------------
kegg_ko_url   <- "https://rest.kegg.jp/list/ko"
out_tsv       <- "kegg_ko_list.tsv"
write_csv_too <- FALSE               # set TRUE to also write CSV
out_csv       <- "kegg_ko_list.csv"

# ------------------------------- Acquisition ---------------------------------
# Read KO list as a 2-column TSV. We do not create any extra columns here.
ko_df <- read.delim(
  file             = kegg_ko_url,
  header           = FALSE,
  sep              = "\t",
  quote            = "",
  stringsAsFactors = FALSE,
  fileEncoding     = "UTF-8",
  col.names        = c("entry", "definition"),
  check.names      = FALSE
)

# ------------------------------- Validation ----------------------------------
required_cols <- c("entry", "definition")
missing_cols  <- setdiff(required_cols, names(ko_df))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "),
       "\nAvailable columns: ", paste(names(ko_df), collapse = ", "))
}

message(sprintf("✓ Loaded KEGG KO list: %d rows, %d columns.", nrow(ko_df), ncol(ko_df)))
message("Columns: ", paste(names(ko_df), collapse = ", "))

# ------------------------------- Persistence ---------------------------------
# Primary output: TSV (UTF-8, tab-delimited, no quotes, no row names)
write.table(
  ko_df,
  file         = out_tsv,
  sep          = "\t",
  quote        = FALSE,
  row.names    = FALSE,
  fileEncoding = "UTF-8"
)
message("✓ TSV saved: ", normalizePath(out_tsv, winslash = "/", mustWork = FALSE))

# Optional: CSV (UTF-8)
if (isTRUE(write_csv_too)) {
  write.csv(
    ko_df,
    file         = out_csv,
    row.names    = FALSE,
    fileEncoding = "UTF-8",
    na           = ""
  )
  message("✓ CSV saved: ", normalizePath(out_csv, winslash = "/", mustWork = FALSE))
}

# ------------------------------- (Optional) ----------------------------------
# If you need the bare K-number (e.g., "K00001"), you can create it later:
# ko_df$ko_id <- sub("^ko:", "", ko_df$entry)
# head(ko_df[, c("entry", "ko_id", "definition")])
