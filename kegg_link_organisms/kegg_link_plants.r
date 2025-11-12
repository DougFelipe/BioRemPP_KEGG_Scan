#' =============================================================================
#' Title: KEGG Plants — Programmatic Retrieval of KO Links (Documented R Script)
#'
#' Purpose
#' -------
#' Build a tidy **KEGG Orthology (KO)** dataset for **all plant organisms**
#' available in a KEGG-derived organism table. For each KEGG `org_code`, the
#' script queries the KEGG REST endpoint `/link/ko/{org_code}` and assembles a
#' compact schema suitable for downstream analyses (e.g., KO richness).
#'
#' Inputs
#' ------
#' One of the following must be present in the working directory (preferred in order):
#'   - `kegg_plants.tsv`  (tab-delimited; UTF-8; columns: T_number | org_code | name | taxonomy)
#'   - `kegg_plants.csv`  (comma-delimited; UTF-8; same columns)
#' Fallback:
#'   - An in-memory `kegg_df` object (data.frame) with the same columns; plants
#'     are selected via `grepl("Plants", taxonomy)`.
#'
#' External Service
#' ----------------
#' - KEGG REST API:
#'   `https://rest.kegg.jp/link/ko/{org_code}`
#'   Returns two columns per line: `<org:gene>\tko:<KXXXXX>`
#'
#' Outputs
#' -------
#' - `all_ko_plants.tsv` (primary; tab-delimited, UTF-8; no row names)
#' - `all_ko_plants.csv` (secondary; UTF-8; no row names)
#'   Schema in both files:
#'     * `org_code` — KEGG organism code (e.g., "ath")
#'     * `gene`     — full gene identifier (e.g., "ath:AT1G01010")
#'     * `ko`       — KO identifier **without** the "ko:" prefix (e.g., "K00844")
#'
#' Methods (Summary)
#' -----------------
#' 1) Load a KEGG plant organism list (TSV/CSV or `kegg_df` fallback).
#' 2) Extract the unique `org_code`s.
#' 3) For each `org_code`, call KEGG `/link/ko/{org_code}` with a robust reader
#'    (retries, minimal backoff).
#' 4) If successful, parse the two-column response and produce the compact schema.
#' 5) Bind per-organism results into a single data.frame and write to disk (TSV/CSV).
#'
#' Design & Reproducibility Notes
#' ------------------------------
#' - `options(timeout = 180)` is set to avoid premature network timeouts.
#' - `read_kegg_link()` includes up to 3 attempts per query with short sleeps.
#' - A gentle `Sys.sleep(0.5)` is inserted between calls to respect KEGG servers.
#' - UTF-8 encoding is used uniformly for portable downstream consumption.
#' - No deduplication beyond the KEGG response is performed.
#'
#' Minimal Usage
#' -------------
#' - Place `kegg_plants.tsv` in the working directory and run:
#'     source("build_all_ko_plants.R")
#' =============================================================================

## ------------------------- Global Network Options ---------------------------
options(timeout = 180)

## -------------------------- Robust KEGG Link Reader -------------------------
#' Read KEGG link TSV with retries and minimal backoff.
#'
#' @param url character; KEGG REST URL (e.g., "https://rest.kegg.jp/link/ko/ath")
#' @param max_attempts integer; number of attempts before giving up
#' @param sleep_between numeric; seconds to sleep between attempts
#' @return data.frame with two columns (V1, V2) or empty data.frame on failure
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
    if (!inherits(res, "try-error")) return(res)  # success
    Sys.sleep(sleep_between)                       # backoff before retry
    attempt <- attempt + 1
  }
  # return empty if all attempts fail
  data.frame(V1 = character(0), V2 = character(0), stringsAsFactors = FALSE)
}

## ------------------------------- Input Loader -------------------------------
# Expect: T_number | org_code | name | taxonomy
plant_files <- c("kegg_plants.tsv", "kegg_plants.csv")

if (file.exists(plant_files[1])) {
  kegg_plants <- read.delim(
    plant_files[1],
    header = TRUE,
    sep = "\t",
    quote = "",
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
} else if (file.exists(plant_files[2])) {
  kegg_plants <- read.csv(
    plant_files[2],
    header = TRUE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
} else if (exists("kegg_df")) {
  # Fallback: derive from in-memory kegg_df if available
  kegg_plants <- kegg_df[grepl("Plants", kegg_df$taxonomy, perl = TRUE),
                         c("T_number", "org_code", "name", "taxonomy"), drop = FALSE]
} else {
  stop("Plant list not found. Provide 'kegg_plants.tsv' (or '.csv') or an in-memory 'kegg_df'.")
}

# Minimal schema validation (fail fast with a clear message)
stopifnot("org_code" %in% names(kegg_plants))

org_codes <- unique(kegg_plants$org_code)
message(sprintf("Found %d Plant org_code(s).", length(org_codes)))

## -------------------------- KEGG Link Retrieval -----------------------------
base_link <- "https://rest.kegg.jp/link/ko/"
all_list  <- vector("list", length(org_codes))

for (i in seq_along(org_codes)) {
  org <- org_codes[i]
  url <- paste0(base_link, org)

  message(sprintf("[%d/%d] Fetching KO links for %s ...", i, length(org_codes), org))
  df <- read_kegg_link(url, max_attempts = 3, sleep_between = 1)

  if (nrow(df) > 0) {
    # KEGG returns two columns: <org:gene> \t ko:<KXXXXX>
    names(df) <- c("gene", "ko_entry")
    df$org_code <- org
    df$ko <- sub("^ko:", "", df$ko_entry)      # strip "ko:" prefix
    # Keep compact schema: org_code | gene | ko
    all_list[[i]] <- df[, c("org_code", "gene", "ko")]
  } else {
    # Store an empty chunk for consistency (no hard stop)
    all_list[[i]] <- data.frame(org_code = character(0),
                                gene     = character(0),
                                ko       = character(0),
                                stringsAsFactors = FALSE)
  }

  # Gentle rate limiting: be polite with KEGG servers
  Sys.sleep(0.5)
}

## ---------------------------- Bind & Persist -------------------------------
all_ko_plants <- do.call(rbind, all_list)
message(sprintf("Total rows collected: %d", nrow(all_ko_plants)))

# Primary export (TSV; UTF-8; no row names)
write.table(
  all_ko_plants,
  file = "all_ko_plants.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Secondary export (CSV; UTF-8; no row names)
write.csv(
  all_ko_plants,
  file = "all_ko_plants.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

## ------------------------------ Quick Peek ----------------------------------
# Optional: preview the first rows in the console (safe for large tables)
utils::head(all_ko_plants)
