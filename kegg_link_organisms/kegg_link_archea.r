#' =============================================================================
#' Title: Build a KEGG KO Dataset for All Archaea
#'
#' Objective
#' ---------
#' For every **Archaea** organism listed in `kegg_archaea.tsv` (or `.csv`),
#' query the KEGG REST API endpoint `https://rest.kegg.jp/link/ko/{org_code}`
#' and assemble a consolidated dataset of **KO links**.
#'
#' Inputs
#' ------
#' 1) `kegg_archaea.tsv` **or** `kegg_archaea.csv` in the working directory,
#'    with the original KEGG columns:
#'       - `T_number`, `org_code`, `name`, `taxonomy`
#'    (Optionally: if these files are absent but an in-memory `kegg_df` exists,
#'    the script will derive Archaea rows from it.)
#'
#' Outputs
#' -------
#' - `all_ko_archaea.tsv` (primary; UTF-8, tab-delimited)
#' - `all_ko_archaea.csv` (secondary; UTF-8)
#'
#' Final Schema
#' ------------
#' - `org_code`  : KEGG organism code (e.g., "ape")
#' - `gene`      : KEGG gene identifier with organism prefix (e.g., "ape:APE_0001")
#' - `ko`        : KEGG Orthology identifier **without** the "ko:" prefix (e.g., "K00001")
#'
#' Methods (Summary)
#' -----------------
#' 1) Load the Archaea organism list (TSV/CSV, or derive from `kegg_df`).
#' 2) For each `org_code`, call `https://rest.kegg.jp/link/ko/{org_code}`.
#' 3) Parse the two-column response (`<org:gene>`, `ko:<KXXXXX>`),
#'    remove the "ko:" prefix, and keep only `org_code|gene|ko`.
#' 4) Bind results across all organisms into a single data frame.
#' 5) Save as TSV (primary) and CSV (secondary).
#'
#' Implementation Notes
#' --------------------
#' - A simple retry wrapper (`read_kegg_link`) provides up to 3 attempts per call.
#' - A small delay (`Sys.sleep(0.5)`) is used to be polite with KEGG servers.
#' - All files are written with UTF-8 encoding; no row names are written.
#'
#' Reproducibility
#' ---------------
#' - The script does not modify input column names or add extra metadata columns
#'   to the organism list; outputs have a compact, analysis-ready schema.
#' - Network results depend on KEGG service availability and content at run-time.
#'
#' Minimal Usage
#' -------------
#' # Ensure `kegg_archaea.tsv` exists in the working directory, then:
#' source("build_all_ko_archaea.R")
#'
#' =============================================================================

# ------------------------------- Setup ----------------------------------------
options(timeout = 180)

# -- Helper: robust TSV reader for KEGG link endpoint --
# Returns a data.frame with two columns (V1, V2) on success; empty on failure.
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
    if (!inherits(res, "try-error")) {
      return(res)
    }
    Sys.sleep(sleep_between)
    attempt <- attempt + 1
  }
  # If all attempts fail, return an explicit empty data frame
  data.frame(V1 = character(0), V2 = character(0), stringsAsFactors = FALSE)
}

# --------------------------- Load Archaea list --------------------------------
# Expect previously generated files with ONLY original KEGG columns:
#   T_number | org_code | name | taxonomy
archaea_file_candidates <- c("kegg_archaea.tsv", "kegg_archaea.csv")

if (file.exists(archaea_file_candidates[1])) {
  kegg_archaea <- read.delim(
    archaea_file_candidates[1],
    header = TRUE,
    sep = "\t",
    quote = "",
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
} else if (file.exists(archaea_file_candidates[2])) {
  kegg_archaea <- read.csv(
    archaea_file_candidates[2],
    header = TRUE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
} else if (exists("kegg_df")) {
  # Fallback: derive Archaea rows from in-memory kegg_df
  kegg_archaea <- kegg_df[grepl("Archaea", kegg_df$taxonomy, perl = TRUE),
                          c("T_number", "org_code", "name", "taxonomy"), drop = FALSE]
} else {
  stop("Archaea list not found. Provide 'kegg_archaea.tsv' or '.csv', or an in-memory 'kegg_df'.")
}

stopifnot("org_code" %in% names(kegg_archaea))
org_codes <- unique(kegg_archaea$org_code)
message(sprintf("Found %d Archaea org_code(s).", length(org_codes)))

# ------------------------- Iterate & fetch KO links ---------------------------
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
    # Remove "ko:" prefix
    df$ko <- sub("^ko:", "", df$ko_entry)

    # Keep compact schema
    all_list[[i]] <- df[, c("org_code", "gene", "ko")]
  } else {
    # Store an explicit empty chunk for this org_code (no/failed links)
    all_list[[i]] <- data.frame(
      org_code = character(0),
      gene     = character(0),
      ko       = character(0),
      stringsAsFactors = FALSE
    )
  }

  # Gentle rate limiting for KEGG API
  Sys.sleep(0.5)
}

# --------------------------- Bind all & save ----------------------------------
all_ko_archaea <- do.call(rbind, all_list)
message(sprintf("Total rows collected: %d", nrow(all_ko_archaea)))

# Primary: TSV
write.table(
  all_ko_archaea,
  file = "all_ko_archaea.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Secondary: CSV
write.csv(
  all_ko_archaea,
  file = "all_ko_archaea.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# Optional quick peek
utils::head(all_ko_archaea)
