read_illumina_sample_sheet <- function(sample_sheet) {
  lines <- readLines(sample_sheet, warn = FALSE)
  data_line <- grep("^\\[Data\\]", trimws(lines))
  
  if (length(data_line)) {
    csv_text <- paste(lines[(data_line[[1]] + 1):length(lines)], collapse = "\n")
    sample_sheet_data <- utils::read.csv(
      text = csv_text,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = "character",
      na.strings = c("", "NA")
    )
  } else {
    sample_sheet_data <- utils::read.csv(
      sample_sheet,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = "character",
      na.strings = c("", "NA")
    )
  }
  
  sample_sheet_data <- sample_sheet_data[rowSums(!is.na(sample_sheet_data)) > 0, , drop = FALSE]
  rownames(sample_sheet_data) <- NULL
  sample_sheet_data
}

list_idat_basenames <- function(idat_dir, recursive = TRUE) {
  red_files <- list.files(idat_dir, pattern = "_Red[.]idat$", full.names = TRUE, recursive = recursive)
  green_files <- list.files(idat_dir, pattern = "_Grn[.]idat$", full.names = TRUE, recursive = recursive)
  red_base <- sub("_Red[.]idat$", "", red_files)
  green_base <- sub("_Grn[.]idat$", "", green_files)
  paired <- intersect(red_base, green_base)
  stats::setNames(paired, basename(paired))
}

add_idat_basenames <- function(sample_sheet_data,
                               idat_dir,
                               basename_col = NULL,
                               sentrix_id_col = "Sentrix_ID",
                               sentrix_position_col = "Sentrix_Position",
                               recursive = TRUE) {
  idat_map <- list_idat_basenames(idat_dir, recursive = recursive)
  if (!length(idat_map)) {
    stop("No paired Red/Grn IDAT files were found in: ", idat_dir, call. = FALSE)
  }
  
  if (!is.null(basename_col) && nzchar(basename_col)) {
    if (!basename_col %in% colnames(sample_sheet_data)) {
      stop("Sample sheet is missing basename column: ", basename_col, call. = FALSE)
    }
    basename_key <- as.character(sample_sheet_data[[basename_col]])
  } else {
    required_cols <- c(sentrix_id_col, sentrix_position_col)
    missing_cols <- setdiff(required_cols, colnames(sample_sheet_data))
    if (length(missing_cols)) {
      stop("Sample sheet is missing required column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    basename_key <- paste0(sample_sheet_data[[sentrix_id_col]], "_", sample_sheet_data[[sentrix_position_col]])
  }
  
  basename_key <- sub("_Red[.]idat$", "", basename_key)
  basename_key <- sub("_Grn[.]idat$", "", basename_key)
  basename_key <- basename(basename_key)
  sample_sheet_data$Basename <- unname(idat_map[basename_key])
  sample_sheet_data
}

validate_idat_pairs <- function(sample_sheet_data) {
  if (!"Basename" %in% colnames(sample_sheet_data)) {
    stop("Sample sheet data must contain a Basename column.", call. = FALSE)
  }
  
  sample_sheet_data$Red_IDAT <- paste0(sample_sheet_data$Basename, "_Red.idat")
  sample_sheet_data$Green_IDAT <- paste0(sample_sheet_data$Basename, "_Grn.idat")
  sample_sheet_data$red_idat_exists <- file.exists(sample_sheet_data$Red_IDAT)
  sample_sheet_data$green_idat_exists <- file.exists(sample_sheet_data$Green_IDAT)
  sample_sheet_data$idat_pair_exists <- sample_sheet_data$red_idat_exists & sample_sheet_data$green_idat_exists
  sample_sheet_data
}

load_and_validate_manifest <- function(config) {
  sample_sheet_file <- config_path(config, config$paths$sample_sheet)
  idat_dir <- config_path(config, config$paths$idat_dir)
  ss <- config$sample_sheet
  
  manifest <- read_illumina_sample_sheet(sample_sheet_file)
  manifest <- add_idat_basenames(
    manifest,
    idat_dir = idat_dir,
    basename_col = ss$basename_col,
    sentrix_id_col = ss$sentrix_id_col %||% "Sentrix_ID",
    sentrix_position_col = ss$sentrix_position_col %||% "Sentrix_Position",
    recursive = isTRUE(ss$recursive_idat_search)
  )
  manifest <- validate_idat_pairs(manifest)
  
  if (!ss$sample_id_col %in% colnames(manifest)) {
    stop("Sample sheet is missing sample ID column: ", ss$sample_id_col, call. = FALSE)
  }
  
  # the name column is required: it is shown next to the IDATid in the logs and the report
  name_col <- name_column(config)
  if (!name_col %in% colnames(manifest)) {
    stop("Sample sheet is missing the sample name column: ", name_col, ". It holds a name or ID of ",
         "each sample and is shown next to the IDATid in the logs and the report. Add it ",
         "(as the first column), or set sample_sheet: name_col in the config.", call. = FALSE)
  }
  blank <- is.na(manifest[[name_col]]) | !nzchar(trimws(as.character(manifest[[name_col]])))
  if (any(blank)) {
    warning(sum(blank), " sample(s) have an empty ", name_col, ", for example ",
            paste(utils::head(as.character(manifest[[ss$sample_id_col]])[blank], 3), collapse = ", "),
            ". Every sample should have one.", call. = FALSE)
  }
  
  check_replicate_groups(manifest, config)

  manifest$sample_id <- make.unique(as.character(manifest[[ss$sample_id_col]]))
  manifest
}

# ---- Replicates ---------------------------------------------------------------------------
# The correlation between replicates (the same sample measured more than once) is a check of FAST QC: whenever
# `FAST_QC: enabled` is true, step 09 correlates the BMIQ betas of every pair of replicates. The sample sheet decides
# if there are any: samples that are replicates of each other have the same value in the column `Replicate_Group`
# (or in the columns listed in `FAST_QC: replicates: group_cols`, all of which must match). A sample that is not
# replicated has an empty value. A sample sheet without replicates (no such column, or no value shared by two or more
# samples) fails the replicate check: the run goes to the end and is marked FAILED, the replicates are missing.
# `FAST_QC: replicate_correlation_threshold` (default 0.9): a pair of replicates with a Pearson correlation
# above it passes (blue in the plot); the others are flagged (dark red). Nothing is removed because of it.
# An older config can have the block `replicates:` at the top level of the config (with `group_cols` and
# `correlation_threshold`): it is still read when the `FAST_QC` block does not have them. Its `enabled` is not used.
replicate_settings <- function(config) {
  x    <- fast_qc_block(config)
  opts <- (if (is.list(x)) x[["replicates"]]) %||% config$replicates %||% list()
  if (!is.list(opts)) opts <- list()
  enabled   <- fast_qc_enabled(config)   # the replicates are checked whenever FAST QC is on
  threshold <- suppressWarnings(as.numeric(fast_qc_value(config, "replicate_correlation_threshold", opts$correlation_threshold, 0.9)))
  if (enabled && (length(threshold) != 1 || is.na(threshold) || threshold <= 0 || threshold >= 1)) {
    stop("FAST_QC: replicate_correlation_threshold must be a number between 0 and 1", call. = FALSE)
  }
  list(
    enabled    = enabled,
    group_cols = as.character(unlist(opts$group_cols %||% "Replicate_Group")),
    threshold  = threshold
  )
}

# Does the sample sheet have the replicate column(s)?
has_replicate_columns <- function(manifest, group_cols) all(group_cols %in% colnames(manifest))

# One label per sample: the value(s) of the replicate column(s), pasted together. NA for a sample
# with an empty value in any of these columns (a sample that has no replicates).
replicate_group_key <- function(manifest, group_cols) {
  missing_cols <- setdiff(group_cols, colnames(manifest))
  if (length(missing_cols)) {
    stop("Replicate column(s) missing from the sample sheet: ", paste(missing_cols, collapse = ", "),
         ". Add the column(s) and mark the replicates in them.", call. = FALSE)
  }
  values <- lapply(group_cols, function(col) trimws(as.character(manifest[[col]])))
  blank  <- Reduce(`|`, lapply(values, function(v) is.na(v) | !nzchar(v)))
  key    <- do.call(paste, c(values, sep = "||"))
  key[blank] <- NA_character_
  key
}

# Checks the replicate columns (only when FAST QC is on) and reports the groups
check_replicate_groups <- function(manifest, config) {
  rs <- replicate_settings(config)
  if (!rs$enabled) return(invisible(NULL))

  cols <- paste(rs$group_cols, collapse = " + ")
  if (!has_replicate_columns(manifest, rs$group_cols)) {
    warning("The sample sheet has no replicate column ", cols, ", so the study has no replicates: the replicate check of ",
            "FAST QC will fail (the run still goes to the end and is marked FAILED). To check replicates, add the ",
            "column and mark the replicates in it.", call. = FALSE)
    return(invisible(NULL))
  }
  key   <- replicate_group_key(manifest, rs$group_cols)
  sizes <- table(key)
  if (!any(sizes > 1)) {
    warning("No replicate group in the sample sheet column(s) ", cols, " has more than one sample, so the study has ",
            "no replicates: the replicate check of FAST QC will fail (the run still goes to the end and is marked FAILED).",
            call. = FALSE)
    return(invisible(NULL))
  }
  message("Replicates (", cols, "): ", sum(sizes > 1), " group(s) with more than one sample (",
          sum(sizes[sizes > 1]), " samples), ", sum(sizes == 1), " group(s) with a single sample, ",
          sum(is.na(key)), " sample(s) without a replicate group")
  invisible(NULL)
}
