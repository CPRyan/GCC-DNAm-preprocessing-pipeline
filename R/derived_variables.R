derived_variables_dir <- function(config) {
  dir <- file.path(config$paths$output_data, "Derived_Variables")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dir
}

derived_file <- function(config, name, suffix = "", ext = "csv") {
  file.path(derived_variables_dir(config), paste0(study_prefix(config), name, suffix, ".", ext))
}

# The tables and plots of the run checks (dip test, replicates, probe QC pass rate, bead count,
# detection p-value, control-probe PCs, run checks) are saved in <output_dir>/data/FAST_qc_output
qc_output_dir <- function(config) {
  dir <- config$paths$output_qc
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dir
}

qc_output_file <- function(config, name, suffix = "", ext = "csv") {
  file.path(qc_output_dir(config), paste0(study_prefix(config), name, suffix, ".", ext))
}

# Row-binds tables whose columns can differ (a missing column is filled with NA)
bind_chunk_tables <- function(tables) {
  cols <- unique(unlist(lapply(tables, colnames)))
  do.call(rbind, lapply(tables, function(t) {
    for (m in setdiff(cols, colnames(t))) t[[m]] <- NA
    t[, cols, drop = FALSE]
  }))
}

# The sample QC tables of all chunks, one file each
export_qc_tables <- function(config, chunks, suffix = "") {
  decisions <- bind_chunk_tables(lapply(chunks, function(k) {
    d <- utils::read.csv(
      qc_filtering_decisions_file(config, k), stringsAsFactors = FALSE, check.names = FALSE,
      colClasses = c(sample_id = "character", failed_metrics_detected = "character",
                     failed_metrics_used_for_filtering = "character")
    )
    d$chunk <- k
    d
  }))
  pass_fail <- bind_chunk_tables(lapply(chunks, function(k) {
    d <- utils::read.csv(qc_pass_fail_file(config, k), stringsAsFactors = FALSE, check.names = FALSE,
                         colClasses = c(sample_id = "character"))
    d$chunk <- k
    d
  }))
  sample_and_chunk_first <- function(d) {
    d[, c("sample_id", "chunk", setdiff(colnames(d), c("sample_id", "chunk"))), drop = FALSE]
  }
  file_decisions <- derived_file(config, "sample_qc_filtering_decisions", suffix)
  file_pass_fail <- derived_file(config, "sample_qc_pass_fail", suffix)
  utils::write.csv(add_name_column(config, sample_and_chunk_first(decisions)), file_decisions, row.names = FALSE)
  utils::write.csv(add_name_column(config, sample_and_chunk_first(pass_fail)), file_pass_fail, row.names = FALSE)
  message("Sample QC tables of ", length(chunks), " chunk(s) (", nrow(decisions), " samples) -> ",
          basename(file_decisions), ", ", basename(file_pass_fail))
  invisible(c(file_decisions, file_pass_fail))
}

# The BMIQ beta and M value matrices of all chunks, one RDS file each (probes in rows, samples
# in columns; the columns are named by the IDATid). The chunks are filtered separately and can
# have different probes, so the file has the probes that all chunks share. With one chunk, the
# chunk file is copied. If the merged matrix would need more than max_gb of memory, it is not
# made (the files of the chunks stay in data/08_bmiq).
export_bmiq_matrices <- function(config, chunks, suffix = "", max_gb = 6) {
  kinds <- c(betas = "BMIQ_betas", Mvalues = "BMIQ_Mvalues")
  written <- character()
  for (kind in names(kinds)) {
    files <- vapply(chunks, function(k) study_file(config, kinds[[kind]], chunk = k, ext = "rds"), character(1))
    if (!all(file.exists(files))) {
      warning("BMIQ ", kind, ": ", sum(!file.exists(files)), " of ", length(files),
              " chunk file(s) missing; the matrix was not made", call. = FALSE)
      next
    }
    dest <- derived_file(config, kinds[[kind]], suffix, "rds")
    
    if (length(files) == 1) {
      file.copy(files, dest, overwrite = TRUE)
      message("BMIQ ", kind, ": copied the file of chunk ", chunks, " -> ", basename(dest))
      written <- c(written, dest)
      next
    }
    
    merged <- readRDS(files[1])
    n_probes <- nrow(merged)
    est_gb <- nrow(merged) * ncol(merged) * length(files) * 8 / 1e9
    if (est_gb > max_gb) {
      message("BMIQ ", kind, ": not merged, it would need about ", round(est_gb, 1), " GB of memory. ",
              "The files of the chunks are in the folder data/08_bmiq.")
      next
    }
    for (f in files[-1]) {
      m <- readRDS(f)
      if (anyDuplicated(c(colnames(merged), colnames(m)))) stop("Duplicate sample IDs across chunks", call. = FALSE)
      n_probes <- c(n_probes, nrow(m))
      shared <- intersect(rownames(merged), rownames(m))
      merged <- cbind(merged[shared, , drop = FALSE], m[shared, , drop = FALSE])
      rm(m)
      gc()
    }
    saveRDS(merged, dest)
    message("BMIQ ", kind, ": ", format(nrow(merged), big.mark = ","), " probes x ", ncol(merged), " samples",
            if (length(unique(n_probes)) > 1) paste0(" (shared by all chunks; the chunks have ",
                                                     paste(format(n_probes, big.mark = ","), collapse = ", "), " probes)"),
            " -> ", basename(dest))
    written <- c(written, dest)
    rm(merged)
    gc()
  }
  invisible(written)
}
# The control-probe PCA scores (written by step 03 for all samples), with the sample names, for the
# chunks that were run. The PCA is calculated before samples are removed, so removed samples are included.
export_control_pca_scores <- function(config, chunks, suffix = "") {
  src <- study_file(config, "control_probe_pca_scores_all_chunks", ext = "csv")
  if (!file.exists(src)) {
    warning("Control-probe PCA scores not found, so not copied to Derived_Variables: ", src, call. = FALSE)
    return(invisible(NULL))
  }
  scores <- utils::read.csv(src, stringsAsFactors = FALSE, check.names = FALSE,
                            colClasses = c(sample_id = "character"))
  manifest <- read_chunk_assignments(config)
  scores <- scores[scores$sample_id %in% manifest$sample_id[manifest$chunk %in% chunks], , drop = FALSE]
  file <- derived_file(config, "control_probe_pca_scores", suffix)
  utils::write.csv(add_name_column(config, scores), file, row.names = FALSE)
  message("Control-probe PCA scores (", nrow(scores), " samples, ", ncol(scores) - 1, " PCs) -> ", basename(file))
  invisible(file)
}

# The dip test of unimodality of the BMIQ betas (step 09 saves one file per chunk; see
# calculate_dip_test() in R/bmiq_downstream.R), all chunks in one table: the sample name, the
# IDATid, the p-value and non_unimodal (TRUE when the p-value is below the threshold).
# A second file has the summary of the table (the same numbers as in the report): metric, value.
export_dip_test <- function(config, chunks, suffix = "") {
  files <- vapply(chunks, function(k) study_file(config, "BMIQ_dip_test", chunk = k, ext = "csv"), character(1))
  found <- file.exists(files)
  if (!any(found)) {
    warning("Dip test files not found, so the table was not made", call. = FALSE)
    return(invisible(NULL))
  }
  if (!all(found)) {
    warning("Dip test: ", sum(!found), " of ", length(files), " chunk file(s) missing; merging the rest", call. = FALSE)
  }
  tbl <- do.call(rbind, lapply(files[found], utils::read.csv, stringsAsFactors = FALSE,
                               check.names = FALSE, colClasses = c(sample_id = "character")))
  summary <- dip_test_summary_table(tbl)   # needs p_threshold, which is not in the output table
  tbl <- tbl[, c("sample_id", "p_value", "non_unimodal"), drop = FALSE]
  file <- qc_output_file(config, "BMIQ_dip_test", suffix)
  summary_file <- qc_output_file(config, "BMIQ_dip_test_summary", suffix)
  utils::write.csv(add_name_column(config, tbl), file, row.names = FALSE)
  utils::write.csv(summary, summary_file, row.names = FALSE)
  message("Dip test of the BMIQ betas (", nrow(tbl), " samples, ", sum(tbl$non_unimodal, na.rm = TRUE),
          " non-unimodal) -> ", basename(file), ", ", basename(summary_file))
  invisible(c(file, summary_file))
}

# The correlations between replicates (step 09 saves one file per chunk; see
# calculate_replicate_correlations() in R/bmiq_downstream.R), all chunks in one table: one row per
# pair of replicates, with the replicate group, the name and IDATid of both samples and the Pearson
# correlation of their BMIQ betas. A second file has the summary (metric, value): the number of
# pairs and the mean, median and minimum correlation.
export_replicate_correlations <- function(config, chunks, suffix = "") {
  files <- vapply(chunks, function(k) study_file(config, "BMIQ_replicate_correlations", chunk = k, ext = "csv"),
                  character(1))
  found <- file.exists(files)
  if (!any(found)) {
    warning("Replicate correlation files not found, so the table was not made", call. = FALSE)
    return(invisible(NULL))
  }
  if (!all(found)) {
    warning("Replicate correlations: ", sum(!found), " of ", length(files),
            " chunk file(s) missing; merging the rest", call. = FALSE)
  }
  tbl <- do.call(rbind, lapply(files[found], utils::read.csv, stringsAsFactors = FALSE, check.names = FALSE,
                               colClasses = c(replicate_group = "character", sample_1 = "character",
                                              sample_2 = "character", correlation = "numeric")))
  if (!nrow(tbl)) {   # a study without replicates: no table (the run check says so)
    message("Replicate correlations: no pair of replicates in the sample sheet, so no table was made")
    return(invisible(NULL))
  }

  # the sample name (Sample_Name) and the IDATid of both samples, like the other tables
  id_col   <- config$sample_sheet$sample_id_col %||% "IDATid"
  name_col <- name_column(config)
  lookup   <- sample_name_lookup(config)
  use_name <- !is.null(lookup) && !identical(name_col, id_col)
  out <- data.frame(replicate_group = tbl$replicate_group, stringsAsFactors = FALSE)
  for (i in 1:2) {
    ids <- tbl[[paste0("sample_", i)]]
    if (use_name) out[[paste0(name_col, "_", i)]] <- unname(lookup[ids])
    out[[paste0(id_col, "_", i)]] <- ids
  }
  out$correlation <- tbl$correlation
  # TRUE when the correlation is above the threshold (FAST_QC: replicate_correlation_threshold, default 0.9)
  out$above_threshold <- !is.na(tbl$correlation) & tbl$correlation > replicate_settings(config)$threshold

  file <- qc_output_file(config, "BMIQ_replicate_correlations", suffix)
  summary_file <- qc_output_file(config, "BMIQ_replicate_correlation_summary", suffix)
  utils::write.csv(out, file, row.names = FALSE)
  utils::write.csv(replicate_correlation_summary(tbl), summary_file, row.names = FALSE)
  message("Replicate correlations of the BMIQ betas (", nrow(out), " pair(s) in ",
          length(unique(out$replicate_group)), " replicate group(s); ", sum(!out$above_threshold),
          " at or below the threshold) -> ", basename(file), ", ", basename(summary_file))
  invisible(c(file, summary_file))
}

# The run checks (compute_run_checks() in R/report.R): one row per check with the rule, the result, the
# status (PASSED, FAILED or NOT RUN), the reason if it failed and the report section that shows it.
# The run status (PASSED or FAILED) goes to the log; a failed check also gives a warning.
# The run is not stopped: the outputs are all written, the report and the log say what to look at.
export_run_checks <- function(config, nums, suffix = "") {
  rc <- nums$run_checks
  if (is.null(rc)) return(invisible(NULL))
  ck <- rc$checks
  colnames(ck)[colnames(ck) == "section"] <- "report_section"
  file <- qc_output_file(config, "run_checks", suffix)
  utils::write.csv(ck, file, row.names = FALSE)
  message("Run status: ", rc$status, " (", sum(ck$status == "PASSED"), " passed, ", sum(ck$status == "FAILED"),
          " failed, ", sum(ck$status == "NOT RUN"), " not run) -> ", basename(file))
  failed <- ck[ck$status == "FAILED", , drop = FALSE]
  for (i in seq_len(nrow(failed))) {
    warning("RUN CHECK FAILED - ", failed$check[i], ": ", failed$reason[i],
            " (see the report page '", failed$report_section[i], "')", call. = FALSE)
  }
  invisible(file)
}
