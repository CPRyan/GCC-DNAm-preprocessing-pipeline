# ==============================================================================
# RUN CHECKS ON THE SAMPLE QC METRICS AND THE PROBE FILTERING (step 09)
# ==============================================================================
# Three checks that use numbers which the earlier steps already saved. The rules and their
# thresholds are set in the config (FAST_QC: ...), the defaults are in brackets:
#
#   1. Probe QC pass rate. Of the probes that are left after the exclusion of the SNP, the
#      cross-reactive/polymorphic and the sex-chromosome (XY) probes, the percentage that also
#      pass the bead count and the detection p-value filters (the probe filtering table of
#      step 07, one table per chunk). The pass rate of all chunks together (the probes that
#      are kept in every chunk, the probes of the merged data) must be at least
#      probe_pass_rate_min_percent (80). The pass rate of each chunk is shown for information.
#   2. Bead count. The mean bead count of a sample (sample QC metrics of step 03) is at least
#      bead_count_min (3) in at least bead_count_min_percent (95) % of the samples.
#   3. Detection p-value. The average detection p-value of a sample (sample QC metrics of
#      step 03) is below detection_p_max (0.05) in at least detection_p_min_percent (95) % of
#      the samples.
#
# Also here, for information only (it does not decide if the run passes or fails):
#   4. Control-probe PCs. The number of principal components of the control probes (the PCA of
#      step 03) that are needed to explain at least control_pca_variance_percent (80) % of the
#      variance, with the scores, the variance explained and a summary.
#
# The sample checks (2 and 3) cover every sample of the run, including the samples that the
# sample QC removed. Every check gives a table in FAST_qc_output (one row per sample, or one
# row per chunk for the probes) and a summary table, a plot (also in FAST_qc_output, and in the report),
# and, for the checks 1 to 3, a line in the run checks on page 1 of the report (compute_run_checks()
# in R/report.R).

# The thresholds of the checks, from the `FAST_QC:` block of the config (with the defaults; an older
# config can still have them in `run_checks:`)
qc_check_settings <- function(config) {
  o <- config$run_checks %||% list()
  get <- function(key, default, min, max) {
    x <- suppressWarnings(as.numeric(fast_qc_value(config, key, o[[key]], default)))
    if (length(x) != 1 || is.na(x) || x < min || x > max) {
      stop("FAST_QC: ", key, " must be a number from ", min, " to ", max, call. = FALSE)
    }
    x
  }
  list(
    bead_min          = get("bead_count_min", 3, 0, 1e6),
    bead_min_percent  = get("bead_count_min_percent", 95, 0, 100),
    det_max           = get("detection_p_max", 0.05, 0, 1),
    det_min_percent   = get("detection_p_min_percent", 95, 0, 100),
    probe_min_percent = get("probe_pass_rate_min_percent", 80, 0, 100),
    pca_percent       = get("control_pca_variance_percent", 80, 0, 100)
  )
}

# ---------- the sample checks (bead count, detection p-value) -----------------------------------

# One row per sample of the chunks: sample_id, chunk, the value of the QC metric `column`, and
# `removed` (TRUE if the sample QC removed the sample; NA if the decisions file is not there)
sample_qc_values <- function(config, chunks, column) {
  tabs <- lapply(chunks, function(k) {
    file <- qc_metrics_file(config, k)
    m <- utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE,
                         colClasses = c(sample_id = "character"))
    if (!column %in% colnames(m)) stop("the column '", column, "' is not in ", basename(file), call. = FALSE)
    removed <- rep(NA, nrow(m))
    dec_file <- qc_filtering_decisions_file(config, k)
    if (file.exists(dec_file)) {
      d <- utils::read.csv(dec_file, stringsAsFactors = FALSE, check.names = FALSE,
                           colClasses = c(sample_id = "character"))
      removed <- d$removed_from_pipeline[match(m$sample_id, d$sample_id)]
    }
    data.frame(sample_id = m$sample_id, chunk = k, value = suppressWarnings(as.numeric(m[[column]])),
               removed = as.logical(removed), stringsAsFactors = FALSE)
  })
  do.call(rbind, tabs)
}

# The check on one QC metric: the percentage of the samples that meet the rule (value >= threshold if
# at_least is TRUE, value < threshold otherwise) must be at least min_percent. Samples without a value
# are not counted. Returns the per-sample table and the numbers.
sample_metric_check <- function(config, chunks, column, threshold, at_least, min_percent) {
  tbl   <- sample_qc_values(config, chunks, column)
  meets <- if (at_least) tbl$value >= threshold else tbl$value < threshold
  tbl$meets_threshold <- meets
  n_tested <- sum(!is.na(meets))
  if (n_tested == 0) stop("no sample has a value for ", column, call. = FALSE)
  n_ok    <- sum(meets, na.rm = TRUE)
  percent <- 100 * n_ok / n_tested
  list(per_sample = tbl, threshold = threshold, at_least = at_least, min_percent = min_percent,
       n_samples = nrow(tbl), n_tested = n_tested, n_ok = n_ok, percent = percent,
       passed = percent >= min_percent - 1e-9)
}

# Check 2: mean bead count of the sample (average over all probes) >= bead_count_min
bead_count_check <- function(config, chunks) {
  s   <- qc_check_settings(config)
  chk <- sample_metric_check(config, chunks, "mean_beadcount", s$bead_min, TRUE, s$bead_min_percent)
  chk$value_name  <- "mean_beadcount"
  chk$label_meets <- paste0("mean bead count >= ", format(s$bead_min))
  chk$label_fails <- paste0("mean bead count < ", format(s$bead_min))
  chk
}

# Check 3: average detection p-value of the sample (over all probes) < detection_p_max
detection_p_check <- function(config, chunks) {
  s   <- qc_check_settings(config)
  chk <- sample_metric_check(config, chunks, "average_det_pval", s$det_max, FALSE, s$det_min_percent)
  chk$value_name  <- "average_det_pval"
  chk$label_meets <- paste0("average detection p < ", format(s$det_max))
  chk$label_fails <- paste0("average detection p >= ", format(s$det_max))
  chk
}

# ---------- the probe check ---------------------------------------------------------------------

# Check 1: from the probe filtering table of every chunk (filters in the order of step 07: no genomic
# position, SNP, cross-reactive/polymorphic, XY, bead count, detection p-value).
#   probes_at_start         = the probes in the data
#   probes_after_exclusions = the probes left after the last of the SNP, cross-reactive and XY filters
#   probes_kept             = the probes left at the end
#   pass_rate_percent       = probes_kept / probes_after_exclusions (the check)
# The bead count and detection p-value filters are judged chunk by chunk, so the chunks can keep different
# probes. The check uses all chunks together: probes_kept is then the number of probes that are kept in
# EVERY chunk (the probes of the merged data; a probe removed in at least one chunk is not kept), taken
# from the tables of the removed probes of step 07. The rows of the single chunks are for information.
probe_pass_rate_check <- function(config, chunks) {
  s <- qc_check_settings(config)
  tabs <- lapply(chunks, function(k) {
    file <- study_file(config, "probe_filter_attrition", chunk = k, ext = "csv")
    if (!file.exists(file)) return(NULL)
    utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  })
  names(tabs) <- as.character(chunks)
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  if (!length(tabs)) stop("no probe filtering tables found", call. = FALSE)

  # the filters that run before the bead count and detection p-value filters (the last one is the last
  # of the SNP, cross-reactive and XY filters)
  last_exclusion <- function(t) {
    excl <- grepl("SNP|cross-reactive|XY", t$filter)
    if (any(excl)) max(which(excl)) else 1L
  }
  make_row <- function(label, start, after, kept) {
    data.frame(chunk = label, probes_at_start = start, probes_after_exclusions = after, probes_kept = kept,
               pass_rate_percent = if (after > 0) 100 * kept / after else NA_real_,
               stringsAsFactors = FALSE)
  }
  per_chunk <- do.call(rbind, lapply(names(tabs), function(k) {
    t <- tabs[[k]]
    make_row(k, t$probes_remaining[1], t$probes_remaining[last_exclusion(t)], t$probes_remaining[nrow(t)])
  }))

  # all chunks together
  if (nrow(per_chunk) == 1) {
    total <- per_chunk
    total$chunk <- "all"
  } else {
    first <- tabs[[1]]
    start <- first$probes_remaining[1]
    early <- first$filter[seq_len(last_exclusion(first))[-1]]
    removed <- lapply(names(tabs), function(k) {
      f <- study_file(config, "probe_filter_removed", chunk = k, ext = "csv")
      if (!file.exists(f)) {
        stop("the table of the removed probes of chunk ", k, " was not found (", basename(f), ")", call. = FALSE)
      }
      utils::read.csv(f, stringsAsFactors = FALSE, colClasses = "character")
    })
    ids_early <- unique(unlist(lapply(removed, function(r) r$probe[r$filter %in% early])))
    ids_all   <- unique(unlist(lapply(removed, function(r) r$probe)))
    total <- make_row("all", start, start - length(ids_early), start - length(ids_all))
  }
  if (is.na(total$pass_rate_percent)) stop("no pass rate could be calculated", call. = FALSE)
  limit <- s$probe_min_percent - 1e-9
  per_chunk$meets_threshold <- !is.na(per_chunk$pass_rate_percent) & per_chunk$pass_rate_percent >= limit
  total$meets_threshold     <- total$pass_rate_percent >= limit
  list(per_chunk = per_chunk, total = total, min_percent = s$probe_min_percent, n_chunks = nrow(per_chunk),
       pass_rate = total$pass_rate_percent, passed = total$meets_threshold)
}

# ---------- control-probe PCs (information only) ------------------------------------------------

# Step 03 calculated the control-probe PCA on all samples, before any sample was removed. Returns the
# number of PCs that are needed to explain at least control_pca_variance_percent (80) % of the
# variance, the variance of every PC, and the scores of these PCs for the samples of the chunks.
control_pca_info <- function(config, chunks) {
  s <- qc_check_settings(config)
  var_file <- study_file(config, "control_probe_pca_variance_all_chunks", ext = "csv")
  if (!file.exists(var_file)) {
    stop("the control-probe PCA of step 03 was not found (", basename(var_file), ")", call. = FALSE)
  }
  v   <- utils::read.csv(var_file, stringsAsFactors = FALSE, check.names = FALSE)
  pct <- 100 * v$variance_explained
  cum <- 100 * v$cumulative_variance_explained
  n_pcs <- which(cum >= s$pca_percent - 1e-9)[1]
  if (is.na(n_pcs)) stop("the PCs explain only ", sprintf("%.1f", max(cum)), "% of the variance", call. = FALSE)
  variance <- data.frame(pc = v$pc, variance_explained_percent = pct, cumulative_percent = cum,
                         in_variance_set = seq_along(pct) <= n_pcs, stringsAsFactors = FALSE)

  # the scores of these PCs: from the saved PCA object (it has all PCs); step 03 saves in the csv only
  # the PCs up to its own cutoff (qc_thresholds: control_pca_variance_threshold)
  scores   <- NULL
  n_probes <- NA_integer_
  rds <- study_file(config, "control_probe_pca_all_chunks", ext = "rds")
  if (file.exists(rds)) {
    pca <- readRDS(rds)
    if (!is.null(pca$x)) {
      x <- pca$x[, seq_len(min(n_pcs, ncol(pca$x))), drop = FALSE]
      scores <- data.frame(sample_id = rownames(x), x, check.names = FALSE, stringsAsFactors = FALSE)
      rownames(scores) <- NULL
      n_probes <- length(pca$center)
    }
  }
  if (is.null(scores)) {
    src <- study_file(config, "control_probe_pca_scores_all_chunks", ext = "csv")
    if (!file.exists(src)) stop("no control-probe PCA scores found", call. = FALSE)
    sc   <- utils::read.csv(src, stringsAsFactors = FALSE, check.names = FALSE, colClasses = c(sample_id = "character"))
    have <- intersect(paste0("PC", seq_len(n_pcs)), colnames(sc))
    if (length(have) < n_pcs) {
      warning("Control-probe PCs: step 03 saved only the first ", length(have), " PCs, so the scores table has these",
              call. = FALSE)
    }
    scores <- sc[, c("sample_id", have), drop = FALSE]
  }
  manifest <- read_chunk_assignments(config)
  scores <- scores[scores$sample_id %in% manifest$sample_id[manifest$chunk %in% chunks], , drop = FALSE]

  summary <- data.frame(
    metric = c("n_samples", "n_control_probes_used", "n_pcs_total", "variance_threshold_percent",
               "n_pcs_for_threshold", "cumulative_variance_percent_at_cutoff"),
    value  = c(nrow(scores), n_probes, length(pct), s$pca_percent, n_pcs, round(cum[n_pcs], 2)),
    stringsAsFactors = FALSE
  )
  list(n_pcs = n_pcs, threshold_percent = s$pca_percent, n_pcs_total = length(pct),
       cumulative_at_cutoff = cum[n_pcs], n_samples = nrow(scores), n_probes = n_probes,
       variance = variance, scores = scores, summary = summary)
}

# ---------- FAST QC: the settings in the `FAST_QC:` block of the config -----------------------------------
# FAST QC is all or nothing: `FAST_QC: enabled: true` (the default) or `false`. It is the run checks of step 09 (probe
# QC pass rate, bead count, detection p-value, non-unimodality of the betas, replicates, and the control-probe PCs for
# information), their tables and plots in the FAST_qc_output folder, their pages in the report and the FAST QC RUN
# STATUS on page 1. The block also has the thresholds of the checks, and its own `plots:` (each plot can be switched
# off; `plots: false` switches all of them off). With `enabled: false` nothing of this is made, and the folder
# FAST_qc_output is not created. `FAST_QC: false` is the short way to write `enabled: false`.

# The block as a list (an older config can have it in bmiq_downstream: FAST_QC:)
fast_qc_block <- function(config) {
  x <- config$FAST_QC %||% (config$bmiq_downstream %||% list())$FAST_QC
  if (is.null(x)) list() else x
}

# FAST QC on or off
fast_qc_enabled <- function(config) {
  x <- fast_qc_block(config)
  if (is.list(x)) x <- x[["enabled"]] %||% TRUE
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("FAST_QC: enabled must be true or false", call. = FALSE)
  }
  x
}

# One setting of the block: its value in the block, else `old` (the place of the setting before the block
# existed), else the default
fast_qc_value <- function(config, key, old = NULL, default = NULL) {
  x <- fast_qc_block(config)
  v <- if (is.list(x)) x[[key]] else NULL
  v %||% old %||% default
}

# Is this plot of FAST QC switched on? (`plots: false` switches all off; a list switches single plots on or off)
fast_qc_plot_wanted <- function(config, key) {
  x   <- fast_qc_block(config)
  opt <- (if (is.list(x)) x[["plots"]]) %||% TRUE
  if (is.list(opt)) isTRUE(opt[[key]] %||% TRUE) else isTRUE(opt)
}

# The dip test and the replicate correlations of step 09 are part of FAST QC. The replicate correlations also
# need `replicates: enabled: true` (that setting also decides how the samples are put in chunks)
dip_test_enabled <- function(config) fast_qc_enabled(config)
replicates_enabled <- function(config) fast_qc_enabled(config) && isTRUE(replicate_settings(config)$enabled)

# The checks of the probe QC pass rate, bead count and detection p-value, and the control-probe PCs together (a check
# that cannot be calculated is NULL, with a warning; all are NULL when FAST QC is switched off)
qc_acceptance_checks <- function(config, chunks) {
  if (!fast_qc_enabled(config)) return(list(probes = NULL, bead = NULL, detection = NULL, pca = NULL))
  safe <- function(what, expr) {
    tryCatch(expr, error = function(e) {
      warning("The run check '", what, "' could not be calculated: ", conditionMessage(e), call. = FALSE)
      NULL
    })
  }
  list(probes    = safe("probe QC pass rate", probe_pass_rate_check(config, chunks)),
       bead      = safe("bead count", bead_count_check(config, chunks)),
       detection = safe("detection p-value", detection_p_check(config, chunks)),
       pca       = safe("control-probe PCs", control_pca_info(config, chunks)))
}

# ---------- the tables in FAST_qc_output -----------------------------------------------------

# <study>_<name>_per_sample.csv: the name and ID of the sample, its chunk, the value, the threshold,
# whether the sample meets the rule, and whether the sample QC removed it
# <study>_<name>_summary.csv (metric, value): the numbers of the check
export_sample_check <- function(config, chk, name, suffix = "") {
  tbl <- chk$per_sample
  out <- data.frame(sample_id = tbl$sample_id, chunk = tbl$chunk, stringsAsFactors = FALSE)
  out[[chk$value_name]]     <- tbl$value
  out$threshold             <- chk$threshold
  out$meets_threshold       <- tbl$meets_threshold
  out$removed_by_sample_qc  <- tbl$removed
  out <- add_name_column(config, out)
  summary <- data.frame(
    metric = c("n_samples", "n_with_value", "threshold", "n_meeting_threshold",
               "percent_meeting_threshold", "required_percent"),
    value  = c(chk$n_samples, chk$n_tested, chk$threshold, chk$n_ok, round(chk$percent, 1), chk$min_percent),
    stringsAsFactors = FALSE
  )
  file_1 <- qc_output_file(config, paste0(name, "_per_sample"), suffix)
  file_2 <- qc_output_file(config, paste0(name, "_summary"), suffix)
  utils::write.csv(out, file_1, row.names = FALSE)
  utils::write.csv(summary, file_2, row.names = FALSE)
  message(name, ": ", chk$n_ok, " of ", chk$n_tested, " samples meet the rule (", sprintf("%.1f%%", chk$percent),
          ") -> ", basename(file_1), ", ", basename(file_2))
  c(file_1, file_2)
}

# <study>_probe_qc_pass_rate_per_chunk.csv: the row "all" (all chunks together, the one the check uses), then
# one row per chunk (for information); <study>_probe_qc_pass_rate_summary.csv: metric and value of "all"
export_probe_pass_rate <- function(config, chk, suffix = "") {
  pc  <- rbind(chk$total, chk$per_chunk)
  out <- data.frame(chunk = pc$chunk, probes_at_start = pc$probes_at_start,
                    probes_after_exclusions = pc$probes_after_exclusions, probes_kept = pc$probes_kept,
                    pass_rate_percent = round(pc$pass_rate_percent, 2),
                    meets_threshold = pc$meets_threshold, stringsAsFactors = FALSE)
  tot <- chk$total
  summary <- data.frame(
    metric = c("n_chunks", "probes_at_start", "probes_after_exclusions", "probes_kept_in_all_chunks",
               "pass_rate_percent", "required_percent"),
    value  = c(chk$n_chunks, tot$probes_at_start, tot$probes_after_exclusions, tot$probes_kept,
               round(tot$pass_rate_percent, 2), chk$min_percent),
    stringsAsFactors = FALSE
  )
  file_1 <- qc_output_file(config, "probe_qc_pass_rate_per_chunk", suffix)
  file_2 <- qc_output_file(config, "probe_qc_pass_rate_summary", suffix)
  utils::write.csv(out, file_1, row.names = FALSE)
  utils::write.csv(summary, file_2, row.names = FALSE)
  message("Probe QC pass rate (all chunks): ", sprintf("%.1f%%", tot$pass_rate_percent), " (",
          format(tot$probes_kept, big.mark = ","), " of ", format(tot$probes_after_exclusions, big.mark = ","),
          " probes) -> ", basename(file_1), ", ", basename(file_2))
  c(file_1, file_2)
}

# <study>_control_probes_pca_scores.csv: the name and ID of the sample and its scores on the PCs that
# explain at least control_pca_variance_percent of the variance;
# <study>_control_probes_pca_summary.csv (metric, value): the number of PCs and a few more numbers;
# <study>_control_probes_pca_variance_explained.csv: every PC with its variance explained (%), the
# cumulative variance (%), and whether it is one of the PCs that are needed to reach the threshold
export_control_pca <- function(config, info, suffix = "") {
  scores   <- add_name_column(config, info$scores)
  variance <- info$variance
  variance$variance_explained_percent <- round(variance$variance_explained_percent, 6)
  variance$cumulative_percent         <- round(variance$cumulative_percent, 6)
  file_1 <- qc_output_file(config, "control_probes_pca_scores", suffix)
  file_2 <- qc_output_file(config, "control_probes_pca_summary", suffix)
  file_3 <- qc_output_file(config, "control_probes_pca_variance_explained", suffix)
  utils::write.csv(scores, file_1, row.names = FALSE)
  utils::write.csv(info$summary, file_2, row.names = FALSE)
  utils::write.csv(variance, file_3, row.names = FALSE)
  message("Control-probe PCs: ", info$n_pcs, " PC(s) explain at least ", format(info$threshold_percent),
          "% of the variance (", sprintf("%.1f%%", info$cumulative_at_cutoff), ") -> ",
          basename(file_1), ", ", basename(file_2), ", ", basename(file_3))
  c(file_1, file_2, file_3)
}

# All the tables of the checks
export_qc_acceptance <- function(config, chunks, suffix = "", checks = qc_acceptance_checks(config, chunks)) {
  files <- character()
  if (!is.null(checks$pca)) files <- c(files, export_control_pca(config, checks$pca, suffix))
  if (!is.null(checks$probes)) files <- c(files, export_probe_pass_rate(config, checks$probes, suffix))
  if (!is.null(checks$bead)) files <- c(files, export_sample_check(config, checks$bead, "bead_count", suffix))
  if (!is.null(checks$detection)) {
    files <- c(files, export_sample_check(config, checks$detection, "detection_pvalue", suffix))
  }
  invisible(files)
}

# ---------- the plots ---------------------------------------------------------------------------
# The colours are those of the other check plots of the report: blue = meets the rule (passed), dark red = does
# not (flagged; nothing is removed because of it). The plots are saved as figures; the report uses them too.

# One point per sample, ordered by value, with a dashed line at the threshold
plot_sample_check <- function(config, chk, key, title, y_label, suffix = "", log_y = FALSE) {
  require_package("ggplot2")
  library(ggplot2)

  d <- chk$per_sample
  d <- d[is.finite(d$value), , drop = FALSE]
  if (log_y) d <- d[d$value > 0, , drop = FALSE]
  if (!nrow(d)) {
    message("Plot '", key, "' skipped: no sample has a value")
    return(invisible(list()))
  }
  d <- d[order(d$value), , drop = FALSE]
  d$sample_order <- seq_len(nrow(d))
  d$status <- factor(ifelse(d$meets_threshold, "meets", "fails"), levels = c("meets", "fails"))
  labels  <- c(meets = sprintf("%s: %d sample(s)", chk$label_meets, sum(d$status == "meets")),
               fails = sprintf("%s: %d sample(s)", chk$label_fails, sum(d$status == "fails")))
  colours <- c(meets = RP_STATUS[["passed"]], fails = RP_FAIL)

  p <- ggplot(d, aes(sample_order, value)) +
    geom_hline(yintercept = chk$threshold, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    geom_point(aes(colour = status), size = 2.4, show.legend = TRUE) +
    scale_colour_manual(values = colours, labels = labels, drop = FALSE, name = NULL) +
    labs(title = title,
         subtitle = sprintf("%.1f%% of the samples meet the rule (at least %s%% are required); dashed line: %s",
                            chk$percent, format(chk$min_percent), format(chk$threshold)),
         x = "Samples, ordered by value", y = y_label) +
    theme_pub() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (log_y) p <- p + scale_y_log10()

  ggsave(qc_output_file(config, key, suffix, "pdf"), p, width = 7.2, height = 3.0)
  out <- list(list(plot = p, width = 7.2, height = 3.0))
  names(out) <- key
  out
}

# One bar for all chunks together (the one the check uses) and one per chunk: the probe QC pass rate, with a
# dashed line at the required pass rate
plot_probe_pass_rate <- function(config, chk, suffix = "") {
  require_package("ggplot2")
  library(ggplot2)

  d <- if (chk$n_chunks > 1) rbind(chk$total, chk$per_chunk) else chk$total
  d <- d[is.finite(d$pass_rate_percent), , drop = FALSE]
  if (!nrow(d)) {
    message("Plot 'probe_pass_rate' skipped: no pass rate")
    return(invisible(list()))
  }
  d$is_all <- d$chunk == "all"
  d$chunk_label <- factor(ifelse(d$is_all, "All chunks", paste0("Chunk ", d$chunk)),
                          levels = ifelse(d$is_all, "All chunks", paste0("Chunk ", d$chunk)))
  d$status <- factor(ifelse(d$meets_threshold, "meets", "fails"), levels = c("meets", "fails"))
  labels  <- c(meets = sprintf("pass rate >= %s%%", format(chk$min_percent)),
               fails = sprintf("pass rate < %s%%", format(chk$min_percent)))
  colours <- c(meets = RP_STATUS[["passed"]], fails = RP_FAIL)

  p <- ggplot(d, aes(chunk_label, pass_rate_percent, fill = status, alpha = is_all)) +
    geom_col(width = 0.6, show.legend = TRUE) +
    geom_hline(yintercept = chk$min_percent, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.1f%%", pass_rate_percent)), vjust = -0.4, size = 3, alpha = 1) +
    scale_fill_manual(values = colours, labels = labels, drop = FALSE, name = NULL) +
    scale_alpha_manual(values = c("FALSE" = 0.55, "TRUE" = 1), guide = "none") +
    coord_cartesian(ylim = c(0, 108)) +
    labs(title = "Probe QC pass rate",
         subtitle = paste0("Probes passing the bead count and detection p-value filters, after the exclusion of SNP, ",
                           "cross-reactive and XY probes"),
         x = NULL, y = "Pass rate (%)") +
    theme_pub()

  ggsave(qc_output_file(config, "probe_pass_rate", suffix, "pdf"), p, width = 7.2, height = 3.0)
  list(probe_pass_rate = list(plot = p, width = 7.2, height = 3.0))
}

# The variance explained by each control-probe PC (bars) and the cumulative variance (line), with a dashed
# line at the threshold; the PCs that are needed to reach it are blue
plot_control_pca <- function(config, info, suffix = "") {
  require_package("ggplot2")
  library(ggplot2)

  d <- info$variance
  n_show <- min(nrow(d), max(info$n_pcs + 10, 20), 40)
  d <- d[seq_len(n_show), , drop = FALSE]
  d$pc_number <- seq_len(n_show)
  d$group <- factor(ifelse(d$in_variance_set, "included", "further"), levels = c("included", "further"))
  labels <- c(included = sprintf("PCs needed to reach %s%% (PC1 to PC%d)", format(info$threshold_percent), info$n_pcs),
              further  = "further PCs")

  p <- ggplot(d, aes(pc_number)) +
    geom_col(aes(y = variance_explained_percent, fill = group), width = 0.7, show.legend = TRUE) +
    geom_line(aes(y = cumulative_percent), colour = "grey30", linewidth = 0.5) +
    geom_point(aes(y = cumulative_percent), colour = "grey30", size = 1.4) +
    geom_hline(yintercept = info$threshold_percent, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = c(included = RP_STATUS[["passed"]], further = "grey75"), labels = labels,
                      drop = FALSE, name = NULL) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(title = "Control-probe PCs: variance explained",
         subtitle = sprintf("%d PC(s) reach %s%% of the variance (%.1f%%); bars: each PC; line: cumulative; dashed line: %s%%",
                            info$n_pcs, format(info$threshold_percent), info$cumulative_at_cutoff, format(info$threshold_percent)),
         x = "Principal component", y = "Variance explained (%)") +
    theme_pub()

  ggsave(qc_output_file(config, "control_probes_pca_variance", suffix, "pdf"), p, width = 7.2, height = 3.0)
  list(control_probes_pca = list(plot = p, width = 7.2, height = 3.0))
}

# The plots of the checks (each can be switched off in FAST_QC: plots)
plot_qc_acceptance <- function(config, chunks, suffix = "", checks = qc_acceptance_checks(config, chunks)) {
  figs <- list()
  if (!is.null(checks$pca) && fast_qc_plot_wanted(config, "control_probes_pca")) {
    figs <- c(figs, plot_control_pca(config, checks$pca, suffix))
  }
  if (!is.null(checks$probes) && fast_qc_plot_wanted(config, "probe_pass_rate")) {
    figs <- c(figs, plot_probe_pass_rate(config, checks$probes, suffix))
  }
  if (!is.null(checks$bead) && fast_qc_plot_wanted(config, "bead_count")) {
    figs <- c(figs, plot_sample_check(config, checks$bead, "bead_count", "Mean bead count per sample",
                                      "Mean bead count", suffix))
  }
  if (!is.null(checks$detection) && fast_qc_plot_wanted(config, "detection_pvalue")) {
    figs <- c(figs, plot_sample_check(config, checks$detection, "detection_pvalue",
                                      "Average detection p-value per sample",
                                      "Average detection p-value (log scale)", suffix, log_y = TRUE))
  }
  invisible(figs)
}
