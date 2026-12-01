safe_study_name <- function(config) {
  study_name <- config$study_name %||% "DNAmStudy"
  gsub("[^A-Za-z0-9_]+", "_", study_name)
}

# The output folders are defined and created in config.R (load_config_from_cli()): the
# user sets paths$output_dir, and paths$output_data, paths$output_figures and
# paths$output_logs are derived from it (see OUTPUT_SUBDIRS).
output_data_dir <- function(config) {
  config_path(config, config$paths$output_data)
}

# Every step saves its files in its own folder inside the data folder, named like the script that makes
# them (scripts/08_bmiq.R -> <output_dir>/data/08_bmiq). This table gives the folder of each kind of file,
# the name that study_file() gets as `suffix`. The folders are created in load_config_from_cli().
# For a new kind of file (a new module), add one line here; a kind that is not in this table is saved in
# the data folder itself.
STEP_FOLDER <- c(
  sample_manifest_validated             = "00_validate_inputs",
  missing_idats                         = "00_validate_inputs",
  targets                               = "01_create_targets_and_chunks",
  targets_chunks                        = "01_create_targets_and_chunks",
  RGset_raw                             = "02_load_rgset_chunks",
  ewas_tools_qc                         = "03_run_raw_qc",
  sample_qc_metrics                     = "03_run_raw_qc",
  sample_qc_pass_fail                   = "03_run_raw_qc",
  control_probe_beta                    = "03_run_raw_qc",
  control_probe_pca_scores_all_chunks   = "03_run_raw_qc",
  control_probe_pca_variance_all_chunks = "03_run_raw_qc",
  control_probe_pca_all_chunks          = "03_run_raw_qc",
  RGset_good_samples                    = "04_filter_samples",
  sample_qc_filtering_decisions         = "04_filter_samples",
  Noob_GRset                            = "05_noob_normalize",
  Blood6_cell_counts                    = "06_noob_downstream",
  BloodExtended_cell_counts             = "06_noob_downstream",
  PCClocks_noob                         = "06_noob_downstream",
  SystemsAge_noob                       = "06_noob_downstream",
  DunedinPACE_noob                      = "06_noob_downstream",
  probe_filtered_GRset                  = "07_probe_filter",
  probe_filter_attrition                = "07_probe_filter",
  probe_filter_removed                  = "07_probe_filter",
  BMIQ_betas                            = "08_bmiq",
  BMIQ_Mvalues                          = "09_bmiq_downstream",
  BMIQ_dip_test                         = "09_bmiq_downstream",
  BMIQ_replicate_correlations           = "09_bmiq_downstream",
  FraminghamPACE_coverage               = "09_bmiq_downstream",
  FraminghamPACE_BMIQ                   = "09_bmiq_downstream",
  methods_summary                       = "09_bmiq_downstream"
)

# The folder in the data folder for one kind of file
step_data_dir <- function(config, kind) {
  folder <- unname(STEP_FOLDER[kind])
  if (length(folder) != 1 || is.na(folder)) return(output_data_dir(config))
  file.path(output_data_dir(config), folder)
}

study_file <- function(config, suffix, chunk = NULL, ext = NULL, dir = step_data_dir(config, suffix)) {
  stem <- safe_study_name(config)
  if (!is.null(chunk)) {
    stem <- paste0(stem, "_", suffix, "_chunk", chunk)
  } else {
    stem <- paste0(stem, "_", suffix)
  }
  if (!is.null(ext)) {
    stem <- paste0(stem, ".", ext)
  }
  file.path(dir, stem)
}

targets_file <- function(config) study_file(config, "targets", ext = "csv")
chunks_file <- function(config) study_file(config, "targets_chunks", ext = "csv")
validated_manifest_file <- function(config) study_file(config, "sample_manifest_validated", ext = "csv")
ewas_qc_file <- function(config) study_file(config, "ewas_tools_qc", ext = "rds")
raw_rgset_file <- function(config, chunk) study_file(config, "RGset_raw", chunk = chunk, ext = "rds")
good_rgset_file <- function(config, chunk) study_file(config, "RGset_good_samples", chunk = chunk, ext = "rds")
noob_grset_file <- function(config, chunk) study_file(config, "Noob_GRset", chunk = chunk, ext = "rds")
qc_metrics_file <- function(config, chunk) study_file(config, "sample_qc_metrics", chunk = chunk, ext = "csv")
qc_pass_fail_file <- function(config, chunk) study_file(config, "sample_qc_pass_fail", chunk = chunk, ext = "csv")
qc_filtering_decisions_file <- function(config, chunk) study_file(config, "sample_qc_filtering_decisions", chunk = chunk, ext = "csv")
probe_filtered_grset_file <- function(config, chunk) study_file(config, "probe_filtered_GRset", chunk = chunk, ext = "rds")
bmiq_betas_file <- function(config, chunk) study_file(config, "BMIQ_betas", chunk = chunk, ext = "rds")