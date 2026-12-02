# Merges the groups that are joined by a key, so that all samples with the same key (a replicate
# group) end up with the same group label. A sample without a key (NA) is not joined to anything.
merge_groups_by_key <- function(groups, key) {
  groups <- as.character(groups)
  repeat {
    changed <- FALSE
    for (k in unique(key[!is.na(key)])) {
      labels <- unique(groups[which(key == k)])
      if (length(labels) > 1) {
        groups[groups %in% labels] <- labels[1]
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  groups
}

# Assigns every sample to a chunk. Samples with the same value in grouping_cols stay together.
# replicate_cols (only when FAST QC is on and the sample sheet has the replicate column(s)): the samples of one replicate
# group also stay together, so that every pair of replicates is in one chunk, where step 09 correlates it.
create_chunk_assignments <- function(manifest, n_chunks = 1, grouping_cols = NULL, seed = 123,
                                     replicate_cols = NULL) {
  if (n_chunks <= 1) {
    manifest$chunk <- 1L
    return(manifest)
  }

  set.seed(seed)
  if (is.null(grouping_cols) || !length(grouping_cols)) {
    groups <- manifest$sample_id
  } else {
    missing_cols <- setdiff(grouping_cols, colnames(manifest))
    if (length(missing_cols)) {
      stop("Chunk grouping column(s) missing from manifest: ", paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    groups <- do.call(paste, c(manifest[grouping_cols], sep = "||"))
  }
  if (!is.null(replicate_cols) && length(replicate_cols)) {
    groups <- merge_groups_by_key(groups, replicate_group_key(manifest, replicate_cols))
  }

  split_idx <- split(seq_len(nrow(manifest)), groups)
  split_idx <- sample(split_idx)
  chunk_sizes <- integer(n_chunks)
  chunk_assignments <- integer(nrow(manifest))

  for (idx in split_idx) {
    best_chunk <- which.min(chunk_sizes)
    chunk_assignments[idx] <- best_chunk
    chunk_sizes[best_chunk] <- chunk_sizes[best_chunk] + length(idx)
  }

  manifest$chunk <- chunk_assignments
  manifest
}

read_chunk_assignments <- function(config) {
  file <- chunks_file(config)
  if (!file.exists(file)) {
    stop("Chunk assignment file does not exist. Run scripts/01_create_targets_and_chunks.R first: ", file, call. = FALSE)
  }
  utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
}

manifest_for_chunk <- function(config, chunk) {
  manifest <- read_chunk_assignments(config)
  manifest[manifest$chunk == chunk, , drop = FALSE]
}
