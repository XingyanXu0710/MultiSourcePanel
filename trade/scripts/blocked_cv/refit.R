# Refit the selected structure on all months using the configured initializations.

# Forty-start full-sample fits after structure selection. Separate from CV.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(input = 'runs/blocked_cv', out = 'runs/blocked_refit', source = 'all'))
inputroot <- safe_relative(opt$input); out <- block_output(opt$out)
names_to_run <- if (opt$source == 'all') source_names else opt$source
catalog <- grouped_catalog(); model <- readRDS(file.path(pkg, 'data/model.rds'))
joint_display <- NULL; singles <- list()
sgdir <- file.path(out, 'single_source')
for (name in names_to_run) {
  folder <- file.path(out, name); dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  load_block_engine(name, TRUE, file.path(out, paste0('build_cache_', if (name == 'joint') 'joint' else 'single')))
  ranking <- read.csv(file.path(inputroot, name, 'cv_ranking.csv')); id <- ranking$id[1]; cand <- catalog[[id]]
  stopifnot(nrow(ranking) %in% c(1L, 609L), is.finite(ranking$cv[1]),
    isTRUE(all.equal(ranking$cv[1], min(ranking$cv))), ranking$K[1] == cand$K,
    ranking$rc[1] == cand$rc, ranking$r_label[1] == cand$r_label)
  dat <- source_dat(model, name); init <- masked_initial_data(dat); initials <- matrix_initials_for(dat, cand$K, 1001:1040, init)
  save_atomic(initials, file.path(folder, 'full_initials.rds'))
  signature <- digest::digest(list(dat = dat, candidate = cand, code = code_hash(name)), algo = 'sha256')
  path <- file.path(folder, 'selected_full_fit.rds')
  if (file.exists(path)) { ans <- readRDS(path); stopifnot(identical(ans$replication_signature, signature)) }
  else {
    # Candidate one uses the original common fitting routine in all three runs.
    ans <- if (name == 'joint' || id == 1L) matrix_fit_bundle(dat, cand, 1001:1040, initials, init) else
      single_fit_bundle(dat, cand, initials, init, 0L)
    ans$replication_signature <- signature; save_atomic(ans, path)
  }
  # Display labels are assigned after estimation, without any archived labels.
  g <- ans$fit$params$g; aligned <- g
  if (name == 'joint') {
    sizes <- tabulate(g, cand$K)
    aligned <- match(g, order(sizes, seq_along(sizes)))
    joint_display <- aligned
    write.csv(data.frame(country = rownames(dat$Y1), group = aligned),
      file.path(out, 'display_groups_reference.csv'), row.names = FALSE)
  } else {
    if (!is.null(joint_display) && cand$K == max(joint_display)) {
      cross <- table(factor(g, levels = 1:cand$K), factor(joint_display, levels = 1:cand$K))
      aligned <- as.integer(clue::solve_LSAP(cross, maximum = TRUE))[g]
    }
    dir.create(sgdir, recursive = TRUE, showWarnings = FALSE)
    write.csv(data.frame(iso3 = rownames(dat$Y1), group = g),
      file.path(sgdir, paste0(name, '_groups_raw.csv')), row.names = FALSE)
    singles[[length(singles) + 1L]] <- list(source = source_id(name), selected_id = id,
      K = cand$K, rc = cand$rc, r = cand$r, cv = ranking$cv[1], full_sizes = tabulate(g, cand$K),
      full_SSE = ans$sse, full_selected_start = ans$selected_start, full_converged_starts = sum(ans$starts$converged),
      mask_count = 10L, grid_summary = list(candidates = nrow(ranking),
        all_requested_complete_10_masks = TRUE, all_candidates_complete_10_masks = nrow(ranking) == length(catalog)))
  }
  write.csv(data.frame(country = rownames(dat$Y1), raw_group = g, display_group = aligned), file.path(folder, 'selected_full_groups.csv'), row.names = FALSE)
  write.csv(ans$starts, file.path(folder, 'full_starts.csv'), row.names = FALSE)
  write_json(list(source = name, candidate = cand, candidates_scored = nrow(ranking),
    selection = if (nrow(ranking) == 1L) 'fixed paper structure' else 'full grouped grid',
    selected_start = ans$selected_start, starts = nrow(ans$starts),
    training_weighted_SSE = ans$sse, raw_sizes = tabulate(g, cand$K), display_sizes = tabulate(aligned, cand$K),
    purpose = 'Unconstrained original numerical fit; equivalent identification normalization is a separate export step.'),
    file.path(folder, 'full_fit_summary.json'))
  cat('Refit', name, 'selected structure using', nrow(ans$starts), 'starts.\n')
}
if (length(singles) == 2L) write_json(list(status = 'complete', sources = singles),
  file.path(sgdir, 'cv_selection_summary.json'))
