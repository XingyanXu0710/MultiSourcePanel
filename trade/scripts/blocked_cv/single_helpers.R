# Mask the inactive source and fit a single-source model.

single_sanitize <- function (dat) {
  if (is.null(dat$active_sources)) dat$active_sources <- c(TRUE, TRUE)
  stopifnot(length(dat$active_sources) == 2L, any(dat$active_sources))
  for (m in which(!dat$active_sources)) {
    dat[[paste0('Y', m)]][] <- 0; dat[[paste0('X', m)]][] <- 0
  }
  dat
}

# Use the same ten source-specific starts and the original rank-feasibility
# repair rule. Repair only initialization failures, never final group sizes.
single_fit_bundle <- function (dat, cand, initials, init_data, h) {
  runs <- lapply(seq_along(initials), function (a) matrix_start(dat, cand, initials[[a]], a, init_data))
  original <- do.call(rbind, lapply(runs, `[[`, 'row'))
  failed <- which(!original$valid)
  keys <- original$initial_key[original$valid]; repairs <- list()
  for (a in failed) {
    if (!grepl('exceeds feasible rank bound', original$error[a], fixed = TRUE)) next
    ini <- initials[[a]]; g <- ini$g; lower <- pmax(3L, cand$r)
    set.seed(2000000L + 1000L * cand$id + 10L * h + ini$seed)
    for (j in seq_len(cand$K)) while (sum(g == j) < lower[j]) {
      sz <- tabulate(g, nbins = cand$K); eligible <- which(sz[g] > lower[g])
      stopifnot(length(eligible) > 0L)
      take <- eligible[sample.int(length(eligible), 1L)]; g[take] <- j
    }
    attempts <- 0L
    while (matrix_partition_key(g) %in% keys) {
      attempts <- attempts + 1L; ab <- sample.int(length(g), 2L)
      if (g[ab[1]] != g[ab[2]]) g[ab] <- rev(g[ab])
      if (attempts > 1000L) stop('Cannot deduplicate rank-feasible initials')
    }
    repaired <- ini; repaired$g <- as.integer(g); repaired$key <- matrix_partition_key(g)
    repaired$type <- paste0(ini$type, '_initial_rank_feasibility_repair')
    runs[[a]] <- matrix_start(dat, cand, repaired, a, init_data)
    stopifnot(runs[[a]]$row$valid)
    keys <- c(keys, repaired$key)
    repairs[[as.character(a)]] <- list(seed = ini$seed, original_groups = ini$g, repaired_groups = g,
      lower_initial_sizes = lower, new_row = runs[[a]]$row)
  }
  rows <- do.call(rbind, lapply(runs, `[[`, 'row'))
  if (!any(rows$valid)) {
    retry <- matrix_fit_bundle(dat, cand, 1001:1040, init_data = init_data, allow_retry = FALSE)
    retry$starts <- rbind(rows, retry$starts); retry$groups <- c(lapply(runs, `[[`, 'group'), retry$groups)
    retry$rank_repair <- repairs; retry$original_starts <- original; return(retry)
  }
  a <- which.min(rows$sse)
  list(fit = runs[[a]]$fit, sse = rows$sse[a], starts = rows, groups = lapply(runs, `[[`, 'group'),
    selected_start = rows$start[a], candidate = cand, rank_repair = repairs, original_starts = original)
}
