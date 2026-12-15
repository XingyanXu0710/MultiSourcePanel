# Fit one candidate and compare valid starts by training error.

matrix_predict <- function (dat, p) {
  N <- nrow(dat$Y1); TT <- ncol(dat$Y1)
  lapply(1:2, function (m) {
    X <- dat[[paste0('X', m)]]; B <- p[[paste0('beta_', m)]]
    eta <- p[[paste0('lambda_', m, 'c')]] %*% t(p$f_c)
    for (i in seq_len(N)) eta[i,] <- eta[i,] + matrix(X[i,,, drop = FALSE], TT, ncol(B)) %*% B[i,]
    for (j in seq_along(p$f_list)) {
      ii <- which(p$g == j)
      if (length(ii)) eta[ii,] <- eta[ii,, drop = FALSE] + p[[paste0('lambda_', m, '_list')]][[j]][ii,, drop = FALSE] %*% t(p$f_list[[j]])
    }
    eta
  })
}

matrix_start <- function (dat, cand, ini, index, init_data = NULL, keep_trace = FALSE) {
  t0 <- proc.time()[3L]
  ans <- tryCatch({
    p <- matrix_initial_params(dat, cand, ini, index, init_data)
    fit_masked_gaussian(dat, p, max_iter = 1000L, tol = 1e-7, min_updates = 10L, stable_rounds = 3L,
                        rank_tolerance = 1e-10, keep_trace = keep_trace)
  }, error = function (e) e)
  ok <- !inherits(ans, 'error'); valid <- ok && isTRUE(ans$valid) && is.finite(ans$sse)
  sse <- if (valid) ans$sse else Inf
  row <- data.frame(start = ini$seed, type = ini$type, initial_key = ini$key,
    initial_sizes = paste(tabulate(ini$g, nbins = cand$K), collapse = '-'), valid = valid, sse = sse,
    converged = valid && ans$converged, iter = if (ok) ans$iter else NA_integer_,
    final_delta_per_obs = if (ok) ans$final_delta_per_obs else NA_real_,
    sizes = if (ok) paste(tabulate(ans$params$g, nbins = cand$K), collapse = '-') else '',
    seconds = proc.time()[3L] - t0, error = if (!ok) conditionMessage(ans) else if (!valid) 'Nonfinite objective or empty final group' else '')
  list(fit = if (valid) ans else NULL, row = row, group = if (ok) as.integer(ans$params$g) else rep(NA_integer_, nrow(dat$Y1)))
}

matrix_fit_bundle <- function (dat, cand, seeds = 1:10, initials = NULL, init_data = NULL, allow_retry = TRUE, keep_trace = FALSE) {
  if (is.null(init_data)) init_data <- masked_initial_data(dat)
  if (is.null(initials)) initials <- matrix_initials_for(dat, cand$K, seeds, init_data)
  stopifnot(length(initials) == length(seeds), identical(as.integer(vapply(initials, function (z) z$seed, integer(1))), as.integer(seeds)))
  best <- NULL; best_sse <- Inf; records <- groups <- list()
  for (a in seq_along(seeds)) {
    z <- matrix_start(dat, cand, initials[[a]], a, init_data, keep_trace)
    records[[a]] <- z$row; groups[[a]] <- z$group
    if (z$row$valid && z$row$sse < best_sse) { best <- z$fit; best_sse <- z$row$sse }
  }
  rows <- do.call(rbind, records)
  if (is.null(best) && allow_retry) {
    retry <- matrix_fit_bundle(dat, cand, 1001:1040, init_data = init_data, allow_retry = FALSE, keep_trace = keep_trace)
    retry$starts <- rbind(rows, retry$starts); retry$groups <- c(groups, retry$groups); return(retry)
  }
  if (is.null(best)) stop(paste('All fixed-budget starts failed:', paste(unique(rows$error), collapse = '; ')))
  list(fit = best, sse = best_sse, starts = rows, groups = groups,
       selected_start = rows$start[which.min(rows$sse)], candidate = cand)
}

matrix_load_code <- function (root, load_kernel = TRUE) {
  source(file.path(root, 'baseline_code/fit_core.R'), local = .GlobalEnv)
  source(file.path(root, 'baseline_code/fit_bundle.R'), local = .GlobalEnv)
  source(file.path(root, 'code/masked_initialization.R'), local = .GlobalEnv)
  source(file.path(root, 'code/masked_kernel.R'), local = .GlobalEnv)
  if (load_kernel) load_masked_gaussian_kernel(file.path(root, 'code'))
  invisible(TRUE)
}

matrix_atomic_rds <- function (x, path) {
  tmp <- paste0(path, '.tmp'); saveRDS(x, tmp); stopifnot(file.rename(tmp, path)); invisible(path)
}
