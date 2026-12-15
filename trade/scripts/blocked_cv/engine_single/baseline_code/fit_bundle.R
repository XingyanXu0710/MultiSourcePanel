# Build the model grid and collect estimates across starting values.

catalog_make <- function () {
  candidates <- list(); id <- 0L
  for (K in 2:4) {
    grids <- as.matrix(expand.grid(rep(list(1:6), K)))
    grids <- grids[apply(grids, 1, function (r) all(diff(r) <= 0)),, drop = FALSE]
    for (rc in 1:3) for (k in seq_len(nrow(grids))) {
      id <- id + 1L; r <- as.integer(grids[k,]); candidates[[id]] <- list(id = id, K = K, rc = rc, r = r, r_label = paste(r, collapse = '-'))
    }
  }
  for (rc in 1:6) { id <- id + 1L; candidates[[id]] <- list(id = id, K = 1L, rc = rc, r = 0L, r_label = '0') }
  candidates
}
candidate_df <- function (c, g, N, TT, reg_df) {
  sizes <- tabulate(g, nbins = c$K)
  reg_df + c$rc * (TT - 1 + 2 * N - c$rc) + sum(c$r * (TT - 1 - c$rc + 2 * sizes - c$r))
}
fit_sse <- function (dat, p) {
  eta <- eta_fast(dat$X1, dat$X2, p)
  sum((dat$Y1 - eta[[1]])^2) + sum((dat$Y2 - eta[[2]])^2)
}
initials_for <- function (dat, K, seeds) {
  if (K > 1L) return(make_initial_partitions(dat, seq_len(ncol(dat$Y1)), K, seeds))
  lapply(seq_along(seeds), function (a) list(g = rep(1L, nrow(dat$Y1)), seed = seeds[a], type = if (a == 1L) 'SVD' else 'perturbed_SVD'))
}
fit_bundle <- function (dat, c, seeds, initials = NULL, baseline = NULL, allow_retry = TRUE) {
  TT <- ncol(dat$Y1); N <- nrow(dat$Y1)
  if (is.null(initials)) initials <- initials_for(dat, c$K, seeds)
  best <- NULL; best_sse <- Inf; rows <- list(); groups <- list()
  if (!is.null(baseline)) {
    baseline_sse <- fit_sse(dat, baseline)
    best <- list(params = baseline, converged = FALSE, loglik = NA_real_, iter = 0L, trace = NULL, baseline_only = TRUE)
    best_sse <- baseline_sse
  }
  for (a in seq_along(seeds)) {
    ini <- initials[[a]]; set.seed(ini$seed); t0 <- proc.time()[3]; warm <- NULL
    # Bootstrap generating parameters are permissible warm starts under its null.
    if (!is.null(baseline) && a == 1L) { warm <- baseline; ini$g <- as.integer(baseline$g); ini$type <- 'bootstrap_null_warm' }
    if (c$K == 1L && a > 1L) {
      warm <- Initialization(dat$X1, dat$X2, dat$Y1, dat$Y2, c$K, c$rc, as.list(c$r), 'gaussian', 'gaussian', initial_groups = ini$g)
      for (m in 1:2) {
        k <- paste0('lambda_', m, 'c'); L <- warm[[k]]
        warm[[k]] <- L + .5 * matrix(rnorm(length(L)), nrow(L), ncol(L)) * sqrt(mean(L^2))
      }
    }
    ans <- tryCatch(fit_on_block_real(dat$X1, dat$X2, dat$Y1, dat$Y2, 1:TT, c$K, c$rc, c$r,
       max_iter = cfg$max_iter, tol = cfg$tol, initial_groups = ini$g, init_params = warm), error = function (e) e)
    valid <- !inherits(ans, 'error') && is.finite(ans$loglik) && all(tabulate(ans$params$g, nbins = c$K) > 0)
    sse <- if (valid) fit_sse(dat, ans$params) else Inf
    groups[[a]] <- if (valid) as.integer(ans$params$g) else rep(NA_integer_, N)
    rows[[a]] <- data.frame(start = ini$seed, type = ini$type, valid = valid, sse = sse,
      converged = valid && ans$converged, iter = if (valid) ans$iter else NA_integer_, seconds = proc.time()[3] - t0,
      error = if (inherits(ans, 'error')) conditionMessage(ans) else if (!valid) 'Nonfinite likelihood or empty final group' else '')
    if (valid && sse < best_sse) { best <- ans; best_sse <- sse; best$baseline_only <- FALSE }
  }
  if (is.null(best) && allow_retry) {
    retry <- fit_bundle(dat, c, 1001:1040, allow_retry = FALSE)
    retry$starts <- rbind(do.call(rbind, rows), retry$starts)
    retry$groups <- c(groups, retry$groups)
    return(retry)
  }
  if (is.null(best)) stop(paste('All fits failed, including fixed retry budget:', paste(unique(vapply(rows, function (r) r$error, character(1))), collapse = '; ')))
  list(fit = best, sse = best_sse, starts = do.call(rbind, rows), groups = groups)
}
