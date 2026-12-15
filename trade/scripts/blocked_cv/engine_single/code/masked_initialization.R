# Construct initial groups and parameter values using visible responses.

# Response masking is enforced before any initialization statistic is computed.
# The ridge fill below is an initialization device only, never an observation.
matrix_partition_key <- function (g) paste(match(g, unique(g)), collapse = '-')

masked_initial_data <- function (dat) {
  dat <- single_sanitize(dat)
  active <- dat$active_sources
  N <- nrow(dat$Y1); TT <- ncol(dat$Y1); obs <- dat$obs
  stopifnot(is.logical(obs), identical(dim(obs), dim(dat$Y1)), all(rowSums(obs) > 0))
  proxy <- dat; raw <- residual <- vector('list', 2L); betas <- vector('list', 2L)
  standardize_observed <- function (Y) {
    Z <- matrix(NA_real_, N, TT)
    for (i in seq_len(N)) {
      tt <- which(obs[i,]); mu <- mean(Y[i, tt]); s <- sqrt(mean((Y[i, tt] - mu)^2))
      if (!is.finite(s) || s < 1e-8) s <- 1
      Z[i, tt] <- (Y[i, tt] - mu) / s
    }
    Z
  }
  for (m in 1:2) {
    X <- dat[[paste0('X', m)]]; Y <- dat[[paste0('Y', m)]]
    # This assignment makes arbitrary hidden values, Inf, and NA equivalent.
    Y[!obs] <- NA_real_; stopifnot(all(is.finite(Y[obs])))
    P <- dim(X)[3]; B <- matrix(0, N, P); R <- Y; filled <- Y
    for (i in seq_len(N)) {
      tt <- which(obs[i,]); D <- matrix(X[i,,, drop = FALSE], TT, P)
      B[i,] <- solve(crossprod(D[tt,, drop = FALSE]) + diag(.01, P),
                   crossprod(D[tt,, drop = FALSE], Y[i, tt]))
      predicted <- as.vector(D %*% B[i,]); filled[i, !obs[i,]] <- predicted[!obs[i,]]
      R[i, tt] <- Y[i, tt] - predicted[tt]
    }
    proxy[[paste0('Y', m)]] <- filled
    raw[[m]] <- standardize_observed(Y); residual[[m]] <- standardize_observed(R); betas[[m]] <- B
  }
  list(proxy = proxy, raw = do.call(cbind, raw[active]), residual = do.call(cbind, residual[active]), beta = betas)
}

# Lloyd updates for a fixed observed-entry squared-distance objective. Every
# row distance is divided by that row's number of observed source-months.
# Centers are consequently weighted by inverse row observation counts.
masked_kmeans <- function (Z, K, nstart = 1L, max_iter = 100L) {
  O <- is.finite(Z); W <- sweep(O, 1L, rowSums(O), '/'); Z0 <- Z; Z0[!O] <- 0
  N <- nrow(Z); P <- ncol(Z); global <- colSums(W * Z0) / pmax(colSums(W), 1e-15)
  best <- NULL; bestloss <- Inf
  for (a in seq_len(nstart)) {
    picked <- sample.int(N, K); C <- Z[picked,, drop = FALSE]
    for (j in seq_len(K)) C[j, !is.finite(C[j,])] <- global[!is.finite(C[j,])]
    old <- integer(N)
    for (it in seq_len(max_iter)) {
      D <- sapply(seq_len(K), function (j) rowSums(W * sweep(Z0, 2L, C[j,], '-')^2))
      g <- max.col(-D, ties.method = 'first')
      # Repair empty initialization clusters only; final fits impose no sizes.
      for (j in which(tabulate(g, nbins = K) == 0L)) {
        eligible <- which(tabulate(g, nbins = K)[g] > 1L)
        take <- eligible[which.max(D[cbind(eligible, g[eligible])])]; g[take] <- j
      }
      for (j in seq_len(K)) {
        ii <- which(g == j); den <- colSums(W[ii,, drop = FALSE])
        val <- colSums((W * Z0)[ii,, drop = FALSE]) / pmax(den, 1e-15)
        val[den == 0] <- global[den == 0]; C[j,] <- val
      }
      if (identical(g, old)) break
      old <- g
    }
    loss <- sum(vapply(seq_len(N), function (i) sum(W[i,] * (Z0[i,] - C[g[i],])^2), numeric(1)))
    if (loss < bestloss) { best <- as.integer(g); bestloss <- loss }
  }
  best
}

matrix_initials_for <- function (dat, K, seeds, init_data = NULL) {
  N <- nrow(dat$Y1)
  if (K == 1L) return(lapply(seq_along(seeds), function (a) list(g = rep(1L, N), seed = seeds[a],
    type = if (a == 1L) 'observed_ridge_SVD' else 'perturbed_observed_ridge_SVD', key = paste(rep(1L, N), collapse = '-'))))
  if (is.null(init_data)) init_data <- masked_initial_data(dat)
  repair <- function (g) {
    sizes <- tabulate(g, nbins = K)
    while (any(sizes < 3L)) {
      small <- which(sizes < 3L)[1L]; large <- which.max(sizes); pool <- which(g == large)
      g[pool[sample.int(length(pool), 1L)]] <- small; sizes <- tabulate(g, nbins = K)
    }
    as.integer(g)
  }
  out <- list(); keys <- character(); base <- NULL
  for (a in seq_along(seeds)) {
    set.seed(seeds[a]); type <- c('masked_raw_kmeans', 'masked_residual_kmeans', 'masked_raw_single',
      'masked_residual_single', 'perturbed_raw', 'random_balanced')[(a - 1L) %% 6L + 1L]
    g <- switch(type,
      masked_raw_kmeans = masked_kmeans(init_data$raw, K, 50L),
      masked_residual_kmeans = masked_kmeans(init_data$residual, K, 10L),
      masked_raw_single = masked_kmeans(init_data$raw, K, 1L),
      masked_residual_single = masked_kmeans(init_data$residual, K, 1L),
      perturbed_raw = { z <- base; i <- sample.int(N, ceiling(.2 * N)); z[i] <- sample.int(K, length(i), replace = TRUE); z },
      random_balanced = sample(rep(seq_len(K), length.out = N)))
    g <- repair(g); if (is.null(base)) base <- g; attempts <- 0L
    while (matrix_partition_key(g) %in% keys) {
      attempts <- attempts + 1L
      if (attempts < 10L) { g <- base; i <- sample.int(N, ceiling(.2 * N)); g[i] <- sample.int(K, length(i), replace = TRUE); type <- 'perturbed_raw_deduplicated' }
      else { g <- sample(rep(seq_len(K), length.out = N)); type <- 'random_balanced_deduplicated' }
      g <- repair(g); if (attempts > 100L) stop('Cannot create distinct initial partitions')
    }
    g <- sample.int(K)[g]; key <- matrix_partition_key(g); keys <- c(keys, key)
    out[[a]] <- list(g = g, seed = seeds[a], type = type, key = key)
  }
  stopifnot(length(unique(keys)) == length(seeds)); out
}

matrix_initial_params <- function (dat, cand, ini, index = 1L, init_data = NULL) {
  if (is.null(init_data)) init_data <- masked_initial_data(dat)
  z <- init_data$proxy; set.seed(ini$seed)
  p <- Initialization(z$X1, z$X2, z$Y1, z$Y2, cand$K, cand$rc, as.list(cand$r),
                    'gaussian', 'gaussian', active_sources = z$active_sources, initial_groups = ini$g)
  p$source_weights <- as.numeric(z$active_sources) / sum(z$active_sources)
  # Algebraically the filled-data ridge solution equals the observed-data one;
  # overwrite it to make that invariant explicit and avoid rounding drift.
  p$beta_1 <- init_data$beta[[1L]]; p$beta_2 <- init_data$beta[[2L]]
  if (cand$K == 1L && index > 1L) for (m in which(z$active_sources)) {
    key <- paste0('lambda_', m, 'c'); L <- p[[key]]
    p[[key]] <- L + .5 * matrix(rnorm(length(L)), nrow(L), ncol(L)) * sqrt(mean(L^2))
  }
  p
}
