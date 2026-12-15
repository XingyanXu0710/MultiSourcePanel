# Measure parameter errors, subspace distance and label recovery.

factor_basis <- function(F, tolerance = 1e-10) {
  F <- as.matrix(F)
  if (!ncol(F))
    return(matrix(0, nrow(F), 0L))
  ss <- svd(F, nu = min(dim(F)), nv = 0L)
  if (!length(ss$d) || ss$d[1L] == 0)
    return(matrix(0, nrow(F), 0L))
  keep <- ss$d > tolerance * ss$d[1L]
  ss$u[, keep, drop = FALSE]
}

projection_distance <- function(Ftrue, Fest, tolerance = 1e-10) {
  stopifnot(nrow(Ftrue) == nrow(Fest))
  q0 <- factor_basis(Ftrue, tolerance)
  qh <- factor_basis(Fest, tolerance)
  r0 <- ncol(q0)
  rh <- ncol(qh)
  if (!r0)
    return(if (rh == 0L) 0 else NA_real_)
  # Squared Frobenius distance = rank(P0)+rank(Ph)-2 tr(P0 Ph).
  # No demeaning: the simulation has no intercept or centering restriction.
  sqrt(max(0, r0 + rh - 2 * sum(crossprod(q0, qh)^2)) / (2 * r0))
}

classification_rate <- function(truth, estimate) {
  stopifnot(length(truth) == length(estimate), !anyNA(truth), !anyNA(estimate))
  tab <- table(truth, estimate)
  k <- max(dim(tab))
  padded <- matrix(0, k, k)
  padded[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
  assignment <- clue::solve_LSAP(padded, maximum = TRUE)
  sum(padded[cbind(seq_len(k), as.integer(assignment))]) / length(truth)
}

recovery_eta <- function(dat, params, m) {
  x <- dat[[paste0('x_', m)]]
  N <- dim(x)[1L]
  TT <- dim(x)[2L]
  p <- dim(x)[3L]
  b <- params[[paste0('beta_', m)]]
  lc <- params[[paste0('lambda_', m, 'c')]]
  lg <- params[[paste0('lambda_', m, '_list')]]
  eta <- lc %*% t(params$f_c)
  for (a in seq_len(p))
    eta <- eta + x[,, a] * b[, a]
  for (j in seq_along(params$f_list)) {
    ix <- which(params$g == j)
    if (length(ix))
      eta[ix, ] <- eta[ix, , drop = FALSE] +
        lg[[j]][ix, , drop = FALSE] %*% t(params$f_list[[j]])
  }
  stopifnot(identical(dim(eta), c(N, TT)))
  eta
}

evaluate_fit <- function(dat, params, weights, fit_type) {
  if (length(weights) != 3L || any(weights < 0) || sum(weights) <= 0)
    stop('weights must have three nonnegative entries with positive sum')
  f0 <- do.call(cbind, c(list(dat$f_c), dat$f_list))
  fh <- do.call(cbind, c(list(params$f_c), params$f_list))
  ranks <- vapply(params$f_list, ncol, integer(1))
  out <- data.frame(
    N = nrow(dat$y_1),
    T = ncol(dat$y_1),
    fit_type = fit_type,
    K = length(params$f_list),
    rc = ncol(params$f_c),
    r = if (length(unique(ranks)) == 1L) ranks[1L] else NA_integer_,
    CCR = classification_rate(dat$g, params$g),
    ARI = mclust::adjustedRandIndex(dat$g, params$g),
    D_proj = projection_distance(f0, fh),
    factor_true_rank = ncol(factor_basis(f0)),
    factor_estimated_rank = ncol(factor_basis(fh)),
    stringsAsFactors = FALSE
  )
  for (m in 1:3) {
    nm <- paste0('source', m)
    b0 <- dat[[paste0('beta_', m)]]
    bh <- params[[paste0('beta_', m)]]
    active <- weights[m] > 0
    bmse <- if (active) mean((bh - b0)^2) else NA_real_
    out[[paste0('beta_mse_', nm)]] <- bmse
    # Both coefficients are slopes in this no-intercept design.
    out[[paste0('slope_mse_', nm)]] <- bmse
    out[[paste0('coef1_mse_', nm)]] <- if (active)
      mean((bh[, 1] - b0[, 1])^2) else
      NA_real_
    out[[paste0('coef2_mse_', nm)]] <- if (active)
      mean((bh[, 2] - b0[, 2])^2) else
      NA_real_
    if (active) {
      z0 <- recovery_eta(dat, dat, m)
      zh <- recovery_eta(dat, params, m)
      out[[paste0('eta_mse_', nm)]] <- mean((zh - z0)^2)
      out[[paste0('probability_mse_', nm)]] <- if (
        dat$families[m] == 'binomial'
      )
        mean((plogis(zh) - plogis(z0))^2) else
        NA_real_
    } else {
      out[[paste0('eta_mse_', nm)]] <- NA_real_
      out[[paste0('probability_mse_', nm)]] <- NA_real_
    }
  }
  out
}
