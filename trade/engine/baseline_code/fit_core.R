# Shared likelihood, initialization and factor-update routines.

check_input_2src <- function (X_1, X_2, Y_1, Y_2) {

  Y_1 <- as.matrix(Y_1)
  Y_2 <- as.matrix(Y_2)

  N <- dim(X_1)[1]
  T <- dim(X_1)[2]
  p1 <- dim(X_1)[3]
  p2 <- dim(X_2)[3]

  stopifnot(dim(X_2)[1] == N, dim(X_2)[2] == T)
  stopifnot(nrow(Y_1) == N, ncol(Y_1) == T)
  stopifnot(nrow(Y_2) == N, ncol(Y_2) == T)

  if (anyNA(X_1)) stop("X_1 contains NA.")
  if (anyNA(X_2)) stop("X_2 contains NA.")
  if (anyNA(Y_1)) stop("Y_1 contains NA.")
  if (anyNA(Y_2)) stop("Y_2 contains NA.")

  list(N = N, T = T, p1 = p1, p2 = p2)
}


# ============================================================
# 1. Basic functions
# ============================================================
# Stable softplus for the Bernoulli log partition function.
b_fun <- function (x) pmax(x, 0) + log1p(exp(-abs(x)))

inv_link_vec <- function (eta, family, clip_prob = 1e-6, clip_mu = 1e-12) {
  switch(
    family,
    gaussian = eta,
    poisson  = pmax(exp(eta), clip_mu),
    binomial = {
      p <- 1 / (1 + exp(-eta))
      pmin(pmax(p, clip_prob), 1 - clip_prob)
    }
  )
}

resolve_effective_weights <- function (active_sources, pi = c(0.5, 0.5)) {
  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  if (length(pi) != 2L) stop("pi must have length 2.")
  pi <- as.numeric(pi)

  # Use fixed weights when only one source is active.
  if (identical(active_sources, c(TRUE, FALSE))) return(c(1, 0))
  if (identical(active_sources, c(FALSE, TRUE))) return(c(0, 1))

  # Weight both active sources by pi.
  w <- pi * as.numeric(active_sources)
  s <- sum(w)
  if (!is.finite(s) || s <= 0) stop("Effective weights are invalid.")
  w / s
}

mu_hat_2src <- function (x_1, x_2, y_1, y_2, params,
                        family_1 = c("binomial", "poisson", "gaussian"),
                        family_2 = c("gaussian", "poisson", "binomial"),
                        clip_prob = 1e-6, clip_mu = 1e-12,
                        active_sources = c(TRUE, TRUE)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  N <- nrow(y_1)
  T <- ncol(y_1)

  g <- as.integer(params$g)
  r_list <- params$r_list
  if (!is.list(r_list)) r_list <- as.list(r_list)
  r_vec <- as.numeric(r_list)

  rc <- if (!is.null(params$rc)) params$rc else ncol(params$f_c)

  beta_1 <- params$beta_1
  beta_2 <- params$beta_2
  f_c <- params$f_c
  f_list <- params$f_list
  lambda_1c <- params$lambda_1c
  lambda_2c <- params$lambda_2c
  lambda_1_list <- params$lambda_1_list
  lambda_2_list <- params$lambda_2_list

  p1 <- dim(x_1)[3]
  p2 <- dim(x_2)[3]

  GET_XI <- function (X, i, p, TT) {
    XI <- X[i, , ]
    XI <- matrix(XI, nrow = TT, ncol = p)
    storage.mode(XI) <- "double"
    XI
  }

  GET_BI <- function (B, i, p) {
    BI <- as.numeric(B[i, ])
    if (length(BI) != p) stop("beta length mismatch.")
    BI
  }

  mu1 <- matrix(0, N, T)
  mu2 <- matrix(0, N, T)

  for (i in 1:N) {
    grp <- g[i]
    rj  <- r_vec[grp]

    if (active_sources[1]) {
      X1i <- GET_XI(x_1, i, p1, T)
      B1i <- GET_BI(beta_1, i, p1)
      eta1 <- as.numeric(X1i %*% B1i)
      if (!is.null(rc) && rc > 0) {
        eta1 <- eta1 + as.numeric(f_c %*% matrix(lambda_1c[i, ], ncol = 1))
      }
      if (!is.na(rj) && rj > 0) {
        eta1 <- eta1 + as.numeric(f_list[[grp]] %*% matrix(lambda_1_list[[grp]][i, ], ncol = 1))
      }
      mu1[i, ] <- inv_link_vec(eta1, family_1, clip_prob, clip_mu)
    }

    if (active_sources[2]) {
      X2i <- GET_XI(x_2, i, p2, T)
      B2i <- GET_BI(beta_2, i, p2)
      eta2 <- as.numeric(X2i %*% B2i)
      if (!is.null(rc) && rc > 0) {
        eta2 <- eta2 + as.numeric(f_c %*% matrix(lambda_2c[i, ], ncol = 1))
      }
      if (!is.na(rj) && rj > 0) {
        eta2 <- eta2 + as.numeric(f_list[[grp]] %*% matrix(lambda_2_list[[grp]][i, ], ncol = 1))
      }
      mu2[i, ] <- inv_link_vec(eta2, family_2, clip_prob, clip_mu)
    }
  }

  list(mu_1 = mu1, mu_2 = mu2)
}

b_binom <- function (z) {
  pmax(z, 0) + log1p(exp(-abs(z)))
}

loglikelihood_2src <- function (x_1, x_2, y_1, y_2, params,
                               family_1 = c("binomial", "poisson", "gaussian"),
                               family_2 = c("gaussian", "poisson", "binomial"),
                               pi = c(0.5, 0.5),
                               include_const = FALSE,
                               clip_prob = 1e-6,
                               clip_mu = 1e-12,
                               active_sources = c(TRUE, TRUE)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  N <- nrow(y_1)
  T <- ncol(y_1)

  w <- resolve_effective_weights(active_sources, pi)
  w1 <- w[1]
  w2 <- w[2]

  g <- as.integer(params$g)
  r_list <- params$r_list
  if (!is.list(r_list)) r_list <- as.list(r_list)
  r_vec <- as.numeric(r_list)
  rc <- if (!is.null(params$rc)) params$rc else ncol(params$f_c)

  beta_1 <- params$beta_1
  beta_2 <- params$beta_2
  f_c <- params$f_c
  f_list <- params$f_list
  lambda_1c <- params$lambda_1c
  lambda_2c <- params$lambda_2c
  lambda_1_list <- params$lambda_1_list
  lambda_2_list <- params$lambda_2_list

  p1 <- dim(x_1)[3]
  p2 <- dim(x_2)[3]

  GET_XI <- function (X, i, p, TT) {
    XI <- X[i, , ]
    XI <- matrix(XI, nrow = TT, ncol = p)
    storage.mode(XI) <- "double"
    XI
  }

  GET_BI <- function (B, i, p) {
    BI <- as.numeric(B[i, ])
    if (length(BI) != p) stop("beta length mismatch.")
    BI
  }

  ll1 <- 0.0
  ll2 <- 0.0

  for (i in 1:N) {
    grp <- g[i]
    rj  <- r_vec[grp]

    if (active_sources[1]) {
      X1i <- GET_XI(x_1, i, p1, T)
      B1i <- GET_BI(beta_1, i, p1)
      eta1 <- as.numeric(X1i %*% B1i)
      if (!is.null(rc) && rc > 0) {
        eta1 <- eta1 + as.numeric(f_c %*% matrix(lambda_1c[i, ], ncol = 1))
      }
      if (!is.na(rj) && rj > 0) {
        eta1 <- eta1 + as.numeric(f_list[[grp]] %*% matrix(lambda_1_list[[grp]][i, ], ncol = 1))
      }

      y1i <- as.numeric(y_1[i, ])
      if (family_1 == "binomial") {
        ll1 <- ll1 + sum(y1i * eta1 - b_binom(eta1))
      } else if (family_1 == "poisson") {
        mu1 <- pmax(exp(eta1), clip_mu)
        ll1 <- ll1 + sum(y1i * eta1 - mu1)
        if (include_const) ll1 <- ll1 - sum(lfactorial(y1i))
      } else {
        ll1 <- ll1 + sum(y1i * eta1 - 0.5 * eta1^2)
      }
    }

    if (active_sources[2]) {
      X2i <- GET_XI(x_2, i, p2, T)
      B2i <- GET_BI(beta_2, i, p2)
      eta2 <- as.numeric(X2i %*% B2i)
      if (!is.null(rc) && rc > 0) {
        eta2 <- eta2 + as.numeric(f_c %*% matrix(lambda_2c[i, ], ncol = 1))
      }
      if (!is.na(rj) && rj > 0) {
        eta2 <- eta2 + as.numeric(f_list[[grp]] %*% matrix(lambda_2_list[[grp]][i, ], ncol = 1))
      }

      y2i <- as.numeric(y_2[i, ])
      if (family_2 == "binomial") {
        ll2 <- ll2 + sum(y2i * eta2 - b_binom(eta2))
      } else if (family_2 == "poisson") {
        mu2 <- pmax(exp(eta2), clip_mu)
        ll2 <- ll2 + sum(y2i * eta2 - mu2)
        if (include_const) ll2 <- ll2 - sum(lfactorial(y2i))
      } else {
        ll2 <- ll2 + sum(y2i * eta2 - 0.5 * eta2^2)
      }
    }
  }

  w1 * ll1 + w2 * ll2
}

auto_pi_pearson_2src <- function (x_1, x_2, y_1, y_2, params,
                                 family_1, family_2,
                                 clip_prob = 1e-6, clip_mu = 1e-12,
                                 eps = 1e-8,
                                 method = c("mean", "trimmed", "winsor", "median"),
                                 trim = 0.1,
                                 active_sources = c(TRUE, TRUE)) {
  method <- match.arg(method)

  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  # Skip adaptive weighting for a single active source.
  if (identical(active_sources, c(TRUE, FALSE))) {
    return(list(
      phi = c(NA_real_, NA_real_),
      pi = c(1, 0),
      w = c(1, 0),
      method = method,
      trim = trim
    ))
  }
  if (identical(active_sources, c(FALSE, TRUE))) {
    return(list(
      phi = c(NA_real_, NA_real_),
      pi = c(0, 1),
      w = c(0, 1),
      method = method,
      trim = trim
    ))
  }

  mus <- mu_hat_2src(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1, family_2 = family_2,
    clip_prob = clip_prob, clip_mu = clip_mu,
    active_sources = active_sources
  )
  mu1 <- mus$mu_1
  mu2 <- mus$mu_2

  Vfun <- function (mu, fam) {
    switch(fam,
           gaussian = matrix(1, nrow(mu), ncol(mu)),
           poisson  = pmax(mu, eps),
           binomial = pmax(mu * (1 - mu), eps))
  }

  r2_1 <- as.vector((y_1 - mu1)^2 / Vfun(mu1, family_1))
  r2_2 <- as.vector((y_2 - mu2)^2 / Vfun(mu2, family_2))

  agg <- function (v) {
    v <- v[is.finite(v)]
    if (!length(v)) return(NA_real_)
    if (method == "mean") return(mean(v))
    if (method == "median") return(median(v))
    if (method == "trimmed") {
      tr <- max(0, min(0.49, trim))
      return(mean(v, trim = tr))
    }
    tr <- max(0, min(0.49, trim))
    qs <- as.numeric(stats::quantile(v, probs = c(tr, 1 - tr), names = FALSE, type = 7))
    v2 <- pmin(pmax(v, qs[1]), qs[2])
    mean(v2)
  }

  phi1 <- agg(r2_1)
  phi2 <- agg(r2_2)
  if (!is.finite(phi1) || phi1 <= 0) phi1 <- mean(r2_1[is.finite(r2_1)])
  if (!is.finite(phi2) || phi2 <= 0) phi2 <- mean(r2_2[is.finite(r2_2)])
  phi1 <- max(phi1, eps)
  phi2 <- max(phi2, eps)

  pi_raw <- c(1 / phi1, 1 / phi2)
  w <- pi_raw / sum(pi_raw)

  list(phi = c(phi1, phi2), pi = pi_raw, w = w, method = method, trim = trim)
}

adjusted_rand_index <- function (g1, g2) {
  g1 <- as.integer(g1)
  g2 <- as.integer(g2)
  N <- length(g1)
  stopifnot(length(g2) == N)

  if (N <= 1) return(NA_real_)

  # Recode labels consecutively before comparing partitions.
  g1 <- as.integer(factor(g1))
  g2 <- as.integer(factor(g2))

  tab <- table(g1, g2)
  a <- rowSums(tab)
  b <- colSums(tab)

  choose2 <- function (x) {
    x <- as.numeric(x)
    ifelse(x >= 2, x * (x - 1) / 2, 0)
  }

  sum_nij <- sum(choose2(tab))
  sum_a   <- sum(choose2(a))
  sum_b   <- sum(choose2(b))
  total_pairs <- choose2(N)

  if (total_pairs <= 0) return(NA_real_)

  expected_index <- sum_a * sum_b / total_pairs
  max_index <- 0.5 * (sum_a + sum_b)
  denom <- max_index - expected_index

  # Guard against degenerate partitions.
  if (!is.finite(denom) || abs(denom) < 1e-12) {
    return(ifelse(identical(as.integer(g1), as.integer(g2)), 1, 0))
  }

  ari <- (sum_nij - expected_index) / denom

  # Protect the numerical range.
  ari <- max(min(ari, 1), -1)
  return(ari)
}

# ============================================================
# Projection distance between subspaces.
# ============================================================
proj_dist <- function (A, B) {
  A <- as.matrix(A)
  B <- as.matrix(B)

  if (nrow(A) != nrow(B)) stop("A and B must have the same number of rows.")

  rA <- ncol(A)
  rB <- ncol(B)

  if (rA == 0 && rB == 0) return(0)
  if (rA == 0 || rB == 0) return(1)

  QA <- qr.Q(qr(A))
  QB <- qr.Q(qr(B))

  PA <- QA %*% t(QA)
  PB <- QB %*% t(QB)

  denom <- sqrt(rA + rB)
  d <- norm(PA - PB, type = "F") / denom

  d <- max(min(d, 1), 0)
  return(d)
}

# ============================================================
# Match the two partitions by maximizing group overlap.
# perm[j] is the second fold's group matched to group j in the first fold.
# ============================================================
match_groups_hungarian <- function (g1, g2, K) {
  if (!requireNamespace("clue", quietly = TRUE)) {
    stop("Package 'clue' is required. Please install.packages('clue').")
  }

  g1 <- as.integer(g1)
  g2 <- as.integer(g2)

  tab <- table(
    factor(g1, levels = 1:K),
    factor(g2, levels = 1:K)
  )

  sol <- clue::solve_LSAP(tab, maximum = TRUE)
  perm <- as.integer(sol)   # fold1 group j matches fold2 group perm[j]
  return(perm)
}

# ============================================================
# Distance between common loading spaces.
# ============================================================
common_loading_distance <- function (par1, par2, active_sources = c(TRUE, TRUE)) {
  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  d_vec <- c()
  if (active_sources[1]) {
    d_vec <- c(d_vec, proj_dist(par1$lambda_1c, par2$lambda_1c))
  }
  if (active_sources[2]) {
    d_vec <- c(d_vec, proj_dist(par1$lambda_2c, par2$lambda_2c))
  }

  mean(d_vec)
}

# ============================================================
# Distance between group-specific loading spaces.
# ============================================================
group_loading_distance <- function (par1, par2, perm,
                                   min_overlap = 2L,
                                   active_sources = c(TRUE, TRUE)) {
  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  K <- length(perm)

  d_group <- rep(NA_real_, K)
  overlap_sizes <- integer(K)

  for (j in 1:K) {
    j2 <- perm[j]

    Ij <- which(as.integer(par1$g) == j & as.integer(par2$g) == j2)
    overlap_sizes[j] <- length(Ij)

    if (length(Ij) < min_overlap) next

    d_vec <- c()

    if (active_sources[1]) {
      L11 <- par1$lambda_1_list[[j]][Ij, , drop = FALSE]
      L21 <- par2$lambda_1_list[[j2]][Ij, , drop = FALSE]
      d_vec <- c(d_vec, proj_dist(L11, L21))
    }

    if (active_sources[2]) {
      L12 <- par1$lambda_2_list[[j]][Ij, , drop = FALSE]
      L22 <- par2$lambda_2_list[[j2]][Ij, , drop = FALSE]
      d_vec <- c(d_vec, proj_dist(L12, L22))
    }

    d_group[j] <- mean(d_vec, na.rm = TRUE)
  }

  ok <- is.finite(d_group) & overlap_sizes >= min_overlap

  if (!any(ok)) {
    return(list(
      Dg = 0,
      d_group = d_group,
      overlap_sizes = overlap_sizes
    ))
  }

  w <- overlap_sizes[ok] / sum(overlap_sizes[ok])
  Dg <- sum(w * d_group[ok])

  list(
    Dg = Dg,
    d_group = d_group,
    overlap_sizes = overlap_sizes
  )
}

# ============================================================
# Combined measure of loading stability.
# ============================================================
lambda_stability_distance <- function (par1, par2,
                                      omega_c = 0.5,
                                      min_overlap = 2L,
                                      active_sources = c(TRUE, TRUE)) {
  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) stop("active_sources must have length 2.")
  if (!any(active_sources)) stop("At least one source must be active.")

  r_vec1 <- vapply(par1$lambda_1_list, ncol, integer(1))
  r_vec2 <- vapply(par2$lambda_1_list, ncol, integer(1))

  if (length(r_vec1) != length(r_vec2)) {
    stop("par1 and par2 have different numbers of groups.")
  }

  if (!all(r_vec1 == r_vec2)) {
    stop("The group-specific dimensions differ between the two folds.")
  }

  perm <- match_groups_hungarian(par1$g, par2$g, max(par1$g))

  Dc <- common_loading_distance(par1, par2, active_sources = active_sources)

  g_obj <- group_loading_distance(
    par1, par2, perm,
    min_overlap = min_overlap,
    active_sources = active_sources
  )

  Dg <- g_obj$Dg
  Dlambda <- omega_c * Dc + (1 - omega_c) * Dg

  list(
    Dlambda = Dlambda,
    Dc = Dc,
    Dg = Dg,
    perm = perm,
    d_group = g_obj$d_group,
    overlap_sizes = g_obj$overlap_sizes
  )
}

# ============================================================
# Convert each candidate rank specification to a vector of length K.
# ============================================================
normalize_r_values <- function (r_spec, K_cand) {
  if (length(r_spec) == 1L) {
    r_vals <- rep(as.integer(r_spec), K_cand)
  } else if (length(r_spec) == K_cand) {
    r_vals <- as.integer(r_spec)
  } else {
    stop(sprintf(
      "Invalid r specification: length(r_spec) = %d, but K = %d. ",
      length(r_spec), K_cand
    ))
  }

  if (any(!is.finite(r_vals)) || any(r_vals < 0)) {
    stop("r_values must be finite nonnegative integers.")
  }

  r_vals
}

# Format the ranks for printing and file output.
r_values_to_label <- function (r_vals) {
  paste(r_vals, collapse = "-")
}


# ============================================================
# 2. Initialization
# ============================================================
Initialization <- function (
    x_1, x_2, y_1, y_2,
    group_number,
    rc,
    r_values,
    family_1 = c("binomial", "poisson", "gaussian"),
    family_2 = c("gaussian", "poisson", "binomial"),
    active_sources = c(TRUE, TRUE),
    initial_groups = NULL
) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  y_1 <- as.matrix(y_1)
  y_2 <- as.matrix(y_2)

  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) {
    stop("active_sources must have length 2.")
  }
  if (!any(active_sources)) {
    stop("At least one source must be active.")
  }

  N <- dim(x_1)[1]
  T <- dim(x_1)[2]
  stopifnot(
    dim(y_1)[1] == N, dim(y_1)[2] == T,
    dim(x_2)[1] == N, dim(x_2)[2] == T,
    dim(y_2)[1] == N, dim(y_2)[2] == T
  )

  p1 <- dim(x_1)[3]
  p2 <- dim(x_2)[3]

  K <- as.integer(group_number)
  stopifnot(length(K) == 1, K >= 1)

  if (!is.list(r_values)) r_values <- as.list(r_values)
  stopifnot(length(r_values) == K)

  n_active <- sum(active_sources)

  rc <- as.integer(rc)
  stopifnot(length(rc) == 1, rc >= 0, rc <= min(n_active * N, T))

  r_values <- lapply(r_values, function (x) as.integer(x))
  stopifnot(all(sapply(r_values, length) == 1))
  stopifnot(all(sapply(r_values, function (x) x >= 0)))

  scale_rows <- function (Y) {
    Y_std <- Y
    for (i in 1:nrow(Y_std)) {
      mu <- mean(Y_std[i, ], na.rm = TRUE)
      sdv <- sqrt(mean((Y_std[i, ] - mu)^2, na.rm = TRUE))
      if (!is.finite(sdv) || sdv < 1e-8) sdv <- 1
      Y_std[i, ] <- (Y_std[i, ] - mu) / sdv
    }
    Y_std
  }

  # ----------------------------------------------------------
  # 1. Use only active sources for the initial partition.
  # ----------------------------------------------------------
  y1_clu <- scale_rows(y_1)
  y2_clu <- scale_rows(y_2)

  clu_mat <- if (all(active_sources)) {
    cbind(y1_clu, y2_clu)
  } else if (active_sources[1]) {
    y1_clu
  } else {
    y2_clu
  }

  if (is.null(initial_groups)) {
    g <- kmeans(clu_mat, centers = K, nstart = 50)$cluster
  } else {
    g <- as.integer(initial_groups)
    stopifnot(length(g) == N, all(g %in% seq_len(K)), all(tabulate(g, nbins = K) > 0L))
  }

  # ----------------------------------------------------------
  # 2. Fit regressions for active sources and set the other coefficients to zero.
  # ----------------------------------------------------------
  beta_1 <- matrix(0, N, p1)
  beta_2 <- matrix(0, N, p2)

  fam_1 <- switch(
    family_1,
    gaussian = gaussian(link = "identity"),
    poisson  = poisson(link = "log"),
    binomial = binomial(link = "logit")
  )
  fam_2 <- switch(
    family_2,
    gaussian = gaussian(link = "identity"),
    poisson  = poisson(link = "log"),
    binomial = binomial(link = "logit")
  )

  get_Xi <- function (X, i, p) {
    Xi <- X[i, , ]
    Xi <- matrix(Xi, nrow = T, ncol = p)
    storage.mode(Xi) <- "double"
    Xi
  }

  for (i in 1:N) {
    if (active_sources[1]) {
      X1_i <- get_Xi(x_1, i, p1)
      if (family_1 == "gaussian") {
        # Only intervention: training-block Gaussian ridge beta initialization.
        beta_1[i, ] <- as.numeric(solve(
          crossprod(X1_i) + diag(0.01, p1),
          crossprod(X1_i, as.numeric(y_1[i, ]))))
      } else {
        fit1 <- try(
          suppressWarnings(
            glm.fit(
              x = X1_i,
              y = as.numeric(y_1[i, ]),
              family = fam_1,
              intercept = FALSE
            )
          ),
          silent = TRUE
        )
        beta_1[i, ] <- if (inherits(fit1, "try-error") || anyNA(fit1$coefficients)) {
          rep(0, p1)
        } else {
          unname(as.numeric(fit1$coefficients))
        }
      }
    }

    if (active_sources[2]) {
      X2_i <- get_Xi(x_2, i, p2)
      if (family_2 == "gaussian") {
        # Only intervention: training-block Gaussian ridge beta initialization.
        beta_2[i, ] <- as.numeric(solve(
          crossprod(X2_i) + diag(0.01, p2),
          crossprod(X2_i, as.numeric(y_2[i, ]))))
      } else {
        fit2 <- try(
          suppressWarnings(
            glm.fit(
              x = X2_i,
              y = as.numeric(y_2[i, ]),
              family = fam_2,
              intercept = FALSE
            )
          ),
          silent = TRUE
        )
        beta_2[i, ] <- if (inherits(fit2, "try-error") || anyNA(fit2$coefficients)) {
          rep(0, p2)
        } else {
          unname(as.numeric(fit2$coefficients))
        }
      }
    }
  }

  inv_link <- function (eta, family) {
    out <- switch(
      family,
      gaussian = eta,
      poisson  = exp(eta),
      binomial = 1 / (1 + exp(-eta))
    )
    if (family == "poisson")  out <- pmin(pmax(out, 0), 1e12)
    if (family == "binomial") out <- pmin(pmax(out, 1e-6), 1 - 1e-6)
    out
  }

  # ----------------------------------------------------------
  # 3. Set inactive-source residuals to zero.
  # ----------------------------------------------------------
  y_1_r <- matrix(0, N, T)
  y_2_r <- matrix(0, N, T)

  for (i in 1:N) {
    if (active_sources[1]) {
      X1_i <- get_Xi(x_1, i, p1)
      eta_1 <- as.vector(X1_i %*% as.numeric(beta_1[i, ]))
      mu_1  <- inv_link(eta_1, family_1)
      y_1_r[i, ] <- y_1[i, ] - mu_1
    }

    if (active_sources[2]) {
      X2_i <- get_Xi(x_2, i, p2)
      eta_2 <- as.vector(X2_i %*% as.numeric(beta_2[i, ]))
      mu_2  <- inv_link(eta_2, family_2)
      y_2_r[i, ] <- y_2[i, ] - mu_2
    }
  }

  stack_active_rows <- function (A1, A2, active_sources) {
    if (all(active_sources)) {
      rbind(A1, A2)
    } else if (active_sources[1]) {
      A1
    } else {
      A2
    }
  }

  # ----------------------------------------------------------
  # 4. Initialize common factors from active-source residuals.
  # ----------------------------------------------------------
  if (rc > 0) {
    y_r <- stack_active_rows(y_1_r, y_2_r, active_sources)
    svd_c <- svd(y_r)

    lambda_1c <- matrix(0, N, rc)
    lambda_2c <- matrix(0, N, rc)

    row_ptr <- 1L
    if (active_sources[1]) {
      lambda_1c <- svd_c$u[row_ptr:(row_ptr + N - 1L), 1:rc, drop = FALSE]
      row_ptr <- row_ptr + N
    }
    if (active_sources[2]) {
      lambda_2c <- svd_c$u[row_ptr:(row_ptr + N - 1L), 1:rc, drop = FALSE]
    }

    f_c <- svd_c$v[, 1:rc, drop = FALSE] %*%
      diag(svd_c$d[1:rc], nrow = rc, ncol = rc)

    if (active_sources[1]) {
      y_1_r <- y_1_r - lambda_1c %*% t(f_c)
    }
    if (active_sources[2]) {
      y_2_r <- y_2_r - lambda_2c %*% t(f_c)
    }
  } else {
    lambda_1c <- matrix(0, N, 0)
    lambda_2c <- matrix(0, N, 0)
    f_c <- matrix(0, T, 0)
  }

  # ----------------------------------------------------------
  # 5. Initialize group factors from active-source residuals.
  # ----------------------------------------------------------
  f_list        <- vector("list", K)
  lambda_1_list <- vector("list", K)
  lambda_2_list <- vector("list", K)

  for (j in 1:K) {
    idxj <- which(g == j)
    nj   <- length(idxj)
    rj   <- as.integer(r_values[[j]])

    if (nj == 0) {
      f_list[[j]]        <- matrix(0, T, rj)
      lambda_1_list[[j]] <- matrix(0, N, rj)
      lambda_2_list[[j]] <- matrix(0, N, rj)

    } else if (rj == 0) {
      f_list[[j]]        <- matrix(0, T, 0)
      lambda_1_list[[j]] <- matrix(0, N, 0)
      lambda_2_list[[j]] <- matrix(0, N, 0)

    } else {
      if (rj > min(n_active * nj, T)) {
        stop(sprintf(
          "r_values[[%d]] = %d exceeds feasible rank bound under active_sources.",
          j, rj
        ))
      }

      y_rj <- stack_active_rows(
        y_1_r[idxj, , drop = FALSE],
        y_2_r[idxj, , drop = FALSE],
        active_sources
      )

      svd_j <- svd(y_rj)
      f_j <- svd_j$v[, 1:rj, drop = FALSE] %*%
        diag(svd_j$d[1:rj], nrow = rj, ncol = rj)
      f_list[[j]] <- f_j

      lambda_1_j <- matrix(0, N, rj)
      lambda_2_j <- matrix(0, N, rj)

      row_ptr <- 1L
      if (active_sources[1]) {
        lambda_1_j[idxj, ] <- svd_j$u[row_ptr:(row_ptr + nj - 1L), 1:rj, drop = FALSE]
        row_ptr <- row_ptr + nj
      }
      if (active_sources[2]) {
        lambda_2_j[idxj, ] <- svd_j$u[row_ptr:(row_ptr + nj - 1L), 1:rj, drop = FALSE]
      }

      lambda_1_list[[j]] <- lambda_1_j
      lambda_2_list[[j]] <- lambda_2_j
    }
  }

  list(
    g = g,
    beta_1 = beta_1,
    beta_2 = beta_2,
    lambda_1c = lambda_1c,
    lambda_2c = lambda_2c,
    f_c = f_c,
    f_list = f_list,
    lambda_1_list = lambda_1_list,
    lambda_2_list = lambda_2_list,
    r_list = r_values,
    rc = rc,
    K = K
  )
}


# ============================================================
# 3. Update wrappers
# ============================================================
Update_group <- function (x_1, x_2, y_1, y_2, params,
                         family_1 = c("binomial", "poisson", "gaussian"),
                         family_2 = c("gaussian", "poisson", "binomial"),
                         include_const = FALSE,
                         weights = c(0.5, 0.5)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)
  y_1 <- as.matrix(y_1)
  y_2 <- as.matrix(y_2)
  Update_group_cpp(x_1, x_2, y_1, y_2,
                   params = params,
                   family_1 = family_1,
                   family_2 = family_2,
                   include_const = include_const,
                   weights = weights)
}

Update_beta <- function (x_1, x_2, y_1, y_2, params,
                        family_1 = c("binomial", "poisson", "gaussian"),
                        family_2 = c("gaussian", "poisson", "binomial"),
                        lambda_reg = 0.01,
                        use_weights = TRUE,
                        weights = c(1, 1)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  y_1 <- as.matrix(y_1)
  y_2 <- as.matrix(y_2)

  dx1 <- dim(x_1)
  dx2 <- dim(x_2)

  stopifnot(length(dx1) == 3L, length(dx2) == 3L)
  stopifnot(dx1[1] == nrow(y_1), dx1[2] == ncol(y_1))
  stopifnot(dx2[1] == nrow(y_2), dx2[2] == ncol(y_2))
  stopifnot(dx1[1] == dx2[1], dx1[2] == dx2[2])

  stopifnot(all(dim(params$beta_1) == c(dx1[1], dx1[3])))
  stopifnot(all(dim(params$beta_2) == c(dx2[1], dx2[3])))
  stopifnot(nrow(params$f_c) == dx1[2])
  stopifnot(length(params$g) == dx1[1])

  Update_beta_cpp(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1,
    family_2 = family_2,
    lambda_reg = lambda_reg,
    use_weights = use_weights,
    weights = weights
  )
}

Update_fc <- function (x_1, x_2, y_1, y_2, params,
                      family_1 = c("gaussian", "binomial", "binary", "poisson"),
                      family_2 = c("gaussian", "binomial", "binary", "poisson"),
                      ridge = 0,
                      use_weights = TRUE,
                      weights = c(1, 1)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  y_1 <- as.matrix(y_1)
  y_2 <- as.matrix(y_2)

  dx1 <- dim(x_1)
  dx2 <- dim(x_2)

  stopifnot(length(dx1) == 3L, length(dx2) == 3L)
  stopifnot(dx1[1] == nrow(y_1), dx1[2] == ncol(y_1))
  stopifnot(dx2[1] == nrow(y_2), dx2[2] == ncol(y_2))
  stopifnot(dx1[1] == dx2[1], dx1[2] == dx2[2])

  stopifnot(nrow(params$beta_1) == dx1[1], ncol(params$beta_1) == dx1[3])
  stopifnot(nrow(params$beta_2) == dx2[1], ncol(params$beta_2) == dx2[3])
  stopifnot(nrow(params$f_c) == dx1[2])
  stopifnot(length(params$g) == dx1[1])

  if (family_1 %in% c("binomial", "binary")) stopifnot(all(y_1 %in% c(0, 1)))
  if (family_2 %in% c("binomial", "binary")) stopifnot(all(y_2 %in% c(0, 1)))
  if (family_1 == "poisson") stopifnot(all(y_1 >= 0))
  if (family_2 == "poisson") stopifnot(all(y_2 >= 0))

  Update_fc_cpp(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1,
    family_2 = family_2,
    ridge = ridge,
    use_weights = use_weights,
    weights = weights
  )
}

Update_lambda_c <- function (x_1, x_2, y_1, y_2, params,
                            family_1 = c("binomial", "poisson", "gaussian"),
                            family_2 = c("gaussian", "poisson", "binomial"),
                            ridge = 1e-6,
                            use_weights = TRUE,
                            weights = c(1, 1)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  Update_lambda_c_cpp(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1,
    family_2 = family_2,
    ridge = ridge,
    use_weights = use_weights,
    weights = weights
  )
}

Update_fj <- function (x_1, x_2, y_1, y_2, params,
                      family_1 = c("gaussian", "binomial", "binary", "poisson"),
                      family_2 = c("gaussian", "binomial", "binary", "poisson"),
                      ridge = 0,
                      use_weights = TRUE,
                      weights = c(1, 1)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  y_1 <- as.matrix(y_1)
  y_2 <- as.matrix(y_2)

  dx1 <- dim(x_1)
  dx2 <- dim(x_2)

  stopifnot(length(dx1) == 3L, length(dx2) == 3L)
  stopifnot(dx1[1] == nrow(y_1), dx1[2] == ncol(y_1))
  stopifnot(dx2[1] == nrow(y_2), dx2[2] == ncol(y_2))
  stopifnot(dx1[1] == dx2[1], dx1[2] == dx2[2])

  stopifnot(nrow(params$beta_1) == dx1[1], ncol(params$beta_1) == dx1[3])
  stopifnot(nrow(params$beta_2) == dx2[1], ncol(params$beta_2) == dx2[3])
  stopifnot(nrow(params$f_c) == dx1[2])
  stopifnot(length(params$g) == dx1[1])

  if (family_1 %in% c("binomial", "binary")) stopifnot(all(y_1 %in% c(0, 1)))
  if (family_2 %in% c("binomial", "binary")) stopifnot(all(y_2 %in% c(0, 1)))
  if (family_1 == "poisson") stopifnot(all(y_1 >= 0))
  if (family_2 == "poisson") stopifnot(all(y_2 >= 0))

  Update_fj_cpp(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1,
    family_2 = family_2,
    ridge = ridge,
    use_weights = use_weights,
    weights = weights
  )
}

Update_lambda_j <- function (x_1, x_2, y_1, y_2, params,
                            family_1 = c("binomial", "poisson", "gaussian"),
                            family_2 = c("gaussian", "poisson", "binomial"),
                            lambda_reg = 1e-4,
                            use_weights = TRUE,
                            weights = c(1, 1)) {
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)

  Update_lambda_j_cpp(
    x_1, x_2, y_1, y_2, params,
    family_1 = family_1,
    family_2 = family_2,
    lambda_reg = lambda_reg,
    use_weights = use_weights,
    weights = weights
  )
}


# ============================================================
# 4. Fit a single block of periods
# ============================================================
fit_on_block_real <- function (x_1, x_2, y_1, y_2,
                              t_idx,
                              K_cand, rc_cand, r_cand,
                              family_1 = "gaussian",
                              family_2 = "gaussian",
                              max_iter = 50L,
                              tol = 1e-4,
                              verbose = FALSE,
                              active_sources = c(TRUE, TRUE),
                              init_params = NULL,
                              fixed_weights = c(0.5, 0.5),
                              initial_groups = NULL,
                              stable_rounds = 3L, min_updates = 10L) {
  xb1 <- x_1[, t_idx, , drop = FALSE]
  xb2 <- x_2[, t_idx, , drop = FALSE]
  yb1 <- y_1[, t_idx, drop = FALSE]
  yb2 <- y_2[, t_idx, drop = FALSE]

  active_sources <- as.logical(active_sources)
  if (length(active_sources) != 2L) {
    stop("active_sources must have length 2.")
  }
  if (!any(active_sources)) {
    stop("At least one source must be active.")
  }

  # ----------------------------------------------------------
  # Coerce the candidate ranks to an integer vector of length K_cand.
  # Accepted forms
  #   1. A scalar repeated for each group
  #   2. A vector of group-specific ranks
  #   3. A list of group-specific ranks
  # ----------------------------------------------------------
  normalize_r_cand <- function (r_cand, K_cand) {
    if (is.list(r_cand)) {
      r_vec <- unlist(r_cand, use.names = FALSE)
    } else {
      r_vec <- as.vector(r_cand)
    }

    if (length(r_vec) == 1L) {
      r_vec <- rep(r_vec, K_cand)
    }

    r_vec <- as.integer(r_vec)

    if (length(r_vec) != K_cand) {
      stop(sprintf("r_cand must have length 1 or K_cand=%d.", K_cand))
    }
    if (any(!is.finite(r_vec)) || any(r_vec < 0)) {
      stop("Each entry of r_cand must be a finite nonnegative integer.")
    }
    r_vec
  }

  r_vec <- normalize_r_cand(r_cand, K_cand)

  params_try <- Initialization(
    xb1, xb2, yb1, yb2,
    group_number = K_cand,
    rc = rc_cand,
    r_values = as.list(r_vec),
    family_1 = family_1,
    family_2 = family_2,
    active_sources = active_sources,
    initial_groups = initial_groups
  )

  # ----------------------------------------------------------
  # Optional warm start
  # Use parameters from the highest-likelihood split as starting values.
  # A split and the full sample have different time dimensions.
  # Transfer only group labels, coefficients and loadings.
  # Estimate the factors again on the current time block.
  # ----------------------------------------------------------
  init_mode <- "fresh"
  if (!is.null(init_params)) {
    N_block <- dim(xb1)[1]

    if (!is.null(init_params$g) && length(init_params$g) == N_block) {
      params_try$g <- as.integer(init_params$g)
    }

    if (!is.null(init_params$beta_1) &&
        all(dim(as.matrix(init_params$beta_1)) == dim(as.matrix(params_try$beta_1)))) {
      params_try$beta_1 <- as.matrix(init_params$beta_1)
    }
    if (!is.null(init_params$beta_2) &&
        all(dim(as.matrix(init_params$beta_2)) == dim(as.matrix(params_try$beta_2)))) {
      params_try$beta_2 <- as.matrix(init_params$beta_2)
    }

    if (!is.null(init_params$lambda_1c) &&
        all(dim(as.matrix(init_params$lambda_1c)) == dim(as.matrix(params_try$lambda_1c)))) {
      params_try$lambda_1c <- as.matrix(init_params$lambda_1c)
    }
    if (!is.null(init_params$lambda_2c) &&
        all(dim(as.matrix(init_params$lambda_2c)) == dim(as.matrix(params_try$lambda_2c)))) {
      params_try$lambda_2c <- as.matrix(init_params$lambda_2c)
    }

    if (!is.null(init_params$lambda_1_list) &&
        length(init_params$lambda_1_list) >= K_cand) {
      for (j in seq_len(K_cand)) {
        if (!is.null(init_params$lambda_1_list[[j]]) &&
            all(dim(as.matrix(init_params$lambda_1_list[[j]])) ==
                dim(as.matrix(params_try$lambda_1_list[[j]])))) {
          params_try$lambda_1_list[[j]] <- as.matrix(init_params$lambda_1_list[[j]])
        }
      }
    }

    if (!is.null(init_params$lambda_2_list) &&
        length(init_params$lambda_2_list) >= K_cand) {
      for (j in seq_len(K_cand)) {
        if (!is.null(init_params$lambda_2_list[[j]]) &&
            all(dim(as.matrix(init_params$lambda_2_list[[j]])) ==
                dim(as.matrix(params_try$lambda_2_list[[j]])))) {
          params_try$lambda_2_list[[j]] <- as.matrix(init_params$lambda_2_list[[j]])
        }
      }
    }

    init_mode <- "warm_start_from_best_split"
  }

  # CV revision: one fixed source-weight vector for every candidate.
  pi_vec <- resolve_effective_weights(active_sources, fixed_weights)

  # Separate source activation from adaptive weighting.
  w_eff <- resolve_effective_weights(active_sources, pi_vec)

  # Recompute factors for a warm start on the current time block.
  # This keeps their dimensions consistent with the observations.
  if (!is.null(init_params)) {
    tmp <- try(
      Update_fc(
        xb1, xb2, yb1, yb2, params_try,
        family_1 = family_1,
        family_2 = family_2,
        weights = w_eff,
        ridge = 1e-4
      ),
      silent = TRUE
    )
    if (!inherits(tmp, "try-error")) params_try <- tmp

    tmp <- try(
      Update_fj(
        xb1, xb2, yb1, yb2, params_try,
        family_1 = family_1,
        family_2 = family_2,
        weights = w_eff
      ),
      silent = TRUE
    )
    if (!inherits(tmp, "try-error")) params_try <- tmp
  }

  old_l <- -Inf
  new_l <- loglikelihood_2src(
    xb1, xb2, yb1, yb2, params_try,
    family_1 = family_1,
    family_2 = family_2,
    pi = w_eff,
    include_const = FALSE,
    active_sources = active_sources
  )

  iter <- 1L; converged <- FALSE; stable_count <- 0L; small_count <- 0L
  delta_per_obs <- Inf; changed <- NA_integer_
  objective_decreases <- 0L
  trace <- list(data.frame(iter = 1L, loglik = new_l, delta_per_obs = NA_real_, changed = NA_integer_,
    group_sizes = paste(tabulate(params_try$g, nbins = K_cand), collapse = '-')))
  while (iter < max_iter && is.finite(new_l)) {
    iter <- iter + 1L
    old_l <- new_l
    old_g <- params_try$g

    params_try <- Update_beta(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      weights = w_eff
    )

    params_try <- Update_fc(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      weights = w_eff,
      ridge = 1e-4
    )

    params_try <- Update_fj(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      weights = w_eff
    )

    params_try <- Update_lambda_c(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      weights = w_eff,
      ridge = 1e-6
    )

    params_try <- Update_lambda_j(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      weights = w_eff
    )

    params_try <- Update_group(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      include_const = FALSE,
      weights = w_eff
    )

    new_l <- loglikelihood_2src(
      xb1, xb2, yb1, yb2, params_try,
      family_1 = family_1,
      family_2 = family_2,
      pi = w_eff,
      include_const = FALSE,
      active_sources = active_sources
    )

    delta_per_obs <- abs(new_l - old_l) / (nrow(yb1) * ncol(yb1))
    changed <- sum(params_try$g != old_g)
    stable_count <- if (changed == 0L) stable_count + 1L else 0L
    small_count <- if (is.finite(delta_per_obs) && delta_per_obs < tol) small_count + 1L else 0L
    if (is.finite(new_l) && new_l < old_l - 1e-8) objective_decreases <- objective_decreases + 1L
    trace[[length(trace) + 1L]] <- data.frame(iter = iter, loglik = new_l,
      delta_per_obs = delta_per_obs, changed = changed,
      group_sizes = paste(tabulate(params_try$g, nbins = K_cand), collapse = '-'))
    converged <- is.finite(new_l) && iter - 1L >= min_updates &&
      stable_count >= stable_rounds && small_count >= stable_rounds
    if (verbose) {
      cat(sprintf(
        "    iter=%d, loglik=%.6f, r=(%s), init=%s, active_sources=(%d,%d), weights=(%.4f, %.4f)\n",
        iter, new_l, paste(r_vec, collapse = "-"), init_mode,
        as.integer(active_sources[1]), as.integer(active_sources[2]),
        w_eff[1], w_eff[2]
      ))
    }
    if (converged) break
  }

  list(
    params = params_try,
    converged = converged,
    stop_reason = if (converged) 'converged' else if (!is.finite(new_l)) 'nonfinite' else 'iteration_limit',
    final_delta_per_obs = delta_per_obs,
    stable_group_rounds = stable_count,
    objective_decreases = objective_decreases,
    trace = do.call(rbind, trace),
    loglik = new_l,
    iter = iter,
    weights = w_eff,
    pi_raw = pi_vec,
    init_mode = init_mode,
    active_sources = active_sources
  )
}


# ============================================================
# 5. Legacy stability helpers
# The blocked CV driver uses held-out errors for selection.
# See scripts/blocked_cv/run.py for the active scoring routine.
