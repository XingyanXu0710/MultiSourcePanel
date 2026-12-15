# Generate a shared panel for the five source combinations.
# The runner passes source_corr from the configuration to gen_data().

exp_safe_R <- function(z, zmax = 700) exp(pmin(z, zmax))

mode_weights <- function(mode) {
  z <- switch(
    mode,
    binary = c(1, 0, 0),
    gaussian = c(0, 1, 0),
    binary_gaussian = c(1, 1, 0),
    gaussian_gaussian = c(0, 1, 1),
    all = c(1, 1, 1),
    three_source = c(1, 1, 1),
    binary_gaussian_gaussian = c(1, 1, 1),
    stop('Unknown source mode: ', mode)
  )
  z / sum(z)
}

gen_data <- function(N, T, seed, source_corr = 0.2) {
  stopifnot(
    length(N) == 1L,
    length(T) == 1L,
    N >= 6L,
    T >= 3L,
    N == as.integer(N),
    T == as.integer(T),
    N %% 3L == 0L
  )
  z <- gen_panel_data3(
    N = N,
    T = T,
    p1 = 2L,
    p2 = 2L,
    p3 = 2L,
    K = 3L,
    group_sizes = rep(N / 3L, 3L),
    rc = 2L,
    r_values = rep(2L, 3L),
    family_1 = 'binomial',
    family_2 = 'gaussian',
    family_3 = 'gaussian',
    sigma1 = 1,
    sigma2 = 2.5,
    sigma3 = 2.5,
    seed = seed,
    dgp = 'DGP2',
    rho = 0.2,
    a = 0.3,
    source_corr = source_corr,
    fc_dist = 'unif',
    beta_means1 = list(c(.3, .6), c(0, 0), c(-.3, -.9)),
    beta_means2 = list(c(.5, -1), c(1, 2), c(3, .1)),
    beta_means3 = list(c(1, .1), c(1.5, .5), c(.5, -.4)),
    beta_jitter1 = .1,
    beta_jitter2 = .1,
    beta_jitter3 = .1,
    lambda_group_mean = c(
      0.29999999999999999,
      0.59999999999999998,
      0.90000000000000002
    ),
    lambda_group_sd = 1,
    binary_common_scale = 1,
    binary_group_scale = 1,
    gaussian_common_scale = 1,
    lamc_min_3 = -1,
    lamc_max_3 = 1
  )
  z$families <- c('binomial', 'gaussian', 'gaussian')
  z$meta$intercept <- FALSE
  z$meta$covariates <- 'Two independent U(-1,1) regressors, centered and scaled over time within each unit-source pair; divisor T for variance.'
  z$meta$seed <- seed
  z
}

gen_panel_data3 <- function(
  N,
  T,
  p1,
  p2,
  p3,
  K,
  group_sizes,
  rc,
  r_values,

  family_1 = c("gaussian", "binomial", "poisson"),
  family_2 = c("gaussian", "binomial", "poisson"),
  family_3 = c("gaussian", "binomial", "poisson"),
  sigma1 = 1,
  sigma2 = 1,
  sigma3 = 1,

  seed = NULL,

  dgp = c("DGP1", "DGP2"),
  rho = 0.2,
  a = 0.3,

  source_corr = 0.2,

  fc_dist = c("unif", "norm"),
  lamc_min_1 = -1,
  lamc_max_1 = 1,
  lamc_min_2 = -1,
  lamc_max_2 = 1,
  lamc_min_3 = -1,
  lamc_max_3 = 1,

  binary_common_scale = 1,
  binary_group_scale = 1,
  gaussian_common_scale = 1,

  lambda_group_mean = NULL,
  lambda_group_sd = 1,
  lambda_group_mean_3 = NULL,
  lambda_group_sd_3 = NULL,

  # beta
  beta_means1 = NULL,
  beta_means2 = NULL,
  beta_means3 = NULL,
  beta_jitter1 = 0.1,
  beta_jitter2 = 0.1,
  beta_jitter3 = 0.1
) {
  if (!is.null(seed))
    set.seed(seed)
  family_1 <- match.arg(family_1)
  family_2 <- match.arg(family_2)
  family_3 <- match.arg(family_3)
  fc_dist <- match.arg(fc_dist)
  dgp <- match.arg(dgp)

  if (
    length(source_corr) != 1L ||
      !is.finite(source_corr) ||
      source_corr <= -0.5 ||
      source_corr >= 1
  ) {
    stop("source_corr must be a finite scalar in (-0.5, 1) for three sources.")
  }

  stopifnot(length(group_sizes) == K, sum(group_sizes) == N)
  stopifnot(length(r_values) == K)

  g <- rep(seq_len(K), times = group_sizes)
  idx_list <- split(seq_len(N), g)
  N_k <- group_sizes

  # Standardize both regressors over time for each unit.
  make_X_like_single <- function(N, T, p) {
    x <- array(runif(N * T * p, -1, 1), dim = c(N, T, p))
    for (i in 1:N) {
      for (j in 1:p) {
        v <- x[i, , j]
        m <- mean(v)
        s <- sqrt(mean((v - m)^2))
        if (!is.finite(s) || s < 1e-12)
          s <- 1.0
        x[i, , j] <- (v - m) / s
      }
    }
    # Retain both standardized regressors.
    x
  }
  x_1 <- make_X_like_single(N, T, p1)
  x_2 <- make_X_like_single(N, T, p2)
  x_3 <- make_X_like_single(N, T, p3)

  # Common factors and source-specific common loadings.
  if (rc > 0) {
    f_c <- if (fc_dist[1] == "unif") {
      matrix(runif(T * rc, -sqrt(3), sqrt(3)), T, rc)
    } else {
      matrix(rnorm(T * rc), T, rc)
    }
    lambda_1c <- binary_common_scale *
      matrix(runif(N * rc, lamc_min_1, lamc_max_1), N, rc)
    lambda_2c <- gaussian_common_scale *
      matrix(runif(N * rc, lamc_min_2, lamc_max_2), N, rc)
    lambda_3c <- matrix(runif(N * rc, lamc_min_3, lamc_max_3), N, rc)
  } else {
    f_c <- matrix(0, T, 0)
    lambda_1c <- matrix(0, N, 0)
    lambda_2c <- matrix(0, N, 0)
    lambda_3c <- matrix(0, N, 0)
  }

  # Group factors are shared. Each source has its own loadings.
  if (is.null(lambda_group_mean)) {
    lambda_group_mean <- seq(0.3, 0.9, length.out = K)
  }
  stopifnot(length(lambda_group_mean) == K)

  if (is.null(lambda_group_mean_3)) {
    lambda_group_mean_3 <- lambda_group_mean
  }
  if (is.null(lambda_group_sd_3)) {
    lambda_group_sd_3 <- lambda_group_sd
  }
  stopifnot(length(lambda_group_mean_3) == K)

  f_list <- vector("list", K)
  lambda_1_list <- vector("list", K)
  lambda_2_list <- vector("list", K)
  lambda_3_list <- vector("list", K)

  for (j in 1:K) {
    rj <- r_values[j]

    if (rj > 0) {
      f_list[[j]] <- matrix(rnorm(T * rj), T, rj)

      mu_j_12 <- lambda_group_mean[j]
      mu_j_3 <- lambda_group_mean_3[j]

      lam1_j <- matrix(0, N, rj)
      lam2_j <- matrix(0, N, rj)
      lam3_j <- matrix(0, N, rj)

      lam1_j[idx_list[[j]], ] <- binary_group_scale *
        matrix(
          rnorm(N_k[j] * rj, mean = mu_j_12, sd = lambda_group_sd),
          N_k[j],
          rj
        )
      lam2_j[idx_list[[j]], ] <- matrix(
        rnorm(N_k[j] * rj, mean = mu_j_12, sd = lambda_group_sd),
        N_k[j],
        rj
      )

      lam3_j[idx_list[[j]], ] <- matrix(
        rnorm(N_k[j] * rj, mean = mu_j_3, sd = lambda_group_sd_3),
        N_k[j],
        rj
      )

      lambda_1_list[[j]] <- lam1_j
      lambda_2_list[[j]] <- lam2_j
      lambda_3_list[[j]] <- lam3_j
    } else {
      f_list[[j]] <- matrix(0, T, 0)
      lambda_1_list[[j]] <- matrix(0, N, 0)
      lambda_2_list[[j]] <- matrix(0, N, 0)
      lambda_3_list[[j]] <- matrix(0, N, 0)
    }
  }

  # Construct the unit coefficients around group-specific means.
  make_beta_means_single <- function(p, K) {
    base_list <- list(
      c(0.5, -1, rep(0, max(0, p - 2))),
      c(1, 2, rep(0, max(0, p - 2))),
      c(3, 0.1, rep(0, max(0, p - 2)))
    )
    lapply(1:K, function(j) base_list[[((j - 1) %% length(base_list)) + 1]])
  }
  if (is.null(beta_means1))
    beta_means1 <- make_beta_means_single(p1, K)
  if (is.null(beta_means2))
    beta_means2 <- make_beta_means_single(p2, K)
  if (is.null(beta_means3))
    beta_means3 <- make_beta_means_single(p3, K)

  beta_1 <- matrix(0, N, p1)
  beta_2 <- matrix(0, N, p2)
  beta_3 <- matrix(0, N, p3)

  for (j in 1:K) {
    bmu1 <- beta_means1[[j]]
    bmu2 <- beta_means2[[j]]
    bmu3 <- beta_means3[[j]]

    jitter1 <- matrix(
      runif(N_k[j] * p1, -beta_jitter1, beta_jitter1),
      N_k[j],
      p1
    )
    jitter2 <- matrix(
      runif(N_k[j] * p2, -beta_jitter2, beta_jitter2),
      N_k[j],
      p2
    )
    jitter3 <- matrix(
      runif(N_k[j] * p3, -beta_jitter3, beta_jitter3),
      N_k[j],
      p3
    )

    beta_1[idx_list[[j]], ] <- matrix(
      rep(bmu1, each = N_k[j]),
      N_k[j],
      p1,
      byrow = FALSE
    ) +
      jitter1
    beta_2[idx_list[[j]], ] <- matrix(
      rep(bmu2, each = N_k[j]),
      N_k[j],
      p2,
      byrow = FALSE
    ) +
      jitter2
    beta_3[idx_list[[j]], ] <- matrix(
      rep(bmu3, each = N_k[j]),
      N_k[j],
      p3,
      byrow = FALSE
    ) +
      jitter3
  }

  # Generate correlated innovations with separable source and unit covariance.
  #   v_{m,it}=qlogis(Phi(z_{m,it})),
  #   y_{m,it}=I(eta_{m,it}+v_{m,it}>=0).
  gen_joint_latent_process <- function(
    N,
    T,
    dgp,
    rho,
    a,
    source_corr,
    spatial_perm = seq_len(N)
  ) {
    stopifnot(abs(rho) < 1, abs(a) < 1)
    stopifnot(length(spatial_perm) == N, setequal(spatial_perm, seq_len(N)))

    R_source <- matrix(source_corr, nrow = 3L, ncol = 3L)
    diag(R_source) <- 1
    eig_R <- eigen(R_source, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig_R) <= 1e-10) {
      stop("The source correlation matrix is not positive definite.")
    }

    if (dgp == "DGP1") {
      S <- diag(N)
    } else {
      S0 <- toeplitz(a^(0:(N - 1L)))
      S <- S0[spatial_perm, spatial_perm, drop = FALSE]
    }

    # Use lower triangular square roots.
    # L_S %*% t(L_S) = S, L_R %*% t(L_R) = R_source.
    L_S <- t(chol(S + 1e-10 * diag(N)))
    L_R <- t(chol(R_source))

    draw_innovation <- function() {
      Z <- matrix(rnorm(N * 3L), nrow = N, ncol = 3L)
      # N x 3 matrix with separable covariance R_source \otimes S.
      L_S %*% Z %*% t(L_R)
    }

    latent_raw <- array(0, dim = c(N, T, 3L))
    variance_time <- numeric(T)

    latent_raw[, 1L, ] <- draw_innovation()
    variance_time[1L] <- 1

    if (T >= 2L) {
      for (tt in 2L:T) {
        innovation_t <- draw_innovation()
        if (dgp == "DGP1") {
          latent_raw[, tt, ] <- innovation_t
          variance_time[tt] <- 1
        } else {
          # The AR recursion uses unscaled innovations.
          latent_raw[, tt, ] <-
            rho * latent_raw[, tt - 1L, ] + innovation_t
          variance_time[tt] <-
            rho^2 * variance_time[tt - 1L] + 1
        }
      }
    }

    # Use the theoretical marginal variance for the copula transformation.
    latent_std <- latent_raw
    for (m in 1:3) {
      latent_std[,, m] <- sweep(
        latent_raw[,, m, drop = FALSE][,, 1L],
        MARGIN = 2L,
        STATS = sqrt(variance_time),
        FUN = "/"
      )
    }

    latent_uniform <- pnorm(latent_std)
    latent_uniform <- pmin(pmax(latent_uniform, 1e-10), 1 - 1e-10)
    latent_logistic <- qlogis(latent_uniform)

    z_flat <- cbind(
      as.vector(latent_std[,, 1L]),
      as.vector(latent_std[,, 2L]),
      as.vector(latent_std[,, 3L])
    )
    logistic_gaussian_flat <- cbind(
      as.vector(latent_logistic[,, 1L]),
      as.vector(latent_raw[,, 2L]),
      as.vector(latent_raw[,, 3L])
    )

    list(
      latent_raw = latent_raw,
      latent_std = latent_std,
      latent_uniform = latent_uniform,
      latent_logistic = latent_logistic,
      variance_time = variance_time,
      S = S,
      R_source = R_source,
      gaussian_copula_corr_empirical = stats::cor(z_flat),
      latent_error_corr_empirical = stats::cor(logistic_gaussian_flat)
    )
  }

  spatial_perm <- if (dgp == "DGP2") sample.int(N) else seq_len(N)

  joint_latent <- gen_joint_latent_process(
    N = N,
    T = T,
    dgp = dgp,
    rho = rho,
    a = a,
    source_corr = source_corr,
    spatial_perm = spatial_perm
  )

  eps1 <- joint_latent$latent_raw[,, 1L]
  eps2 <- joint_latent$latent_raw[,, 2L]
  eps3 <- joint_latent$latent_raw[,, 3L]

  latent_uniform1 <- joint_latent$latent_uniform[,, 1L]
  latent_uniform2 <- joint_latent$latent_uniform[,, 2L]
  latent_uniform3 <- joint_latent$latent_uniform[,, 3L]

  latent_logistic1 <- joint_latent$latent_logistic[,, 1L]
  latent_logistic2 <- joint_latent$latent_logistic[,, 2L]
  latent_logistic3 <- joint_latent$latent_logistic[,, 3L]

  # Map the latent predictors to the active observation families.
  y_1 <- matrix(0, N, T)
  y_2 <- matrix(0, N, T)
  y_3 <- matrix(0, N, T)

  # Record conditional probabilities to diagnose saturation.
  prob_1_true <- if (family_1 == "binomial") matrix(NA_real_, N, T) else NULL

  for (i in 1:N) {
    grp <- g[i]
    rj <- r_values[grp]

    eta_fc1 <- if (rc > 0)
      as.numeric(f_c %*% matrix(lambda_1c[i, ], ncol = 1)) else
      rep(0, T)
    eta_fc2 <- if (rc > 0)
      as.numeric(f_c %*% matrix(lambda_2c[i, ], ncol = 1)) else
      rep(0, T)
    eta_fc3 <- if (rc > 0)
      as.numeric(f_c %*% matrix(lambda_3c[i, ], ncol = 1)) else
      rep(0, T)

    eta_fj1 <- if (rj > 0)
      as.numeric(f_list[[grp]] %*% matrix(lambda_1_list[[grp]][i, ], ncol = 1)) else
      rep(0, T)
    eta_fj2 <- if (rj > 0)
      as.numeric(f_list[[grp]] %*% matrix(lambda_2_list[[grp]][i, ], ncol = 1)) else
      rep(0, T)
    eta_fj3 <- if (rj > 0)
      as.numeric(f_list[[grp]] %*% matrix(lambda_3_list[[grp]][i, ], ncol = 1)) else
      rep(0, T)

    eta_xb1 <- as.numeric(x_1[i, , ] %*% beta_1[i, ])
    eta_xb2 <- as.numeric(x_2[i, , ] %*% beta_2[i, ])
    eta_xb3 <- as.numeric(x_3[i, , ] %*% beta_3[i, ])

    eta1 <- eta_xb1 + eta_fc1 + eta_fj1
    eta2 <- eta_xb2 + eta_fc2 + eta_fj2
    eta3 <- eta_xb3 + eta_fc3 + eta_fj3

    if (family_1 == "gaussian") {
      y_1[i, ] <- eta1 + sigma1 * eps1[i, ]
    } else if (family_1 == "binomial") {
      # Threshold the predictor plus a standard logistic disturbance.
      p1_true <- plogis(eta1)
      prob_1_true[i, ] <- p1_true
      y_1[i, ] <- as.integer(eta1 + latent_logistic1[i, ] >= 0)
    } else {
      mu1 <- pmax(exp_safe_R(eta1), 1e-12)
      y_1[i, ] <- qpois(latent_uniform1[i, ], lambda = mu1)
    }

    if (family_2 == "gaussian") {
      y_2[i, ] <- eta2 + sigma2 * eps2[i, ]
    } else if (family_2 == "binomial") {
      y_2[i, ] <- as.integer(eta2 + latent_logistic2[i, ] >= 0)
    } else {
      mu2 <- pmax(exp_safe_R(eta2), 1e-12)
      y_2[i, ] <- qpois(latent_uniform2[i, ], lambda = mu2)
    }

    if (family_3 == "gaussian") {
      y_3[i, ] <- eta3 + sigma3 * eps3[i, ]
    } else if (family_3 == "binomial") {
      y_3[i, ] <- as.integer(eta3 + latent_logistic3[i, ] >= 0)
    } else {
      mu3 <- pmax(exp_safe_R(eta3), 1e-12)
      y_3[i, ] <- qpois(latent_uniform3[i, ], lambda = mu3)
    }
  }

  # Summarize the binary probabilities.
  # extreme_05 = P(p < 0.05 or p > 0.95)
  # extreme_01 = P(p < 0.01 or p > 0.99)
  # mean_information = mean[p(1-p)]
  binary_prob_diag <- NULL
  if (!is.null(prob_1_true)) {
    summarize_prob <- function(pp) {
      pp <- as.numeric(pp)
      data.frame(
        q01 = as.numeric(quantile(pp, 0.01)),
        q05 = as.numeric(quantile(pp, 0.05)),
        median = median(pp),
        q95 = as.numeric(quantile(pp, 0.95)),
        q99 = as.numeric(quantile(pp, 0.99)),
        extreme_05 = mean(pp < 0.05 | pp > 0.95),
        extreme_01 = mean(pp < 0.01 | pp > 0.99),
        mean_information = mean(pp * (1 - pp))
      )
    }

    overall_diag <- summarize_prob(prob_1_true)
    by_group_diag <- do.call(
      rbind,
      lapply(seq_len(K), function(j) {
        out_j <- summarize_prob(prob_1_true[g == j, , drop = FALSE])
        out_j$group <- j
        out_j[, c("group", setdiff(names(out_j), "group")), drop = FALSE]
      })
    )

    binary_prob_diag <- list(
      overall = overall_diag,
      by_group = by_group_diag
    )
  }

  list(
    y_1 = y_1,
    y_2 = y_2,
    y_3 = y_3,
    x_1 = x_1,
    x_2 = x_2,
    x_3 = x_3,
    g = g,
    beta_1 = beta_1,
    beta_2 = beta_2,
    beta_3 = beta_3,
    f_c = f_c,
    lambda_1c = lambda_1c,
    lambda_2c = lambda_2c,
    lambda_3c = lambda_3c,
    f_list = f_list,
    lambda_1_list = lambda_1_list,
    lambda_2_list = lambda_2_list,
    lambda_3_list = lambda_3_list,
    r_list = as.list(r_values),
    meta = list(
      N = N,
      T = T,
      p1 = p1,
      p2 = p2,
      p3 = p3,
      K = K,
      group_sizes = group_sizes,
      rc = rc,
      r_values = r_values,
      family_1 = family_1,
      family_2 = family_2,
      family_3 = family_3,
      sigma1 = sigma1,
      sigma2 = sigma2,
      sigma3 = sigma3,
      dgp = dgp,
      rho = rho,
      a = a,
      source_corr = source_corr,
      R_source = joint_latent$R_source,
      spatial_perm = spatial_perm,
      ar_variance_time = joint_latent$variance_time,
      gaussian_copula_corr_empirical = joint_latent$gaussian_copula_corr_empirical,
      latent_error_corr_empirical = joint_latent$latent_error_corr_empirical,
      binary_latent_distribution = "standard logistic",
      binary_latent_rule = "y = I(eta + v >= 0)",
      binary_prob_diag = binary_prob_diag
    )
  )
}
