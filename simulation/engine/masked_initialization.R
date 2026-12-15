# Initialize regressions and factor spaces using the observed entries.

masked_initialization <-
  function(
    observed,
    x_1,
    x_2,
    x_3,
    y_1,
    y_2,
    y_3,
    group_number = 3L,
    rc = 2L,
    r_values = NULL,
    family_1 = c("binomial", "poisson", "gaussian"),
    family_2 = c("binomial", "poisson", "gaussian"),
    family_3 = c("binomial", "poisson", "gaussian"),
    weights = c(1 / 3, 1 / 3, 1 / 3),
    initial_group = NULL
  ) {
    family_1 <- match.arg(family_1)
    family_2 <- match.arg(family_2)
    family_3 <- match.arg(family_3)
    weights <- normalize_weights_3src(weights)
    active <- weights > 0
    y_1 <- as.matrix(y_1)
    y_2 <- as.matrix(y_2)
    y_3 <- as.matrix(y_3)
    stopifnot(
      length(dim(x_1)) == 3,
      length(dim(x_2)) == 3,
      length(dim(x_3)) == 3
    )
    N <- dim(x_1)[1]
    TT <- dim(x_1)[2]
    stopifnot(
      all(dim(y_1) == c(N, TT)),
      all(dim(y_2) == c(N, TT)),
      all(dim(y_3) == c(N, TT))
    )
    stopifnot(
      dim(x_2)[1] == N && dim(x_2)[2] == TT,
      dim(x_3)[1] == N && dim(x_3)[2] == TT
    )
    K <- as.integer(group_number)
    rc <- as.integer(rc)
    stopifnot(K >= 1, rc >= 0)
    if (is.null(r_values))
      r_values <- rep(rc, K)
    if (!is.list(r_values))
      r_values <- as.list(as.numeric(r_values))
    stopifnot(length(r_values) == K)
    p1 <- dim(x_1)[3]
    p2 <- dim(x_2)[3]
    p3 <- dim(x_3)[3]
    fam_of <- function(fam)
      switch(
        fam,
        gaussian = gaussian(link = "identity"),
        poisson = poisson(link = "log"),
        binomial = binomial(link = "logit")
      )
    fam_1 <- fam_of(family_1)
    fam_2 <- fam_of(family_2)
    fam_3 <- fam_of(family_3)
    fill_training_mean <- function(y) {
      a <- y
      for (i in seq_len(N))
        a[i, !observed[i, ]] <- mean(y[i, observed[i, ]])
      a
    }
    y_for_kmeans <- list()
    if (active[1])
      y_for_kmeans <- c(
        y_for_kmeans,
        list(
          sqrt(weights[1]) *
            fill_training_mean(y_1)
        )
      )
    if (active[2])
      y_for_kmeans <- c(
        y_for_kmeans,
        list(
          sqrt(weights[2]) *
            fill_training_mean(y_2)
        )
      )
    if (active[3])
      y_for_kmeans <- c(
        y_for_kmeans,
        list(
          sqrt(weights[3]) *
            fill_training_mean(y_3)
        )
      )
    if (is.null(initial_group)) {
      g <- kmeans(
        do.call(cbind, y_for_kmeans),
        centers = K,
        nstart = 50
      )$cluster
    } else {
      stopifnot(
        length(initial_group) == N,
        all(is.finite(initial_group)),
        all(initial_group == as.integer(initial_group)),
        all(initial_group >= 1L),
        all(initial_group <= K),
        all(tabulate(initial_group, nbins = K) > 0L)
      )
      g <- as.integer(initial_group)
    }
    beta_1 <- matrix(0, N, p1)
    beta_2 <- matrix(0, N, p2)
    beta_3 <- matrix(0, N, p3)
    for (i in seq_len(N)) {
      if (active[1]) {
        Xi1 <- x_1[i, , , drop = FALSE][1, , ]
        yi1 <- as.numeric(y_1[i, ])
        fit1 <- try(
          suppressWarnings(glm.fit(
            x = Xi1[observed[i, ], , drop = FALSE],
            y = yi1[observed[i, ]],
            family = fam_1,
            intercept = FALSE
          )),
          silent = TRUE
        )
        beta_1[i, ] <- if (
          inherits(fit1, "try-error") ||
            any(!is.finite(fit1$coefficients))
        )
          0 else
          unname(fit1$coefficients)
      }
      if (active[2]) {
        Xi2 <- x_2[i, , , drop = FALSE][1, , ]
        yi2 <- as.numeric(y_2[i, ])
        fit2 <- try(
          suppressWarnings(glm.fit(
            x = Xi2[observed[i, ], , drop = FALSE],
            y = yi2[observed[i, ]],
            family = fam_2,
            intercept = FALSE
          )),
          silent = TRUE
        )
        beta_2[i, ] <- if (
          inherits(fit2, "try-error") ||
            any(!is.finite(fit2$coefficients))
        )
          0 else
          unname(fit2$coefficients)
      }
      if (active[3]) {
        Xi3 <- x_3[i, , , drop = FALSE][1, , ]
        yi3 <- as.numeric(y_3[i, ])
        fit3 <- try(
          suppressWarnings(glm.fit(
            x = Xi3[observed[i, ], , drop = FALSE],
            y = yi3[observed[i, ]],
            family = fam_3,
            intercept = FALSE
          )),
          silent = TRUE
        )
        beta_3[i, ] <- if (
          inherits(fit3, "try-error") ||
            any(!is.finite(fit3$coefficients))
        )
          0 else
          unname(fit3$coefficients)
      }
    }
    inv_link <- function(eta, family)
      switch(
        family,
        gaussian = eta,
        poisson = exp_safe_R(eta),
        binomial = plogis(eta)
      )
    y_1_r <- matrix(0, N, TT)
    y_2_r <- matrix(0, N, TT)
    y_3_r <- matrix(0, N, TT)
    for (i in seq_len(N)) {
      if (active[1]) {
        eta1 <- as.vector(
          x_1[i, , , drop = FALSE][1, , ] %*%
            beta_1[i, ]
        )
        y_1_r[i, ] <- y_1[i, ] - inv_link(eta1, family_1)
      }
      if (active[2]) {
        eta2 <- as.vector(
          x_2[i, , , drop = FALSE][1, , ] %*%
            beta_2[i, ]
        )
        y_2_r[i, ] <- y_2[i, ] - inv_link(eta2, family_2)
      }
      if (active[3]) {
        eta3 <- as.vector(
          x_3[i, , , drop = FALSE][1, , ] %*%
            beta_3[i, ]
        )
        y_3_r[i, ] <- y_3[i, ] - inv_link(eta3, family_3)
      }
    }
    y_1_r[!observed] <- 0
    y_2_r[!observed] <- 0
    y_3_r[!observed] <- 0
    get_svd_components <- function(M, r) {
      r <- as.integer(r)
      if (r <= 0) {
        return(list(
          U = matrix(0, nrow(M), 0),
          D = numeric(0),
          V = matrix(0, ncol(M), 0)
        ))
      }
      sv <- svd(M)
      re <- min(r, length(sv$d))
      U <- matrix(0, nrow(M), r)
      V <- matrix(0, ncol(M), r)
      D <- rep(0, r)
      if (re > 0) {
        U[, seq_len(re)] <- sv$u[, seq_len(re), drop = FALSE]
        V[, seq_len(re)] <- sv$v[, seq_len(re), drop = FALSE]
        D[seq_len(re)] <- sv$d[seq_len(re)]
      }
      list(U = U, D = D, V = V)
    }
    lambda_1c <- matrix(0, N, rc)
    lambda_2c <- matrix(0, N, rc)
    lambda_3c <- matrix(0, N, rc)
    f_c <- matrix(0, TT, rc)
    if (!is.null(rc) && rc > 0) {
      y_stack <- list()
      src_id <- integer(0)
      if (active[1]) {
        y_stack <- c(y_stack, list(sqrt(weights[1]) * y_1_r))
        src_id <- c(src_id, 1L)
      }
      if (active[2]) {
        y_stack <- c(y_stack, list(sqrt(weights[2]) * y_2_r))
        src_id <- c(src_id, 2L)
      }
      if (active[3]) {
        y_stack <- c(y_stack, list(sqrt(weights[3]) * y_3_r))
        src_id <- c(src_id, 3L)
      }
      svd_c <- get_svd_components(do.call(rbind, y_stack), rc)
      f_c <- svd_c$V %*% diag(svd_c$D, nrow = rc, ncol = rc)
      row_start <- 1L
      for (ss in src_id) {
        idx <- row_start:(row_start + N - 1L)
        Lam <- svd_c$U[idx, , drop = FALSE] / sqrt(weights[ss])
        if (ss == 1L)
          lambda_1c <- Lam
        if (ss == 2L)
          lambda_2c <- Lam
        if (ss == 3L)
          lambda_3c <- Lam
        row_start <- row_start + N
      }
      if (active[1])
        y_1_r <- y_1_r - lambda_1c %*% t(f_c)
      if (active[2])
        y_2_r <- y_2_r - lambda_2c %*% t(f_c)
      if (active[3])
        y_3_r <- y_3_r - lambda_3c %*% t(f_c)
    }
    y_1_r[!observed] <- 0
    y_2_r[!observed] <- 0
    y_3_r[!observed] <- 0
    f_list <- vector("list", K)
    lambda_1_list <- vector("list", K)
    lambda_2_list <- vector("list", K)
    lambda_3_list <- vector("list", K)
    for (j in seq_len(K)) {
      idxj <- which(g == j)
      nj <- length(idxj)
      rj <- as.integer(as.numeric(r_values[[j]]))
      if (rj > 0 && nj > 0) {
        y_stack_j <- list()
        src_id <- integer(0)
        if (active[1]) {
          y_stack_j <- c(
            y_stack_j,
            list(
              sqrt(weights[1]) *
                y_1_r[idxj, , drop = FALSE]
            )
          )
          src_id <- c(src_id, 1L)
        }
        if (active[2]) {
          y_stack_j <- c(
            y_stack_j,
            list(
              sqrt(weights[2]) *
                y_2_r[idxj, , drop = FALSE]
            )
          )
          src_id <- c(src_id, 2L)
        }
        if (active[3]) {
          y_stack_j <- c(
            y_stack_j,
            list(
              sqrt(weights[3]) *
                y_3_r[idxj, , drop = FALSE]
            )
          )
          src_id <- c(src_id, 3L)
        }
        svd_j <- get_svd_components(do.call(rbind, y_stack_j), rj)
        f_j <- svd_j$V %*% diag(svd_j$D, nrow = rj, ncol = rj)
        lam1_j <- matrix(0, N, rj)
        lam2_j <- matrix(0, N, rj)
        lam3_j <- matrix(0, N, rj)
        row_start <- 1L
        for (ss in src_id) {
          rows <- row_start:(row_start + nj - 1L)
          Lam_sub <- svd_j$U[rows, , drop = FALSE] / sqrt(weights[ss])
          if (ss == 1L)
            lam1_j[idxj, ] <- Lam_sub
          if (ss == 2L)
            lam2_j[idxj, ] <- Lam_sub
          if (ss == 3L)
            lam3_j[idxj, ] <- Lam_sub
          row_start <- row_start + nj
        }
        f_list[[j]] <- f_j
        lambda_1_list[[j]] <- lam1_j
        lambda_2_list[[j]] <- lam2_j
        lambda_3_list[[j]] <- lam3_j
      } else {
        f_list[[j]] <- matrix(0, TT, rj)
        lambda_1_list[[j]] <- matrix(0, N, rj)
        lambda_2_list[[j]] <- matrix(0, N, rj)
        lambda_3_list[[j]] <- matrix(0, N, rj)
      }
    }
    list(
      g = g,
      rc = rc,
      beta_1 = beta_1,
      beta_2 = beta_2,
      beta_3 = beta_3,
      lambda_1c = lambda_1c,
      lambda_2c = lambda_2c,
      lambda_3c = lambda_3c,
      f_c = f_c,
      f_list = f_list,
      lambda_1_list = lambda_1_list,
      lambda_2_list = lambda_2_list,
      lambda_3_list = lambda_3_list,
      r_list = r_values,
      weights = weights
    )
  }
