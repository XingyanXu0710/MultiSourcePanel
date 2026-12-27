# Cross individual folds with consecutive time blocks. Use one mask for all sources.

make_folds <- function(N, TT, V = 2L, W = 5L, seed = 1L) {
  stopifnot(V >= 2L, W >= 2L, V <= N, W <= TT)
  set.seed(seed)
  unit_fold <- integer(N)
  unit_fold[sample.int(N)] <- rep(seq_len(V), length.out = N)
  time_fold <- rep(
    seq_len(W),
    times = diff(floor(seq(0, TT, length.out = W + 1L)))
  )
  folds <- list()
  for (v in seq_len(V))
    for (w in seq_len(W)) {
      held <- outer(unit_fold == v, time_fold == w, "&")
      folds[[length(folds) + 1L]] <- list(
        v = v,
        w = w,
        held = held,
        observed = !held
      )
    }
  stopifnot(all(Reduce(`+`, lapply(folds, `[[`, "held")) == 1L))
  list(folds = folds, unit_fold = unit_fold, time_fold = time_fold)
}

validation_loss_sum <- function(dat, params, held) {
  # SMSE on the response scale. Normalize each unit and source separately.
  eta <- predict_eta(dat, params)
  rows <- which(held, arr.ind = TRUE)[, 1L]
  units <- unique(rows)
  index <- match(rows, units)
  val <- 0
  for (m in which(dat$weights > 0)) {
    y <- dat[[paste0("y_", m)]]
    z <- eta[[m]][held]
    if (any(!is.finite(z)))
      return(Inf)
    mu <- if (dat$families[m] == "binomial") plogis(z) else z

    # Only training periods enter the sample variance (denominator n - 1).
    s2 <- vapply(units, function(i) var(y[i, !held[i, ]]), numeric(1))
    bad <- which(!is.finite(s2) | s2 <= 0)
    if (length(bad)) {
      stop(sprintf(
        "SMSE needs positive training variance for source %d, unit %d",
        m,
        units[bad[1L]]
      ))
    }
    val <- val + dat$weights[m] * sum((y[held] - mu)^2 / s2[index])
  }
  val
}

candidate_cv <- function(dat, folds, K, r, cfg, base_seed, progress = NULL) {
  rows <- list()
  score <- 0
  failures <- character()
  for (f in seq_along(folds)) {
    z <- folds[[f]]
    if (is.function(progress))
      progress(f - 1L, length(folds))
    fit <- tryCatch(
      fit_multistart(
        dat,
        z$observed,
        K = K,
        r = r,
        starts = cfg$cv_starts,
        max_iter = cfg$max_iter_cv,
        tol = cfg$tol,
        seed = base_seed + f * 100L
      ),
      error = function(e) list(valid = FALSE, error = conditionMessage(e))
    )
    good <- isTRUE(fit$valid) && is.finite(fit$loss)
    loss_sum <- if (good) validation_loss_sum(dat, fit$params, z$held) else Inf
    why <- if (!is.null(fit$error))
      fit$error else if (!is.null(fit$reason))
      fit$reason else
      ""
    if (!good || !is.finite(loss_sum))
      failures <- c(failures, paste(f, why))
    rows[[f]] <- data.frame(
      K = K,
      r = r,
      v = z$v,
      w = z$w,
      n_train = sum(z$observed),
      n_valid = sum(z$held),
      loss_sum = loss_sum,
      training_loss = if (good) fit$loss else NA_real_,
      valid = good && is.finite(loss_sum),
      converged = isTRUE(fit$converged),
      error = why,
      numerical_diagnostics = as.character(jsonlite::toJSON(
        fit$diagnostics,
        auto_unbox = TRUE
      ))
    )
    score <- score + loss_sum
    if (is.function(progress)) progress(f, length(folds))
  }
  list(
    K = K,
    r = r,
    cv = score / (nrow(dat$y_1) * ncol(dat$y_1)),
    folds = do.call(rbind, rows),
    failures = failures
  )
}
