# Center and rotate the factors, compensate the loadings and check fitted values.

# Prediction-preserving identification of the newly estimated fits.
# Run from any working directory: Rscript /path/to/package/scripts/normalize_identification.R
# This script does not estimate models, use validation responses, or overwrite input fits.
options(warn = 1)
script_arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) stop('Run this file with Rscript.')
script <- normalizePath(sub('^--file=', '', script_arg), winslash = '/', mustWork = TRUE)
root <- dirname(dirname(script))
out <- file.path(root, 'generated', 'identified')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace('jsonlite', quietly = TRUE)) stop('Install jsonlite before running this script.')

model <- readRDS(file.path(root, 'data', 'model.rds'))
dat <- model[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
TT <- ncol(dat$Y1)
N <- nrow(dat$Y1)
roster <- read.csv(file.path(root, 'data', 'country_roster.csv'))
period <- colnames(dat$Y1)
stopifnot(nrow(roster) == N, length(period) == TT)

predict_saved <- function (d, p) {
  lapply(1:2, function (m) {
    X <- d[[paste0('X', m)]]
    B <- p[[paste0('beta_', m)]]
    eta <- p[[paste0('lambda_', m, 'c')]] %*% t(p$f_c)
    for (i in seq_len(N)) eta[i, ] <- eta[i, ] +
      matrix(X[i, , , drop = FALSE], TT, ncol(B)) %*% B[i, ]
    for (j in seq_along(p$f_list)) {
      ii <- which(p$g == j)
      if (length(ii) && ncol(p$f_list[[j]])) eta[ii, ] <- eta[ii, , drop = FALSE] +
        p[[paste0('lambda_', m, '_list')]][[j]][ii, , drop = FALSE] %*% t(p$f_list[[j]])
    }
    eta
  })
}

# Whiten factors, diagonalize the pooled active-source loading Gram, and fix signs.
# F -> F S^{-1} Q, L -> L S Q preserves F L' exactly.
whiten <- function (F, loads, weights) {
  r <- ncol(F)
  if (!r) return(list(F = F, L = loads, min_eigen = NA_real_))
  ev <- eigen(crossprod(F) / nrow(F), symmetric = TRUE)
  if (min(ev$values) <= 1e-12) stop('Degenerate centered factor space; do not silently lower its rank.')
  S <- ev$vectors %*% diag(sqrt(ev$values), r) %*% t(ev$vectors)
  Si <- ev$vectors %*% diag(1 / sqrt(ev$values), r) %*% t(ev$vectors)
  gram <- Reduce('+', lapply(seq_along(loads), function (m) weights[m] * crossprod(loads[[m]])))
  Q <- eigen(S %*% gram %*% S, symmetric = TRUE)$vectors
  Fnew <- F %*% Si %*% Q
  Lnew <- lapply(loads, function (L) L %*% S %*% Q)
  for (k in seq_len(r)) {
    average <- sum(vapply(seq_along(Lnew), function (m) weights[m] * mean(Lnew[[m]][, k]), numeric(1)))
    sgn <- if (average < 0) - 1 else 1
    Fnew[, k] <- Fnew[, k] * sgn
    for (m in seq_along(Lnew)) Lnew[[m]][, k] <- Lnew[[m]][, k] * sgn
  }
  list(F = Fnew, L = Lnew, min_eigen = min(ev$values))
}

identify <- function (p, weights) {
  K <- length(p$f_list)
  muC <- colMeans(p$f_c)
  muJ <- lapply(p$f_list, colMeans)
  for (m in 1:2) {
    bn <- paste0('beta_', m); cn <- paste0('lambda_', m, 'c'); jn <- paste0('lambda_', m, '_list')
    p[[bn]][, 1] <- p[[bn]][, 1] + as.vector(p[[cn]] %*% muC)
    for (j in seq_len(K)) {
      ii <- which(p$g == j)
      if (length(muJ[[j]])) p[[bn]][ii, 1] <- p[[bn]][ii, 1] +
        as.vector(p[[jn]][[j]][ii, , drop = FALSE] %*% muJ[[j]])
    }
  }
  p$f_c <- sweep(p$f_c, 2, muC)
  transfers <- vector('list', K)
  for (j in seq_len(K)) {
    if (!ncol(p$f_list[[j]])) next
    p$f_list[[j]] <- sweep(p$f_list[[j]], 2, muJ[[j]])
    if (!ncol(p$f_c)) next
    A <- solve(crossprod(p$f_c), crossprod(p$f_c, p$f_list[[j]]))
    transfers[[j]] <- A
    p$f_list[[j]] <- p$f_list[[j]] - p$f_c %*% A
    ii <- which(p$g == j)
    for (m in 1:2) {
      cn <- paste0('lambda_', m, 'c'); jn <- paste0('lambda_', m, '_list')
      p[[cn]][ii, ] <- p[[cn]][ii, , drop = FALSE] +
        p[[jn]][[j]][ii, , drop = FALSE] %*% t(A)
    }
  }
  z <- whiten(p$f_c, list(p$lambda_1c, p$lambda_2c), weights)
  p$f_c <- z$F; p$lambda_1c <- z$L[[1]]; p$lambda_2c <- z$L[[2]]
  minima <- c(common = z$min_eigen)
  for (j in seq_len(K)) {
    if (!ncol(p$f_list[[j]])) next
    z <- whiten(p$f_list[[j]], list(p$lambda_1_list[[j]], p$lambda_2_list[[j]]), weights)
    p$f_list[[j]] <- z$F
    p$lambda_1_list[[j]] <- z$L[[1]]; p$lambda_2_list[[j]] <- z$L[[2]]
    minima <- c(minima, setNames(z$min_eigen, paste0('group', j)))
  }
  list(params = p, removed_common_mean = muC, removed_group_means = muJ,
       group_common_transfers = transfers, centered_min_eigenvalues = minima)
}

diagnostics <- function (p) list(
  common_mean = colMeans(p$f_c), group_means = lapply(p$f_list, colMeans),
  common_gram = crossprod(p$f_c) / TT,
  group_grams = lapply(p$f_list, function (F) crossprod(F) / TT),
  common_group_cross = lapply(p$f_list, function (F) crossprod(p$f_c, F) / TT))

cv <- Sys.getenv('TRADE_CV_DIR', 'runs/blocked_cv')
stopifnot(cv %in% c('runs/blocked_cv', 'runs/paper_cv'))
files <- c(joint = file.path(cv, 'joint/selected_full_fit.rds'),
           common_rc1 = 'runs/reader/fit/common_rc1/fit.rds',
           common_rc2 = 'runs/reader/fit/common_rc2/fit.rds',
           metals = file.path(cv, 'metals/selected_full_fit.rds'),
           machinery = file.path(cv, 'machinery/selected_full_fit.rds'))
missing <- files[!file.exists(file.path(root, files))]
if (length(missing)) stop('Required local fits are missing: ', paste(missing, collapse = ', '))
hashes <- tools::md5sum(file.path(root, files))
reports <- list()
for (role in names(files)) {
  obj <- readRDS(file.path(root, files[[role]]))
  stopifnot(!is.null(obj$fit$params))
  weights <- obj$fit$weights
  if (is.null(weights)) weights <- c(.5, .5)
  weights <- as.numeric(weights)
  stopifnot(length(weights) == 2L, all(weights >= 0), sum(weights) > 0)
  d <- dat
  for (m in which(weights == 0)) {
    d[[paste0('X', m)]][] <- 0
    d[[paste0('Y', m)]][] <- 0
  }
  for (m in which(weights > 0)) stopifnot(all(d[[paste0('X', m)]][, , 1] == 1))
  p <- obj$fit$params
  transform <- identify(p, weights)
  p1 <- transform$params
  before <- predict_saved(d, p); after <- predict_saved(d, p1)
  delta <- max(abs(unlist(before) - unlist(after)))
  sse <- function (e) sum(vapply(1:2, function (m) weights[m] *
    sum((d[[paste0('Y', m)]] - e[[m]])^2), numeric(1)))
  diag_after <- diagnostics(p1)
  mean_error <- max(abs(c(diag_after$common_mean, unlist(diag_after$group_means))))
  orth_error <- max(c(0, abs(unlist(diag_after$common_group_cross))))
  gram_error <- max(c(0, abs(diag_after$common_gram - diag(ncol(p1$f_c))),
    unlist(lapply(seq_along(p1$f_list), function (j)
      abs(diag_after$group_grams[[j]] - diag(ncol(p1$f_list[[j]])))))))
  stopifnot(delta < 1e-10, abs(sse(before) - sse(after)) < 1e-9,
            identical(p$g, p1$g), mean_error < 1e-10, orth_error < 1e-10, gram_error < 1e-10)
  destination <- file.path(out, role)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  audit <- list(status = 'passed', input = files[[role]], weights = weights,
    before = diagnostics(p), after = diag_after,
    max_prediction_difference = delta, weighted_SSE_before = sse(before), weighted_SSE_after = sse(after),
    memberships_unchanged = identical(p$g, p1$g), max_factor_mean = mean_error,
    max_common_group_cross = orth_error, max_gram_error = gram_error,
    centered_min_eigenvalues = transform$centered_min_eigenvalues,
    removed_common_mean = transform$removed_common_mean,
    removed_group_means = transform$removed_group_means,
    group_common_transfers = transform$group_common_transfers)
  obj$fit$params <- p1
  obj$identification <- list(operation = 'Prediction-preserving post-estimation normalization; no refit.',
    input = files[[role]], audit = audit,
    historical_metadata = 'Optimization trace, convergence, starts and original fit diagnostics are retained from the original optimization; they are not a newly optimized constrained solution.',
    penalty_caveat = 'The ridge penalties and optimization trajectory are not invariant under this transformation.')
  saveRDS(obj, file.path(destination, 'fit_identified.rds'))
  factor_table <- data.frame(period = period)
  for (k in seq_len(ncol(p1$f_c))) factor_table[[paste0('common_', k)]] <- p1$f_c[, k]
  for (j in seq_along(p1$f_list)) for (k in seq_len(ncol(p1$f_list[[j]])))
    factor_table[[paste0('raw_group_', j, '_factor_', k)]] <- p1$f_list[[j]][, k]
  write.csv(factor_table, file.path(destination, 'factors_identified.csv'), row.names = FALSE)
  groups <- data.frame(country = roster$country, raw_group = p1$g)
  if (role == 'joint') {
    mapping <- read.csv(file.path(root, 'runs', 'reader', 'analysis', 'group_label_mapping.csv'))
    groups$display_group <- mapping$display_group[match(groups$raw_group, mapping$raw_group)]
  }
  write.csv(groups, file.path(destination, 'groups.csv'), row.names = FALSE)
  coefficient_table <- do.call(rbind, lapply(1:2, function (m) {
    B <- p1[[paste0('beta_', m)]]
    data.frame(source = m, active = weights[m] > 0, country = roster$country,
      intercept = B[, 1], slope_log_GDP_scaled = B[, 2], slope_log_REER_scaled = B[, 3])
  }))
  write.csv(coefficient_table, file.path(destination, 'coefficients_training_scale.csv'), row.names = FALSE)
  jsonlite::write_json(audit, file.path(destination, 'audit.json'), pretty = TRUE,
                      auto_unbox = TRUE, digits = 17, na = 'null')
  reports[[role]] <- audit
  cat(sprintf('%s: prediction difference %.3g; mean %.3g; orthogonality %.3g\n',
              role, delta, mean_error, orth_error))
}
stopifnot(identical(unname(hashes), unname(tools::md5sum(file.path(root, files)))))
jsonlite::write_json(list(status = 'passed', original_files_unchanged = TRUE,
  operation = 'Post-estimation identification only; no optimization or CV rerun.',
  original_md5 = as.list(setNames(unname(hashes), files)), models = reports),
  file.path(out, 'identification_audit.json'), pretty = TRUE, auto_unbox = TRUE, digits = 17, na = 'null')
cat('Saved identified fits, factor CSVs, coefficient CSVs and audits in: ', out, '\n', sep = '')
