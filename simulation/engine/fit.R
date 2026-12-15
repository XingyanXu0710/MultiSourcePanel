# Fit the model by sequential Rcpp updates with identification after every sweep.

compile_one_kernel <- function(file, cache_dir, env = .GlobalEnv) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  file <- normalizePath(file, winslash = '/', mustWork = TRUE)
  cache_dir <- normalizePath(cache_dir, winslash = '/', mustWork = TRUE)
  # Reuse a successful native Windows fallback build without invoking make.
  if (.Platform$OS.type == 'windows') {
    z <- readLines(file, warn = FALSE)
    candidates <- list.files(
      cache_dir,
      pattern = paste0('^', basename(file), '$'),
      recursive = TRUE,
      full.names = TRUE
    )
    for (candidate in rev(candidates)) {
      q <- readLines(candidate, warn = FALSE)
      wrapper <- paste0(candidate, '.R')
      if (
        length(q) < length(z) ||
          !identical(q[seq_along(z)], z) ||
          !file.exists(wrapper)
      )
        next
      line <- readLines(wrapper, warn = FALSE)
      line <- line[grepl('dyn.load', line, fixed = TRUE)][1]
      dll <- sub("^.*dyn[.]load\\('([^']+)'\\).*$", '\\1', line)
      if (!is.na(dll) && file.exists(dll)) {
        sys.source(wrapper, envir = env)
        return(invisible(TRUE))
      }
    }
  }
  err <- tryCatch(
    {
      Rcpp::sourceCpp(
        file,
        cacheDir = cache_dir,
        showOutput = FALSE,
        verbose = FALSE,
        env = env
      )
      NULL
    },
    error = identity
  )
  if (is.null(err))
    return(invisible(TRUE))
  # Same translation unit; only for Windows hosts where MSYS make cannot run.
  compiler <- Sys.getenv('SIMULATION_CXX', unset = unname(Sys.which('g++')))
  if (
    .Platform$OS.type != 'windows' ||
      !nzchar(compiler) ||
      !file.exists(compiler)
  )
    stop(err)
  z <- readLines(file, warn = FALSE)
  generated <- list.files(
    cache_dir,
    pattern = paste0('^', basename(file), '$'),
    recursive = TRUE,
    full.names = TRUE
  )
  generated <- generated[vapply(
    generated,
    function(p) {
      q <- readLines(p, warn = FALSE)
      length(q) >= length(z) && identical(q[seq_along(z)], z)
    },
    logical(1)
  )]
  if (!length(generated))
    stop(err)
  generated <- generated[which.max(file.info(generated)$mtime)]
  wrapper <- paste0(generated, '.R')
  line <- readLines(wrapper, warn = FALSE)
  line <- line[grepl('dyn.load', line, fixed = TRUE)][1]
  dll <- sub("^.*dyn[.]load\\('([^']+)'\\).*$", '\\1', line)
  old <- Sys.getenv('PATH')
  on.exit(Sys.setenv(PATH = old), add = TRUE)
  Sys.setenv(
    PATH = paste(
      dirname(compiler),
      file.path(R.home(), 'bin', 'x64'),
      old,
      sep = ';'
    )
  )
  args <- c(
    '-std=gnu++17',
    '-O2',
    '-shared',
    '-static-libgcc',
    '-DNDEBUG',
    '-DARMA_DONT_USE_OPENMP',
    paste0('-I', shQuote(dirname(file))),
    paste0('-I', shQuote(file.path(R.home(), 'include'))),
    paste0('-I', shQuote(system.file('include', package = 'Rcpp'))),
    paste0('-I', shQuote(system.file('include', package = 'RcppArmadillo'))),
    shQuote(generated),
    '-o',
    shQuote(dll),
    paste0('-L', shQuote(file.path(R.home(), 'bin', 'x64'))),
    '-lR',
    '-lRlapack',
    '-lRblas',
    '-lgfortran',
    '-lquadmath'
  )
  log <- system2(compiler, args, stdout = TRUE, stderr = TRUE)
  writeLines(log, file.path(cache_dir, paste0(basename(file), '.build.log')))
  if (!is.null(attr(log, 'status')) || !file.exists(dll))
    stop('C++ compilation failed; inspect cache build log.')
  sys.source(wrapper, envir = env)
  invisible(TRUE)
}

load_engine <- function(
  root,
  cache_dir = Sys.getenv(
    'SIMULATION_RCPP_CACHE',
    unset = file.path(root, '.rcpp_cache')
  )
) {
  header <- file.path(root, 'engine', 'stable_newton.h')
  if (file.exists(header))
    cache_dir <- file.path(
      cache_dir,
      paste0(
        'headers_',
        substr(
          digest::digest(
            readBin(header, 'raw', n = file.info(header)$size),
            algo = 'sha256',
            serialize = FALSE
          ),
          1L,
          16L
        )
      )
    )
  stopifnot(
    requireNamespace('Rcpp', quietly = TRUE),
    requireNamespace('RcppArmadillo', quietly = TRUE)
  )
  source(
    file.path(root, 'engine', 'original_initialization.R'),
    local = .GlobalEnv
  )
  source(
    file.path(root, 'engine', 'masked_initialization.R'),
    local = .GlobalEnv
  )
  for (n in c('beta', 'fc', 'fj', 'lambda_c', 'lambda_j', 'group'))
    compile_one_kernel(
      file.path(root, 'engine', paste0('Update_', n, '_cpp.cpp')),
      cache_dir
    )
  invisible(TRUE)
}

engine_data <- function(dat, observed) {
  N <- nrow(dat$y_1)
  TT <- ncol(dat$y_1)
  if (
    !is.logical(observed) ||
      anyNA(observed) ||
      !identical(dim(observed), c(N, TT))
  )
    stop('Invalid observed mask.')
  if (any(rowSums(observed) == 0) || any(colSums(observed) == 0))
    stop('Every unit and time needs observed responses.')
  if (is.null(dat$families))
    dat$families <- c('binomial', 'gaussian', 'gaussian')
  dat$families[dat$families == 'binary'] <- 'binomial'
  if (
    length(dat$families) != 3 ||
      any(!dat$families %in% c('binomial', 'gaussian'))
  )
    stop('Only Bernoulli/logit and Gaussian are supported.')
  dat$weights <- normalize_weights_3src(dat$weights)
  for (m in 1:3) {
    xn <- paste0('x_', m)
    yn <- paste0('y_', m)
    if (
      !identical(dim(dat[[yn]]), c(N, TT)) ||
        !identical(dim(dat[[xn]])[1:2], c(N, TT))
    )
      stop('Data dimensions mismatch.')
    if (any(!is.finite(dat[[xn]])))
      stop('Covariates must be finite.')
    if (dat$weights[m] > 0 && any(!is.finite(dat[[yn]][observed])))
      stop('Observed response is nonfinite.')
    # A single common mask excludes every source at the same individual/date.
    dat[[yn]][!observed] <- NA_real_
  }
  dat
}

predict_eta <- function(dat, params) {
  N <- nrow(dat$y_1)
  TT <- ncol(dat$y_1)
  out <- vector('list', 3)
  for (m in 1:3) {
    x <- dat[[paste0('x_', m)]]
    b <- params[[paste0('beta_', m)]]
    a <- params[[paste0('lambda_', m, 'c')]] %*% t(params$f_c)
    for (k in seq_len(dim(x)[3]))
      a <- a + x[,, k] * b[, k]
    for (j in seq_along(params$f_list)) {
      idx <- which(params$g == j)
      if (length(idx))
        a[idx, ] <- a[idx, , drop = FALSE] +
          params[[paste0('lambda_', m, '_list')]][[j]][idx, , drop = FALSE] %*%
            t(params$f_list[[j]])
    }
    out[[m]] <- a
  }
  out
}

latent_norm_squared <- function(dat, params) {
  z <- sum(params$f_c^2) +
    sum(vapply(params$f_list, function(f) sum(f^2), numeric(1)))
  for (m in which(dat$weights > 0)) {
    z <- z + sum(params[[paste0('lambda_', m, 'c')]]^2)
    for (j in seq_along(params$f_list)) {
      ij <- which(params$g == j)
      z <- z +
        sum(params[[paste0('lambda_', m, '_list')]][[j]][ij, , drop = FALSE]^2)
    }
  }
  z
}

pseudo_loss <- function(dat, params, observed, include_penalty = TRUE) {
  eta <- predict_eta(dat, params)
  out <- 0
  for (m in which(dat$weights > 0)) {
    z <- eta[[m]][observed]
    y <- dat[[paste0('y_', m)]][observed]
    if (any(!is.finite(z)) || any(!is.finite(y)))
      return(Inf)
    b <- if (dat$families[m] == 'binomial')
      pmax(z, 0) + log1p(exp(-abs(z))) else
      z * z / 2
    out <- out + dat$weights[m] * mean(b - y * z)
  }
  lambda <- if (include_penalty)
    getOption('simulation.latent_penalty', 0) else
    0
  if (lambda > 0)
    out <- out + lambda * latent_norm_squared(dat, params) / (2 * sum(observed))
  if (!is.finite(out)) Inf else out
}

initialize_masked <- function(dat, observed, K, r, initial_group = NULL) {
  args <- c(
    list(observed = observed),
    dat[c('x_1', 'x_2', 'x_3', 'y_1', 'y_2', 'y_3')],
    list(
      group_number = K,
      rc = r,
      r_values = as.list(rep(r, K)),
      family_1 = dat$families[1],
      family_2 = dat$families[2],
      family_3 = dat$families[3],
      weights = dat$weights,
      initial_group = initial_group
    )
  )
  do.call(masked_initialization, args)
}

initial_partition_key <- function(g) paste(match(g, unique(g)), collapse = '-')

# Training-only initialization sequence. Preserve the original first start,
# then explore distinct partitions without using labels or validation losses.
initialization_factory <- function(dat, observed, K, r, seed) {
  N <- nrow(dat$y_1)
  seen <- character()
  base_group <- NULL
  features <- lapply(which(dat$weights > 0), function(m) {
    y <- dat[[paste0('y_', m)]]
    for (i in seq_len(N))
      y[i, !observed[i, ]] <- mean(y[i, observed[i, ]])
    sqrt(dat$weights[m]) * y
  })
  features <- do.call(cbind, features)
  function(s) {
    set.seed(as.integer(seed + s - 1L))
    if (s == 1L) {
      p <- initialize_masked(dat, observed, K, r)
      base_group <<- as.integer(p$g)
      key <- initial_partition_key(base_group)
      seen <<- c(seen, key)
      return(list(params = p, type = 'original_kmeans50', key = key))
    }
    kind <- c('raw_kmeans1', 'resampled_20pct', 'random_partition')[
      (s - 2L) %% 3L + 1L
    ]
    accepted <- FALSE
    g <- NULL
    used <- kind
    for (attempt in seq_len(250L)) {
      # Stop repeating deterministic k-means solutions after bounded retries.
      fallback <- attempt > 25L ||
        (kind == 'resampled_20pct' && is.null(base_group))
      if (fallback || kind == 'random_partition') {
        g <- sample.int(K, N, replace = TRUE)
        used <- if (fallback) paste0(kind, '_fallback_random') else kind
      } else if (kind == 'raw_kmeans1') {
        g <- tryCatch(
          kmeans(features, centers = K, nstart = 1L)$cluster,
          error = function(e) NULL
        )
        if (is.null(g)) next
      } else {
        g <- base_group
        ii <- sample.int(N, max(1L, ceiling(.2 * N)))
        g[ii] <- sample.int(K, length(ii), replace = TRUE)
      }
      if (any(tabulate(g, nbins = K) == 0L))
        next
      key <- initial_partition_key(g)
      if (!key %in% seen) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted)
      stop('Cannot obtain a distinct nonempty initial partition.')
    p <- initialize_masked(dat, observed, K, r, initial_group = g)
    seen <<- c(seen, key)
    list(params = p, type = used, key = key)
  }
}

step_parameters <- function(dat, params) {
  args <- c(
    dat[c('x_1', 'x_2', 'x_3', 'y_1', 'y_2', 'y_3')],
    list(
      family_1 = dat$families[1],
      family_2 = dat$families[2],
      family_3 = dat$families[3],
      weights = dat$weights
    )
  )
  params <- do.call(
    Update_beta_cpp,
    c(args, list(params = params, lr = .3, lambda_reg = .01))
  )
  lambda <- getOption('simulation.latent_penalty', 0)
  params <- do.call(
    Update_fc_cpp,
    c(args, list(params = params, ridge = 0, latent_penalty = lambda))
  )
  params <- do.call(
    Update_fj_cpp,
    c(args, list(params = params, ridge = 0, lr = 1, latent_penalty = lambda))
  )
  params <- do.call(
    Update_lambda_c_cpp,
    c(
      args,
      list(
        params = params,
        ridge = 0,
        lr = 1,
        backtrack = TRUE,
        shrink = .5,
        max_bt = 10L,
        latent_penalty = lambda
      )
    )
  )
  params <- do.call(
    Update_lambda_j_cpp,
    c(
      args,
      list(
        params = params,
        lambda_reg = .01,
        ridge_max = 1e6,
        step_min = 1e-6,
        latent_penalty = lambda
      )
    )
  )
  params <- do.call(
    Update_group_cpp,
    c(
      args,
      list(params = params, include_const = FALSE, latent_penalty = lambda)
    )
  )
  # Loading updates and reassignment may change their Gram matrices. These
  # final orthogonal rotations preserve predictions for ALL candidate groups,
  # as well as the L2 penalty. They do not change the fitted group labels.
  rotate_loading_axes(dat, params)
}

rotate_loading_axes <- function(dat, params) {
  active <- which(dat$weights > 0)
  N <- length(params$g)
  symmetric_axes <- function(gram)
    eigen((gram + t(gram)) / 2, symmetric = TRUE)$vectors
  lc_names <- paste0('lambda_', active, 'c')
  gram <- Reduce(`+`, lapply(lc_names, function(nm) crossprod(params[[nm]]))) /
    N
  U <- symmetric_axes(gram)
  params$f_c <- params$f_c %*% U
  for (nm in lc_names)
    params[[nm]] <- params[[nm]] %*% U
  for (j in seq_along(params$f_list)) {
    ii <- which(params$g == j)
    if (!length(ii))
      next
    names_j <- paste0('lambda_', active, '_list')
    gram <- Reduce(
      `+`,
      lapply(names_j, function(nm)
        crossprod(params[[nm]][[j]][ii, , drop = FALSE])
      )
    ) /
      length(ii)
    U <- symmetric_axes(gram)
    params$f_list[[j]] <- params$f_list[[j]] %*% U
    # Include off-group auxiliary rows, so candidate-group predictions too
    # are unchanged by this rotation.
    for (nm in names_j)
      params[[nm]][[j]] <- params[[nm]][[j]] %*% U
  }
  params
}

identification_diagnostics <- function(dat, params) {
  TT <- nrow(params$f_c)
  active <- which(dat$weights > 0)
  gram_error <- function(F) max(abs(crossprod(F) / TT - diag(ncol(F))))
  offdiag <- function(G) max(abs(G - diag(diag(G), nrow = nrow(G))))
  common_gram <- Reduce(
    `+`,
    lapply(active, function(m) crossprod(params[[paste0('lambda_', m, 'c')]]))
  ) /
    length(params$g)
  groups <- vapply(
    seq_along(params$f_list),
    function(j) {
      ii <- which(params$g == j)
      if (!length(ii))
        return(Inf)
      G <- Reduce(
        `+`,
        lapply(active, function(m)
          crossprod(params[[paste0('lambda_', m, '_list')]][[j]][
            ii,
            ,
            drop = FALSE
          ])
        )
      ) /
        length(ii)
      offdiag(G) / max(1, max(abs(G)))
    },
    numeric(1)
  )
  list(
    factor_gram_error = max(vapply(
      c(list(params$f_c), params$f_list),
      gram_error,
      numeric(1)
    )),
    common_group_cross_error = max(vapply(
      params$f_list,
      function(F) max(abs(crossprod(params$f_c, F) / TT)),
      numeric(1)
    )),
    loading_gram_relative_offdiag = max(
      offdiag(common_gram) / max(1, max(abs(common_gram))),
      groups
    )
  )
}

solver_diagnostics <- function(reset = FALSE) {
  out <- list()
  for (block in c('beta', 'fc', 'fj', 'lambda_c', 'lambda_j')) {
    fn <- get0(paste0('solver_diagnostics_', block, '_cpp'), mode = 'function')
    if (!is.null(fn)) out[[block]] <- fn(reset = reset)
  }
  out
}

fit_one_start <- function(
  dat,
  observed,
  K,
  r,
  max_iter,
  tol,
  seed,
  initial = NULL
) {
  invisible(solver_diagnostics(TRUE))
  set.seed(seed)
  p <- if (is.null(initial)) initialize_masked(dat, observed, K, r) else initial
  initial_key <- initial_partition_key(p$g)
  old <- Inf
  loss <- pseudo_loss(dat, p, observed)
  trace <- loss
  iter <- 1L
  likelihood_trace <- pseudo_loss(dat, p, observed, include_penalty = FALSE)
  constraint_max <- c(
    factor_gram_error = 0,
    common_group_cross_error = 0,
    loading_gram_relative_offdiag = 0
  )
  constraint_trace <- list()
  small_rounds <- 0L
  group_rounds <- 0L
  objective_increases <- 0L
  # The original criterion is absolute change in mean pseudo log likelihood.
  # max_iter counts the initialized state, hence max_iter-1 update sweeps.
  while (iter < max_iter && is.finite(loss)) {
    iter <- iter + 1L
    old <- loss
    oldg <- p$g
    p <- step_parameters(dat, p)
    ids <- unlist(identification_diagnostics(dat, p))
    constraint_trace[[length(constraint_trace) + 1L]] <- ids
    constraint_max <- pmax(constraint_max, ids)
    if (any(!is.finite(ids)) || any(ids > 1e-7))
      stop('Identification constraints failed after update sweep.')
    loss <- pseudo_loss(dat, p, observed)
    trace <- c(trace, loss)
    likelihood_trace <- c(
      likelihood_trace,
      pseudo_loss(dat, p, observed, include_penalty = FALSE)
    )
    if (is.finite(loss) && loss > old + 1e-8 * max(1, abs(old))) {
      objective_increases <- objective_increases + 1L
      # Scale normalization and common/group projection preserve predictions,
      # but not a raw-coordinate latent L2 penalty. Record this event instead
      # of rejecting or undoing a required identification transformation.
    }
    small_rounds <- if (is.finite(loss) && abs(loss - old) <= tol)
      small_rounds + 1L else
      0L
    group_rounds <- if (identical(p$g, oldg)) group_rounds + 1L else 0L
    if (iter - 1L >= 10L && small_rounds >= 3L && group_rounds >= 3L) break
  }
  sizes <- tabulate(as.integer(p$g), nbins = K)
  valid <- is.finite(loss) && all(sizes > 0) && all(is.finite(unlist(p)))
  reason <- if (!is.finite(loss))
    'nonfinite training loss' else if (any(sizes == 0))
    'empty estimated group' else if (!valid)
    'nonfinite parameter' else
    ''
  # A group with no calibration observations in a date has an unidentified
  # factor at that date. Reject this fit; never enforce balanced group sizes.
  if (valid && !all(observed))
    for (j in seq_len(K))
      if (any(colSums(observed[p$g == j, , drop = FALSE]) == 0)) {
        valid <- FALSE
        reason <- 'group lacks observed responses at a time'
        break
      }
  eta <- predict_eta(dat, p)
  max_eta <- max(vapply(
    which(dat$weights > 0),
    function(m) max(abs(eta[[m]][observed])),
    numeric(1)
  ))
  max_eta_all <- max(vapply(
    which(dat$weights > 0),
    function(m) max(abs(eta[[m]])),
    numeric(1)
  ))
  max_beta <- max(vapply(
    which(dat$weights > 0),
    function(m) max(abs(p[[paste0('beta_', m)]])),
    numeric(1)
  ))
  list(
    params = p,
    loss = loss,
    valid = valid,
    reason = reason,
    converged = is.finite(loss) &&
      small_rounds >= 3L &&
      group_rounds >= 3L &&
      iter - 1L >= 10L,
    iterations = iter,
    trace = trace,
    likelihood_trace = likelihood_trace,
    identification_trace = constraint_trace,
    seed = seed,
    group_sizes = sizes,
    initial_key = initial_key,
    latent_penalty = getOption('simulation.latent_penalty', 0),
    diagnostics = list(
      max_abs_eta = max_eta,
      max_abs_eta_all = max_eta_all,
      max_abs_beta = max_beta,
      objective_increases = objective_increases,
      identification_every_sweep = TRUE,
      identification_max_errors = as.list(constraint_max),
      stable_group_rounds = group_rounds,
      small_objective_rounds = small_rounds,
      numerical_updates = solver_diagnostics(FALSE)
    )
  )
}

fit_multistart <- function(dat, observed, K, r, starts, max_iter, tol, seed) {
  dat <- engine_data(dat, observed)
  if (starts < 1 || max_iter < 2 || tol <= 0 || K < 1 || r < 1)
    stop('Invalid fit settings.')
  best <- NULL
  rows <- vector('list', starts)
  diverse <- isTRUE(getOption('simulation.diverse_starts', TRUE))
  factory <- if (diverse)
    initialization_factory(dat, observed, K, r, seed) else
    NULL
  for (s in seq_len(starts)) {
    init_type <- if (diverse) NA_character_ else 'legacy_kmeans50'
    init_key <- NA_character_
    fit <- tryCatch(
      {
        if (diverse) {
          ini <- factory(s)
          init_type <- ini$type
          init_key <- ini$key
          fit_one_start(
            dat,
            observed,
            K,
            r,
            max_iter,
            tol,
            as.integer(seed + s - 1L),
            initial = ini$params
          )
        } else
          fit_one_start(
            dat,
            observed,
            K,
            r,
            max_iter,
            tol,
            as.integer(seed + s - 1L)
          )
      },
      error = function(e)
        list(
          valid = FALSE,
          loss = Inf,
          converged = FALSE,
          iterations = NA_integer_,
          reason = conditionMessage(e),
          diagnostics = list(numerical_updates = solver_diagnostics(FALSE))
        )
    )
    if (is.na(init_key) && !is.null(fit$initial_key))
      init_key <- fit$initial_key
    rows[[s]] <- data.frame(
      start = s,
      seed = seed + s - 1L,
      loss = fit$loss,
      valid = fit$valid,
      converged = fit$converged,
      iterations = fit$iterations,
      reason = fit$reason,
      init_type = init_type,
      init_key = init_key,
      numerical_diagnostics = as.character(jsonlite::toJSON(
        fit$diagnostics,
        auto_unbox = TRUE
      )),
      stringsAsFactors = FALSE
    )
    if (isTRUE(fit$valid) && (is.null(best) || fit$loss < best$loss)) {
      best <- fit
      best$start <- s
    }
  }
  if (is.null(best))
    best <- list(
      valid = FALSE,
      loss = Inf,
      params = NULL,
      converged = FALSE,
      iterations = NA_integer_,
      start = NA_integer_,
      reason = 'No valid initialization'
    )
  best$starts <- do.call(rbind, rows)
  best
}
