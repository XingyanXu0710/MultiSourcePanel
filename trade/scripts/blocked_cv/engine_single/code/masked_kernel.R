# Compile and call the observed-cell Gaussian fitting kernel.

# Portable compilation wrapper. The C++ solver and the R API below are unchanged.
# Builds are local to MATRIX_CV_CACHE_DIR (normally the run directory).
load_masked_gaussian_kernel <- function (code_dir, cache_dir = Sys.getenv('MATRIX_CV_CACHE_DIR', unset = file.path(tempdir(), 'empirical_trade_rcpp')), rebuild = FALSE) {
  stopifnot(requireNamespace('Rcpp', quietly = TRUE), requireNamespace('RcppArmadillo', quietly = TRUE))
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  source_file <- normalizePath(file.path(code_dir, 'masked_gaussian.cpp'), winslash = '/', mustWork = TRUE)
  cache_dir <- normalizePath(cache_dir, winslash = '/', mustWork = TRUE)
  error <- tryCatch({
    Rcpp::sourceCpp(source_file, cacheDir = cache_dir, rebuild = rebuild, showOutput = FALSE, verbose = FALSE, env = .GlobalEnv)
    NULL
  }, error = identity)
  if (is.null(error)) return(invisible(TRUE))
  # Optional Windows fallback: the same Rcpp-generated translation unit can
  # be built directly when an execution sandbox cannot launch MSYS make.
  compiler <- Sys.getenv('MATRIX_CV_CXX', unset = unname(Sys.which('g++')))
  if (.Platform$OS.type != 'windows' || !nzchar(compiler) || !file.exists(compiler)) stop(error)
  source_lines <- readLines(source_file, warn = FALSE)
  generated <- list.files(cache_dir, pattern = '^masked_gaussian[.]cpp$', recursive = TRUE, full.names = TRUE)
  generated <- generated[vapply(generated, function (p) { z <- readLines(p, warn = FALSE); length(z) >= length(source_lines) && identical(z[seq_along(source_lines)], source_lines) }, logical(1))]
  if (!length(generated)) stop(error)
  generated <- generated[which.max(file.info(generated)$mtime)]
  wrapper <- paste0(generated, '.R')
  lines <- readLines(wrapper, warn = FALSE)
  line <- lines[grepl('dyn.load', lines, fixed = TRUE)][1L]
  dll <- sub("^.*dyn[.]load\\('([^']+)'\\).*$", '\\1', line)
  old_path <- Sys.getenv('PATH'); on.exit(Sys.setenv(PATH = old_path), add = TRUE)
  Sys.setenv(PATH = paste(dirname(compiler), file.path(R.home(), 'bin', 'x64'), old_path, sep = ';'))
  args <- c('-std=gnu++17', '-O2', '-shared', '-static-libgcc', '-DNDEBUG', '-DARMA_DONT_USE_OPENMP',
    paste0('-I', shQuote(file.path(R.home(), 'include'))),
    paste0('-I', shQuote(system.file('include', package = 'Rcpp'))),
    paste0('-I', shQuote(system.file('include', package = 'RcppArmadillo'))),
    shQuote(generated), '-o', shQuote(dll), paste0('-L', shQuote(file.path(R.home(), 'bin', 'x64'))),
    '-lR', '-lRlapack', '-lRblas', '-lgfortran', '-lquadmath')
  log <- system2(compiler, args, stdout = TRUE, stderr = TRUE)
  writeLines(log, file.path(cache_dir, 'native_build.log'))
  if (!is.null(attr(log, 'status')) || !file.exists(dll)) stop('Kernel compilation failed; inspect native_build.log in the run cache.')
  sys.source(wrapper, envir = .GlobalEnv)
  invisible(TRUE)
}

check_masked_dat <- function (dat) {
  needed <- c("X1", "X2", "Y1", "Y2", "obs")
  if (!all(needed %in% names(dat))) stop("dat must contain X1, X2, Y1, Y2, obs")
  if (!is.logical(dat$obs) || anyNA(dat$obs)) stop("dat$obs must be a logical matrix without NA")
  if (!identical(dim(dat$Y1), dim(dat$obs)) || !identical(dim(dat$Y2), dim(dat$obs)))
    stop("Y and obs dimensions differ")
  # Deliberately inspect observed responses only: NA/Inf in hidden cells is legal.
  if (any(!is.finite(dat$Y1[dat$obs])) || any(!is.finite(dat$Y2[dat$obs])))
    stop("Observed responses must be finite")
  invisible(TRUE)
}

fit_masked_gaussian <- function (dat, init_params, max_iter = 1000L, tol = 1e-7,
                               min_updates = 10L, stable_rounds = 3L,
                               keep_trace = FALSE, rank_tolerance = 1e-10,
                               audit_normalization = FALSE) {
  check_masked_dat(dat)
  masked_gaussian_fit_cpp(dat$X1, dat$X2, dat$Y1, dat$Y2, dat$obs, init_params,
                         as.integer(max_iter), tol, as.integer(min_updates),
                         as.integer(stable_rounds), keep_trace, rank_tolerance,
                         audit_normalization)
}

step_masked_gaussian <- function (dat, init_params, block = "all", rank_tolerance = 1e-10,
                                audit_normalization = TRUE) {
  check_masked_dat(dat)
  masked_gaussian_step_cpp(dat$X1, dat$X2, dat$Y1, dat$Y2, dat$obs, init_params,
                          block, rank_tolerance, audit_normalization)
}
