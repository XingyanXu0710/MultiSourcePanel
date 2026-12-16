# Shared paths, input validation and full-sample estimation.

# Package-relative paths; no working-directory or original-machine dependency.
package_root <- function () {
  arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)
  if (!length(arg)) stop('Run this script with Rscript --vanilla.')
  normalizePath(file.path(dirname(sub('^--file=', '', arg[1])), '..'), winslash = '/', mustWork = TRUE)
}
read_options <- function (defaults) {
  args <- commandArgs(TRUE)
  if (length(args) %% 2L) stop('Options must be --name value pairs.')
  if (length(args)) for (i in seq(1L, length(args), 2L)) {
    key <- sub('^--', '', args[i])
    if (!startsWith(args[i], '--') || !key %in% names(defaults)) stop('Unknown option: ', args[i])
    defaults[[key]] <- args[i + 1L]
  }
  defaults
}
output_dir <- function (root, relative) {
  if (!nzchar(relative) || grepl('(^[/\\]|^[A-Za-z]:)', relative) || '..' %in% strsplit(gsub('\\', '/', relative, fixed = TRUE), '/', fixed = TRUE)[[1]])
    stop('--out must be a package-relative directory under runs/.')
  relative <- gsub('\\', '/', relative, fixed = TRUE)
  if (!startsWith(relative, 'runs/')) stop('--out must be under runs/. Provider files are read-only inputs.')
  path <- file.path(root, relative)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = '/', mustWork = TRUE)
}
load_engine <- function (root, compile = FALSE, cache = NULL) {
  if (!is.null(cache)) Sys.setenv(MATRIX_CV_CACHE_DIR = cache)
  source(file.path(root, 'engine/code/matrix_fit_bundle.R'), local = .GlobalEnv)
  matrix_load_code(file.path(root, 'engine'), load_kernel = compile)
}
write_json <- function (x, path) jsonlite::write_json(x, path, pretty = TRUE, auto_unbox = TRUE, digits = 17, na = 'null')
dependency_versions <- function () {
  packages <- c('Rcpp', 'RcppArmadillo', 'jsonlite', 'digest', 'clue')
  setNames(lapply(packages, function (p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(getNamespaceVersion(p)) else NA_character_
  }), packages)
}
save_atomic <- function (x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, '.tmp'); saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop('Unable to save checkpoint: ', path)
  invisible(path)
}
validate_inputs <- function (model, root) {
  stopifnot(nrow(model$Y1) == 45L, ncol(model$Y1) == 120L, all(model$obs),
    identical(dimnames(model$Y1), dimnames(model$Y2)),
    identical(colnames(model$Y1), format(seq(as.Date('2010-01-01'), as.Date('2019-12-01'), by = 'month'), '%Y%m')),
    identical(model$metadata$variant, 'full_sample'))
  roster <- read.csv(file.path(root, 'data/country_roster.csv'), stringsAsFactors = FALSE)
  stopifnot(identical(rownames(model$Y1), roster$country))
  for (m in 1:2) {
    yn <- paste0('Y', m); xn <- paste0('X', m)
    stopifnot(identical(model[[yn]], model$raw_response[[yn]] - model$offset[[yn]]),
      identical(dim(model[[xn]]), c(45L, 120L, 3L)), all(is.finite(model[[xn]])))
  }
  invisible(TRUE)
}
run_signature <- function (root, model) {
  files <- list.files(file.path(root, 'engine'), pattern = '[.](R|cpp)$', recursive = TRUE, full.names = TRUE)
  digest::digest(list(model = model, engine = unname(tools::md5sum(sort(files)))), algo = 'sha256')
}
fit_full_candidate <- function (dat, candidate, folder, signature, workers = 1L, seeds = 1001:1040) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  init_data <- masked_initial_data(dat)
  initials <- matrix_initials_for(dat, candidate$K, seeds, init_data)
  save_atomic(initials, file.path(folder, 'initials.rds'))
  jobs <- lapply(seq_along(seeds), function (a) list(index = a, ini = initials[[a]]))
  one <- function (job) {
    path <- file.path(folder, sprintf('start_%04d.rds', job$ini$seed))
    if (file.exists(path)) {
      z <- readRDS(path)
      if (!identical(z$signature, signature) || !identical(z$candidate, candidate)) stop('Checkpoint signature mismatch: ', path)
    } else {
      z <- matrix_start(dat, candidate, job$ini, job$index, init_data, keep_trace = TRUE)
      z$signature <- signature; z$candidate <- candidate; save_atomic(z, path)
    }
    cat('candidate', candidate$id, 'start', job$ini$seed, 'SSE', z$row$sse, '\n'); flush.console()
    z
  }
  # Each start sets its own original seed; scheduling does not change its fit.
  if (workers > 1L && .Platform$OS.type != 'windows') {
    fits <- parallel::mclapply(jobs, one, mc.cores = workers, mc.set.seed = FALSE)
  } else if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    root <- package_root(); cache <- Sys.getenv('MATRIX_CV_CACHE_DIR')
    parallel::clusterExport(cl, c('root', 'cache'), envir = environment())
    parallel::clusterEvalQ(cl, { source(file.path(root, 'scripts/common.R')); load_engine(root, TRUE, cache); NULL })
    fits <- parallel::parLapplyLB(cl, jobs, one)
  } else fits <- lapply(jobs, one)
  if (any(vapply(fits, inherits, logical(1), 'try-error'))) stop('At least one worker failed.')
  rows <- do.call(rbind, lapply(fits, function (z) z$row)); w <- which.min(rows$sse)
  if (!length(w) || !isTRUE(rows$valid[w])) stop('All starts invalid; inspect checkpoints.')
  answer <- list(fit = fits[[w]]$fit, sse = rows$sse[w], starts = rows, groups = lapply(fits, function (z) z$group),
    candidate = candidate, selected_start = rows$start[w], signature = signature)
  save_atomic(answer, file.path(folder, 'fit.rds'))
  write.csv(rows, file.path(folder, 'starts.csv'), row.names = FALSE)
  answer
}
