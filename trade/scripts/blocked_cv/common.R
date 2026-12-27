# Load the selected engine and fingerprint each blocked CV run.

# Helpers for the current consecutive-two-year matrix CV, package-relative.
this_script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
pkg <- normalizePath(file.path(dirname(this_script), '../..'), winslash = '/', mustWork = TRUE)
helper_dir <- file.path(pkg, 'scripts/blocked_cv')
source(file.path(pkg, 'scripts/common.R'))
source(file.path(helper_dir, 'single_helpers.R'))
source_names <- c('joint', 'metals', 'machinery')
source_id <- function (name) { stopifnot(name %in% source_names); match(name, source_names) - 1L }
load_block_engine <- function (name, compile = FALSE, cache = NULL) {
  if (!is.null(cache)) Sys.setenv(MATRIX_CV_CACHE_DIR = cache)
  eng <- if (name == 'joint') file.path(pkg, 'engine') else file.path(helper_dir, 'engine_single')
  source(file.path(eng, 'code/matrix_fit_bundle.R'), local = .GlobalEnv)
  matrix_load_code(eng, compile)
  if (name != 'joint') {
    rawfit <- fit_masked_gaussian
    assign('fit_masked_gaussian', local({ original <- rawfit; function (dat, ...) original(single_sanitize(dat), ...) }), .GlobalEnv)
  }
}
safe_relative <- function (path) {
  stopifnot(nzchar(path), !grepl('(^[/\\\\]|^[A-Za-z]:)', path),
    !'..' %in% strsplit(gsub('\\', '/', path, fixed = TRUE), '/', fixed = TRUE)[[1]])
  file.path(pkg, path)
}
block_output <- function (path) {
  stopifnot(startsWith(gsub('\\', '/', path, fixed = TRUE), 'runs/'))
  p <- safe_relative(path); dir.create(p, recursive = TRUE, showWarnings = FALSE)
  normalizePath(p, winslash = '/', mustWork = TRUE)
}
source_dat <- function (dat, name) {
  if (name == 'joint') return(dat)
  dat$active_sources <- (1:2) == source_id(name)
  single_sanitize(dat)
}
code_hash <- function (name) {
  eng <- if (name == 'joint') file.path(pkg, 'engine') else file.path(helper_dir, 'engine_single')
  ff <- c(list.files(eng, pattern = '[.](R|cpp)$', recursive = TRUE, full.names = TRUE),
    list.files(helper_dir, pattern = '[.](R|py)$', recursive = FALSE, full.names = TRUE))
  ff <- sort(unique(ff)); names(ff) <- substring(ff, nchar(pkg) + 2L)
  hashes <- vapply(ff, function (p) digest::digest(readBin(p, 'raw', n = file.info(p)$size), algo = 'sha256', serialize = FALSE), character(1))
  hashes
}
cv_catalog <- function () {
  defs <- new.env(parent = globalenv())
  sys.source(file.path(pkg, 'engine/baseline_code/fit_bundle.R'), envir = defs)
  grid <- defs$catalog_make()
  stopifnot(identical(vapply(grid, function (z) z$id, integer(1)), 1:615),
    all(vapply(grid[610:615], function (z) z$K == 1L && z$r == 0L, logical(1))),
    identical(vapply(grid[610:615], function (z) z$rc, integer(1)), 1:6),
    grid[[1]]$K == 2L, grid[[1]]$rc == 1L, identical(grid[[1]]$r, c(1L, 1L)))
  grid
}

# Each held-out observation uses its own economy and source's training months.
heldout_variance <- function (y, H) {
  rows <- which(H, arr.ind = TRUE)[, 1L]
  units <- unique(rows)
  s2 <- vapply(units, function (i) var(y[i, !H[i, ]]), numeric(1))
  if (any(!is.finite(s2) | s2 <= 0)) stop('SMSE requires positive training variances.')
  s2[match(rows, units)]
}

# Use the same two-group specification for all membership comparisons.
paper_specification <- function (ranking, catalog) {
  n <- nrow(ranking)
  stopifnot(n %in% c(1L, length(catalog)), identical(sort(ranking$id), seq_len(n)),
    is.finite(ranking$cv[1]), ranking$cv[1] == min(ranking$cv))
  cand <- catalog[[1L]]
  pos <- match(cand$id, ranking$id)
  stopifnot(is.finite(ranking$cv[pos]), ranking$K[pos] == cand$K,
    ranking$rc[pos] == cand$rc, ranking$r_label[pos] == cand$r_label)
  list(candidate = cand, cv = ranking$cv[pos], paper_rank = pos,
    cv_winner_id = if (n > 1L) ranking$id[1] else NA_integer_)
}

block_signature <- function (input, name) digest::digest(list(input = input, code = code_hash(name)), algo = 'sha256')
