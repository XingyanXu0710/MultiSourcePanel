#!/usr/bin/env Rscript
# Run, resume or summarize independent panel simulations.

options(warn = -1)
Sys.setenv(
  OMP_NUM_THREADS = '1',
  OPENBLAS_NUM_THREADS = '1',
  MKL_NUM_THREADS = '1',
  VECLIB_MAXIMUM_THREADS = '1',
  BLIS_NUM_THREADS = '1'
)
entry <- grep('^--file=', commandArgs(FALSE), value = TRUE)
if (length(entry) != 1L)
  stop('Use Rscript run_simulation.R ...')
PACKAGE_ROOT <- normalizePath(
  dirname(sub('^--file=', '', entry)),
  winslash = '/',
  mustWork = TRUE
)
args <- commandArgs(TRUE)
action <- if (length(args)) args[1L] else 'help'
if (action %in% c('help', '--help', '-h')) {
  cat(
    'Rscript --vanilla run_simulation.R run --config configs/test.R --output runs/test --workers 40 [--cv on|off] [--reps 5]\n',
    'Rscript --vanilla run_simulation.R summarize --output runs/test\n',
    'Rscript --vanilla run_simulation.R check\n',
    sep = ''
  )
  quit(status = 0)
}
if (!action %in% c('run', 'summarize', 'check'))
  stop('Unknown action: ', action)
opt <- list(
  config = 'configs/test.R',
  output = 'runs/test',
  workers = '40',
  cv = NULL,
  reps = NULL
)
rest <- args[-1L]
if (length(rest) %% 2L)
  stop('Options require --name value pairs')
if (length(rest))
  for (i in seq(1L, length(rest), by = 2L)) {
    key <- sub('^--', '', rest[i])
    if (!startsWith(rest[i], '--') || !key %in% names(opt))
      stop('Unknown option: ', rest[i])
    opt[[key]] <- rest[i + 1L]
  }
needed <- c(
  'Rcpp',
  'RcppArmadillo',
  'jsonlite',
  'expm',
  'gtools',
  'mclust',
  'clue',
  'digest'
)
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing))
  stop(
    'Missing packages: ',
    paste(missing, collapse = ', '),
    '. Run Rscript install_dependencies.R'
  )
for (f in c('R/runtime.R', 'R/runner.R'))
  source(file.path(PACKAGE_ROOT, f))
absolute <- function(path) {
  if (!grepl('^(/|[A-Za-z]:)', path))
    path <- file.path(PACKAGE_ROOT, path)
  path
}
out <- absolute(opt$output)
if (action == 'summarize' && !file.exists(file.path(out, 'RUN_FREEZE.rds')))
  stop('No RUN_FREEZE.rds in output directory')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = '/', mustWork = TRUE)
if (action == 'summarize') {
  summarize_run(out)
  quit(status = 0)
}
for (f in c('R/dgp.R', 'R/metrics.R', 'R/cv.R', 'engine/fit.R'))
  source(file.path(PACKAGE_ROOT, f))
if (action == 'check') {
  load_engine(PACKAGE_ROOT)
  cat(
    'CHECK_OK: R/Rcpp engine loaded; available CPUs=',
    available_cpus(),
    '.\n',
    sep = ''
  )
  quit(status = 0)
}
env <- new.env(parent = globalenv())
sys.source(absolute(opt$config), envir = env)
cfg <- env$config
if (is.null(cfg$latent_penalty))
  cfg$latent_penalty <- 0.1
if (is.null(cfg$diverse_starts))
  cfg$diverse_starts <- TRUE
if (!is.null(opt$cv)) {
  if (!opt$cv %in% c('on', 'off'))
    stop('--cv must be on or off')
  cfg$cv <- opt$cv == 'on'
}
if (!is.null(opt$reps))
  cfg$repetitions <- suppressWarnings(as.numeric(opt$reps))
stopifnot(
  is.matrix(cfg$NT),
  ncol(cfg$NT) == 2L,
  all(is.finite(cfg$NT)),
  all(cfg$NT >= 10L),
  all(cfg$NT[, 1L] %% 3L == 0L),
  length(cfg$repetitions) == 1L,
  cfg$repetitions >= 1L,
  cfg$seed_start > 0L,
  is.logical(cfg$cv),
  length(cfg$cv) == 1L,
  !is.na(cfg$cv),
  all(
    cfg$modes %in%
      c('binary', 'gaussian', 'binary_gaussian', 'gaussian_gaussian', 'all')
  ),
  length(cfg$modes) > 0L,
  !anyDuplicated(cfg$modes),
  cfg$V >= 2L,
  cfg$W >= 2L,
  length(cfg$Ks) > 0L,
  length(cfg$ranks) > 0L,
  all(cfg$Ks >= 2L),
  all(cfg$ranks >= 1L),
  cfg$cv_starts >= 1L,
  cfg$full_starts >= 1L,
  cfg$max_iter_cv >= 2L,
  cfg$max_iter_full >= 2L,
  cfg$tol > 0,
  length(cfg$latent_penalty) == 1L,
  is.finite(cfg$latent_penalty),
  cfg$latent_penalty >= 0,
  is.logical(cfg$diverse_starts),
  length(cfg$diverse_starts) == 1L,
  !is.na(cfg$diverse_starts),
  cfg$source_corr > -0.5,
  cfg$source_corr < 1
)
integers <- c(
  cfg$NT,
  cfg$repetitions,
  cfg$seed_start,
  cfg$Ks,
  cfg$ranks,
  cfg$fixed_K,
  cfg$fixed_r,
  cfg$V,
  cfg$W,
  cfg$cv_starts,
  cfg$full_starts,
  cfg$max_iter_cv,
  cfg$max_iter_full
)
stopifnot(
  all(is.finite(integers)),
  all(integers == floor(integers)),
  !anyDuplicated(as.data.frame(cfg$NT)),
  !anyDuplicated(cfg$Ks),
  !anyDuplicated(cfg$ranks),
  cfg$fixed_K >= 2L,
  cfg$fixed_r >= 1L,
  cfg$V <= min(cfg$NT[, 1L]),
  cfg$W <= min(cfg$NT[, 2L])
)
requested <- suppressWarnings(as.numeric(opt$workers))
if (
  length(requested) != 1L ||
    !is.finite(requested) ||
    requested < 1 ||
    requested != floor(requested)
)
  stop('--workers must be a positive integer')
jobs <- list()
for (a in seq_len(nrow(cfg$NT)))
  for (s in seq_len(cfg$repetitions))
    for (m in cfg$modes)
      jobs[[length(jobs) + 1L]] <- list(
        N = cfg$NT[a, 1L],
        T = cfg$NT[a, 2L],
        seed = cfg$seed_start + s - 1L,
        mode = m
      )
ncpu <- available_cpus()
workers <- as.integer(min(requested, ncpu, length(jobs)))
code_files <- sort(c(
  list.files(
    file.path(PACKAGE_ROOT, 'engine'),
    pattern = '[.](R|cpp|h)$',
    recursive = TRUE,
    full.names = TRUE
  ),
  list.files(
    file.path(PACKAGE_ROOT, 'R'),
    pattern = '[.]R$',
    full.names = TRUE
  ),
  file.path(PACKAGE_ROOT, 'run_simulation.R')
))
code_hash <- unname(tools::md5sum(code_files))
names(code_hash) <- substring(code_files, nchar(PACKAGE_ROOT) + 2L)
if (anyNA(code_hash))
  stop('Cannot hash all source files')
signature <- digest::digest(
  list(config = cfg, code = code_hash),
  algo = 'sha256'
)
freeze_path <- file.path(out, 'RUN_FREEZE.rds')
if (file.exists(freeze_path)) {
  old <- readRDS(freeze_path)
  if (!identical(old$signature, signature))
    stop(
      'Configuration/code changed. Choose a NEW --output folder; existing results are protected.'
    )
} else {
  freeze <- list(
    signature = signature,
    config = cfg,
    code_hash = code_hash,
    implementation = 'R/Rcpp sequential block updates with safeguarded Newton steps and latent-only L2',
    no_intercept = TRUE,
    latent_parameter_penalty = cfg$latent_penalty,
    beta_penalty = 0,
    source_corr = cfg$source_corr,
    R = R.version.string,
    packages = lapply(setNames(needed, needed), function(x)
      as.character(getNamespaceVersion(x))
    ),
    created = as.character(Sys.time())
  )
  atomic_rds(freeze, freeze_path)
  write_json(freeze, file.path(out, 'RUN_FREEZE.json'))
}
writeLines(as.character(Sys.getpid()), file.path(out, 'MAIN_PID.txt'))
load_engine(PACKAGE_ROOT) # Compile once before fork / PSOCK cache reload.
pending <- Filter(
  function(j) !file.exists(file.path(out, 'jobs', job_name(j), 'result.rds')),
  jobs
)
actual_workers <- if (length(pending)) min(workers, length(pending)) else 0L
cat(
  'START ',
  jsonlite::toJSON(
    list(
      engine = 'R/Rcpp',
      task_unit = 'N,T,seed,mode',
      workers = actual_workers,
      available_cpus = ncpu,
      total_scenarios = length(jobs),
      pending = length(pending),
      cv = cfg$cv,
      candidates_per_scenario = if (cfg$cv)
        length(cfg$Ks) * length(cfg$ranks) else
        0L,
      folds = if (cfg$cv) cfg$V * cfg$W else 0L,
      latent_penalty = cfg$latent_penalty
    ),
    auto_unbox = TRUE
  ),
  '\n',
  sep = ''
)
flush.console()
if (length(pending)) {
  ans <- run_jobs(pending, cfg, out, actual_workers, PACKAGE_ROOT)
  for (a in seq_along(ans))
    if (is.null(ans[[a]]) || inherits(ans[[a]], 'try-error')) {
      dir <- file.path(out, 'jobs', job_name(pending[[a]]))
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      write_json(
        list(
          status = 'failed',
          id = job_name(pending[[a]]),
          error = 'Worker terminated outside fitting error handler; inspect the run log.'
        ),
        file.path(dir, 'error.json')
      )
    }
}
summarize_run(out)
status <- jsonlite::read_json(
  file.path(out, 'table_export_status.json'),
  simplifyVector = TRUE
)
if (!isTRUE(status$complete))
  quit(status = 2L)
