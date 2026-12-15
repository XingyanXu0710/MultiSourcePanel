# Limit each worker to one BLAS thread and distribute independent jobs.

nproc_unthreaded <- function(
  command = unname(Sys.which('nproc')),
  execute = base::system2
) {
  if (!nzchar(command))
    return(NA_integer_)
  keys <- c('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT')
  previous <- Sys.getenv(keys, unset = NA_character_)
  on.exit(
    {
      for (key in keys) {
        if (is.na(previous[[key]]))
          Sys.unsetenv(key) else
          do.call(Sys.setenv, setNames(list(previous[[key]]), key))
      }
    },
    add = TRUE
  )
  Sys.unsetenv(keys)
  value <- tryCatch(
    suppressWarnings(execute(command, stdout = TRUE, stderr = FALSE)),
    error = function(e) NA_character_
  )
  value <- suppressWarnings(as.integer(value))
  if (length(value) == 1L && is.finite(value) && value > 0L)
    value else
    NA_integer_
}

available_cpus <- function(
  os_type = .Platform$OS.type,
  detect = parallel::detectCores,
  probe = nproc_unthreaded
) {
  n <- suppressWarnings(detect(logical = TRUE))
  if (length(n) != 1L || !is.finite(n) || n < 1L)
    n <- NA_integer_
  if (os_type == 'unix') {
    limit <- probe()
    if (length(limit) == 1L && is.finite(limit) && limit > 0L)
      n <- if (is.na(n)) limit else min(n, limit)
  }
  if (is.na(n)) 1L else as.integer(n)
}

run_jobs <- function(jobs, cfg, out, workers, root) {
  if (!length(jobs))
    return(list())
  workers <- min(workers, length(jobs))
  if (workers == 1L)
    return(lapply(jobs, function(j) run_one(j, cfg, out)))
  if (.Platform$OS.type == 'unix') {
    return(parallel::mclapply(
      jobs,
      function(j) run_one(j, cfg, out),
      mc.cores = workers,
      mc.preschedule = FALSE,
      mc.set.seed = FALSE,
      mc.cleanup = TRUE
    ))
  }
  # Windows: independent R processes, same seeds and same compiled updates.
  cl <- parallel::makePSOCKcluster(workers, outfile = '')
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(
    cl,
    function(root) {
      options(warn = -1)
      Sys.setenv(
        OMP_NUM_THREADS = '1',
        OPENBLAS_NUM_THREADS = '1',
        MKL_NUM_THREADS = '1',
        VECLIB_MAXIMUM_THREADS = '1',
        BLIS_NUM_THREADS = '1'
      )
      assign('PACKAGE_ROOT', root, envir = .GlobalEnv)
      for (file in c(
        'R/dgp.R',
        'R/metrics.R',
        'R/cv.R',
        'R/runner.R',
        'engine/fit.R'
      ))
        sys.source(file.path(root, file), envir = .GlobalEnv)
      load_engine(root)
      NULL
    },
    root
  )
  parallel::parLapplyLB(
    cl,
    jobs,
    function(j, cfg, out) run_one(j, cfg, out),
    cfg = cfg,
    out = out
  )
}
