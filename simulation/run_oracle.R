#!/usr/bin/env Rscript
# Fit the three-source model with known labels and check membership after each sweep.

oracle_load <- function(root) {
  options(warn = -1)
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    BLIS_NUM_THREADS = "1"
  )
  for (f in c(
    "R/runtime.R",
    "R/runner.R",
    "R/dgp.R",
    "R/metrics.R",
    "engine/fit.R"
  ))
    sys.source(file.path(root, f), envir = .GlobalEnv)
  load_engine(root)
  invisible(TRUE)
}

# Use the original fit_one_start and step_parameters, with exactly one local
# substitution. No edits or overrides in .GlobalEnv or the original R/Rcpp files.
oracle_fit <- function(obs, labels, cfg, fit_seed) {
  mask <- matrix(TRUE, nrow(obs$y_1), ncol(obs$y_1))
  dat <- engine_data(obs, mask)
  target <- as.integer(labels) + 0L
  K <- cfg$fixed_K
  r <- cfg$fixed_r
  stopifnot(
    length(target) == nrow(mask),
    all(target %in% seq_len(K)),
    all(tabulate(target, nbins = K) > 0L)
  )
  options(simulation.latent_penalty = cfg$latent_penalty)
  set.seed(fit_seed)
  # Fixed labels bypass k-means. The original GLMs and residual SVDs are deterministic.
  init <- initialize_masked(dat, mask, K, r, initial_group = target + 0L)
  stopifnot(identical(as.integer(init$g), target))
  checked <- 0L
  e <- new.env(parent = environment(step_parameters))
  e$Update_group_cpp <- function(params, ...) {
    stopifnot(identical(as.integer(params$g), target))
    checked <<- checked + 1L
    params
  }
  e$step_parameters <- step_parameters
  environment(e$step_parameters) <- e
  fit <- fit_one_start
  environment(fit) <- e
  z <- fit(
    dat,
    mask,
    K,
    r,
    cfg$max_iter_full,
    cfg$tol,
    fit_seed,
    initial = init
  )
  if (!isTRUE(z$valid))
    stop("Invalid oracle fit: ", z$reason)
  stopifnot(
    checked > 0L,
    checked == z$iterations - 1L,
    identical(as.integer(z$params$g), target),
    isTRUE(z$diagnostics$identification_every_sweep)
  )
  z$label_checks <- checked
  z
}

oracle_job <- function(j, cfg, out) {
  id <- job_name(j)
  path <- file.path(out, "jobs", paste0(id, ".rds"))
  tryCatch(
    {
      d <- gen_data(j$N, j$T, j$seed, source_corr = cfg$source_corr)
      d$weights <- mode_weights("all")
      d$families <- c("binomial", "gaussian", "gaussian")
      # Only X, Y, families, weights and the known partition enter estimation.
      obs <- d[c(
        "x_1",
        "x_2",
        "x_3",
        "y_1",
        "y_2",
        "y_3",
        "families",
        "weights"
      )]
      fit <- oracle_fit(obs, d$g, cfg, as.integer(90000L + j$seed - 1000L))
      # Only now use the generating parameters for the paper's recovery metrics.
      a <- evaluate_fit(d, fit$params, d$weights, "oracle")
      stopifnot(
        a$CCR == 1,
        a$ARI == 1,
        a$K == 3,
        a$rc == 2,
        a$r == 2,
        all(is.finite(unlist(a[c("D_proj", paste0("beta_mse_source", 1:3))])))
      )
      a$CCR <- a$ARI <- NA_real_
      a <- cbind(
        N = j$N,
        T = j$T,
        mode = "all",
        seed = j$seed,
        a[setdiff(names(a), c("N", "T"))],
        converged = fit$converged,
        iterations = fit$iterations,
        training_loss = fit$loss,
        label_checks = fit$label_checks,
        max_id_error = max(unlist(fit$diagnostics$identification_max_errors))
      )
      atomic_rds(a, path)
      cat(sprintf(
        "RESULT %s ok iter=%d converged=%s D_proj=%.5f\n",
        id,
        fit$iterations,
        fit$converged,
        a$D_proj
      ))
      flush.console()
      TRUE
    },
    error = function(err) {
      cat(sprintf("ERROR %s %s\n", id, conditionMessage(err)))
      flush.console()
      FALSE
    }
  )
}

oracle_export <- function(paths, jobs, cfg, out, root) {
  present <- file.exists(paths)
  write_json(
    list(
      expected = length(paths),
      completed = sum(present),
      complete = all(present),
      missing = basename(paths[!present])
    ),
    file.path(out, "oracle_status.json")
  )
  if (!all(present))
    stop(
      "Incomplete oracle run. See oracle_status.json and rerun the same command."
    )
  d <- do.call(rbind, lapply(paths, readRDS))
  stopifnot(
    nrow(d) == length(jobs),
    all(d$fit_type == "oracle"),
    all(d$mode == "all"),
    all(d$label_checks == d$iterations - 1L),
    all(d$max_id_error <= 1e-7),
    all(is.na(d$CCR)),
    all(is.na(d$ARI)),
    identical(
      sprintf("N%d_T%d_seed%d_all", d$N, d$T, d$seed),
      unname(vapply(jobs, job_name, character(1)))
    )
  )
  write.csv(
    d,
    file.path(out, "oracle_by_replication.csv"),
    row.names = FALSE,
    na = ""
  )
  metrics <- c(paste0("beta_mse_source", 1:3), "D_proj")
  summary <- do.call(
    rbind,
    lapply(seq_len(nrow(cfg$NT)), function(i) {
      x <- d[d$N == cfg$NT[i, 1] & d$T == cfg$NT[i, 2], ]
      stopifnot(identical(
        as.integer(x$seed),
        seq.int(cfg$seed_start, length.out = cfg$repetitions)
      ))
      s <- data.frame(
        N = x$N[1],
        T = x$T[1],
        mode = "all",
        fit_type = "oracle",
        n = nrow(x),
        n_converged = sum(x$converged)
      )
      for (m in metrics) {
        stopifnot(all(is.finite(x[[m]])))
        s[[paste0(m, "_mean")]] <- mean(x[[m]])
        s[[paste0(m, "_sd")]] <- sd(x[[m]])
      }
      s
    })
  )
  write.csv(
    summary,
    file.path(out, "oracle_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  if (cfg$repetitions >= 2L) {
    table_rows <- vapply(
      c(150L, 300L),
      function(n) {
        cells <- unlist(lapply(c(150L, 300L), function(tt) {
          a <- summary[summary$N == n & summary$T == tt, ]
          c(
            vapply(
              metrics,
              function(m)
                sprintf(
                  "\\ms{%.4f}{%.4f}",
                  a[[paste0(m, "_mean")]],
                  a[[paste0(m, "_sd")]]
                ),
              character(1)
            ),
            "-"
          )
        }))
        paste0("  & oracle & ", paste(cells, collapse = " & "), " \\\\*")
      },
      character(1)
    )
    writeLines(
      c(
        paste0("% Oracle, ", cfg$repetitions, " replications per setting."),
        "% N=150",
        table_rows[1],
        "% N=300",
        table_rows[2]
      ),
      file.path(out, "oracle_rows.tex")
    )
    template <- file.path(root, "table1_oracle_blank.tex")
    if (cfg$repetitions == 200L && file.exists(template)) {
      tab <- readLines(template, warn = FALSE, encoding = "UTF-8")
      ii <- grep("^ *& *oracle *&", tab)
      if (length(ii) == 2L && all(!grepl("ms\\{", tab[ii]))) {
        tab[ii] <- table_rows
        writeLines(tab, file.path(out, "table1_with_oracle.tex"))
      }
    }
  }
  cat(sprintf(
    "SUMMARY completed=%d converged=%d output=%s\n",
    nrow(d),
    sum(d$converged),
    out
  ))
}

# Hash the R/Rcpp sources actually used, allowing LF/CRLF conversion in transit.
# The distribution checksums cover the formatted sources listed in SOURCES.csv.
check_engine <- function(root) {
  expected <- c(
    "engine/fit.R" = "1ba82dc11ed6af5ccc29fbec941e0ded",
    "engine/masked_initialization.R" = "c24fe384cac5b9f7f559264a632eac20",
    "engine/original_initialization.R" = "d61b6b68efeb48e72b45547e1980f935",
    "engine/stable_newton.h" = "d81bf2a9bb6e03d274d6e493c869312b",
    "engine/Update_beta_cpp.cpp" = "234713c4a93166f90bc85f19c872937b",
    "engine/Update_fc_cpp.cpp" = "d1855606ce0203f554ea5ad3f43bd08b",
    "engine/Update_fj_cpp.cpp" = "bbe2f7ddfa294d9590e8dbf42d2bf245",
    "engine/Update_group_cpp.cpp" = "074a394e9e51db72ba032c6ccb2669a4",
    "engine/Update_lambda_c_cpp.cpp" = "377a131cc0a03ba4a6b9702c4cf3dcbf",
    "engine/Update_lambda_j_cpp.cpp" = "5000c2573b3f2493c80d7ba98ddfe2c9",
    "R/cv.R" = "ac8bd7d3375662389d32eb4be941abf3",
    "R/dgp.R" = "600b51400611bcbf254b874c48349e72",
    "R/metrics.R" = "a58fac8e83bb47f4f6e5a41ed9279c5e",
    "R/runner.R" = "bd4af0b36056be53bae0029e1294a3cd",
    "R/runtime.R" = "502107dd2a21e771507f92aa8c99dfbf",
    "run_simulation.R" = "72fd35b5d805b8d4111a6631cd6ea10d"
  )
  actual <- vapply(
    names(expected),
    function(f) {
      p <- file.path(root, f)
      if (!file.exists(p))
        return("MISSING")
      b <- readBin(p, "raw", n = file.info(p)$size)
      digest::digest(
        charToRaw(gsub("\r\n", "\n", rawToChar(b), fixed = TRUE)),
        algo = "md5",
        serialize = FALSE
      )
    },
    character(1)
  )
  bad <- names(expected)[actual != expected]
  if (length(bad))
    stop(
      "Use the original final CV200 package (per-sweep orthogonalization). Different/missing files: ",
      paste(bad, collapse = ", ")
    )
  actual
}

oracle_main <- function() {
  args <- commandArgs(TRUE)
  if (any(args %in% c("--help", "-h"))) {
    cat(
      "Rscript --vanilla run_oracle.R --workers 40 --reps 200 --output runs/oracle_R200\n"
    )
    return(invisible(NULL))
  }
  if (length(args) && args[1] == "run")
    args <- args[-1L]
  opt <- list(workers = "40", reps = "200", output = NULL)
  if (length(args) %% 2L)
    stop("Use --workers, --reps and --output followed by their values")
  for (i in seq_along(args))
    if (i %% 2L) {
      key <- sub("^--", "", args[i])
      if (!key %in% names(opt))
        stop("Unknown argument: ", args[i])
      opt[[key]] <- args[i + 1L]
    }
  stopifnot(
    grepl("^[1-9][0-9]*$", opt$reps),
    grepl("^[1-9][0-9]*$", opt$workers)
  )
  me <- normalizePath(
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
    winslash = "/",
    mustWork = TRUE
  )
  root <- dirname(me)
  req <- c(
    "digest",
    "Rcpp",
    "RcppArmadillo",
    "expm",
    "jsonlite",
    "clue",
    "mclust"
  )
  for (p in req)
    if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p)
  engine_md5 <- check_engine(root)
  # Fixed to the paper's frozen settings; later edits to configs/test.R cannot affect this run.
  cfg <- list(
    NT = rbind(c(150L, 150L), c(150L, 300L), c(300L, 150L), c(300L, 300L)),
    repetitions = as.integer(opt$reps),
    seed_start = 1001L,
    modes = "all",
    cv = FALSE,
    fixed_K = 3L,
    fixed_r = 2L,
    source_corr = 0.3,
    latent_penalty = 0.01,
    max_iter_full = 100L,
    tol = 1e-7,
    full_starts = 1L,
    fixed_labels = TRUE
  )
  if (is.null(opt$output))
    opt$output <- paste0("runs/oracle_R", cfg$repetitions)
  out <- opt$output
  if (!grepl("^(/|[A-Za-z]:)", out))
    out <- file.path(root, out)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(out, winslash = "/", mustWork = TRUE)
  meta <- file.path(out, "ORACLE_FREEZE.rds")
  stamp <- list(
    config = cfg,
    engine_md5 = engine_md5,
    patch_md5 = unname(tools::md5sum(me)),
    R = R.version.string,
    packages = lapply(setNames(req, req), function(x)
      as.character(getNamespaceVersion(x))
    )
  )
  if (file.exists(meta)) {
    if (!identical(readRDS(meta), stamp))
      stop("Oracle run settings changed. Use a new --output directory.")
  } else if (length(list.files(out, all.files = TRUE, no.. = TRUE)))
    stop("Use a new, empty --output directory.")
  oracle_load(root)
  if (!file.exists(meta))
    atomic_rds(stamp, meta)
  write_json(stamp, file.path(out, "ORACLE_FREEZE.json"))
  dir.create(file.path(out, "jobs"), showWarnings = FALSE)
  writeLines(as.character(Sys.getpid()), file.path(out, "MAIN_PID.txt"))
  jobs <- list()
  for (i in seq_len(nrow(cfg$NT)))
    for (s in seq_len(cfg$repetitions))
      jobs[[length(jobs) + 1L]] <- list(
        N = cfg$NT[i, 1],
        T = cfg$NT[i, 2],
        seed = cfg$seed_start + s - 1L,
        mode = "all"
      )
  paths <- file.path(
    out,
    "jobs",
    paste0(vapply(jobs, job_name, character(1)), ".rds")
  )
  todo <- jobs[!file.exists(paths)]
  workers <- min(available_cpus(), as.integer(opt$workers), length(todo))
  cat(sprintf(
    "START oracle all_sources=TRUE fixed_labels=TRUE cv=FALSE workers=%d pending=%d total=%d\n",
    workers,
    length(todo),
    length(jobs)
  ))
  flush.console()
  if (workers == 1L) {
    ans <- lapply(todo, oracle_job, cfg = cfg, out = out)
  } else if (workers > 1L && .Platform$OS.type == "unix") {
    ans <- parallel::mclapply(
      todo,
      oracle_job,
      cfg = cfg,
      out = out,
      mc.cores = workers,
      mc.preschedule = FALSE,
      mc.set.seed = FALSE
    )
  } else if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers, outfile = "")
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(
      cl,
      function(file) {
        sys.source(file, envir = .GlobalEnv)
        oracle_load(dirname(file))
        TRUE
      },
      me
    )
    ans <- parallel::parLapplyLB(cl, todo, oracle_job, cfg = cfg, out = out)
  }
  oracle_export(paths, jobs, cfg, out, root)
}
if (sys.nframe() == 0L)
  oracle_main()
