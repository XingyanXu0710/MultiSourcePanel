# Run a single panel and source combination, then aggregate completed jobs.

atomic_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Unable to save checkpoint: ", path)
}
write_json <- function(x, path)
  jsonlite::write_json(
    x,
    path,
    pretty = TRUE,
    auto_unbox = TRUE,
    digits = 17,
    na = "null"
  )
job_name <- function(j) sprintf("N%d_T%d_seed%d_%s", j$N, j$T, j$seed, j$mode)

run_one <- function(j, cfg, out) {
  options(
    simulation.latent_penalty = if (is.null(cfg$latent_penalty))
      0 else
      cfg$latent_penalty
  )
  options(
    simulation.diverse_starts = if (is.null(cfg$diverse_starts))
      TRUE else
      cfg$diverse_starts
  )
  id <- job_name(j)
  dir <- file.path(out, "jobs", id)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(file.path(dir, "result.rds")))
    return(readRDS(file.path(dir, "result.rds")))
  started <- proc.time()[3]
  warnings_seen <- character()
  result <- tryCatch(
    withCallingHandlers(
      {
        dat <- gen_data(j$N, j$T, j$seed, source_corr = cfg$source_corr)
        dat$weights <- mode_weights(j$mode)
        dat$families <- c("binomial", "gaussian", "gaussian")
        if (isTRUE(cfg$save_data))
          atomic_rds(dat, file.path(dir, "data.rds"))
        # Same split and start seeds for every candidate and source mode of a panel.
        fold_seed <- as.integer(100000L + j$seed)
        fit_seed <- as.integer(90000L + j$seed - 1000L)
        full_fit <- function(K, r) {
          path <- file.path(dir, sprintf("full_K%d_r%d.rds", K, r))
          if (file.exists(path))
            return(readRDS(path))
          write_json(
            list(
              dataset = id,
              stage = "full_fit",
              K = K,
              r = r,
              starts = cfg$full_starts
            ),
            file.path(dir, "progress.json")
          )
          fit <- fit_multistart(
            dat,
            matrix(TRUE, j$N, j$T),
            K = K,
            r = r,
            starts = cfg$full_starts,
            max_iter = cfg$max_iter_full,
            tol = cfg$tol,
            seed = fit_seed
          )
          if (!isTRUE(fit$valid))
            stop("No valid full fit for K=", K, ",r=", r)
          atomic_rds(fit, path)
          fit
        }
        recovery <- list()
        selected <- NULL
        cand_rows <- list()
        fold_rows <- list()
        # Save fixed-structure diagnostics before selection, including when CV fails.
        fit <- full_fit(cfg$fixed_K, cfg$fixed_r)
        fit_type <- if (cfg$fixed_K == 3L && cfg$fixed_r == 2L)
          "true_structure" else
          "fixed_structure"
        recovery[[1L]] <- cbind(
          evaluate_fit(dat, fit$params, dat$weights, fit_type),
          converged = isTRUE(fit$converged),
          iterations = fit$iterations,
          training_loss = fit$loss
        )
        interim <- recovery[[1L]]
        interim <- cbind(
          N = j$N,
          T = j$T,
          mode = j$mode,
          seed = j$seed,
          interim[, setdiff(names(interim), c("N", "T")), drop = FALSE]
        )
        write.csv(interim, file.path(dir, "recovery.csv"), row.names = FALSE)
        if (isTRUE(cfg$cv)) {
          partition <- make_folds(j$N, j$T, cfg$V, cfg$W, fold_seed)
          atomic_rds(partition, file.path(dir, "folds.rds"))
          grid <- expand.grid(K = cfg$Ks, r = cfg$ranks)
          grid <- grid[order(grid$K, grid$r), , drop = FALSE]
          for (a in seq_len(nrow(grid))) {
            K <- grid$K[a]
            r <- grid$r[a]
            path <- file.path(dir, sprintf("cv_K%d_r%d.rds", K, r))
            if (file.exists(path))
              ans <- readRDS(path) else {
              ans <- candidate_cv(
                dat,
                partition$folds,
                K,
                r,
                cfg,
                fit_seed,
                progress = function(done, total)
                  write_json(
                    list(
                      dataset = id,
                      stage = "CV",
                      completed_candidates = a - 1L,
                      total_candidates = nrow(grid),
                      K = K,
                      r = r,
                      completed_folds = done,
                      total_folds = total
                    ),
                    file.path(dir, "progress.json")
                  )
              )
              atomic_rds(ans, path)
            }
            cand_rows[[a]] <- data.frame(
              K = K,
              rc = r,
              r = r,
              CV = ans$cv,
              valid = is.finite(ans$cv),
              converged_folds = sum(ans$folds$converged)
            )
            fold_rows[[a]] <- ans$folds
            write_json(
              list(
                dataset = id,
                stage = "CV",
                completed_candidates = a,
                total_candidates = nrow(grid)
              ),
              file.path(dir, "progress.json")
            )
          }
          candidates <- do.call(rbind, cand_rows)
          write.csv(
            candidates,
            file.path(dir, "cv_candidates.csv"),
            row.names = FALSE
          )
          write.csv(
            do.call(rbind, fold_rows),
            file.path(dir, "cv_folds.csv"),
            row.names = FALSE
          )
          idx <- order(candidates$CV, candidates$K, candidates$r)[1]
          if (!is.finite(candidates$CV[idx]))
            stop("All CV candidates invalid; see cv_folds.csv")
          selected <- candidates[idx, , drop = FALSE]
          fit <- full_fit(selected$K, selected$r)
          recovery[[length(recovery) + 1L]] <- cbind(
            evaluate_fit(dat, fit$params, dat$weights, "CV_selected"),
            converged = isTRUE(fit$converged),
            iterations = fit$iterations,
            training_loss = fit$loss
          )
        }
        recover <- do.call(rbind, recovery)
        recover <- cbind(
          N = j$N,
          T = j$T,
          mode = j$mode,
          seed = j$seed,
          recover[, setdiff(names(recover), c("N", "T")), drop = FALSE]
        )
        write.csv(recover, file.path(dir, "recovery.csv"), row.names = FALSE)
        list(
          status = "ok",
          id = id,
          job = j,
          selected = selected,
          recovery = recover,
          seconds = unname(proc.time()[3] - started),
          warnings = unique(warnings_seen)
        )
      },
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e)
      list(
        status = "failed",
        id = id,
        job = j,
        error = conditionMessage(e),
        seconds = unname(proc.time()[3] - started),
        warnings = unique(warnings_seen)
      )
  )
  write_json(
    result,
    file.path(dir, if (result$status == "ok") "result.json" else "error.json")
  )
  if (result$status == "ok")
    atomic_rds(result, file.path(dir, "result.rds"))
  write_json(
    list(dataset = id, stage = result$status),
    file.path(dir, "progress.json")
  )
  info <- list(
    dataset = id,
    status = result$status,
    seconds = round(result$seconds, 2)
  )
  if (!is.null(result$selected))
    info <- c(
      info,
      list(
        selected_K = result$selected$K,
        selected_r = result$selected$r,
        CV = result$selected$CV
      )
    )
  if (result$status == "ok") {
    z <- result$recovery[result$recovery$fit_type != "CV_selected", ][
      1,
      ,
      drop = FALSE
    ]
    info <- c(
      info,
      list(
        fixed_CCR = z$CCR,
        fixed_D_proj = z$D_proj,
        fixed_converged = z$converged,
        fixed_beta_MSE = as.list(z[
          1,
          grep('^beta_mse_source', names(z)),
          drop = FALSE
        ]),
        latent_penalty = if (is.null(cfg$latent_penalty))
          0 else
          cfg$latent_penalty
      )
    )
    if (!is.null(result$selected)) {
      q <- result$recovery[result$recovery$fit_type == 'CV_selected', ][
        1,
        ,
        drop = FALSE
      ]
      info <- c(
        info,
        list(
          selected_CCR = q$CCR,
          selected_D_proj = q$D_proj,
          selected_converged = q$converged,
          selected_beta_MSE = as.list(q[
            1,
            grep('^beta_mse_source', names(q)),
            drop = FALSE
          ]),
          selected_converged_folds = result$selected$converged_folds
        )
      )
    }
  } else
    info$error <- result$error
  cat(
    "RESULT ",
    jsonlite::toJSON(info, auto_unbox = TRUE, digits = 8),
    "\n",
    sep = ""
  )
  flush.console()
  result
}

summarize_run <- function(out) {
  files <- list.files(
    file.path(out, "jobs"),
    pattern = "^result[.]rds$",
    recursive = TRUE,
    full.names = TRUE
  )
  results <- lapply(files, readRDS)
  errors <- list.files(
    file.path(out, "jobs"),
    pattern = "^error[.]json$",
    recursive = TRUE,
    full.names = TRUE
  )
  errors <- errors[!file.exists(file.path(dirname(errors), "result.rds"))]
  freeze <- readRDS(file.path(out, "RUN_FREEZE.rds"))
  expected <- nrow(freeze$config$NT) *
    freeze$config$repetitions *
    length(freeze$config$modes)
  write_json(
    list(
      expected = expected,
      completed = length(results),
      failed = length(errors),
      complete = length(results) == expected,
      error_files = errors
    ),
    file.path(out, "table_export_status.json")
  )
  metric_files <- list.files(
    file.path(out, "jobs"),
    pattern = "^recovery[.]csv$",
    recursive = TRUE,
    full.names = TRUE
  )
  if (!length(metric_files)) {
    cat(sprintf(
      "SUMMARY completed=0 expected=%d failed=%d; no recovery rows yet.\n",
      expected,
      length(errors)
    ))
    return(invisible(NULL))
  }
  rows <- do.call(
    rbind,
    lapply(metric_files, read.csv, stringsAsFactors = FALSE)
  )
  rows <- rows[order(rows$N, rows$T, rows$mode, rows$seed, rows$fit_type), ]
  write.csv(
    rows,
    file.path(out, "recovery_by_replication.csv"),
    row.names = FALSE,
    na = ""
  )
  ids <- c("N", "T", "mode", "fit_type")
  metrics <- intersect(
    c(
      "CCR",
      "ARI",
      "D_proj",
      paste0("beta_mse_source", 1:3),
      paste0("coef1_mse_source", 1:3),
      paste0("coef2_mse_source", 1:3),
      paste0("eta_mse_source", 1:3)
    ),
    names(rows)
  )
  ss <- split(rows, interaction(rows[ids], drop = TRUE))
  summary <- do.call(
    rbind,
    lapply(ss, function(d) {
      v <- d[1, ids, drop = FALSE]
      v$n <- nrow(d)
      v$n_converged <- sum(d$converged)
      for (m in metrics) {
        x <- d[[m]][is.finite(d[[m]])]
        v[[paste0(m, "_mean")]] <- if (length(x)) mean(x) else NA_real_
        v[[paste0(m, "_sd")]] <- if (length(x) > 1) sd(x) else NA_real_
        v[[paste0(m, "_n")]] <- length(x)
      }
      v
    })
  )
  write.csv(
    summary,
    file.path(out, "recovery_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  selected <- lapply(results, function(z) {
    if (is.null(z$selected))
      return(NULL)
    cbind(
      N = z$job$N,
      T = z$job$T,
      mode = z$job$mode,
      seed = z$job$seed,
      z$selected
    )
  })
  selected <- do.call(rbind, selected)
  if (!is.null(selected)) {
    write.csv(
      selected,
      file.path(out, "selected_by_replication.csv"),
      row.names = FALSE
    )
    freq <- aggregate(
      rep(1L, nrow(selected)),
      selected[c("N", "T", "mode", "K", "r")],
      sum
    )
    names(freq)[ncol(freq)] <- "count"
    den <- aggregate(count ~ N + T + mode, freq, sum)
    names(den)[4] <- "completed"
    freq <- merge(freq, den)
    freq$proportion <- freq$count / freq$completed
    write.csv(
      freq,
      file.path(out, "selection_frequency.csv"),
      row.names = FALSE
    )
  }
  # A compact ready-to-paste table; all completed replications retained.
  tex <- c(
    "% Means (sample standard deviations); see status JSON for completeness.",
    "\\begin{tabular}{rrllrrrrr}",
    "\\toprule",
    "$N$ & $T$ & Method & Fit & $\\beta_1$ MSE & $\\beta_2$ MSE & $\\beta_3$ MSE & $\\mathcal D_{\\mathrm{proj}}$ & CCR \\\\",
    "\\midrule"
  )
  fmt <- function(row, m) {
    a <- row[[paste0(m, "_mean")]]
    b <- row[[paste0(m, "_sd")]]
    if (!is.finite(a))
      return("--")
    sprintf("%.4f (%s)", a, if (is.finite(b)) sprintf("%.4f", b) else "--")
  }
  for (i in seq_len(nrow(summary))) {
    z <- summary[i, ]
    method <- c(
      binary = "B",
      gaussian = "G1",
      binary_gaussian = "B, G1",
      gaussian_gaussian = "G1, G2",
      all = "B, G1, G2"
    )[[z$mode]]
    tex <- c(
      tex,
      paste0(
        paste(
          c(
            z$N,
            z$T,
            method,
            gsub("_", " ", z$fit_type),
            vapply(
              c(paste0("beta_mse_source", 1:3), "D_proj", "CCR"),
              function(m) fmt(z, m),
              character(1)
            )
          ),
          collapse = " & "
        ),
        " \\\\"
      )
    )
  }
  writeLines(
    c(tex, "\\bottomrule", "\\end{tabular}"),
    file.path(out, "recovery_table.tex")
  )
  cat(sprintf(
    "SUMMARY completed=%d expected=%d failed=%d; files in %s\n",
    length(results),
    expected,
    length(errors),
    out
  ))
  invisible(summary)
}
