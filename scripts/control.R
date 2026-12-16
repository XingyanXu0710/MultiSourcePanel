# Keep data generation, numerical settings and estimation in the study scripts.
print_help <- function() {
  cat(
    "Usage: Rscript run.R --task TASK [options]\n\n",
    "  tables            Rebuild Tables 1 and 2 from archived records\n",
    "  check             Verify the design and load the Rcpp kernels\n",
    "  fixed             Estimate the known structure without CV\n",
    "  simulation        Run blocked CV and full-sample estimation\n",
    "  oracle            Fit the three-source model with known labels\n",
    "  all               Run simulation, oracle and both simulation tables\n",
    "  trade-sources     List the original provider downloads\n",
    "  trade-verify      Check reader-supplied files\n",
    "  trade-panel       Build the estimation inputs and fold assignments\n",
    "  trade-paper       Evaluate the paper structure and refit from raw data\n",
    "  trade-all         Rebuild, select, refit and produce empirical results\n",
    "  trade-tables      Reproduce empirical tables and figures\n",
    "  trade-cv-audit    Audit locally computed cross-validation scores\n",
    "  trade-cv          Run the empirical cross-validation grid\n",
    "  trade-refit       Refit all selected models and benchmarks\n",
    "  trade-refit-single  Refit the specified single-source model\n\n",
    "Simulation options: --seeds 200 --workers 40 --output DIR\n",
    "Table options:      --simulation DIR --oracle DIR --output DIR\n",
    "Trade options:      --workers 1 --source all|joint|metals|machinery\n",
    "Use python trade/reproduce.py --help for additional empirical tasks.\n",
    sep = ""
  )
}

parse_options <- function(args) {
  if (length(args) %% 2L) stop("Supply options as --name value pairs.")
  keys <- args[seq(1L, length(args), 2L)]
  if (any(!startsWith(keys, "--")) || anyDuplicated(keys)) {
    stop("Each option must start with -- and appear only once.")
  }
  values <- args[seq(2L, length(args), 2L)]
  if (any(!nzchar(values)) || any(startsWith(values, "--"))) stop("Missing option value.")
  setNames(as.list(values), substring(keys, 3L))
}

invoke <- function(command, args) {
  status <- system2(command, vapply(args, shQuote, character(1), USE.NAMES = FALSE))
  if (status != 0L) stop("Task failed with exit status ", status, ".")
  invisible(status)
}

main <- function(root, args) {
  if (!length(args) || any(args %in% c("--help", "-h"))) return(print_help())
  old <- setwd(root)
  on.exit(setwd(old), add = TRUE)
  opt <- parse_options(args)
  task <- opt[["task"]]
  if (is.null(task)) stop("Choose --task or run with --help.")
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  run_r <- function(...) invoke(rscript, c("--vanilla", ...))
  value <- function(key, fallback) if (is.null(opt[[key]])) fallback else opt[[key]]
  allow <- function(...) {
    bad <- setdiff(names(opt), c("task", ...))
    if (length(bad)) stop("Unsupported option for ", task, ": --", bad[1L])
  }
  for (name in intersect(names(opt), c("workers", "seeds"))) {
    if (!grepl("^[1-9][0-9]*$", opt[[name]])) stop("Expected a positive integer for --", name)
  }

  if (task == "tables") {
    allow("simulation", "oracle", "output")
    return(run_r("scripts/simulation_tables.R",
                 "--simulation", value("simulation", "results/simulation/cv200"),
                 "--oracle", value("oracle", "results/simulation/oracle200"),
                 "--output", value("output", "output/tables")))
  }
  if (task == "check") {
    allow()
    run_r("tests/check.R")
    return(run_r("simulation/run_simulation.R", "check", "--output", file.path(root, "output/check")))
  }
  if (startsWith(task, "trade-")) {
    action <- substring(task, 7L)
    allowed <- switch(action,
      "tables" =, "verify" =, "sources" =, "panel" = character(),
      "refit" =, "all" =, "paper" = "workers",
      "cv-audit" = "source",
      "cv" =, "refit-single" = c("source", "workers"),
      stop("Unknown empirical task. Run with --help.")
    )
    allow(allowed)
    if (action == "refit-single" && !isTRUE(opt[["source"]] %in% c("metals", "machinery"))) {
      stop("Specify --source metals or --source machinery.")
    }
    python <- Sys.getenv("MULTISOURCE_PYTHON", if (.Platform$OS.type == "windows") "python" else "python3")
    cmd <- c("trade/reproduce.py", action, "--rscript", rscript)
    for (k in intersect(allowed, names(opt))) cmd <- c(cmd, paste0("--", k), opt[[k]])
    return(invoke(python, cmd))
  }
  if (!task %in% c("simulation", "oracle", "fixed", "all")) stop("Unknown task. Run with --help.")
  allow("seeds", "workers", "output")
  reps <- value("seeds", "200")
  dest <- path.expand(value("output", file.path("output", paste0(task, "_R", reps))))
  if (!grepl("^(/|[A-Za-z]:|\\\\)", dest)) dest <- file.path(root, dest)
  sim_dir <- if (task == "all") file.path(dest, "simulation") else dest
  oracle_dir <- if (task == "all") file.path(dest, "oracle") else dest
  common <- c("--reps", reps, "--workers", value("workers", "40"))

  if (task %in% c("simulation", "fixed", "all")) {
    run_r("simulation/run_simulation.R", "run", "--config", "configs/production.R",
          "--cv", if (task == "fixed") "off" else "on", common, "--output", sim_dir)
  }
  if (task %in% c("oracle", "all")) {
    run_r("simulation/run_oracle.R", common, "--output", oracle_dir)
  }
  if (task == "all") {
    run_r("scripts/simulation_tables.R", "--simulation", sim_dir, "--oracle", oracle_dir,
          "--output", file.path(dest, "tables"))
  }
  invisible(NULL)
}
