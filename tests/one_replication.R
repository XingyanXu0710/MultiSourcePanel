#!/usr/bin/env Rscript
# Run every candidate for one archived Gaussian panel without changing its settings.
PACKAGE_ROOT <- normalizePath("simulation", winslash = "/")
for (name in c("runtime", "runner", "dgp", "metrics", "cv")) {
  source(file.path(PACKAGE_ROOT, "R", paste0(name, ".R")))
}
source("simulation/engine/fit.R")
source("simulation/configs/production.R")
load_engine(PACKAGE_ROOT)
job <- list(N = config$NT[1L, 1L], T = config$NT[1L, 2L],
            seed = config$seed_start, mode = "gaussian")
out <- tempfile("replication-")
res <- run_one(job, config, out)
if (!identical(res$status, "ok")) stop(res$error)
ref <- read.csv("results/simulation/cv200/selected_by_replication.csv")
ref <- subset(ref, N == job$N & T == job$T & mode == job$mode & seed == job$seed)
grid <- read.csv(file.path(out, "jobs", job_name(job), "cv_folds.csv"))
stopifnot(nrow(ref) == 1L, nrow(grid) == length(config$Ks) * length(config$ranks) * config$V * config$W)
cat(sprintf("Archived: K = %d, r = %d, CV = %.10f\n", ref$K, ref$r, ref$CV))
cat(sprintf("Local:    K = %d, r = %d, CV = %.10f\n",
            res$selected$K, res$selected$r, res$selected$CV))
stopifnot(res$selected$K == ref$K, res$selected$r == ref$r)
