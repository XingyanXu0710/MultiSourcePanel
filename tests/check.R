#!/usr/bin/env Rscript
# Check the archived design, distribution hashes and the complete block masks.
PACKAGE_ROOT <- normalizePath("simulation", winslash = "/")
source("simulation/configs/production.R")
source("simulation/R/dgp.R")
source("simulation/R/cv.R")
source("simulation/run_oracle.R")
freeze <- jsonlite::read_json("results/simulation/cv200/RUN_FREEZE.json", simplifyVector = TRUE)
oracle <- jsonlite::read_json("results/simulation/oracle200/ORACLE_FREEZE.json", simplifyVector = TRUE)
manifest <- read.csv("simulation/SOURCES.csv", stringsAsFactors = FALSE)
actual <- unname(tools::md5sum(file.path(PACKAGE_ROOT, manifest$file)))
stopifnot(
  identical(actual, manifest$distributed_md5),
  identical(sort(freeze$code_hash), sort(manifest$original_md5[
    startsWith(manifest$file, "engine/") | startsWith(manifest$file, "R/") |
      manifest$file == "run_simulation.R"
  ])),
  oracle$patch_md5 == manifest$original_md5[manifest$file == "run_oracle.R"],
  length(check_engine(PACKAGE_ROOT)) == 16L,
  isTRUE(all.equal(config, freeze$config, tolerance = 0))
)
for (i in seq_len(nrow(config$NT))) {
  n <- config$NT[i, 1L]
  tt <- config$NT[i, 2L]
  split <- make_folds(n, tt, config$V, config$W, 100000L + config$seed_start)
  stopifnot(
    length(split$folds) == config$V * config$W,
    all(diff(split$time_fold) %in% 0:1),
    all(Reduce("+", lapply(split$folds, function(f) f$held)) == 1L)
  )
  for (f in split$folds) {
    stopifnot(
      identical(f$held, !f$observed),
      all(rowSums(f$observed) > 0L), all(colSums(f$observed) > 0L)
    )
  }
}
panel <- gen_data(config$NT[1, 1], config$NT[1, 2], config$seed_start, config$source_corr)
stopifnot(
  identical(panel$meta$intercept, FALSE),
  panel$meta$source_corr == config$source_corr,
  panel$meta$K == config$fixed_K,
  all(panel$meta$r_values == config$fixed_r),
  all(panel$y_1 %in% 0:1)
)
for (x in panel[c("x_1", "x_2", "x_3")]) {
  stopifnot(max(abs(apply(x, c(1, 3), mean))) < 1e-12,
            max(abs(apply(x^2, c(1, 3), mean) - 1)) < 1e-12)
}

# Check the validation score for binary and Gaussian responses.
local({
  predict_eta <- function(dat, params) params
  score <- validation_loss_sum
  environment(score) <- environment()
  held <- matrix(FALSE, 3, 5)
  held[2:3, 1:2] <- TRUE
  dat <- list(
    weights = c(0.5, 0.5, 0), families = c("binomial", "gaussian", "gaussian"),
    y_1 = rbind(rep(0, 5), c(1, 1, 0, 0, 1), c(0, 1, 1, 1, 0)),
    y_2 = rbind(rep(0, 5), c(2, 4, 2, 4, 6), c(3, 6, 3, 6, 9))
  )
  eta <- list(matrix(qlogis(0.75), 3, 5), matrix(0, 3, 5))
  # Binary training variances are 1/3. Gaussian training variances are 4 and 9.
  binary <- (3 * 0.25^2 + 0.75^2) / (1 / 3)
  gaussian <- (2^2 + 4^2) / 4 + (3^2 + 6^2) / 9
  stopifnot(isTRUE(all.equal(score(dat, eta, held), (binary + gaussian) / 2)))
})
cat("Verified simulation sources, production settings, covariates, fold designs and validation scores.\n")
