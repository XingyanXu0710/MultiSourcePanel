#!/usr/bin/env Rscript
# Fit the two common-only benchmarks and export the freshly refitted joint model.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
root <- package_root()
opt <- read_options(list(workers = '1'))
workers <- as.integer(opt$workers)
stopifnot(is.finite(workers), workers >= 1L)
cv <- Sys.getenv('TRADE_CV_DIR', 'runs/blocked_cv')
stopifnot(cv %in% c('runs/blocked_cv', 'runs/paper_cv'))
out <- output_dir(root, 'runs/reader')
model <- readRDS(file.path(root, 'data/model.rds'))
validate_inputs(model, root)
load_engine(root, TRUE, file.path(root, cv, 'build_cache_joint'))
dat <- model[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
signature <- run_signature(root, model)
folder <- file.path(root, cv, 'joint')
grouped <- readRDS(file.path(folder, 'selected_full_fit.rds'))
ranking <- read.csv(file.path(folder, 'cv_ranking.csv'))
stopifnot(grouped$candidate$id == ranking$id[1], nrow(grouped$starts) == 40L,
          identical(grouped$candidate$r, c(1L, 1L)), grouped$candidate$rc == 1L)
baselines <- lapply(1:2, function(rc) fit_full_candidate(
  dat, list(id = 609L + rc, K = 1L, rc = as.integer(rc), r = 0L, r_label = '0'),
  file.path(out, paste0('fit/common_rc', rc)), signature, workers))
source(file.path(root, 'scripts/export_fit.R'))
role <- if (nrow(ranking) == 609) 'Full grouped CV search' else 'Fixed paper structure'
export_analysis(root, file.path(out, 'analysis'), grouped, baselines, role)
write_json(list(mode = role, cv_dir = cv, signature = signature,
  completed = format(Sys.time(), tz = 'UTC', usetz = TRUE),
  R = R.version.string, platform = R.version$platform, packages = dependency_versions()),
  file.path(out, 'run_metadata.json'))
