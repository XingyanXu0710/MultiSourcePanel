#!/usr/bin/env Rscript
# Export saved estimates or refit the joint model and its common-factor benchmarks.

script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
root <- package_root()
opt <- read_options(list(mode = 'reference', out = 'runs/reference', workers = '1'))
stopifnot(opt$mode %in% c('reference', 'refit', 'smoke'))
workers <- as.integer(opt$workers); stopifnot(is.finite(workers), workers >= 1L)
out <- output_dir(root, opt$out)
model <- readRDS(file.path(root, 'data/model.rds')); validate_inputs(model, root)
load_engine(root, compile = opt$mode != 'reference', cache = file.path(out, 'build_cache'))
catalog <- Filter(function (z) z$K >= 2L, catalog_make())
stopifnot(length(catalog) == 609L, identical(catalog[[1]]$r, c(1L, 1L)))
dat <- model[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
signature <- run_signature(root, model)
if (opt$mode == 'reference') {
  grouped <- readRDS(file.path(root, 'reference/fit/full_c0001.rds'))
  baselines <- lapply(1:2, function (rc) readRDS(file.path(root, sprintf('reference/fit/common_rc%d/fit.rds', rc))))
} else {
  grouped <- fit_full_candidate(dat, catalog[[1]], file.path(out, 'fit/full'), signature, workers,
    if (opt$mode == 'smoke') 1001L else 1001:1040)
  if (opt$mode == 'smoke') {
    stopifnot(isTRUE(grouped$fit$valid), is.finite(grouped$sse))
    write_json(list(status = 'passed', N = 45L, T = 120L, candidates = 609L, masks = 10L,
      compiled_from_source = TRUE, start = 1001L, SSE = grouped$sse, converged = grouped$fit$converged), file.path(out, 'smoke_check.json'))
    cat('Smoke check passed. This is one start, not the 40-start result.\n')
    quit(save = 'no')
  }
  baselines <- lapply(1:2, function (rc) fit_full_candidate(dat,
    list(id = 609L + rc, K = 1L, rc = as.integer(rc), r = 0L, r_label = '0'),
    file.path(out, paste0('fit/common_rc', rc)), signature, workers))
}
source(file.path(root, 'scripts/export_fit.R'))
export_analysis(root, out, grouped, baselines,
  if (opt$mode == 'reference') 'Saved full-sample fit also selected by current consecutive two-year blocked CV; reproduced exports' else 'Fresh 40-start full-sample refit of the blocked-CV-selected structure')
write_json(list(mode = opt$mode, signature = signature, completed = format(Sys.time(), tz = 'UTC', usetz = TRUE),
  R = R.version.string, platform = R.version$platform, packages = dependency_versions()), file.path(out, 'run_metadata.json'))
