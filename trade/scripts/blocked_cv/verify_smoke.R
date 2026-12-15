# Compare the first candidate and first holdout with archived estimates.

# Check small fresh fits against the original saved candidate-1/fold-1 fits.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(out = 'runs/blocked_cv_validation'))
out <- block_output(opt$out); rows <- list()
for (name in source_names) {
  load_block_engine(name, FALSE)
  fresh <- readRDS(file.path(out, name, 'smoke/h01_c0001.rds'))
  old <- readRDS(file.path(pkg, 'reference/blocked_cv', name, 'fits/h01_c0001.rds'))
  dat <- readRDS(file.path(out, name, 'inputs.rds'))$masks[[1]]$dat
  a <- matrix_predict(dat, fresh$fit$params); b <- matrix_predict(dat, old$fit$params)
  active <- if (name == 'joint') 1:2 else source_id(name)
  delta <- max(vapply(active, function (m) max(abs(a[[m]] - b[[m]])), numeric(1)))
  stopifnot(delta < 1e-9, identical(fresh$fit$params$g, old$fit$params$g),
    abs(fresh$sse - old$sse) < 1e-9, fresh$selected_start == old$selected_start)
  rows[[name]] <- list(max_abs_prediction_change = delta, sse_new = fresh$sse, sse_frozen = old$sse,
    selected_start = fresh$selected_start, group_memberships_identical = TRUE,
    fresh_starts = nrow(fresh$starts), status = 'passed')
}
write_json(rows, file.path(out, 'smoke_comparison.json')); print(rows)
