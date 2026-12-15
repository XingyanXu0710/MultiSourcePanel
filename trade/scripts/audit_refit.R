#!/usr/bin/env Rscript
# Compare refitted predictions and partitions with the saved models.

script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
root <- package_root(); opt <- read_options(list(out = 'runs/refit_validation'))
out <- output_dir(root, opt$out)
paths <- c(full = 'fit/full/fit.rds', common_rc1 = 'fit/common_rc1/fit.rds', common_rc2 = 'fit/common_rc2/fit.rds')
refs <- c('reference/fit/full_c0001.rds', 'reference/fit/common_rc1/fit.rds', 'reference/fit/common_rc2/fit.rds')
load_engine(root, FALSE)
dat <- readRDS(file.path(root, 'data/model.rds'))[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
rows <- lapply(seq_along(paths), function (i) {
  fresh <- readRDS(file.path(out, paths[i])); ref <- readRDS(file.path(root, refs[i]))
  difference <- max(abs(unlist(matrix_predict(dat, fresh$fit$params)) - unlist(matrix_predict(dat, ref$fit$params))))
  start_difference <- max(abs(fresh$starts$sse - ref$starts$sse))
  stopifnot(nrow(fresh$starts) == 40L, all(fresh$starts$valid), difference < 1e-8, start_difference < 1e-8,
    identical(fresh$selected_start, ref$selected_start))
  data.frame(model = names(paths)[i], starts = 40L, valid_starts = sum(fresh$starts$valid),
    converged_starts = sum(fresh$starts$converged), selected_start = fresh$selected_start, SSE = fresh$fit$sse,
    reference_SSE = ref$fit$sse, max_abs_prediction_difference = difference, max_abs_start_SSE_difference = start_difference)
})
write.csv(do.call(rbind, rows), file.path(out, 'refit_verification.csv'), row.names = FALSE)
print(do.call(rbind, rows))
