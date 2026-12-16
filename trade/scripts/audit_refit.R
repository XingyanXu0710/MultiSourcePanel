#!/usr/bin/env Rscript
# Verify that all five fresh fits use 40 starts and reproduce their reported SSE.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
root <- package_root()
cv <- Sys.getenv('TRADE_CV_DIR', 'runs/blocked_cv')
stopifnot(cv %in% c('runs/blocked_cv', 'runs/paper_cv'))
out <- output_dir(root, 'runs/reader')
paths <- c(joint = file.path(root, cv, 'joint/selected_full_fit.rds'),
           common_rc1 = file.path(out, 'fit/common_rc1/fit.rds'),
           common_rc2 = file.path(out, 'fit/common_rc2/fit.rds'),
           metals = file.path(root, cv, 'metals/selected_full_fit.rds'),
           machinery = file.path(root, cv, 'machinery/selected_full_fit.rds'))
load_engine(root, FALSE)
dat <- readRDS(file.path(root, 'data/model.rds'))[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
rows <- lapply(names(paths), function(name) {
  fit <- readRDS(paths[[name]])
  active <- switch(name, metals = 1L, machinery = 2L, 1:2)
  pred <- matrix_predict(dat, fit$fit$params)
  # The estimation kernels store twice the source-weighted training SSE.
  sse <- 2 * mean(vapply(active, function(m) sum((dat[[paste0('Y', m)]] - pred[[m]])^2), numeric(1)))
  valid <- fit$starts$valid & is.finite(fit$starts$sse)
  stopifnot(nrow(fit$starts) == 40L, any(valid), abs(sse - fit$sse) < 1e-8,
            abs(sse - min(fit$starts$sse[valid])) < 1e-8)
  data.frame(model = name, starts = nrow(fit$starts), valid_starts = sum(valid),
    converged_starts = sum(fit$starts$converged), selected_start = fit$selected_start,
    kernel_SSE = sse, residual_SSE = sse * length(active) / 2, max_sse_error = abs(sse - fit$sse))
})
write.csv(do.call(rbind, rows), file.path(out, 'refit_verification.csv'), row.names = FALSE)
print(do.call(rbind, rows))
