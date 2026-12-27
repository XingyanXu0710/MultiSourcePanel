# Recompute training and validation errors directly from the smoke fits.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(out = 'runs/blocked_cv', source = 'all'))
out <- block_output(opt$out); rows <- list()
sources <- if (opt$source == 'all') source_names else opt$source
stopifnot(all(sources %in% source_names))
for (name in sources) {
  load_block_engine(name, FALSE)
  fresh <- readRDS(file.path(out, name, 'smoke/h01_c0001.rds'))
  inputs <- readRDS(file.path(out, name, 'inputs.rds'))
  mk <- inputs$masks[[1]]; dat <- mk$dat
  stopifnot(identical(fresh$run_signature, block_signature(inputs, name)),
    isTRUE(fresh$fit$valid), fresh$mask_id == 1L, fresh$candidate$id == 1L,
    identical(!dat$obs, mk$H), sum(mk$H) == fresh$row$score_cells)
  fitted <- matrix_predict(dat, fresh$fit$params)
  active <- if (name == 'joint') 1:2 else source_id(name)
  train <- held <- scaled <- 0
  for (m in active) {
    key <- paste0('Y', m)
    target <- inputs$raw_response[[key]] - mk$offset[[key]]
    stopifnot(all(is.na(dat[[key]][mk$H])),
      identical(dat[[key]][dat$obs], target[dat$obs]))
    error <- target - fitted[[m]]
    train <- train + sum(error[dat$obs]^2)
    held <- held + sum(error[mk$H]^2)
    for (i in which(rowSums(mk$H) > 0L)) {
      s2 <- var(dat[[key]][i, dat$obs[i, ]])
      scaled <- scaled + sum(error[i, mk$H[i, ]]^2) / s2
    }
  }
  # Both kernels use twice the source-weighted training SSE.
  weighted <- 2 * train / length(active)
  stopifnot(abs(weighted - fresh$sse) < 1e-9, abs(held - fresh$row$SSE) < 1e-9,
    abs(scaled - fresh$row$SSSE) < 1e-9,
    fresh$selected_start == fresh$starts$start[which.min(fresh$starts$sse)])
  rows[[name]] <- list(training_weighted_SSE = weighted, held_out_SSE = held,
    training_MSE = train / (sum(dat$obs) * length(active)),
    held_out_MSE = held / (sum(mk$H) * length(active)),
    held_out_SMSE = scaled / (sum(mk$H) * length(active)),
    selected_start = fresh$selected_start, starts = nrow(fresh$starts), status = 'passed')
}
write_json(rows, file.path(out, 'smoke_comparison.json')); print(rows)
