# Process one shard of the candidate-by-fold grid and save its validation scores.

script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(out = 'runs/blocked_cv', source = 'joint', worker = '1', workers = '1', smoke = 'false', grid = 'all'))
name <- opt$source; stopifnot(name %in% source_names)
out <- block_output(opt$out); folder <- file.path(out, name)
load_block_engine(name, TRUE, file.path(out, paste0('build_cache_', if (name == 'joint') 'joint' else 'single')))
input <- readRDS(file.path(folder, 'inputs.rds')); catalog <- readRDS(file.path(out, 'catalog.rds'))
signature <- block_signature(input, name); stopifnot(identical(signature, readRDS(file.path(folder, 'freeze.rds'))$signature))
worker <- as.integer(opt$worker); workers <- as.integer(opt$workers); smoke <- identical(opt$smoke, 'true')
stopifnot(opt$grid %in% c('all', 'paper'))
nc <- if (opt$grid == 'paper') 1L else length(catalog)
jobs <- if (smoke) 1L else seq_len(nc * length(input$masks))
jobs <- jobs[jobs %% workers == worker %% workers]
for (job in jobs) {
  h <- (job - 1L) %% 10L + 1L; id <- (job - 1L) %/% 10L + 1L; cand <- catalog[[id]]
  path <- file.path(folder, if (smoke) 'smoke' else 'fits', sprintf('h%02d_c%04d.rds', h, id))
  if (file.exists(path)) {
    cached <- readRDS(path)
    stopifnot(identical(cached$run_signature, signature))
    csv <- sub('[.]rds$', '.csv', path)
    if (!file.exists(csv)) write.csv(cached$row, csv, row.names = FALSE)
    next
  }
  mk <- input$masks[[h]]; dat <- mk$dat; ini <- input$initials[[h]][[as.character(cand$K)]]
  t0 <- proc.time()[3]
  ans <- tryCatch(if (name == 'joint') matrix_fit_bundle(dat, cand, 1:10, ini, input$init_data[[h]], allow_retry = TRUE)
    else single_fit_bundle(dat, cand, ini, input$init_data[[h]], h), error = function (e) list(fit = NULL, error = conditionMessage(e)))
  valid <- !is.null(ans$fit); ss <- ss_std <- c(Inf, Inf); uu <- dd <- NA_integer_; active <- if (name == 'joint') 1:2 else source_id(name)
  if (valid) {
    eta <- matrix_predict(dat, ans$fit$params); H <- mk$H; ss <- ss_std <- numeric(2)
    for (m in active) {
      yn <- paste0('Y', m); y <- input$raw_response[[yn]]
      err2 <- (y[H] - eta[[m]][H] - mk$offset[[yn]][H])^2
      ss[m] <- sum(err2)
      ss_std[m] <- sum(err2 / heldout_variance(y, H))
    }
    ix <- which(H, arr.ind = TRUE); g <- ans$fit$params$g; d <- ans$fit$diagnostics
    uu <- sum(d$observed_group_time_counts[cbind(g[ix[, 1]], ix[, 2])] == 0L)
    dd <- sum(d$group_time_information_rank[cbind(g[ix[, 1]], ix[, 2])] < cand$r[g[ix[, 1]]])
  }
  row <- data.frame(source_name = name, mask_id = h, id = id, K = cand$K, rc = cand$rc, r_label = cand$r_label, sum_r = sum(cand$r),
    score_cells = sum(mk$H), train_cells = sum(dat$obs), SSE_metals = ss[1], SSE_machinery = ss[2],
    SSE = sum(ss), SSSE_metals = ss_std[1], SSSE_machinery = ss_std[2], SSSE = sum(ss_std),
    training_weighted_SSE = if (valid) ans$sse else Inf,
    selected_start = if (valid) ans$selected_start else NA_integer_, starts = if (valid) nrow(ans$starts) else 0L,
    valid_starts = if (valid) sum(ans$starts$valid) else 0L, converged_starts = if (valid) sum(ans$starts$converged) else 0L,
    repaired_starts = if (valid) length(ans$rank_repair) else 0L, valid = valid, converged = valid && ans$fit$converged,
    sizes = if (valid) paste(tabulate(ans$fit$params$g, nbins = cand$K), collapse = '-') else '',
    unsupported = uu, rank_deficient = dd, seconds = proc.time()[3] - t0, error = if (valid) '' else ans$error)
  ans$row <- row; ans$run_signature <- signature; ans$source_name <- name; ans$mask_id <- h
  save_atomic(ans, path); write.csv(row, sub('[.]rds$', '.csv', path), row.names = FALSE)
  cat(name, 'mask', h, 'candidate', id, 'valid', valid, 'seconds', row$seconds, '\n'); flush.console()
}
