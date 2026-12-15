# Build the ten economy-by-time holdouts and validate training-only transformations.

script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(out = 'runs/blocked_cv', source = 'all'))
names_to_run <- if (opt$source == 'all') source_names else opt$source
stopifnot(all(names_to_run %in% source_names))
out <- block_output(opt$out)
base <- readRDS(file.path(pkg, 'data/base45.rds'))
model <- readRDS(file.path(pkg, 'data/model.rds'))
raw_y <- base$log120; raw_X <- base$raw_X
countries <- base$countries; periods <- colnames(raw_y[[1]])
N <- length(countries); TT <- length(periods); years <- as.integer(substr(periods, 1, 4))
folds <- model$country_folds; catalog <- frozen_catalog()
stopifnot(N == 45L, TT == 120L, length(catalog) == 609L,
  identical(sort(unlist(folds)), 1:45), identical(lengths(folds), c(22L, 23L)))
blank <- matrix(FALSE, N, TT, dimnames = list(countries, periods))
build_block <- function (truth, H) {
  O <- !H; dat <- list(X1 = NULL, X2 = NULL, Y1 = NULL, Y2 = NULL, obs = O)
  offsets <- standards <- diagnostics <- list()
  for (m in 1:2) {
    yn <- paste0('Y', m); xn <- paste0('X', m); src <- truth[[yn]]
    target <- offset <- matrix(NA_real_, N, TT, dimnames = dimnames(H)); X <- raw_X
    means <- sds <- matrix(NA_real_, N, 2L, dimnames = list(countries, dimnames(X)[[3]][-1]))
    di <- vector('list', N)
    for (i in seq_len(N)) {
      visible <- O[i,]; use2010 <- which(visible & years == 2010L)
      stopifnot(all(is.finite(src[i, visible])))
      if (length(use2010)) { ind <- use2010; yr <- 2010L; scope <- 'visible_2010_months'; fallback <- FALSE }
      else {
        available <- unique(years)[vapply(unique(years), function (y) all(visible[years == y]), logical(1))]
        yr <- min(available); ind <- which(years == yr); scope <- 'earliest_fully_visible_calendar_year'; fallback <- TRUE
      }
      center <- mean(src[i, ind]); offset[i,] <- center; target[i, visible] <- src[i, visible] - center
      for (p in 2:3) {
        mu <- mean(raw_X[i, visible, p]); ss <- sd(raw_X[i, visible, p]); stopifnot(is.finite(ss), ss > 0)
        X[i,, p] <- (raw_X[i,, p] - mu) / ss; means[i, p - 1L] <- mu; sds[i, p - 1L] <- ss
      }
      di[[i]] <- list(observed_count = sum(visible), first_year_observed_count = length(use2010),
        center_scope = scope, center_year = yr, center_month_count = length(ind), center = center,
        fallback = fallback, hidden_response_read = FALSE)
    }
    names(di) <- countries; dat[[yn]] <- target; dat[[xn]] <- X; offsets[[yn]] <- offset; diagnostics[[yn]] <- di
    standards[[xn]] <- list(mean = means, sd = sds, sd_ddof = 1L, observed_month_count = rowSums(O),
      scope = 'O-only country/source predictor mean and sample SD')
  }
  list(dat = dat, offset = offsets, standardization = standards, diagnostics = diagnostics)
}
full <- build_block(raw_y, blank)
stopifnot(all(vapply(c('Y1', 'Y2', 'X1', 'X2', 'obs'), function (k) identical(full$dat[[k]], model[[k]]), logical(1))))
save_atomic(full$dat, file.path(out, 'full_sample_dat.rds'))
save_atomic(catalog, file.path(out, 'catalog.rds'))
for (name in names_to_run) {
  folder <- file.path(out, name); dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  load_block_engine(name, FALSE)
  masks <- initials <- init_data <- vector('list', 10L); coverage <- blank * 0L; checks <- list()
  for (q in 1:5) for (v in 1:2) {
    h <- 2L * (q - 1L) + v; H <- blank; H[folds[[v]], ((q - 1) * 24L + 1L):(q * 24L)] <- TRUE
    built <- build_block(raw_y, H); bad <- raw_y
    for (m in 1:2) bad[[m]][H] <- rep(c(Inf, NaN, -Inf, 1e100), length.out = sum(H))
    stopifnot(identical(built, build_block(bad, H)))
    dat <- source_dat(built$dat, name); ini <- masked_initial_data(dat)
    poisoned <- dat
    for (m in if (name == 'joint') 1:2 else source_id(name)) poisoned[[paste0('Y', m)]][H] <- NaN
    if (name != 'joint') { m <- 3L - source_id(name); poisoned[[paste0('Y', m)]][] <- NaN; poisoned[[paste0('X', m)]][] <- NaN }
    stopifnot(identical(ini, masked_initial_data(poisoned)))
    masks[[h]] <- c(list(dat = dat, offset = built$offset, H = H, q = q, q2 = NA_integer_, v = v), built[c('standardization', 'diagnostics')])
    init_data[[h]] <- ini
    initials[[h]] <- setNames(lapply(2:4, function (K) matrix_initials_for(dat, K, 1:10, ini)), as.character(2:4))
    coverage <- coverage + H
    checks[[h]] <- data.frame(mask_id = h, time_fold = q, country_fold = v, score_cells = sum(H), train_cells = sum(!H),
      training_fraction = mean(!H), hidden_response_invariance = TRUE,
      fallback_economies = sum(vapply(built$diagnostics[[1]], function (d) d$fallback, logical(1))))
  }
  stopifnot(all(coverage == 1L))
  input <- list(masks = masks, initials = initials, init_data = init_data, raw_response = raw_y, countries = countries,
    periods = periods, N = N, T = TT, scheme = 'years2_5', country_folds = folds, time_fold = rep(1:5, each = 24L), mask_count = 10L)
  if (name != 'joint') input$source <- source_id(name)
  refpath <- file.path(pkg, 'reference/blocked_cv', name, 'inputs.rds')
  same <- NULL
  if (file.exists(refpath)) {
    ref <- readRDS(refpath)
    same <- vapply(c('masks', 'initials', 'init_data', 'raw_response', 'countries', 'periods', 'country_folds', 'time_fold'), function (k) identical(input[[k]], ref[[k]]), logical(1))
    stopifnot(all(same))
  }
  sig <- block_signature(input, name); ip <- file.path(folder, 'inputs.rds')
  if (file.exists(ip)) stopifnot(identical(readRDS(ip), input)) else save_atomic(input, ip)
  save_atomic(list(signature = sig, protocol = 'years2_5', code_hashes = code_hash(name)), file.path(folder, 'freeze.rds'))
  write.csv(do.call(rbind, checks), file.path(folder, 'preparation_checks.csv'), row.names = FALSE)
  write_json(list(status = 'passed', source = name, mask_count = 10L, no_purge = TRUE, each_cell_scored_once = TRUE,
    same_as_frozen_inputs = as.list(same), full_sample_same_as_saved = TRUE,
    centering = 'Visible 2010 mean; if none, earliest fully visible year (2012).',
    mean_training_fraction = 0.9, starts = 1:10, all_invalid_retry = 1001:1040), file.path(folder, 'preparation_audit.json'))
  cat('Prepared and audited', name, '10 contiguous two-year rectangle masks.\n')
}
