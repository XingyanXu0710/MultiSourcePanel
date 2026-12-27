# Reconstruct held-out predictions for the paper's two-group comparisons.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), 'common.R'))
opt <- read_options(list(input = 'runs/blocked_cv', out = 'runs/blocked_cv_export', source = 'all'))
inputroot <- safe_relative(opt$input); out <- block_output(opt$out)
names_to_run <- if (opt$source == 'all') source_names else opt$source
catalog <- cv_catalog()
for (name in names_to_run) {
  folder <- file.path(inputroot, name); output <- file.path(out, name); dir.create(output, recursive = TRUE, showWarnings = FALSE)
  load_block_engine(name, FALSE)
  input <- readRDS(file.path(folder, 'inputs.rds')); rank <- read.csv(file.path(folder, 'cv_ranking.csv'))
  paper <- paper_specification(rank, catalog)
  id <- paper$candidate$id; rows <- list(); coverage <- matrix(0L, input$N, input$T)
  for (h in seq_along(input$masks)) {
    mk <- input$masks[[h]]; fit <- readRDS(file.path(folder, 'fits', sprintf('h%02d_c%04d.rds', h, id)))
    pred <- matrix_predict(mk$dat, fit$fit$params); ix <- which(mk$H, arr.ind = TRUE); coverage <- coverage + mk$H
    for (m in if (name == 'joint') 1:2 else source_id(name)) {
      key <- paste0('Y', m); off <- mk$offset[[key]][ix]; truth <- input$raw_response[[key]][ix]
      rows[[length(rows) + 1L]] <- data.frame(source = m, mask_id = h, id = id,
        country = input$countries[ix[, 1]], month = input$periods[ix[, 2]],
        observed_log = truth, prediction_log = pred[[m]][ix] + off, training_offset = off,
        observed_transformed = truth - off, prediction_transformed = pred[[m]][ix],
        training_variance = heldout_variance(input$raw_response[[key]], mk$H))
    }
  }
  oo <- do.call(rbind, rows); oo$squared_error <- (oo$observed_log - oo$prediction_log)^2
  oo$standardized_squared_error <- oo$squared_error / oo$training_variance
  smse <- mean(oo$standardized_squared_error)
  stopifnot(all(coverage == 1L), !anyDuplicated(oo[c('source', 'country', 'month')]),
    abs(smse - paper$cv) < 1e-12)
  write.csv(oo, file.path(output, 'selected_validation_predictions.csv'), row.names = FALSE)
  write_json(list(status = 'passed', source = name, id = id, rows = nrow(oo), metric = 'SMSE', cv = smse,
    ranking_cv = paper$cv, paper_rank = paper$paper_rank, cv_winner_id = paper$cv_winner_id,
    each_cell_scored_once = TRUE, refit = FALSE), file.path(output, 'oof_export_audit.json'))
  cat('Exported', name, nrow(oo), 'held-out responses; SMSE=', smse, '\n')
}
