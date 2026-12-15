# Export the factor series, group memberships, residuals and model comparisons.

# Export computations adapted from the original export_and_baselines.R.
# Four models only: covariates, common rank 1, common rank 2, full grouped.
export_analysis <- function (package, root, grouped, baselines, analysis_role) {
for (d in c('data', 'results')) dir.create(file.path(root, d), recursive = TRUE, showWarnings = FALSE)
writec <- function (x, p) write.csv(x, file.path(root, p), row.names = FALSE, na = '')
writej <- function (x, p) jsonlite::write_json(x, file.path(root, p), pretty = TRUE, auto_unbox = TRUE, digits = 17, na = 'null')
model <- readRDS(file.path(package, 'data/model.rds')); dat <- model[c('X1', 'X2', 'Y1', 'Y2', 'obs')]
N <- nrow(dat$Y1); TT <- ncol(dat$Y1); stopifnot(N == 45L, TT == 120L, all(dat$obs))
countries <- rownames(dat$Y1); period <- colnames(dat$Y1); year <- as.integer(substr(period, 1, 4)); month <- as.integer(substr(period, 5, 6))
winner <- grouped$candidate$id
p <- grouped$fit$params; K <- grouped$candidate$K; rawg <- as.integer(p$g); mapping <- 1:K
oldgroups <- read.csv(file.path(package, 'data/display_groups_reference.csv')); oldg <- oldgroups$group[match(countries, oldgroups$country)]
if (K == 2L && sum((3L - rawg) == oldg) > sum(rawg == oldg)) mapping <- c(2L, 1L)
g <- mapping[rawg]; writec(data.frame(raw_group = 1:K, display_group = mapping), 'results/group_label_mapping.csv')
fits <- list(grouped = grouped, restricted_rc1 = baselines[[1]], common_only_rc2 = baselines[[2]])
ff <- data.frame(period = period, year = year, month = month); fl <- loads <- list(); orient <- list()
addfactor <- function (name, values, loading, kind, group, dim) {
 ff[[name]] <<- values; sgn <- if (mean(loading) < 0) - 1 else 1
 orient[[name]] <<- list(sign = sgn, raw_mean_loading = mean(loading), rule = 'Positive mean assigned loading across active sources', kind = kind, group = group, dimension = dim)
 fl[[length(fl) + 1L]] <<- data.frame(factor = name, period = period, raw = values, oriented_standardized = sgn * as.numeric(scale(values)), kind = kind, group = group, dimension = dim)
}
for (d in seq_len(ncol(p$f_c))) { n <- if (d == 1) 'common_grouped' else paste0('common_grouped_', d); addfactor(n, p$f_c[, d], c(p$lambda_1c[, d], p$lambda_2c[, d]), 'common', 0, d) }
for (j in 1:K) for (d in seq_len(ncol(p$f_list[[j]]))) { gg <- mapping[j]; n <- if (d == 1) paste0('group', gg) else paste0('group', gg, '_', d); ii <- which(rawg == j); addfactor(n, p$f_list[[j]][, d], c(p$lambda_1_list[[j]][ii, d], p$lambda_2_list[[j]][ii, d]), 'group', gg, d) }
pr <- fits$restricted_rc1$fit$params; addfactor('common_restricted', pr$f_c[, 1], c(pr$lambda_1c[, 1], pr$lambda_2c[, 1]), 'restricted_common', 0, 1)
for (rc in 2:2) { pp <- fits[[paste0('common_only_rc', rc)]]$fit$params; for (d in 1:rc) ff[[paste0('common_rc', rc, '_', d)]] <- pp$f_c[, d] }
writec(ff, 'data/factors_raw.csv'); writec(do.call(rbind, fl), 'data/factors_long.csv'); writej(orient, 'results/factor_loading_orientation.json')
components <- coeffs <- fitstats <- residuals <- loadlong <- list(); covpred <- list(); llrows <- list()
for (m in 1:2) {
 yn <- paste0('Y', m); xn <- paste0('X', m); Y <- dat[[yn]]; raw <- model$raw_response[[yn]]; X <- dat[[xn]]; B <- p[[paste0('beta_', m)]]; ss <- model$standardization[[xn]]
 bo <- B; bo[, -1] <- B[, -1] / ss$sd; bo[, 1] <- B[, 1] - rowSums(B[, -1] * ss$mean / ss$sd)
 for (k in 1:3) coeffs[[length(coeffs) + 1L]] <- data.frame(source = m, country = countries, group = g, covariate = dimnames(X)[[3]][k], coefficient_standardized = B[, k], coefficient_original_units = bo[, k])
 xb <- jb <- covonly <- matrix(0, N, TT)
 for (i in 1:N) { Xi <- matrix(X[i,,, drop = FALSE], TT, 3); xb[i,] <- Xi %*% B[i,]; covonly[i,] <- Xi %*% solve(crossprod(Xi) + .01 * diag(3), crossprod(Xi, Y[i,])); j <- rawg[i]; jb[i,] <- p[[paste0('lambda_', m, '_list')]][[j]][i,] %*% t(p$f_list[[j]]) }
 cb <- p[[paste0('lambda_', m, 'c')]] %*% t(p$f_c); pred <- xb + cb + jb; stopifnot(max(abs(pred - matrix_predict(dat, p)[[m]])) < 1e-9)
 covpred[[yn]] <- covonly
 components[[m]] <- data.frame(source = m, country = rep(countries, each = TT), group = rep(g, each = TT), period = rep(period, N), year = rep(year, N), month = rep(month, N), log_amount = as.vector(t(raw)), centered_response = as.vector(t(Y)), offset = as.vector(t(model$offset[[yn]])), covariate_component = as.vector(t(xb)), common_component = as.vector(t(cb)), group_component = as.vector(t(jb)), fitted_centered = as.vector(t(pred)), residual = as.vector(t(Y - pred)), covariates_only_fitted_centered = as.vector(t(covonly)))
 for (d in seq_len(ncol(p$f_c))) loadlong[[length(loadlong) + 1L]] <- data.frame(source = m, country = countries, group = g, kind = 'common', dimension = d, loading = p[[paste0('lambda_', m, 'c')]][, d])
 for (j in 1:K) { ii <- which(rawg == j); for (d in seq_len(ncol(p$f_list[[j]]))) loadlong[[length(loadlong) + 1L]] <- data.frame(source = m, country = countries[ii], group = g[ii], kind = 'group', dimension = d, loading = p[[paste0('lambda_', m, '_list')]][[j]][ii, d]) }
 llrows[[m]] <- data.frame(source = m, country = countries, group = g, common_loading = p[[paste0('lambda_', m, 'c')]][, 1], group_loading = vapply(1:N, function (i) p[[paste0('lambda_', m, '_list')]][[rawg[i]]][i, 1], numeric(1)))
 preds <- c(list(covariates_only = covonly), lapply(fits, function (z) matrix_predict(dat, z$fit$params)[[m]]))
 for (n in names(preds)) { ee <- Y - preds[[n]]; sse <- sum(ee^2); tss <- sum((raw - rowMeans(raw))^2); fitstats[[length(fitstats) + 1L]] <- data.frame(model = n, source = m, SSE = sse, within_country_TSS = tss, within_country_R2 = 1 - sse / tss, training_MSE = sse / (N * TT))
 residuals[[length(residuals) + 1L]] <- data.frame(model = n, source = m, country = rep(countries, each = TT), group = rep(g, each = TT), period = rep(period, N), observed = as.vector(t(Y)), fitted = as.vector(t(preds[[n]])), residual = as.vector(t(ee))) }
}
cc <- do.call(rbind, components); fs <- do.call(rbind, fitstats); bb <- do.call(rbind, coeffs)
stopifnot(abs(sum(cc$residual^2) - grouped$fit$sse) < 1e-7)
writec(cc, 'data/country_components_long.csv'); writec(do.call(rbind, llrows), 'data/loadings.csv'); writec(do.call(rbind, loadlong), 'data/loadings_long.csv'); writec(bb, 'data/coefficients_original_units.csv'); writec(fs, 'results/within_country_fit_comparison.csv'); writec(do.call(rbind, residuals), 'data/model_residuals_long.csv')
writec(data.frame(country = countries, group = g), 'data/country_groups.csv')
saveRDS(list(covariates_only = covpred, full_inputs = dat, full_offsets = model$offset), file.path(root, 'data/covariates_only_fit.rds'))
syn <- profiles <- season <- list()
for (m in 1:2) for (j in 1:K) { ii <- which(g == j); Y <- dat[[paste0('Y', m)]][ii,, drop = FALSE]; cm <- cc[cc$source == m & cc$group == j,]; Xb <- matrix(cm$covariate_component, length(ii), byrow = TRUE); Cb <- matrix(cm$common_component, length(ii), byrow = TRUE)
 mats <- list(centered_response = Y, after_covariates = Y - Xb, after_covariates_common = Y - Xb - Cb)
 for (n in names(mats)) { a <- mats[[n]]; for (k in seq_along(ii)) { inc <- colMeans(a); loo <- if (length(ii) > 1) colMeans(a[-k,, drop = FALSE]) else rep(NA_real_, TT); syn[[length(syn) + 1L]] <- data.frame(source = m, group = j, country = countries[ii[k]], series = n, inclusive_correlation = cor(a[k,], inc), leave_one_out_correlation = if (length(ii) > 1) cor(a[k,], loo) else NA_real_) } }
 for (k in seq_along(ii)) { y <- Y[k,]; ey <- resid(lm(y ~ factor(year))); eym <- resid(lm(y ~ factor(year) + factor(month))); season[[length(season) + 1L]] <- data.frame(source = m, group = j, country = countries[ii[k]], month_partial_R2 = 1 - sum(eym^2) / sum(ey^2)); for (mm in 1:12) profiles[[length(profiles) + 1L]] <- data.frame(source = m, group = j, country = countries[ii[k]], month = mm, mean_year_demeaned_response = mean(ey[month == mm]), months_in_sample = sum(month == mm)) }
}
sy <- do.call(rbind, syn); prf <- do.call(rbind, profiles); se <- do.call(rbind, season)
writec(sy, 'results/country_synchronization.csv'); writec(prf, 'results/country_month_profiles.csv'); writec(se, 'results/country_seasonality.csv')
writec(aggregate(cbind(inclusive_correlation, leave_one_out_correlation) ~ source + group + series, sy, mean, na.action = na.pass), 'results/group_synchronization.csv')
writec(aggregate(mean_year_demeaned_response ~ source + group + month, prf, mean), 'results/group_month_profiles.csv'); writec(aggregate(month_partial_R2 ~ source + group, se, mean), 'results/group_seasonality.csv')
writec(aggregate(cbind(centered_response, covariate_component, common_component, group_component, residual) ~ source + group + period, cc, mean), 'results/group_component_means.csv')
writej(list(status = 'complete', analysis_role = analysis_role, N = N, T = TT, selected_id = winner, structure = grouped$candidate, structure_display = list(K = K, rc = grouped$candidate$rc, r = grouped$candidate$r[order(mapping)]), group_sizes = as.list(table(g)), group_label_map = mapping, selected_start = grouped$selected_start, valid_starts = sum(grouped$starts$valid), converged_starts = sum(grouped$starts$converged), SSE = grouped$fit$sse, temporal_paths = ncol(p$f_c) + sum(vapply(p$f_list, ncol, integer(1))), active_loading_slots = 2L * (N * ncol(p$f_c) + sum(vapply(1:K, function (j) sum(rawg == j) * ncol(p$f_list[[j]]), integer(1)))), fitstats = fs, group_members = lapply(1:K, function (j) countries[g == j]), all_original_months = TRUE, source_model = 'data/model.rds', source_fit = analysis_role), 'results/core_summary.json')
cat('Export complete:', root, '\n'); print(fs)
}
