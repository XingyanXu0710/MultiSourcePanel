#!/usr/bin/env Rscript
# Convert the four reconstructed level series to the published R input shapes.
# The fold-specific training transformations are recomputed in blocked_cv/prepare.R.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(script), "common.R"))
args <- commandArgs(TRUE)
out <- normalizePath(args[1], mustWork = TRUE)
roster <- read.csv(file.path(out, "country_roster.csv"), stringsAsFactors = FALSE)
countries <- roster$country
periods <- format(seq(as.Date("2010-01-01"), as.Date("2019-12-01"), by = "month"), "%Y%m")
N <- length(countries)
TT <- length(periods)
stopifnot(N == 45L, TT == 120L, !anyDuplicated(countries))
if (length(args) > 1L) {
  stopifnot(length(args) == 3L, args[2] == "--extract-reer")
  options(digits = 17)
  x <- readxl::read_excel(args[3], sheet = "REER_MONTHLY_120", .name_repair = "minimal")
  keys <- sprintf("%dM%02d", rep(2010:2019, each = 12), rep(1:12, 10))
  rows <- match(keys, x[[1]])
  stopifnot(!anyNA(rows), !anyDuplicated(x[[1]][x[[1]] %in% keys]),
            !anyDuplicated(names(x)), all(roster$bruegel_series %in% names(x)))
  subset <- as.data.frame(x[rows, c(names(x)[1], roster$bruegel_series)])
  write.csv(subset, file.path(out, "reer_original_workbook_extract.csv"), row.names = FALSE, na = "")
  quit(save = "no")
}
read_levels <- function(name) {
  values <- readBin(file.path(out, paste0(name, ".bin")), "double",
                    n = N * TT + 1L, size = 8L, endian = "little")
  stopifnot(length(values) == N * TT, all(is.finite(values)), all(values > 0))
  matrix(values, N, TT, byrow = TRUE, dimnames = list(countries, periods))
}
amounts <- list(Y1 = read_levels("metals"), Y2 = read_levels("machinery"))
GDP <- read_levels("GDP")
REER <- read_levels("REER")
log120 <- lapply(amounts, log)
regressors <- c("intercept", "log_real_GDP_relative_2010", "log_REER_relative_201001")
raw_X <- array(1, c(N, TT, 3L), dimnames = list(countries, periods, regressors))
raw_X[, , 2L] <- log(GDP) - log(GDP[, 1L])
raw_X[, , 3L] <- log(REER) - log(REER[, 1L])
base <- list(log120 = log120, raw_X = raw_X, raw_amounts = amounts,
             raw_X_including_baseline = raw_X, GDP = GDP, REER = REER,
             countries = countries, periods = periods,
             metadata = list(N = N, T = TT, selection = "95% per-source union within complete100"))

# Retain January 2010 and center each response by its own first calendar year.
obs <- matrix(TRUE, N, TT, dimnames = list(countries, periods))
offset <- lapply(log120, function(y) {
  z <- y
  for (i in seq_len(N)) z[i, ] <- mean(y[i, 1:12])
  z
})
X <- raw_X
mu <- sigma <- matrix(NA_real_, N, 2L, dimnames = list(countries, regressors[-1L]))
for (i in seq_len(N)) for (p in 2:3) {
  x <- raw_X[i, , p]
  mu[i, p - 1L] <- mean(x)
  sigma[i, p - 1L] <- sd(x)
  stopifnot(is.finite(sigma[i, p - 1L]), sigma[i, p - 1L] > 0)
  X[i, , p] <- (x - mu[i, p - 1L]) / sigma[i, p - 1L]
}
scaling <- list(mean = mu, sd = sigma, sd_ddof = 1L, observed_month_count = rowSums(obs),
                scope = "O-only country/source predictor mean and sample SD")
set.seed(2026100801L, kind = "Mersenne-Twister", sample.kind = "Rejection")
perm <- sample.int(N)
folds <- list(perm[1:22], perm[23:45])
model <- list(X1 = X, X2 = X, Y1 = log120$Y1 - offset$Y1, Y2 = log120$Y2 - offset$Y2,
              obs = obs, raw_response = log120, offset = offset,
              raw_X = raw_X, raw_X1 = raw_X, raw_X2 = raw_X,
              standardization = list(X1 = scaling, X2 = scaling),
              metadata = list(variant = "full_sample", N = N, T = TT, M = 2L,
                              preprocessing = "first12_mean", regressors = regressors,
                              source_metadata = base$metadata),
              country_folds = folds)
audit <- list(
  original_log_equals_log_amount = identical(lapply(amounts, log), model$raw_response),
  full_response_equals_first12_log_center = all(vapply(c("Y1", "Y2"), function(k)
    max(abs(rowMeans(model[[k]][, 1:12]))) < 1e-12, logical(1))),
  covariate_realGDP_relative2010_log = max(abs(raw_X[, , 2] - log(GDP / GDP[, 1]))) < 1e-12,
  covariate_REER_relative201001_log = max(abs(raw_X[, , 3] - log(REER / REER[, 1]))) < 1e-12,
  full_X_country_mean_sampleSD_standardization =
    all(X[, , 1] == 1) && max(abs(apply(X[, , 2:3], c(1, 3), mean))) < 1e-12 &&
    max(abs(apply(X[, , 2:3], c(1, 3), sd) - 1)) < 1e-12
)
stopifnot(all(unlist(audit)), identical(sort(unlist(folds)), seq_len(N)))
write_json(c(list(status = "passed", N = N, T_raw = TT, T_model = TT, M = 2L), audit),
           file.path(out, "model_input_audit.json"))
write.csv(data.frame(country = countries, country_fold = ifelse(seq_len(N) %in% folds[[1]], 1L, 2L)),
          file.path(out, "country_fold_assignment.csv"), row.names = FALSE)
saveRDS(base, file.path(out, "base45.rds"))
saveRDS(model, file.path(out, "model.rds"))
