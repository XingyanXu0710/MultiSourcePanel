# Run one replication in each sample size and source combination.

config <- list(
  NT = rbind(c(150L, 150L), c(150L, 300L), c(300L, 150L), c(300L, 300L)),
  repetitions = 1L,
  seed_start = 1001L,
  modes = c(
    'binary',
    'gaussian',
    'binary_gaussian',
    'gaussian_gaussian',
    'all'
  ),
  cv = TRUE,
  V = 2L,
  W = 5L,
  Ks = 2:4,
  ranks = 1:4,
  fixed_K = 3L,
  fixed_r = 2L,
  cv_starts = 1L,
  full_starts = 10L,
  max_iter_cv = 100L,
  max_iter_full = 100L,
  tol = 1e-4,
  latent_penalty = 0.01,
  diverse_starts = TRUE,
  source_corr = 0.3,
  save_data = FALSE
)
