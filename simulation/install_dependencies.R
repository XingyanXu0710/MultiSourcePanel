# Install any missing R packages required by the simulation engine.

options(warn = -1)
packages <- c(
  'Rcpp',
  'RcppArmadillo',
  'jsonlite',
  'expm',
  'gtools',
  'mclust',
  'clue',
  'digest'
)
missing <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing))
  install.packages(missing, repos = 'https://cloud.r-project.org')
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
cat(
  'Dependencies ready. Rcpp compilation also requires the server g++/make toolchain.\n'
)
