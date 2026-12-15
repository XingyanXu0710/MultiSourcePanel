# Use the same design as test.R for the full Monte Carlo experiment.

source(file.path(PACKAGE_ROOT, 'configs', 'test.R'), local = TRUE)
config$repetitions <- 200L
