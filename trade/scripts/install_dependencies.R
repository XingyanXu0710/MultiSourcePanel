#!/usr/bin/env Rscript
# Install missing R packages and report the versions used.

# Install the dependencies used by the unchanged fitting engine and exports.
packages <- c('Rcpp', 'RcppArmadillo', 'jsonlite', 'digest', 'clue', 'readxl')
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = 'https://cloud.r-project.org')
cat('Dependencies available:\n')
print(setNames(vapply(packages, function (p) { requireNamespace(p); as.character(getNamespaceVersion(p)) }, character(1)), packages))
cat('Refitting also requires a compiler: Rtools on Windows, Xcode command line tools on macOS, or g++ and make on Linux.\n')
