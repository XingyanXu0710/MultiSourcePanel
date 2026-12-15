#!/usr/bin/env Rscript
# Install packages for both studies using their original dependency lists.
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(gsub("~+~", " ", entry, fixed = TRUE))))
source(file.path(root, "simulation", "install_dependencies.R"), local = TRUE)
source(file.path(root, "trade", "scripts", "install_dependencies.R"), local = TRUE)
