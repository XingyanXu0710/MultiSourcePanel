#!/usr/bin/env Rscript
# Resolve the project once, including paths containing spaces.
entry <- grep("^--file=", commandArgs(FALSE), value = TRUE)
file <- sub("^--file=", "", entry)
root <- dirname(normalizePath(gsub("~+~", " ", file, fixed = TRUE), mustWork = TRUE))
source(file.path(root, "scripts", "control.R"))
tryCatch(
  main(root, commandArgs(TRUE)),
  error = function(e) {
    message(conditionMessage(e))
    quit(status = 1L)
  }
)
