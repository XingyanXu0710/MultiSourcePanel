#!/usr/bin/env Rscript
# Rebuild both simulation tables from replication records using base R.

paths <- c(simulation = "results/simulation/cv200",
           oracle = "results/simulation/oracle200",
           output = "output/tables")
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Rscript --vanilla scripts/simulation_tables.R",
      "[--simulation DIR] [--oracle DIR] [--output DIR]\n")
  quit()
}
while (length(args)) {
  name <- sub("^--", "", args[1])
  if (length(args) < 2 || !name %in% names(paths)) {
    stop("Expected --simulation DIR, --oracle DIR or --output DIR.")
  }
  paths[name] <- args[2]
  args <- args[-(1:2)]
}

# Match the order of the methods and sample sizes in the manuscript.
labels <- c(oracle = "oracle", binary = "B", gaussian = "G1",
            binary_gaussian = "B, G1", gaussian_gaussian = "G1, G2",
            all = "B, G1, G2")
modes <- names(labels)[-1]
sizes <- c(150L, 300L)
metrics <- c(paste0("beta_mse_source", 1:3), "D_proj", "CCR")
sources <- list(oracle = 1:3, binary = 1, gaussian = 2,
                binary_gaussian = 1:2, gaussian_gaussian = 2:3, all = 1:3)

read_runs <- function(folder, file) {
  read.csv(file.path(paths[[folder]], file), na.strings = c("", "NA"),
           stringsAsFactors = FALSE)
}
fits <- read_runs("simulation", "recovery_by_replication.csv")
selected <- read_runs("simulation", "selected_by_replication.csv")
oracle <- read_runs("oracle", "oracle_by_replication.csv")

# Keep the fixed-structure refits regardless of which structure CV selected.
cols <- c("N", "T", "mode", "seed", "K", "rc", "r", "converged", metrics)
stopifnot(all(oracle$fit_type == "oracle"), all(oracle$mode == "all"))
oracle$mode <- "oracle"
fixed <- rbind(fits[fits$fit_type == "true_structure", cols], oracle[cols])
stopifnot(all(fixed$K == 3 & fixed$rc == 2 & fixed$r == 2),
          all(selected$valid), all(selected$rc == selected$r),
          all(selected$K %in% 2:4), all(selected$r %in% 1:4))

# Require the same complete grid of independent replications in both tables.
seeds <- sort(unique(selected$seed))
check_grid <- function(data, methods) {
  keys <- c("N", "T", "mode", "seed")
  if (!length(seeds) || anyNA(data[keys]) || anyDuplicated(data[keys]) ||
      !all(data$N %in% sizes & data$T %in% sizes & data$mode %in% methods) ||
      !all(data$seed %in% seeds) ||
      nrow(data) != length(sizes)^2 * length(methods) * length(seeds)) {
    stop("Check the sample sizes, methods and seeds for missing or duplicate runs.")
  }
}
check_grid(fixed, names(labels))
check_grid(selected, modes)

summarize_recovery <- function(x) {
  method <- x$mode[1]
  active <- c(metrics[sources[[method]]], "D_proj", if (method != "oracle") "CCR")
  ans <- data.frame(n = nrow(x), n_converged = sum(x$converged))
  for (metric in metrics) {
    values <- x[[metric]]
    if (metric %in% active) {
      stopifnot(all(is.finite(values)))
    } else {
      stopifnot(all(is.na(values)))
    }
    if (metric == "CCR" && method != "oracle") {
      # Restore integer counts before rounding decimal half ties in the paper.
      correct <- round(values * x$N)
      stopifnot(all(abs(values * x$N - correct) < 1e-8))
      values <- correct / x$N
    }
    ans[[paste0(metric, "_mean")]] <- mean(values)
    ans[[paste0(metric, "_sd")]] <- sd(values)
  }
  ans
}

summarize_selection <- function(x) {
  data.frame(n = nrow(x),
             C_r = mean(x$r == 2), U_r = mean(x$r < 2), O_r = mean(x$r > 2),
             C_K = mean(x$K == 3), U_K = mean(x$K < 3), O_K = mean(x$K > 3),
             C_r_K = mean(x$r == 2 & x$K == 3))
}

summarize_grid <- function(data, methods, statistic) {
  grid <- expand.grid(T = sizes, mode = methods, N = sizes,
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  stats <- lapply(seq_len(nrow(grid)), function(i) {
    take <- data$N == grid$N[i] & data$T == grid$T[i] & data$mode == grid$mode[i]
    statistic(data[take, ])
  })
  cbind(grid[c("N", "T", "mode")], do.call(rbind, stats))
}
recovery <- summarize_grid(fixed, names(labels), summarize_recovery)
selection <- summarize_grid(selected, modes, summarize_selection)

# Format manuscript values only after computing the unrounded summaries.
four_digits <- function(x) {
  sprintf("%.4f", floor(x * 10000 + 0.5 + 1e-9) / 10000)
}
recovery_cells <- function(row) {
  vapply(metrics, function(metric) {
    avg <- row[[paste0(metric, "_mean")]]
    spread <- row[[paste0(metric, "_sd")]]
    if (is.na(avg)) return("-")
    if (is.na(spread)) return(four_digits(avg))
    sprintf(r"(\ms{%s}{%s})", four_digits(avg), four_digits(spread))
  }, character(1))
}
selection_cells <- function(row) {
  sprintf("%.3f", unlist(row[c("C_r", "U_r", "O_r", "C_K", "U_K", "O_K", "C_r_K")]))
}

table_rows <- function(data, methods, cells) {
  blocks <- lapply(sizes, function(n) {
    rows <- vapply(methods, function(method) {
      pair <- data[data$N == n & data$mode == method, ]
      paste(c("", labels[[method]], cells(pair[1, ]), cells(pair[2, ])),
            collapse = " & ")
    }, character(1))
    if (methods[1] == "oracle") {
      prefix <- sprintf(r"(\multirow{6}{*}[-3.1em]{$N=%d$}\vphantom{\ms{X}{X}})", n)
      sep <- " \\\\*\n\\noalign{\\vskip 2pt}\n"
    } else {
      prefix <- sprintf(r"(\multirow{5}{*}{$N=%d$})", n)
      sep <- " \\\\\n"
    }
    paste0(prefix, paste(rows, collapse = sep), " \\\\")
  })
  paste(blocks, collapse = "\n\\midrule\n")
}

header <- r"(\toprule
 & Method & \multicolumn{5}{c}{$T=150$} & \multicolumn{5}{c}{$T=300$} \\
\cmidrule(lr){3-7} \cmidrule(lr){8-12}
 & & $\beta_{1}^{(\text{MSE})}$ & $\beta_{2}^{(\text{MSE})}$ & $\beta_{3}^{(\text{MSE})}$ & $\mathcal{D}_{\mathrm{proj}}$ & $CCR$
   & $\beta_{1}^{(\text{MSE})}$ & $\beta_{2}^{(\text{MSE})}$ & $\beta_{3}^{(\text{MSE})}$ & $\mathcal{D}_{\mathrm{proj}}$ & $CCR$ \\
\midrule)"
table1 <- c(
  r"({
\providecommand{\ms}[2]{\begin{tabular}[c]{@{}c@{}}#1\\(#2)\end{tabular}}
\setlength{\tabcolsep}{1.3pt}
\renewcommand{\arraystretch}{0.9}
\scriptsize
\setlength{\LTleft}{0pt plus 1fill}
\setlength{\LTright}{0pt plus 1fill}
\setlength{\LTcapwidth}{\textwidth}
\begin{longtable}{@{}ll*{5}{c}*{5}{c}@{}}
\caption{Simulation results under correctly specified $K$ and $(r_c,r_1,\ldots,r_K)$.}
\label{tab:sim-three-source-param}\\)",
  header,
  r"(\endfirsthead
\multicolumn{12}{c}{\tablename\ \thetable\ -- continued} \\)",
  header,
  r"(\endhead
\midrule
\multicolumn{12}{r}{\scriptsize Continued on next page}\\
\endfoot
\bottomrule
\addlinespace[4pt])",
  if (length(seeds) > 1) {
    sprintf(r"(\multicolumn{12}{l}{\footnotesize Entries are means over %d replications with sample standard deviations in parentheses.}\\)", length(seeds))
  },
  r"(\endlastfoot)",
  table_rows(recovery, names(labels), recovery_cells),
  r"(\end{longtable}
})"
)

table2 <- c(
  r"(\begin{table}[htbp]
\centering
\caption{Structural-selection performance.}
\label{tab:sim-three-source}
\small
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.32}
\resizebox{\textwidth}{!}{%
\begin{tabular}{@{}ll*{14}{c}@{}}
\toprule
 & Method & \multicolumn{7}{c}{$T=150$} & \multicolumn{7}{c}{$T=300$} \\
\cmidrule(lr){3-9}\cmidrule(lr){10-16}
 & & $C_r$ & $U_r$ & $O_r$ & $C_K$ & $U_K$ & $O_K$ & $C_{r,K}$
   & $C_r$ & $U_r$ & $O_r$ & $C_K$ & $U_K$ & $O_K$ & $C_{r,K}$ \\
\midrule)",
  table_rows(selection, modes, selection_cells),
  r"(\bottomrule
\end{tabular}%
}\par
\vspace{2mm}
\begin{minipage}{\textwidth}\footnotesize
$C$, $U$, and $O$ denote correct selection, underselection, and overselection.
The shared factor dimension is $r$ and the number of groups is $K$.
$C_{r,K}$ is the proportion of replications in which CV selects both $K=3$ and $r_c=r_1=\cdots=r_K=r=2$.
\end{minipage}
\end{table})"
)

out <- paths[["output"]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(recovery, file.path(out, "table1.csv"), row.names = FALSE, na = "")
write.csv(selection, file.path(out, "table2.csv"), row.names = FALSE, na = "")
writeLines(table1, file.path(out, "table1.tex"))
writeLines(table2, file.path(out, "table2.tex"))
message("Wrote both tables to ", out, " (", length(seeds), " runs per setting).")
