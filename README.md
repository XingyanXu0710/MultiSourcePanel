# MultiSourcePanel

Replication code for *A Multi-source Factor Model for Panel Data with Latent Group Structure*.

The repository contains the R/Rcpp estimation code, Monte Carlo results for 200 replications per setting, and the empirical analysis of monthly imports in 45 economies. A single entry point, `run.R`, dispatches each task to its study directory. Run commands from the repository root.

[Simulation design](simulation/README.md) · [Archived results](results/simulation/README.md) · [Empirical application](trade/README.md)

## 1. Rebuild the simulation tables

A working installation of R is sufficient for this step. The command reads the archived CSV records and takes no estimation steps.

```sh
Rscript --vanilla run.R --task tables
```

| Manuscript output | Files in `output/tables/` |
| --- | --- |
| Table 1. Estimation under the true structure, including the oracle | `table1.tex` and `table1.csv` |
| Table 2. Structural selection under blocked cross-validation | `table2.tex` and `table2.csv` |

The [results guide](results/simulation/README.md) explains the metrics, the LaTeX packages and how to use fresh simulation output.

## 2. Install dependencies for estimation

R needs a C++ compiler compatible with RcppArmadillo. Use Rtools on Windows, the Xcode command line tools on macOS, or g++ and make on Linux. The [run record](results/simulation/cv200/RUN_FREEZE.json) gives the R and package versions used for the paper.

```sh
Rscript --vanilla scripts/install_packages.R
Rscript --vanilla run.R --task check
Rscript --vanilla run.R --help
```

The check compares the production settings with the archived run, verifies the distributed sources, tests the fold masks and loads all six compiled kernels. The initial compilation takes longer than subsequent launches. Python is required only for the trade workflow and the optional Linux job utility.

## 3. Run the simulations

For a first check, fit the known structure once in each of the 20 settings. The optional second command runs all 12 candidates and all ten folds for one Gaussian panel.

```sh
Rscript --vanilla run.R --task fixed --seeds 1 --workers 4
Rscript --vanilla tests/one_replication.R
```

For the complete simulation study, including the oracle and both tables, run

```sh
Rscript --vanilla run.R --task all --seeds 200 --workers 40 --output output/paper
```

`--seeds` counts replications per setting starting at 1001. `--workers` caps the number of parallel jobs. The complete run evaluates 480,000 candidate-fold fits before counting full-sample fits. The following tasks can also be launched separately.

| Task | Computation | Default output |
| --- | --- | --- |
| `fixed` | True structure with memberships estimated | `output/fixed_R200/` |
| `simulation` | Blocked CV, true-structure fits and selected fits | `output/simulation_R200/` |
| `oracle` | Three sources with memberships fixed at the truth | `output/oracle_R200/` |
| `all` | Simulation, oracle and tables computed from those new runs | `output/all_R200/` |

To resume a stopped run, repeat the original command using the same output folder and software. Each job records completed fits and candidates. The engine checks the run configuration and code hashes before reuse. Use a fresh output folder when switching code versions. Keep new runs separate from `results/`.

## 4. Reproduce the empirical application

Download [`trade_inputs_local_20261215.zip`](https://github.com/XingyanXu0710/MultiSourcePanel/releases/download/trade-20261215/trade_inputs_local_20261215.zip) from the [private release](https://github.com/XingyanXu0710/MultiSourcePanel/releases/tag/trade-20261215) and put it beside `run.R`. The source ZIP alone contains the code and simulation records. The release asset supplies the empirical inputs and saved estimates. See the [data preparation guide](trade/data/README.md) ([中文版](trade/data/README_CN.md)) for the file layout and checks.

From the repository root, run

```sh
python -m pip install -r trade/requirements.txt
python -m zipfile -e trade_inputs_local_20261215.zip trade
python trade/reproduce.py verify
python trade/reproduce.py tables
```

Skip extraction if the inputs already pass verification. Keep the data private and check the providers' terms before sharing the archive or changing repository visibility.

The tables and figures appear in `trade/output/tables/` and `trade/output/figures/`. To use a particular Python interpreter with the R entry point, set `MULTISOURCE_PYTHON` to its executable path.

| Task | Purpose |
| --- | --- |
| `trade-verify` | Verify the input archive and corresponding code |
| `trade-tables` | Redraw the tables, external-factor comparisons and partition diagram |
| `trade-cv-audit` | Recalculate the rankings from the saved validation scores |
| `trade-refit` | Estimate the joint model and its benchmarks |
| `trade-refit-single --source metals` | Refit the metals model. Use `machinery` for the other model |
| `trade-cv --source all --workers 4` | Repeat the entire empirical model search |

See the [empirical guide](trade/README.md) for data sources, preparation, exact refit commands and a short numerical check.

## 5. Repository map

```text
run.R                 Command-line entry point
scripts/              Task dispatch, dependencies and simulation tables
simulation/           Data generator, Rcpp kernels, CV and oracle
results/simulation/   Replication records and original run metadata
trade/                Empirical preparation, estimation and figures
tests/                Design checks and one complete Gaussian selection trial
```

The entry point and task-oriented documentation follow the layout of [FedICR](https://github.com/zhangyanUSTC/FedICR). Each study keeps its original estimation routines and settings.
