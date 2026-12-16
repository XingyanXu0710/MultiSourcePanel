# Monthly imports in 45 economies

This application estimates a joint panel model and two single-source models for metals and metal products and for machinery and electrical products. The sample covers January 2010 through December 2019. Readers obtain the original files directly from the providers and generate every empirical input, fitted model and exhibit locally.

[Data sources and download instructions](data/README.md) · [中文数据准备说明](data/README_CN.md) · [File manifest](data/sources.json)

## 1. Prepare the downloads

Run the commands on this page from the repository root. Install R, a compiler suitable for RcppArmadillo and Python 3.10 or later. Use Rtools on Windows, Xcode Command Line Tools on macOS or g++ and make on Linux. Set `MULTISOURCE_PYTHON` to the Python executable if needed.

```sh
Rscript --vanilla trade/scripts/install_dependencies.R
python -m pip install -r trade/requirements.txt
Rscript --vanilla run.R --task trade-sources
```

Follow the [data guide](data/README.md) to save the 27 panel inputs and 22 external files under `trade/`. Keep the original file formats. The checks identify missing paths and differences from the study vintages. Use `python trade/reproduce.py verify --strict` to require exact file hashes.

```sh
Rscript --vanilla run.R --task trade-verify
```

## 2. Reproduce the full study

```sh
Rscript --vanilla run.R --task trade-all --workers 4
```

The driver builds the panel, runs blocked cross-validation (CV), refits the selected models and benchmarks, normalizes the estimates and writes the tables and figures. Python coordinates the files and reports. R and Rcpp perform estimation. No separate data bundle or saved estimates are required.

Each search scores 609 grouped structures on ten holdouts, for 18,270 candidate-by-fold fits across the three searches. Two economy folds are crossed with five consecutive two-year blocks. A holdout excludes the same economy-month cells from every active source. Training data determine the centering offsets and covariate scales. Each candidate uses ten initializations per fold, with a retry if all are invalid. The score is the sum of squared held-out errors divided by the total number of held-out observations across active sources. Full-sample refits use 40 initializations.

Repeat the same command to resume after interruption. Completed fits are checked against the input and code signatures. Use a separate clean project directory for different data vintages or code versions.

### Shorter check using the published structure

```sh
Rscript --vanilla run.R --task trade-paper --workers 4
```

This command rebuilds the panel and estimates the published specification with two groups, one common factor and one factor per group. It evaluates that specification on all ten folds and refits on the full sample. It skips the other 608 candidates in each search, so it cannot verify the selection ranking. Results are kept in `trade/runs/paper_cv/` and `trade/output/fixed/`.

## 3. Inspect the results

The following checkpoints refer to the study vintages. All three grouped searches selected `K = 2`, `rc = 1` and `r = (1, 1)`. Group labels in comparisons are aligned to the joint fit.

| Model | Group sizes | CV mean squared error |
| --- | ---: | ---: |
| Joint | 20 / 25 | 0.02335535 |
| Metals | 24 / 21 | 0.03139900 |
| Machinery and electrical products | 16 / 29 | 0.01630674 |

The full run writes the following files under `trade/`. Replace `<model>` with `joint`, `metals` or `machinery`.

| Path | Contents |
| --- | --- |
| `data/raw/`, `data/base45.rds`, `data/model.rds` | Locally constructed panel, responses, covariates and folds |
| `runs/reader/data_cv_audit.json` | Sample and transformation checks |
| `runs/blocked_cv/<model>/cv_ranking.csv` | All candidate scores and ranks |
| `runs/blocked_cv/<model>/selected_validation_predictions.csv` | Held-out observations and predictions |
| `runs/blocked_cv/<model>/selected_full_fit.rds` | Locally estimated parameters |
| `runs/blocked_cv/<model>/selected_full_groups.csv` | Raw and aligned memberships |
| `runs/reader/`, `generated/` | Benchmark fits, analysis files and identification checks |
| `output/tables/`, `output/figures/` | Tables and figures |

If a different specification wins, the driver preserves the new rankings, predictions and fits and stops before producing exhibits that assume the published structure. Check the data versions and estimation logs.

## 4. Run one stage at a time

```sh
Rscript --vanilla run.R --task trade-panel
Rscript --vanilla run.R --task trade-cv --source all --workers 4
Rscript --vanilla run.R --task trade-cv-audit --source all
Rscript --vanilla run.R --task trade-refit --workers 4
Rscript --vanilla run.R --task trade-tables
```

The panel and CV stages need only the 27 panel inputs. Install all 49 inputs before generating the complete exhibits. After `trade-all` or `trade-paper`, use `trade-tables` to redraw the latest completed analysis from local estimates. The two workflows share intermediate analysis files. Run the intended workflow again to switch between them.
