# Empirical application · Monthly imports

The joint analysis covers 45 economies, 120 months and two product categories. The Python driver calls the original R and Rcpp estimation routines and rebuilds the manuscript tables and figures.

## 1. Prepare the inputs

Download [`trade_inputs_local_20261215.zip`](https://github.com/XingyanXu0710/MultiSourcePanel/releases/download/trade-20261215/trade_inputs_local_20261215.zip) from the [private release](https://github.com/XingyanXu0710/MultiSourcePanel/releases/tag/trade-20261215). Save it in the repository root, next to `run.R`. The source ZIP does not include this asset. See the [data preparation guide](data/README.md) ([中文版](data/README_CN.md)) for the checklist and source files.

Run the commands below from `trade/`. Skip extraction if verification already succeeds.

```sh
python -m zipfile -e ../trade_inputs_local_20261215.zip .
python reproduce.py verify
```

The check covers 18,448 files, including 40 files supplied by the code repository. The following paths are available locally after extraction.

| Local path | Contents |
| --- | --- |
| `data/raw/` and `data/upstream/` | Chapter workbooks, the Mexico supplement, the 155-economy panel and GDP and exchange-rate inputs |
| `data/base45.rds` and `data/model.rds` | The estimation panel, observed responses, regressors and country splits |
| `data/external/` and `analysis_extensions/` | External series and the offline inputs for the group profiles |
| `reference/fit/`, `reference/analysis/`, `reference/single_source/` | Saved estimates, analysis exports and partitions |
| `reference/blocked_cv/` | Candidate catalog, fold inputs, all validation scores and the ten winning fold fits per specification |

**Country folds.** The original export of `data/model.rds` omitted `country_folds`. The release archive restores this one field from the archived joint CV inputs. The ordered indices agree exactly with both single-source input files and the earlier saved model. The groupings also agree with `data/country_fold_assignment.csv`. Every pre-existing field is unchanged. The preparation step checks the reconstructed masks, initializations and transformations against the archived inputs.

## 2. Rebuild the paper output

The table and figure workflow uses Python only. The tested versions are in `requirements-tested.txt`. A less restrictive dependency list is available in `requirements.txt`.

```sh
python -m pip install -r requirements-tested.txt
python reproduce.py tables
```

The default command uses the saved analysis and creates the following files.

| Output | Contents |
| --- | --- |
| `output/tables/paper_main_tables.tex` | Model structure and fit |
| `output/tables/paper_external_group_profiles.tex` | External characteristics by group |
| `output/tables/21_current_blocked_cv_selection.csv` | Selected structures and validation scores |
| `output/figures/common_factor_external_controls.png` | Common factor and price indices |
| `output/figures/group_factor_external_seasonality.png` | Group 2 factor and Eurostat seasonality |
| `output/figures/joint_vs_single_group_partitions.png` | Joint and single-source partitions |

Use `python reproduce.py sample` to repeat the coverage screen. Use `python reproduce.py cv-audit` to recompute the candidate rankings from all 18,270 saved fold scores. Both commands work offline.

## 3. Estimate the models

Full estimation requires R, Rcpp and a C++ compiler. Install the matching Rtools release on Windows, the Xcode command line tools on macOS, or a toolchain with make and g++ on Linux. Use `--rscript /path/to/Rscript` if Rscript is outside your PATH. On Windows, `MATRIX_CV_CXX` can identify the Rtools g++ executable for the existing compiler fallback.

```sh
Rscript --vanilla scripts/install_dependencies.R
python reproduce.py raw
python reproduce.py prepare
python reproduce.py smoke --run-dir runs/smoke
Rscript --vanilla scripts/blocked_cv/verify_smoke.R --out runs/smoke
```

The raw-data check rebuilds the import panel and covariates from archived inputs in `runs/upstream/`. It uses R's readxl or Python's xlrd for the exchange-rate workbook. Estimation reads the original R inputs. The smoke test estimates the first candidate on the first fold for each specification and compares the fitted values and assignments with the archived fits.

For the paper's full-sample estimates and benchmarks, run the following commands.

```sh
python reproduce.py refit --workers 4
Rscript --vanilla scripts/audit_refit.R --out runs/refit
python reproduce.py refit-single --source metals
python reproduce.py refit-single --source machinery
python reproduce.py identify
```

The joint refit uses the reported structure and the one- and two-common-factor benchmarks. The single-source refits use the archived rankings. Each reported fit uses 40 initializations. The joint refit writes figures and tables under `output/refit/`. The identification command applies the zero-time-mean normalization to the archived fits, verifies the predictions and writes separate files under `generated/identified/`.

### Repeat the full model search

```sh
python reproduce.py cv --source all --workers 4
```

This is the most expensive step. The search uses two economy folds and five consecutive two-year blocks. Each held-out rectangle spans the same months across active sources. The training data determine the response offsets and covariate scales. A missing 2010 baseline uses the earliest fully visible year, 2012. Each observation is scored once.

The grouped grid covers 2–4 groups, 1–3 common factors and 1–6 factors per group, with group ranks in nonincreasing order. Each specification evaluates 609 candidates on ten folds, starting each fit from ten initializations. The code retries candidates with no valid start. Rankings appear in `runs/blocked_cv/<source>/cv_ranking.csv`.

| Specification | Groups | Common rank | Group ranks | Validation MSE |
| --- | --- | --- | --- | --- |
| Joint | 20 / 25 | 1 | 1, 1 | 0.02335535 |
| Metals | 24 / 21 | 1 | 1, 1 | 0.03139900 |
| Machinery and electrical products | 16 / 29 | 1 | 1, 1 | 0.01630674 |

To export predictions and refit directly from the newly computed rankings, use the lower-level driver with an explicit input directory. Keep the outputs separate from the archived results.

```sh
python scripts/blocked_cv/run.py --stage export --input runs/blocked_cv --out runs/new_predictions --source all
python scripts/blocked_cv/run.py --stage refit --input runs/blocked_cv --out runs/new_estimates --source all
```

## Data sources

The original series cover January 2010 through December 2019. The upstream checks use archived vintages. New downloads may differ from those snapshots. The provider links below identify the sources. Reproducing the exact archive also requires the saved model inputs, reference estimates and validation outputs.

- [ITC Trade Map](https://www.trademap.org/) supplies imports from the world for metals and metal products (HS 72–83 excluding reserved chapter 77) and machinery and electrical products (HS 84–85). [UN Comtrade](https://comtradeplus.un.org/) supplies the 2019 Mexico supplement. Each category retains the largest importers covering at least 95% of the value among 100 complete, strictly positive economies. The union contains 45 economies.
- [Penn World Table 10.01](https://doi.org/10.34894/QT5BCC) supplies annual real GDP (`rgdpna`), repeated across months. The [Darvas and Bruegel database](https://www.bruegel.org/publications/datasets/real-effective-exchange-rates-for-178-countries-a-new-database) supplies the monthly CPI-based real effective exchange rate against 120 partners. Both sources use an intercept and the two log covariates.
- The external comparisons use the [CPB World Trade Monitor](https://www.cpb.nl/en/world-trade-monitor), [World Bank commodity prices](https://www.worldbank.org/en/research/commodity-markets) and [Eurostat industrial production](https://ec.europa.eu/eurostat/databrowser/view/sts_inpr_m/default/table?lang=en).
- Economic profiles use [World Development Indicators](https://databank.worldbank.org/source/world-development-indicators), [OECD Trade in Value Added](https://www.oecd.org/en/topics/sub-issues/trade-in-value-added.html) and [OECD steel capacity](https://data-explorer.oecd.org/). The scripts rebuild these profiles offline from the archived inputs.
