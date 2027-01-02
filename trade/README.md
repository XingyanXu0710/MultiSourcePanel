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

The driver builds the panel, selects the model structure by blocked cross-validation (CV), refits the models and computes the empirical results. Python runs the workflow. R and Rcpp perform estimation.

Each search compares 615 specifications. The common-only models have one to six common factors. Grouped models have two to four groups, one to three common factors and one to six factors per group. Each fold crosses one of two sets of economies with one of five consecutive two-year blocks. Both sources use the same holdouts.

The CV score averages squared prediction errors scaled by the variance of log imports over the 96 training months for each economy and product category. The joint model gives both sources equal weight. Each fold uses ten initializations and each full-sample fit uses 40.

Repeat the command to resume an interrupted run.

### Shorter check using the published structure

```sh
Rscript --vanilla run.R --task trade-paper --workers 4
```

This command rebuilds the panel and estimates the published specification with two groups, one common factor and one factor per group. It evaluates that specification on all ten folds and refits on the full sample. It does not rank candidates. Results are kept in `trade/runs/paper_cv/` and `trade/output/fixed/`.

## 3. Inspect the results

The joint model selects two groups, one common factor and one factor per group. Each single-source model selects two common factors without group-specific factors. To compare memberships, we fit both single-source models with the structure selected jointly and align their labels to the joint partition.

| Model | Minimum CV score | Two-group CV score | Group sizes for comparison |
| --- | ---: | ---: | ---: |
| Joint | 0.661185 | 0.661185 | 20 / 25 |
| Metals | 0.667067 | 0.676454 | 24 / 21 |
| Machinery and electrical products | 0.581019 | 0.602010 | 16 / 29 |

| Cross-economy variation explained | Joint | Metals only | Machinery/electrical only |
| --- | ---: | ---: | ---: |
| Seasonal strength of metals imports | 45.3% | 42.1% | 36.4% |
| Seasonal strength of machinery and electrical imports | 27.1% | 18.2% | 20.5% |
| Machinery and transport equipment share of manufacturing value added | 11.2% | 5.6% | 7.4% |
| R&D expenditure as a share of GDP | 18.2% | 7.7% | 7.9% |

### In-sample fit

Adjusted $R^2$ is 0.3705 with covariates alone, 0.5908 with one common factor and 0.6916 with two common factors. The joint model with one common factor and one factor per group yields 0.7315.

For each model, we sum squared residuals across both sources to obtain $\mathrm{SSE}$. We compute $\mathrm{SST}$ by subtracting each economy's mean log imports for each product category before squaring and summing. The adjustment uses

$$
R^2_{\mathrm{adj}} = 1 -
\frac{\mathrm{SSE}/(n-d)}{\mathrm{SST}/(n-d_0)}.
$$

There are $n=10{,}800$ observations and $d_0=90$ economy–category means. The model dimensions $d$ are 270, 478, 684 and 802, respectively, treating group memberships as fixed. After estimation, run `Rscript --vanilla run.R --task trade-tables` to recompute these values from the observed and fitted log imports in `trade/runs/reader/analysis/model_residuals_long.csv`.

### Output files

The full run writes the following files under `trade/`. Replace `<model>` with `joint`, `metals` or `machinery`.

| Path | Contents |
| --- | --- |
| `data/raw/`, `data/base45.rds`, `data/model.rds` | Locally constructed panel, responses, covariates and folds |
| `runs/reader/data_cv_audit.json` | Sample and transformation checks |
| `runs/blocked_cv/<model>/cv_ranking.csv` | Candidate scores and ranks |
| `runs/blocked_cv/<model>/selected_validation_predictions.csv` | Held-out predictions and training variances for the two-group specification |
| `runs/blocked_cv/<model>/selected_full_fit.rds` | Full-sample estimates under the joint structure |
| `runs/blocked_cv/<model>/selected_full_groups.csv` | Two-group memberships before and after label alignment |
| `runs/reader/`, `generated/` | Benchmark fits, analysis files and identification checks |
| `output/data/model_structure.csv` | Group sizes and factor dimensions |
| `output/data/model_fit.csv` | Model dimensions, sums of squares, within and adjusted $R^2$ |
| `output/tables/blocked_cv_top5.csv` | Five best joint specifications and their scores by source |
| `output/tables/20_partition_observed_external_evidence.csv` | [Cross-economy variation explained by each partition](scripts/build_current_evidence.py) |
| `output/figures/blocked_cv_predictions_panels.png` | Observed and predicted log imports for both sources |
| `output/tables/`, `output/figures/` | Summary statistics and figures |

## 4. Run one stage at a time

```sh
Rscript --vanilla run.R --task trade-panel
Rscript --vanilla run.R --task trade-cv --source all --workers 4
Rscript --vanilla run.R --task trade-cv-audit --source all
Rscript --vanilla run.R --task trade-refit --workers 4
Rscript --vanilla run.R --task trade-tables
```

The panel and CV stages need only the 27 panel inputs. Install all 49 inputs before generating the complete exhibits. After `trade-all` or `trade-paper`, use `trade-tables` to redraw the latest completed analysis from local estimates. The two workflows share intermediate analysis files. Run the intended workflow again to switch between them.
