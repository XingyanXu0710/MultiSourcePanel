# Monthly imports · Data preparation

[中文说明](README_CN.md) · [Empirical workflow](../README.md) · [Repository overview](../../README.md)

Run all commands in this guide from the repository root, where `run.R` is located. The simulations run without these inputs.

## 1. Download the matching archive

Sign in to GitHub with access to this private repository. In [Releases](https://github.com/XingyanXu0710/MultiSourcePanel/releases/tag/trade-20261215), choose [`trade_inputs_local_20261215.zip`](https://github.com/XingyanXu0710/MultiSourcePanel/releases/download/trade-20261215/trade_inputs_local_20261215.zip) under **Assets**. Put it next to `run.R`. GitHub's **Source code** downloads do not contain the empirical data.

The archive is 37,587,722 bytes. Its SHA-256 digest is `1cec15bda252db587022122f7ebc4a18f3f52211311a5a9a8bbd28bc62908f23`.

## 2. Prepare and verify

```sh
python -m zipfile -e trade_inputs_local_20261215.zip trade
python trade/reproduce.py verify
```

Skip extraction if the verification already passes. Expect `Verified 18448 packaged source/reference/data files.` The manifest belongs at `trade/artifact_checksums.json`. If verification fails, check that the archive was extracted directly into `trade/` and that the code matches the release.

| Local path under `trade/` | Role |
| --- | --- |
| `data/upstream/` | Trade Map chapter workbooks, UN Comtrade supplement, GDP and REER inputs |
| [`data/raw/`](raw/README.md) | Monthly panel for 155 economies, coverage screen and audit |
| `data/base45.rds`, `data/model.rds` | Estimation panel, regressors, responses and fold assignments |
| `data/external/`, `analysis_extensions/` | Economic indicators and external benchmarks |
| `reference/` | Joint and single-source fits, held-out scores and analysis exports |

## 3. Reproduce the results

```sh
python -m pip install -r trade/requirements.txt
python trade/reproduce.py sample
python trade/reproduce.py cv-audit
python trade/reproduce.py tables
```

The sample screen retains 45 of 100 eligible economies. The panel has 120 months and two categories, giving 10,800 observations. The CV audit checks 609 candidates on ten folds for each of three specifications. The selected joint model has two groups of 20 and 25 economies, one common factor and one factor per group.

Tables and figures are written to `trade/output/tables/` and `trade/output/figures/`. These steps use saved results. See the [estimation instructions](../README.md#3-estimate-the-models) to rebuild the upstream panel and refit the models.

## 4. Data access

The archive preserves the data vintages used in the paper. See [provider links and variable definitions](../README.md#data-sources). Keep the archive and extracted data private. Check provider permissions before sharing, adding readers or making the repository public. Remove restricted release assets before public distribution.
