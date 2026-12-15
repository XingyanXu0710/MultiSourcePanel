# Simulation results

Run this command from the repository root with R 4.0 or later. It uses only base R and reads the archived replication records. No model fitting is required.

```sh
Rscript --vanilla scripts/simulation_tables.R --output output/tables
```

The script writes `table1.tex` and `table2.tex` for the paper, together with the unrounded summaries `table1.csv` and `table2.csv`. To typeset the tables, load `amsmath`, `booktabs`, `longtable`, `multirow` and `graphicx` in the preamble and include the files in the document body.

```tex
\input{output/tables/table1.tex}
\input{output/tables/table2.tex}
```

## Replication records

Each setting uses seeds 1001 through 1200. Both sample dimensions take the values 150 and 300. B denotes the binary source. G1 and G2 denote the two Gaussian sources.

| File | Records | Use |
| --- | ---: | --- |
| `cv200/recovery_by_replication.csv` | 8,000 | Fixed-structure and CV-selected estimates for five source combinations |
| `cv200/selected_by_replication.csv` | 4,000 | One selected configuration per setting and seed |
| `oracle200/oracle_by_replication.csv` | 800 | Three-source fits with known group assignments |

**Table 1** uses all 4,000 `true_structure` fits with three groups and a shared factor dimension of two, plus all 800 oracle fits. Each cell reports a mean and sample standard deviation across replications. A dash marks an inactive source or the oracle classification rate. The oracle holds memberships fixed, uses one start and sets the convergence tolerance to `1e-7`. The main experiment uses ten full-sample starts and a tolerance of `1e-4`.

**Table 2** compares the selected group count and shared factor dimension with their true values. C, U and O denote correct selection, underselection and overselection. Joint success requires both values to be correct in the same replication.

The tables retain every replication. One fixed-structure fit (G1, N = T = 150, seed 1089) and two CV-selected full-sample fits have a false convergence flag. All 4,000 selected configurations are marked valid. Of these, 17 report convergence in nine folds and the rest in all ten.

The original summaries and frequency counts accompany the records for comparison. `RUN_FREEZE.json` and `ORACLE_FREEZE.json` preserve the original settings, software versions and source hashes. The hashes refer to the files used on the simulation server before repository formatting.

## Use fresh runs

Point the script to the directories containing the same three replication CSV files. Both runs must cover the four sample sizes and the same seeds. The CV run must include all five source combinations. A single replication yields means only.

```sh
Rscript --vanilla scripts/simulation_tables.R \
  --simulation runs/cv200 --oracle runs/oracle200 --output output/new_tables
```
