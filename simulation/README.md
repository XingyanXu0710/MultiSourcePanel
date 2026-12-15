# Simulation design

Run the examples from the project root. The two configurations define the same panel sizes and source combinations. `configs/test.R` uses one replication by default. `configs/production.R` uses 200. The repository entry point passes the requested replication count explicitly.

| Design choice | Paper run |
| --- | --- |
| Panel dimensions | All four pairs of N and T in {150, 300} |
| Source combinations | B, G1, B + G1, G1 + G2, B + G1 + G2 |
| True structure | Three equal groups, two common factors, two factors per group |
| Candidate structures | K in {2, 3, 4} and a shared rank r in {1, 2, 3, 4} |
| Validation | Two random unit folds crossed with five consecutive time blocks |
| Optimization | One start per fold and ten for each ordinary full-sample fit |
| Convergence | At most 100 iterations and tolerance 1e-4 |
| Latent penalty | 0.01 on factors and loadings, zero on regression coefficients |
| Oracle | All sources, known assignments, one start and tolerance 1e-7 |

## From a seed to a fitted model

1. `R/dgp.R` generates a common panel for all five source combinations. Both regressors are independent uniform draws on (−1, 1) standardized over time within each unit and source. There is no intercept. The runner passes the configured source correlation of 0.3 explicitly. Both Gaussian noise scales are 2.5. Group loading means are 0.3, 0.6 and 0.9 with standard deviation 1.
2. `R/runner.R` assigns equal weights to the active sources and fits the true structure. `R/cv.R` then evaluates the same set of masks for every candidate. Each unit–time cell is held out once across all active sources. The score uses the Bernoulli log loss or half the squared Gaussian error, weighted across sources.
3. `engine/fit.R` and the six C++ update routines fit the model. Normalization, orthogonalization and loading compensation run on each sweep. The runner ranks candidates by validation loss, then K and r. It reuses the full-sample fit when the selected structure matches the true one.
4. `R/metrics.R` evaluates slope estimation, joint factor-space distance and label recovery. `run_oracle.R` uses the same engine with known labels and checks them at each sweep.

## Server commands

Launch the complete simulation study on a Linux server with up to 40 worker processes.

```sh
nohup Rscript --vanilla run.R --task all --seeds 200 --workers 40 \
  --output output/paper > paper.log 2>&1 < /dev/null &
tail -f paper.log
```

A job corresponds to one panel size, seed and source combination. The program writes per-job progress beneath `output/paper/simulation/jobs/`. Completed simulations, oracle results and manuscript tables appear in separate subdirectories of `output/paper/`. Repeating the command reuses completed jobs. The terminal shortcut Ctrl+C exits `tail` while the background job continues.

For direct access to the original command-line interfaces, run these commands from the project root. Relative outputs passed to these two scripts resolve under `simulation/`.

```sh
Rscript --vanilla simulation/run_simulation.R run --config configs/production.R \
  --cv on --reps 200 --workers 40 --output runs/cv200
Rscript --vanilla simulation/run_oracle.R --reps 200 --workers 40 --output runs/oracle200
```

## Source integrity

`SOURCES.csv` pairs the original file hashes with the hashes of the formatted distribution. The original execution records are preserved in `results/simulation/`. The oracle verifies the formatted engine using refreshed file checksums. These checksums identify source files and have no role in numerical estimation.

At packaging, the parsed R expressions and numeric literals were checked against the original sources after accounting for those checksums. C++ tokens and Rcpp export attributes were checked separately. The distribution uses LF line endings. The archived results come from the original server run. Compiler, numerical library and R package versions can affect a fresh fit.
