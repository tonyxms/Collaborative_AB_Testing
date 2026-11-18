# Section 5 L2 comparison

Figures 5 and 6 use 20 saved designs: five methods and four covariate settings,
with 0/20/50/100 added covariates. Each of two scenarios has 100 paired response
replications, giving 4,000 fits. Designs and calibrated simulator parameters
are supplied in `inputs/section5_l2`.

From the repository root:

```sh
Rscript --vanilla experiments/section5_l2/run_simulation.R
```

The result is `output/section5_l2/replication_metrics.csv`, with columns
`mode, setting, omega, rep, method, l2, fit_status, message`. The `fit_status`
column records the fit outcome; `message` contains warnings, singularity
information, and failure details. Failed fits have `NA` in `l2`. The runner
completes all requested fits and exits with status 2 if any L2 value is
non-finite. Use `--output-dir DIR` for another run.

For a five-fit diagnostic:

```sh
Rscript --vanilla experiments/section5_l2/run_simulation.R \
  --mode fixed --cases experiment --replications 1 --output-dir output/l2_example
```

Scenario A (`fixed`) holds fitted subject effects fixed. Scenario B
(`fresh_matched`) uses saved independent normal effects at the same empirical
scale. Methods and scenarios share the corresponding experimental-error draws.
Analysis uses maximum-likelihood `lmer` (`REML=FALSE`), `bobyqa`, and `maxfun=100000`.

## Optional design reconstruction

```sh
python experiments/section5_l2/build_designs.py
```

This writes a new `output/section5_l2_designs` directory. GREED-BP/GREED-SDP
are rebuilt; SDR/RAND/PB designs are copied. Seeds are 100/320/350/400 for
0/20/50/100 added covariates. BP uses 50 seconds, one thread, Seed 0,
NodefileStart 0.5, and checked integer rounding. BP subproblems are solved
in the main process.
GREED-SDP uses 100/100/100/120 seconds and one thread.

The default design scale matches the empirical SD in `parameters.rds`;
`--design-tau` can supply it explicitly. Subproblem status and BP gaps are
recorded in `solver_status.csv`. To use the new designs, pass
`--design-dir output/section5_l2_designs` to the R entry point.

See [input details](../../inputs/section5_l2/README.md) for the parameter fields
and subject-label convention.
