# Inputs for Figures 5 and 6

This directory contains the 20 final design tables and the plain simulator
parameter/draw list. Subject labels have been replaced consistently by 1–193,
following the original factor-level order. Row order, all other numeric values,
and experimental factor levels are retained. The original identifier mapping is
not included. These are derived study inputs, not fully synthetic data.

Design filenames follow `design_bias_mse_experiment{case}{method}.txt`.
The case suffix is empty, `_rand20`, `_rand50`, or `_rand100`; method suffixes are
empty (GREED-BP), `_sdp`, `_sdr`, `_random`, and `_random_pb`. Each table has
579 rows: 193 subjects × 3 experiments. Columns are `User_ID`, `problem_set`,
`x`, the four recorded covariates, and any added `c1,...,c20/50/100` covariates.
The stored GREED designs are the final variance-matched designs.

`parameters.rds` is a plain R list; it contains no original outcome records,
model frame, fitted model object, or calibration code.

| Field | Meaning |
|---|---|
| `schema_version` | 1 |
| `B`, `sigma`, `theta` | 100, 1, 1 |
| `design_tau` | Empirical standard deviation of the fitted subject effects |
| `fixed_coefficients` | 18 named fixed-effect coefficients in model-matrix order |
| `truth` | Three treatment coefficients used to calculate L2 error |
| `problem_levels` | Explicit experiment factor order |
| `subject_levels` | Character vector `1:193` in the preserved subject order |
| `fixed_u` | Subject effects named by the replacement labels |
| `noise_keys` | Subject/experiment keys in noise-row order |
| `noise` | 579 × 100 shared experimental errors |
| `matched_u` | 193 × 100 shared scale-matched subject-effect draws |

The fixed-effects formula is
`~ problem_set*x + problem_set*avg_prior_percent_completion +
problem_set*avg_prior_percent_correct + problem_set*Male + problem_set*Unknown`,
with treatment contrasts for `problem_set`. Added covariates have coefficient
one. The same saved draws are reused for every corresponding method/scenario.
