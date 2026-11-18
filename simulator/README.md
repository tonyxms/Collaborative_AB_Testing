# Response simulator

`response_simulator.R` builds the Section 5 mean from calibrated coefficients,
covariates, allocations, and subject effects, then adds the shared experimental errors.
It fits the maximum-likelihood mixed model and returns L2 errors with fitting status.

Run `experiments/section5_l2/run_simulation.R` for the study. See the
[input description](../inputs/section5_l2/README.md) for the required fields.
