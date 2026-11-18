# Saved figure results

These replication-level tables are sufficient to redraw the six figures:

- `section4/design_metrics.csv`: 3,208 allocations, with D-efficiency and the
  first/last treatment-effect variances.
- `section5_deff/case_study_d_efficiency_all_runs.csv`: 2,928 records for the
  main and supplementary D-efficiency figures.
- `section5_l2/replication_metrics.csv`: 4,000 response-model fits and L2 errors.

These tables hold one row per allocation or response-model fit. The plotting
scripts require complete tables with finite metric values. New computations
write to `output/`, separate from these saved paper results. L2 plots use the
same fixed axes for both scenarios; D-efficiency plots determine their axis
ranges from the data.
