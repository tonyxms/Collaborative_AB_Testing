# Saved figure results

These replication-level tables are sufficient to redraw the six figures:

- `section4/design_metrics.csv`: 3,208 allocations, with D-efficiency and the
  first/last treatment-effect variances.
- `section5_deff/case_study_d_efficiency_all_runs.csv`: 2,928 records for the
  main and supplementary D-efficiency figures.
- `section5_l2/replication_metrics.csv`: 4,000 response-model fits and L2 errors.

These are method-level experimental results, not original ASSISTments outcomes.
Plotting requires the complete set of finite values; failed fits are not
silently removed. New computations write to `output/`, leaving these saved
paper results unchanged. Fixed plotting axes are stored with the plotting code.
