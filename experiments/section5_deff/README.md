# Section 5 D-efficiency

From the repository root:

```sh
python experiments/section5_deff/run_experiment.py
```

The script reads `inputs/section5_deff/covariates.csv` and `original_design.txt` and writes `output/section5_deff/case_study_d_efficiency_all_runs.csv` for Figure 4 and the supplementary figure. 
For another run, use `--output` to specify a new CSV file.

The comparison uses N=193, K=3, p=5/25/55/105, $\sigma$=1/0.1, and $\tau$=0.1/1/10.
Each randomized method has 30 designs while ORIGINAL and GREED-BP have one, for a total of 2928 rows. 
We use a single random number generator seeded at 100 to generate three separate sets of additional covariates, with 20, 50, and 100 covariates, respectively.

SDP/SDR limits are 100/100/150/200 seconds for p=5/25/55/105 when $\sigma$=1, and 200 seconds throughout when $\sigma$=0.1. 
BP subproblems run in separate processes with a 50-second limit.
All solvers use one thread.

For the inexpensive methods only:

```sh
python experiments/section5_deff/run_experiment.py \
  --methods original random random_pb --output output/deff_random_methods.csv
```

New CSVs contain 12 columns, including solver status, warnings, and errors.
The saved paper table has six columns. 
A failed replication is recorded before the run stops.

To rerun BP alone:

```sh
python experiments/section5_deff/run_experiment.py \
  --methods bp --output output/deff_bp_rerun.csv
```

This recomputes all 24 BP designs from the beginning and writes them to the new file.

In the saved table, the six p=5 GREED-BP values come from an earlier run and are stored to two decimal places. 
The p=25/55/105 values were recomputed with the same covariates as the other methods.
The saved table contains the D-efficiency values used in Figure 4 and the supplementary figure.
