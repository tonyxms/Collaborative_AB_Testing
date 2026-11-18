# Section 4: Figures 2 and 3

From the repository root:

```sh
python experiments/section4/run_simulation.py
```

The result is `output/section4/design_metrics.csv`. 
The eight settings use N=96, p=10/70 (including the intercept), K=4/8, $\tau$=0.25/2, and $\sigma$=1.
For each of the eight settings, RAND, PB, SDR, and GREED-SDP each generate 100 allocations, and GREED-BP only generates one.
The result table contains one row per allocation, for a total of 3208 rows.
New runs include `solver_status` in addition to the nine columns in the saved paper table. 
Completed rows are saved immediately and a failed solve stops the run. 
For another run, use `--output` to specify a new CSV file.

All three random streams start at seed 100. 
The original analysis generated five covariate matrices for p=10 and the figures use the first. 
The remaining random draws are consumed before generating p=70.
This preserves the covariates and random draws used for p=70 in the original analysis.
All 100 inputs are generated even for a selected subset. 
SDR restores its corresponding Python random state for QR-column selection.

For a small diagnostic:

```sh
python experiments/section4/run_simulation.py --cases p10_k4_tau0p25 \
  --methods RAND PB --replications 2 --output output/section4_example.csv
```

SDP/BP subproblems use a 50-second limit and one solver thread. 
Each BP subproblems runs in a separate process.
This experiment uses the Section 4 implementations in `frozen_methods/`.
