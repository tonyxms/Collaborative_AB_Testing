# Collaborative Optimal Design of Controlled Experiments with Subject Covariates

Code accompanying the paper by William Fisher, Minshen Xu, Qiong Zhang, Lulu Kang, and Xinwei Deng. 
The repository contains the Section 4 simulations, Section 5 D-efficiency and response studies, and supplementary D-efficiency figure.

## Setup

Use Python 3.11 for the supplied computation dependencies.
R 4.5.3 was used.
From the repository root:

```sh
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-plot.txt
```

The R plotting scripts use `dplyr`, `readr`, `ggplot2`, and `gridExtra`. 
Response fitting additionally uses `lme4`. 
Package versions are listed in `r-packages.txt`. 

SDR and GREED-SDP require a MOSEK license.

Both Sections 4 and 5 use BP subproblems with quadratic objectives.
The Section 4 subproblems have 192 variables and can be solved using Gurobi's bundled size-limited license.
The Section 5 subproblems have 386 variables and require a full-size Gurobi license.

Redrawing figures and running the L2 study with the supplied designs do not require solver licenses.

## Redraw the figures

```sh
python reproduce_figures.py
```

This reads the saved tables in `results/` and writes six PDFs to `output/figures/`, replacing previously generated PDFs there.
Use `--only section4`, `--only section5_deff`, or `--only section5_l2` to select a group, and `--output-dir PATH` for another destination. 
The supplied paper PDFs are in `figures/`. 

| Paper figure | Calculation script | PDF |
|---|---|---|
| Section 4, Figure 2 | `experiments/section4/run_simulation.py` | `D_efficiency_n_96_outrep_0_combined.pdf` |
| Section 4, Figure 3 | `experiments/section4/run_simulation.py` | `Variances_n_96_outrep_0_combined.pdf` |
| Section 5, Figure 4 | `experiments/section5_deff/run_experiment.py` | `d_efficiency_sigma_1_combined.pdf` |
| Section 5, Figure 5 | `experiments/section5_l2/run_simulation.R` | `case_l2_A_tau_su.pdf` |
| Section 5, Figure 6 | `experiments/section5_l2/run_simulation.R` | `case_l2_B_tau_su.pdf` |
| Supplementary D-efficiency | `experiments/section5_deff/run_experiment.py` | `d_efficiency_sigma_01_combined.pdf` |

## Recompute the experiments

```sh
python experiments/section4/run_simulation.py
python experiments/section5_deff/run_experiment.py
Rscript --vanilla experiments/section5_l2/run_simulation.R
```

These commands write to `output/section4/`, `output/section5_deff/`, and `output/section5_l2/`. 
Experiment settings and command-line options are described in the [Section 4](experiments/section4/README.md), [D-efficiency](experiments/section5_deff/README.md), and [L2](experiments/section5_l2/README.md) READMEs.

The L2 study uses the 20 supplied designs and calibrated parameters. 
Rebuilding the GREED-BP and GREED-SDP designs is optional:

```sh
python experiments/section5_l2/build_designs.py
Rscript --vanilla experiments/section5_l2/run_simulation.R \
  --design-dir output/section5_l2_designs --output-dir output/rebuilt/section5_l2
```

The builder rebuilds GREED-BP and GREED-SDP designs and copies the supplied SDR/RAND/PB designs. 
Time-limited optimization can return feasible solutions that are not certified optima.
Recomputing designs on another machine may give different results.

After the three default experiments finish, plot their complete tables with:

```sh
python reproduce_figures.py --results-dir output --output-dir output/recomputed_figures
```

`--results-dir` takes the parent of the experiment directories. 
For the optional rebuilt L2 run, use `--only section5_l2 --results-dir output/rebuilt`.

## Methods

| File in `methods/` | Purpose |
|---|---|
| `Approximation_Algorithm.py` | SDP relaxation and randomized SDR allocations |
| `Hierarchical_Decomposition_Algorithms.py` | Sequential GREED-SDP and GREED-BP construction |
| `IntegerProgramFormulation.py` | Gurobi binary quadratic subproblem |
| `Random_Allocation.py` | RAND and PB allocations |
| `Evaluation_Metrics.py` | Treatment-effect precision matrices |

Section 5 uses `methods/` and Section 4 uses `experiments/section4/frozen_methods/`.
The two versions use the same optimization formulations, with minor differences in implementation.
The [method notes](methods/README.md) describe the functions in `methods/`.

## Included inputs

`inputs/section5_deff/` contains observed covariates and original assignments for the ORIGINAL comparison. 
`inputs/section5_l2/` contains the 20 treatment allocation designs, calibrated coefficients, fitted subject effects and their empirical standard deviation.
It also contains the saved random draws used to simulate responses in 100 replications.
Each input directory has a README describing its contents.

The Section 5 inputs are based on the ASSISTments study and use consistent subject IDs (1–193) across files.
The original ASSISTments CSV, observed outcome records, the table linking original and recorded IDs, the calibration code, and the fitted calibration model objects are kept outside this repository.
