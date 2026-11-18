# Inputs for Figure 4 and the supplementary D-efficiency figure

`covariates.csv` has 193 subjects and four recorded covariates; the intercept
is added by the script. `original_design.txt` has 579 rows containing subject,
experiment and the original -1/+1 assignment. It is the design labelled
ORIGINAL in the comparison.

Subject identifiers are the labels 1–193, shared with the response simulator
inputs. Rows are in the original order.

The experiment generates the additional 20/50/100 covariates sequentially
from seed 100, which reproduces the input matrices of the published comparison.
