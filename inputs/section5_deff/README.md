# Inputs for Figure 4 and the supplementary D-efficiency figure

`covariates.csv` has 193 subjects and four recorded covariates; the intercept
is added by the script. `original_design.txt` has 579 rows containing subject,
experiment and the original -1/+1 assignment. It supplies the ORIGINAL
comparison, not an observed response.

Subject identifiers use the same replacement labels 1–193 as the response
simulator. The original row order and numeric values are retained. The
historical covariate header `Uknown` is spelled `Unknown` here. Neither file
contains the original completion outcomes or the identifier mapping.

The experiment generates the additional 20/50/100 covariates sequentially
from seed 100, preserving the input matrices used for the final comparison.
