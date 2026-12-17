# Part 3. Multivariable Mendelian randomization with FLOW-MR

These scripts use FLOW-MR to estimate the direct effects of childhood BMI on adult disease risk and the indirect effects mediated by BMI at later ages.

## Analyses

- **Two-exposure models** include BMI at one childhood age and in adulthood.
- **Three-exposure models** include BMI at an earlier childhood age, at 7 or 8 years and in adulthood. They also compare the direct effects of BMI at the two childhood ages.

## Scripts

For each model, run the GRAPPLE script to prepare the GWAS summary statistics, then run the FLOW-MR script to estimate the effects.

| Model | Prepare inputs | Fit model |
| --- | --- | --- |
| Two exposures | `1.1_grapple_2exp.R` | `2.1_flowmr_2exp.R` |
| Three exposures | `3.1_grapple_3exp.R` | `4.1_flowmr_3exp.R` |

## Output

For each outcome, the scripts report direct, indirect and total effects of childhood BMI with 95% credible intervals and model convergence diagnostics.

