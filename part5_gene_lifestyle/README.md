# Part 5. Childhood BMI polygenic score and adult lifestyle

We examined associations of age-specific BMI polygenic scores (PGSs) and five adult lifestyle factors with incident type 2 diabetes in UK Biobank. Each script analyzes one childhood age and saves its results in a separate directory.

- **6 weeks** — [`Cox_lifestyle_6w.R`](Cox_lifestyle_6w.R)
- **1.5 years** — [`Cox_lifestyle_1.5y.R`](Cox_lifestyle_1.5y.R)

For each age, both Cox models include the childhood BMI PGS, sedentary time, smoking, diet, physical activity, sleep duration and covariates. Model 2 also adjusts for the adult BMI PGS.

## Results

- **Panel B** (`panel_B_interactions.csv`) reports multiplicative interactions between the childhood BMI PGS and each lifestyle factor. We used 1-df likelihood ratio tests and applied the Benjamini–Hochberg correction across the five tests within each model.
- **Panel C** (`panel_C_main_associations.csv`) reports main associations from models without interaction terms.
- **Stratified estimates** (`PGS_by_lifestyle.csv`) give hazard ratios per SD increase in the childhood BMI PGS for the favorable and unfavorable groups of each lifestyle factor.
