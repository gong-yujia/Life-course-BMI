# Part 4. Polygenic score construction for childhood BMI

We constructed separate polygenic scores (PGSs) for BMI at **6 weeks** and **1.5 years** using age-specific GWAS summary statistics from the Norwegian Mother, Father and Child Cohort Study (MoBa).

## Script

For each age, [`prscs_array.slurm`](prscs_array.slurm) runs PRS-CS on chromosomes 1–22, one chromosome per job, with the global shrinkage parameter fixed at φ = 0.01.

## Output

We used the chromosome-specific SNP weights from PRS-CS to calculate each age-specific BMI PGS for UK Biobank participants.
