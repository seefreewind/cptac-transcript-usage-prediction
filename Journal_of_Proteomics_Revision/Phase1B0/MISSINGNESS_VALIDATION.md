# Missingness validation

The membership file and canonical gene-list hashes match the authorized S2_DS3116 hashes. The original S2 remains3,126 genes. No gene was screened on effect size, P value or simulated outcome.

Historical complete-case membership was read from Phase1A_R/results/AB_CASE_SUPPORT.tsv. For each cancer, case IDs were aligned once, and masks retained exactly the observed A/B gene-specific support. No missing outcome was filled or imputed. The3,116-gene pressure test preserved all20 masks;88 of31,160 gene×cancer pairs have different original A/B support. The same random weight at a shared case ID is used in both representations, even where a gene uses different masks. This is a paired **simulation random stream**, not a claim that the original A/B estimates use paired case support.

| Cancer | Minimum A n | Minimum B n | Genes with differing A/B masks |
| --- | --- | --- | --- |
| BRCA | 80 | 80 | 14 |
| CCRCC | 73 | 73 | 6 |
| COAD | 71 | 71 | 16 |
| GBM | 71 | 71 | 10 |
| HNSCC | 72 | 72 | 6 |
| LSCC | 97 | 97 | 2 |
| LUAD | 89 | 89 | 2 |
| OV | 71 | 71 | 25 |
| PDAC | 73 | 73 | 0 |
| UCEC | 71 | 71 | 7 |

The frozen ScenarioE calibration panel selected12 evenly spaced indices in the sorted membership list, solely for small-scale algorithm validation. These are not a redefined study estimand. It happens that every selected OV gene has 78–78 A cases and 78–78 B cases, from78 active case IDs. Thus this Type I panel does not exercise heterogeneous within-panel missingness. We retain this limitation and do not choose a replacement panel after seeing results. The all3,116 pressure test exercises nontrivial missing masks, but one synthetic dataset per cancer and99 draws does not qualify Type I error for all observed missingness patterns.

Conditioning on the observed mask does not identify its missingness mechanism. Protein detection, covariates and RNA representation can affect inclusion; MNAR remains possible. Synthetic outcomes were generated independently of the historical missingness process and cannot show that the mask is ignorable. Nor do these tests validate the real CPTAC covariate distribution, residual distribution or batch/plex structure. Cases excluded from every target gene remain outside the active-case simulation domain.

No real CPTAC protein values were read by the B0 simulation engine. Reused real information consists of case membership and the explicitly authorized fixed observed cancer Jackknife SE for conditional REML computation. Actual real covariates and original protein residuals have not been bootstrapped. These limits are part of the blocked methodological qualification.
