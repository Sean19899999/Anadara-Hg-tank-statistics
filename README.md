# Chronic inorganic Hg exposure in *Anadara kagoshimensis*: statistical analysis code

R code for every statistical analysis in the manuscript "toxics-4776390" (Toxics, MDPI). The code is also provided as Supplementary File S1.

## Input

`Supplementary_Data.xlsx` (Supplementary Data of the article). Place it in `data/` or pass its path to `run_all.sh`.

## Run

```sh
sh run_all.sh data/Supplementary_Data.xlsx
```

Results are written to `output/` as CSV tables. `output/R_versions.txt` records the R and package versions.

Tested with R 4.3.3, lme4 1.1.37, pbkrtest 0.5.5, emmeans 1.11.2 and readxl 1.4.5.

## Experimental unit

The tank is the experimental unit throughout: three tanks per treatment. Clam values are averaged within each tank before testing.

## Scripts

| Script | Analysis | Manuscript item |
|---|---|---|
| `R/01_prepare_inputs.R` | Converts the clam-level sheets S2_Biochemistry and S14_Gill_Morphometry to CSV | n/a |
| `R/02_biochem_tank_splitplot.R` | Tank means; split-plot linear mixed models with a random tank intercept (REML); model contrasts by time | Section 3.2 |
| `R/03_biochem_tank_extra.R` | Tank-level descriptive statistics; digestive gland/gill log-ratio model | Figure 3, Supplementary Data S2 |
| `R/04_kr_ftests_pbkrtest.R` | Kenward–Roger F tests (pbkrtest::KRmodcomp) for biochemical endpoints, tissue ratio and gill morphometry | Table 2 |
| `R/05_pertime_ttests.R` | Hg–control t tests on tank values at each time (pooled variance, Holm across four times; Welch's tests for comparison) | Figure 3, Sections 3.2–3.3 |
| `R/06_gill_morph_splitplot.R` | Gill morphometry split-plot models (raw and log10 scales) | Section 3.3 |
| `R/07_tissue_hg_oxygen_acute_qpcr.R` | Tissue Hg against 0 h (Welch t, log10, Holm); repeated-measures ANOVA; gill/digestive-gland ratios; comparison of the five tissues at 21 d (randomized-block ANOVA, paired t tests between tissues, Holm across ten pairs; Figure 2c); chamber oxygen split-plot ANOVA with Greenhouse–Geisser correction; acute 96 h LC50 (probit); RT-qPCR versus RNA-seq regression | Tissue Hg, oxygen consumption, acute toxicity and RT-qPCR results |
| `R/08_detectable_differences.R` | Smallest Hg–control differences detectable with three tanks per treatment (80% power, two-sided alpha 0.05) | Discussion (limitations), response to the academic editors |

## Licence

MIT.
