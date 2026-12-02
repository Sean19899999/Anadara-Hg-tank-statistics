#!/usr/bin/env sh
# Runs every analysis from Supplementary_Data.xlsx. Usage: sh run_all.sh [path/to/Supplementary_Data.xlsx]
set -e
XLSX="${1:-data/Supplementary_Data.xlsx}"
OUT=output
mkdir -p "$OUT/work"
Rscript R/01_prepare_inputs.R "$XLSX" "$OUT/work"
Rscript R/02_biochem_tank_splitplot.R "$OUT/work/biochem_animal_values.csv" "$OUT"
Rscript R/03_biochem_tank_extra.R "$OUT/work/biochem_animal_values.csv" "$OUT"
Rscript R/04_kr_ftests_pbkrtest.R "$OUT/biochem_tank_means_used.csv" "$OUT/work/gill_animal_means.csv" "$OUT"
Rscript R/05_pertime_ttests.R "$OUT/work/biochem_animal_values.csv" "$OUT/work/gill_animal_means.csv" "$OUT"
Rscript R/06_gill_morph_splitplot.R "$OUT/work/gill_animal_means.csv" "$OUT"
Rscript R/07_tissue_hg_oxygen_acute_qpcr.R "$XLSX" "$OUT"
Rscript R/08_detectable_differences.R "$XLSX" "$OUT"
Rscript -e 'pk <- c("lme4","pbkrtest","emmeans","readxl"); cat(R.version.string, "\n"); for (p in pk) cat(p, as.character(packageVersion(p)), "\n")' > "$OUT/R_versions.txt"
cat "$OUT/R_versions.txt"
