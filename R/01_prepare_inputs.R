# Converts the clam-level sheets of Supplementary Data into the CSV inputs used by scripts 02-06.
# Usage: Rscript 01_prepare_inputs.R Supplementary_Data.xlsx <workdir>
#   S2_Biochemistry      -> biochem_animal_values.csv (tissue, endpoint, time_h, treatment, tank, sample_id, value)
#   S14_Gill_Morphometry -> gill_animal_means.csv     (time, treatment, tank, clam, width, gap)
# Tanks are numbered 1-3 (control) and 7-9 (Hg), so tank labels are unique across treatments.
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly = TRUE)
xlsx <- args[1]; wd <- args[2]
dir.create(wd, showWarnings = FALSE, recursive = TRUE)

b <- read_excel(xlsx, sheet = "S2_Biochemistry")
bio <- data.frame(tissue = b$Tissue, endpoint = b$Endpoint, time_h = 24 * as.numeric(b$`Time (d)`),
                  treatment = b$Treatment, tank = as.integer(b$Tank), sample_id = b$`Sample label`,
                  value = as.numeric(b$Value), stringsAsFactors = FALSE)
bio <- bio[!is.na(bio$tissue), ]
write.csv(bio, file.path(wd, "biochem_animal_values.csv"), row.names = FALSE)

g <- suppressMessages(read_excel(xlsx, sheet = "S14_Gill_Morphometry", skip = 3))
g <- g[!is.na(g$Treatment) & g$Treatment %in% c("Baseline", "Control", "Hg"), ]
gill <- data.frame(time = g$Time, treatment = g$Treatment, tank = as.integer(g$Tank), clam = as.integer(g$Clam),
                   width = as.numeric(g$`Filament width (µm)`), gap = as.numeric(g$`Interfilament distance (µm)`),
                   stringsAsFactors = FALSE)
write.csv(gill, file.path(wd, "gill_animal_means.csv"), row.names = FALSE)

cat("Biochemistry: ", nrow(bio), " clam values (", sum(!is.na(bio$value)), " non-missing)\n", sep = "")
print(table(bio$treatment, bio$time_h / 24, dnn = c("treatment", "day")))
cat("Gill morphometry: ", nrow(gill), " clams\n", sep = "")
print(table(gill$treatment, gill$time))
