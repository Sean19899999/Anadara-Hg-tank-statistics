# Supplementary File S1 (part): smallest Hg-control differences detectable with three tanks per treatment
# Usage: Rscript detectable_differences.R Supplementary_Data.xlsx <outdir>
# For each endpoint, the residual SD is the pooled within-treatment SD of the tank values at 1-21 d
# (all time-by-treatment cells pooled). The detectable difference is the true difference that a two-sample
# pooled-variance t test with n = 3 tanks per group (two-sided alpha = 0.05) would detect with 80% power
# (power.t.test, stats package); it is also expressed relative to the mean of the concurrent control tanks.
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly = TRUE)
xlsx <- args[1]; outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pooled_sd <- function(v, cell) {
  s <- tapply(v, cell, function(x) if (length(x) > 1) c(ss = sum((x - mean(x))^2), df = length(x) - 1) else c(ss = 0, df = 0))
  s <- do.call(rbind, s)
  sqrt(sum(s[, "ss"]) / sum(s[, "df"]))
}
mdd <- function(sd, n = 3, power = 0.8, alpha = 0.05) power.t.test(n = n, sd = sd, sig.level = alpha, power = power)$delta
# unequal group sizes (two Hg tanks versus three control tanks at 21 d): two-sided pooled-variance t test
mdd_unequal <- function(sd, n1 = 2, n2 = 3, power = 0.8, alpha = 0.05) {
  df <- n1 + n2 - 2; tc <- qt(1 - alpha / 2, df); se <- sd * sqrt(1 / n1 + 1 / n2)
  pw <- function(d) pt(tc, df, ncp = d / se, lower.tail = FALSE) + pt(-tc, df, ncp = d / se)
  uniroot(function(d) pw(d) - power, c(1e-8 * sd, 100 * sd))$root
}
row <- function(label, v, trt, time) {
  keep <- !is.na(v) & !is.na(time) & time > 0
  v <- v[keep]; trt <- trt[keep]; time <- time[keep]
  s <- pooled_sd(v, paste(trt, time))
  cm <- mean(v[trt == "Control"])
  d80 <- mdd(s)
  data.frame(Endpoint = label, Pooled_SD = s, Control_mean = cm, Detectable_diff_80 = d80,
             Detectable_pct_of_control_80 = 100 * d80 / cm,
             Detectable_pct_of_control_50 = 100 * mdd(s, power = 0.5) / cm,
             Control_only_SD = (sc <- pooled_sd(v[trt == "Control"], time[trt == "Control"])),
             Detectable_pct_control_only_SD_80 = 100 * mdd(sc) / cm,
             # Holm across four times: the smallest P value is tested at 0.05/4
             Detectable_pct_alpha0125_80 = 100 * mdd(s, alpha = 0.0125) / cm,
             Detectable_pct_2v3_tanks_80 = 100 * mdd_unequal(s) / cm)
}

out <- list()
tmn <- read_excel(xlsx, sheet = "S2_Tank_Means")
for (tis in c("Gill", "Digestive gland")) for (ep in c("SOD", "CAT", "GSH", "MDA")) {
  d <- subset(tmn, Tissue == tis & Endpoint == ep)
  out[[length(out) + 1]] <- row(paste(tis, ep), d$`Tank mean`, d$Treatment, d$`Time (d)`)
}
mo <- read_excel(xlsx, sheet = "S14_Gill_Morphometry", skip = 3)
mo <- subset(mo, Treatment %in% c("Control", "Hg"))
mo$time <- as.numeric(sub(" h", "", mo$Time))
out[[length(out) + 1]] <- row("Gill filament width", as.numeric(mo$`Filament width (µm)`), mo$Treatment, mo$time)
out[[length(out) + 1]] <- row("Gill interfilament distance", as.numeric(mo$`Interfilament distance (µm)`), mo$Treatment, mo$time)
s1 <- read_excel(xlsx, sheet = "S1_Tissue_Hg_Oxygen")
ox <- subset(s1, Endpoint == "Chamber DO decline" & `Record type` == "Chamber observation")
out[[length(out) + 1]] <- row("Chamber oxygen decline", ox$Value, ox$Treatment, ox$`Time (h)`)
res <- do.call(rbind, out)
write.csv(res, file.path(outdir, "detectable_differences.csv"), row.names = FALSE)
print(res, digits = 4, row.names = FALSE)
