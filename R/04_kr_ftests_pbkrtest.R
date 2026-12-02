# Kenward–Roger F tests computed directly with pbkrtest::KRmodcomp (unrounded denominator df) for the
# split-plot tank-value models: biochemical endpoints, DG/gill log ratio and gill morphometry (raw, log10).
# Effects are tested with sum-to-zero contrasts (Type III), the same hypotheses as emmeans::joint_tests.
# Usage: Rscript kr_ftests_pbkrtest.R <biochem_tank_means_used.csv> <gill animal_means.csv> <outdir>
suppressMessages({library(lme4); library(pbkrtest)})
args <- commandArgs(TRUE)
options(contrasts = c("contr.sum", "contr.poly"))
kr <- function(s, label) {
  s$tank <- factor(s$tank); s$time <- factor(s$time); s$treatment <- factor(s$treatment, levels = c("Control", "Hg"))
  m <- lmer(y ~ treatment * time + (1 | tank), data = s, REML = TRUE)
  cn <- colnames(getME(m, "X"))
  Ls <- list(treatment = matrix(as.numeric(cn == "treatment1"), nrow = 1),
             time = t(sapply(grep("^time[0-9]$", cn), function(i) as.numeric(seq_along(cn) == i))),
             `treatment:time` = t(sapply(grep(":", cn), function(i) as.numeric(seq_along(cn) == i))))
  do.call(rbind, lapply(names(Ls), function(k) { r <- KRmodcomp(m, Ls[[k]])$test
    data.frame(analysis = label, term = k, df1 = r["Ftest", "ndf"], df2 = r["Ftest", "ddf"], F = r["Ftest", "stat"], p = r["Ftest", "p.value"],
               var_tank = as.data.frame(VarCorr(m))$vcov[1]) }))
}
tm <- read.csv(args[1], stringsAsFactors = FALSE); tm$time <- tm$time_h; tm$y <- tm$value
res <- list()
for (ti in unique(tm$tissue)) for (ep in unique(tm$endpoint))
  res[[length(res) + 1]] <- kr(tm[tm$tissue == ti & tm$endpoint == ep, ], paste(ti, ep))
g <- tm[tm$tissue == "Gill", ]; dg <- tm[tm$tissue == "Digestive gland", ]
m <- merge(g, dg, by = c("endpoint", "treatment", "time_h", "tank"), suffixes = c("_g", "_dg"))
m$y <- log(m$value_dg / m$value_g); m$time <- m$time_h
for (ep in unique(m$endpoint)) res[[length(res) + 1]] <- kr(m[m$endpoint == ep, ], paste("DG/gill log ratio", ep))
a <- read.csv(args[2], stringsAsFactors = FALSE); a <- a[a$time != "0 h", ]
a$tank <- paste(a$treatment, a$tank)
for (v in c("width", "gap")) for (tr in c("raw", "log10")) {
  s <- a[!is.na(a[[v]]), ]; s$y <- if (tr == "raw") s[[v]] else log10(s[[v]])
  res[[length(res) + 1]] <- kr(s, paste("Gill morphometry", v, tr))
}
out <- do.call(rbind, res)
write.csv(out, file.path(args[3], "KR_Ftests_pbkrtest.csv"), row.names = FALSE)
options(width = 200); print(out, digits = 4)
