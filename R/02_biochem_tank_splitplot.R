suppressMessages({library(lme4); library(emmeans); library(pbkrtest)})
args <- commandArgs(TRUE)
d <- read.csv(args[1], stringsAsFactors = FALSE)
d <- d[!is.na(d$value) & d$time_h > 0, ]
tm <- aggregate(value ~ tissue + endpoint + treatment + time_h + tank, data = d, FUN = mean)
tm$tank <- factor(tm$tank); tm$time <- factor(tm$time_h); tm$treatment <- factor(tm$treatment, levels = c("Control", "Hg"))
emm_options(lmer.df = "kenward-roger")
out <- list(); pw <- list()
for (ti in unique(tm$tissue)) for (ep in unique(tm$endpoint)) {
  s <- tm[tm$tissue == ti & tm$endpoint == ep, ]
  m <- lmer(value ~ treatment * time + (1 | tank), data = s, REML = TRUE)
  jt <- as.data.frame(joint_tests(m))
  jt$tissue <- ti; jt$endpoint <- ep; jt$n_tank_time <- nrow(s); jt$var_tank <- as.data.frame(VarCorr(m))$vcov[1]
  out[[paste(ti, ep)]] <- jt
  ct <- as.data.frame(summary(contrast(emmeans(m, ~ treatment | time), "revpairwise"), infer = TRUE, adjust = "none"))
  ct$p_holm <- p.adjust(ct$p.value, "holm"); ct$tissue <- ti; ct$endpoint <- ep
  em <- as.data.frame(emmeans(m, ~ treatment | time))
  ctrl <- em$emmean[em$treatment == "Control"]; ct$pct_of_control <- 100 * (ctrl + ct$estimate) / ctrl
  pw[[paste(ti, ep)]] <- ct
}
res <- do.call(rbind, out); pr <- do.call(rbind, pw)
write.csv(res, file.path(args[2], "biochem_tank_splitplot_F.csv"), row.names = FALSE)
write.csv(pr, file.path(args[2], "biochem_tank_splitplot_contrasts.csv"), row.names = FALSE)
write.csv(tm, file.path(args[2], "biochem_tank_means_used.csv"), row.names = FALSE)
options(width = 200)
print(res[, c("tissue", "endpoint", "model term", "df1", "df2", "F.ratio", "p.value", "var_tank")], digits = 3)
print(pr[, c("tissue", "endpoint", "time", "estimate", "df", "p.value", "p_holm", "pct_of_control")], digits = 3)
