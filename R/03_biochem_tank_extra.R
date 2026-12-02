# Tank-level tissue comparison (log DG/gill tank-mean ratio) and tank-level descriptive summaries.
# Usage: Rscript biochem_tank_extra.R <biochem_animal_values.csv> <outdir>
suppressMessages({library(lme4); library(emmeans); library(pbkrtest)})
args <- commandArgs(TRUE)
d <- read.csv(args[1], stringsAsFactors = FALSE)
d <- d[!is.na(d$value), ]
tm <- aggregate(value ~ tissue + endpoint + treatment + time_h + tank, data = d, FUN = mean)
na <- aggregate(value ~ tissue + endpoint + treatment + time_h + tank, data = d, FUN = length)
tm$n_animals <- na$value
write.csv(tm, file.path(args[2], "biochem_tank_means_all.csv"), row.names = FALSE)

# descriptive: mean and SD of tank means
sm <- aggregate(value ~ tissue + endpoint + treatment + time_h, data = tm,
                FUN = function(v) c(mean = mean(v), sd = sd(v), n_tanks = length(v)))
sm <- do.call(data.frame, sm)
names(sm) <- c("tissue", "endpoint", "treatment", "time_h", "mean", "sd", "n_tanks")
anim <- aggregate(value ~ tissue + endpoint + treatment + time_h, data = d, FUN = length)
sm$n_animals <- anim$value[match(paste(sm$tissue, sm$endpoint, sm$treatment, sm$time_h),
                                 paste(anim$tissue, anim$endpoint, anim$treatment, anim$time_h))]
write.csv(sm, file.path(args[2], "biochem_tank_summary.csv"), row.names = FALSE)

# tissue ratio: log(DG tank mean / gill tank mean), 1-21 d
emm_options(lmer.df = "kenward-roger")
w <- tm[tm$time_h > 0, ]
g <- w[w$tissue == "Gill", ]; dg <- w[w$tissue == "Digestive gland", ]
key <- function(x) paste(x$endpoint, x$treatment, x$time_h, x$tank)
m <- merge(transform(g, k = key(g))[, c("k", "endpoint", "treatment", "time_h", "tank", "value")],
           transform(dg, k = key(dg))[, c("k", "value")], by = "k", suffixes = c("_gill", "_dg"))
m$lr <- log(m$value_dg / m$value_gill)
m$tank <- factor(m$tank); m$time <- factor(m$time_h); m$treatment <- factor(m$treatment, levels = c("Control", "Hg"))
res <- list(); jt_all <- list()
for (ep in unique(m$endpoint)) {
  s <- m[m$endpoint == ep, ]
  fit <- lmer(lr ~ treatment * time + (1 | tank), data = s, REML = TRUE)
  jt <- as.data.frame(joint_tests(fit)); jt$endpoint <- ep; jt_all[[ep]] <- jt
  ct <- as.data.frame(summary(contrast(emmeans(fit, ~ treatment | time), "revpairwise"), infer = TRUE))
  ct$p_holm <- p.adjust(ct$p.value, "holm"); ct$ratio_of_ratios <- exp(ct$estimate); ct$endpoint <- ep
  res[[ep]] <- ct
}
r <- do.call(rbind, res); j <- do.call(rbind, jt_all)
write.csv(r, file.path(args[2], "biochem_tissue_ratio_tank_KR.csv"), row.names = FALSE)
write.csv(j, file.path(args[2], "biochem_tissue_ratio_tank_KR_F.csv"), row.names = FALSE)
options(width = 200)
print(j[j$`model term` == "treatment:time", ], digits = 3)
print(r[, c("endpoint", "time", "ratio_of_ratios", "df", "p.value", "p_holm")], digits = 3)
print(sm[sm$time_h > 0, ], digits = 3)
