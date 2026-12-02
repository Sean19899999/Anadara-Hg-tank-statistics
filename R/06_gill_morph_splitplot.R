# Gill morphometry with the same tank split-plot mixed model as the biochemistry (1-21 d).
# Usage: Rscript gill_morph_splitplot.R <animal_means.csv> <outdir>
suppressMessages({library(lme4); library(emmeans); library(pbkrtest)})
args <- commandArgs(TRUE)
a <- read.csv(args[1], stringsAsFactors = FALSE)
a <- a[a$time != "0 h", ]
emm_options(lmer.df = "kenward-roger")
out <- list(); ctl <- list()
for (v in c("width", "gap")) {
  s <- a[!is.na(a[[v]]), ]
  s$y <- s[[v]]
  s$tank <- factor(paste(s$treatment, s$tank)); s$time <- factor(s$time, levels = unique(a$time))
  s$treatment <- factor(s$treatment, levels = c("Control", "Hg"))
  for (tr in c("raw", "log10")) {
    s$yy <- if (tr == "raw") s$y else log10(s$y)
    m <- lmer(yy ~ treatment * time + (1 | tank), data = s, REML = TRUE)
    jt <- as.data.frame(joint_tests(m)); jt$variable <- v; jt$scale <- tr; jt$n <- nrow(s)
    out[[paste(v, tr)]] <- jt
    ct <- as.data.frame(summary(contrast(emmeans(m, ~ treatment | time), "revpairwise"), infer = TRUE))
    ct$p_holm <- p.adjust(ct$p.value, "holm"); ct$variable <- v; ct$scale <- tr
    ctl[[paste(v, tr)]] <- ct
  }
}
r <- do.call(rbind, out); c2 <- do.call(rbind, ctl)
write.csv(r, file.path(args[2], "gill_morph_splitplot_F.csv"), row.names = FALSE)
write.csv(c2, file.path(args[2], "gill_morph_splitplot_contrasts.csv"), row.names = FALSE)
options(width = 200)
print(r, digits = 3)
print(c2[, c("variable", "scale", "time", "estimate", "df", "p.value", "p_holm")], digits = 3)
print(table(a$treatment, a$time))
