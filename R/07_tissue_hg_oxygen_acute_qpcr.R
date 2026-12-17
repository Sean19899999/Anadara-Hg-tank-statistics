# Supplementary File S1 (part): tissue Hg, chamber oxygen decline, acute LC50 and RT-qPCR/RNA-seq agreement
# Usage: Rscript tissue_hg_oxygen_acute_qpcr.R Supplementary_Data.xlsx <outdir>
# Input sheets: S1_Tissue_Hg_Oxygen, S11_Acute_Mortality, S10_qPCR_RNAseq_Comparison (Supplementary Data).
# Experimental unit: tank (three per treatment). R >= 4.0 with readxl; no other packages are required.
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly = TRUE)
xlsx <- args[1]; outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
times <- c(24, 96, 168, 504)

# ---------------- Tissue Hg: one value per tank, tissue and time ----------------
s1 <- read_excel(xlsx, sheet = "S1_Tissue_Hg_Oxygen")
s1$Tank <- as.character(s1$Tank)
hg <- subset(s1, Endpoint == "Tissue Hg" & `Record type` == "Analytical reading" &
               Tissue %in% c("Gill", "Digestive gland"))
# 0 h: two determinations per control tank are averaged; later times: one pooled value per tank
tm <- aggregate(Value ~ Tissue + Treatment + `Time (h)` + Tank, data = hg, FUN = mean)
names(tm)[names(tm) == "Time (h)"] <- "Time"
tm$log10 <- log10(tm$Value)

res_base <- list(); res_rm <- list(); res_step <- list()
for (tis in c("Gill", "Digestive gland")) {
  d <- subset(tm, Tissue == tis)
  b <- d$log10[d$Time == 0]
  r <- do.call(rbind, lapply(times, function(t) {
    x <- d$log10[d$Time == t]
    w <- t.test(x, b, var.equal = FALSE); pv <- t.test(x, b, var.equal = TRUE)
    data.frame(Tissue = tis, Time_d = t / 24, Fold_vs_0h = 10^(mean(x) - mean(b)),
               Welch_t = unname(w$statistic), df = unname(w$parameter), P = w$p.value,
               P_pooled = pv$p.value)
  }))
  r$P_Holm <- p.adjust(r$P, "holm"); r$P_pooled_Holm <- p.adjust(r$P_pooled, "holm"); res_base[[tis]] <- r
  # repeated-measures ANOVA, Hg tanks at 1-21 d, tanks as subjects
  e <- subset(d, Time %in% times)
  e$Tank <- factor(e$Tank); e$Timef <- factor(e$Time)
  a <- summary(aov(log10 ~ Timef + Error(Tank / Timef), data = e))
  tt <- a[["Error: Tank:Timef"]][[1]]
  res_rm[[tis]] <- data.frame(Tissue = tis, F = tt["Timef", "F value"], df1 = tt["Timef", "Df"],
                              df2 = tt["Residuals", "Df"], P = tt["Timef", "Pr(>F)"])
  # successive times: paired t tests on log10 values of the same tanks, Holm across three steps
  w <- reshape(e[, c("Tank", "Time", "log10")], idvar = "Tank", timevar = "Time", direction = "wide")
  st <- do.call(rbind, lapply(list(c(24, 96), c(96, 168), c(168, 504)), function(p) {
    x2 <- w[[paste0("log10.", p[2])]]; x1 <- w[[paste0("log10.", p[1])]]
    k <- t.test(x2, x1, paired = TRUE)
    data.frame(Tissue = tis, Comparison = sprintf("%g d vs %g d", p[2] / 24, p[1] / 24),
               Fold = 10^mean(x2 - x1), t = unname(k$statistic), df = unname(k$parameter), P = k$p.value)
  }))
  st$P_Holm <- p.adjust(st$P, "holm"); res_step[[tis]] <- st
}
res_base <- do.call(rbind, res_base); res_rm <- do.call(rbind, res_rm); res_step <- do.call(rbind, res_step)

# gill versus digestive gland in the same tanks: paired log ratios, Holm across the five times
g <- subset(tm, Tissue == "Gill"); dg <- subset(tm, Tissue == "Digestive gland")
m <- merge(g, dg, by = c("Treatment", "Time", "Tank"), suffixes = c(".g", ".dg"))
res_ratio <- do.call(rbind, lapply(c(0, times), function(t) {
  x <- with(subset(m, Time == t), log10.g - log10.dg)
  k <- t.test(x)
  data.frame(Time_d = t / 24, Tanks = length(x), Ratio = 10^mean(x), CI_low = 10^k$conf.int[1],
             CI_high = 10^k$conf.int[2], t = unname(k$statistic), P = k$p.value)
}))
res_ratio$P_Holm <- p.adjust(res_ratio$P, "holm")

# five tissues at 21 d in the three Hg tanks: randomized-block ANOVA on log10 values (tank as block),
# then paired t tests between tissues within tanks, Holm across the ten pairs
tis5 <- c("Gill", "Digestive gland", "Mantle", "Muscle", "Blood")
h5 <- subset(s1, Endpoint == "Tissue Hg" & `Record type` == "Analytical reading" &
               `Time (h)` == 504 & Tissue %in% tis5)
h5 <- aggregate(Value ~ Tissue + Tank, data = h5, FUN = mean)
h5$log10 <- log10(h5$Value); h5$Tank <- factor(h5$Tank); h5$Tissue <- factor(h5$Tissue, levels = tis5)
a5 <- anova(lm(log10 ~ Tank + Tissue, data = h5))
res_t5 <- data.frame(Tanks = nlevels(h5$Tank), F = a5["Tissue", "F value"], df1 = a5["Tissue", "Df"],
                     df2 = a5["Residuals", "Df"], P = a5["Tissue", "Pr(>F)"])
w5 <- reshape(h5[, c("Tank", "Tissue", "log10")], idvar = "Tank", timevar = "Tissue", direction = "wide")
res_t5p <- do.call(rbind, combn(tis5, 2, simplify = FALSE, FUN = function(p) {
  x <- w5[[paste0("log10.", p[1])]] - w5[[paste0("log10.", p[2])]]
  k <- t.test(x)
  data.frame(Tissue_1 = p[1], Tissue_2 = p[2], Ratio = 10^mean(x), CI_low = 10^k$conf.int[1],
             CI_high = 10^k$conf.int[2], t = unname(k$statistic), df = unname(k$parameter), P = k$p.value)
}))
res_t5p$P_Holm <- p.adjust(res_t5p$P, "holm")

# ---------------- Chamber oxygen decline: one blank-corrected chamber per tank ----------------
ox <- subset(s1, Endpoint == "Chamber DO decline" & `Record type` == "Chamber observation" & `Time (h)` %in% times)
ox <- data.frame(Treatment = factor(ox$Treatment), Time = factor(ox$`Time (h)`), Tank = factor(ox$Tank),
                 Value = ox$Value)
a <- summary(aov(Value ~ Treatment * Time + Error(Tank / Time), data = ox))
bt <- a[["Error: Tank"]][[1]]; wt <- a[["Error: Tank:Time"]][[1]]
rn <- trimws(rownames(wt))
# Greenhouse-Geisser epsilon from the pooled within-treatment covariance of the four times
wide <- reshape(ox[, c("Tank", "Treatment", "Time", "Value")], idvar = c("Tank", "Treatment"),
                timevar = "Time", direction = "wide")
Y <- as.matrix(wide[, grep("^Value", names(wide))])
R <- Y - apply(Y, 2, function(col) ave(col, wide$Treatment))
S <- crossprod(R) / (nrow(Y) - nlevels(ox$Treatment))
k <- ncol(Y); C <- diag(k) - matrix(1 / k, k, k); Sc <- C %*% S %*% C
eps <- min(1, max(1 / (k - 1), sum(diag(Sc))^2 / ((k - 1) * sum(diag(Sc %*% Sc)))))
res_ox <- data.frame(
  Effect = c("Treatment", "Time", "Treatment x Time"),
  df1 = c(bt["Treatment", "Df"], wt[match("Time", rn), "Df"], wt[match("Treatment:Time", rn), "Df"]),
  df2 = c(bt["Residuals", "Df"], rep(wt[match("Residuals", rn), "Df"], 2)),
  F = c(bt["Treatment", "F value"], wt[match("Time", rn), "F value"], wt[match("Treatment:Time", rn), "F value"]),
  P = c(bt["Treatment", "Pr(>F)"], wt[match("Time", rn), "Pr(>F)"], wt[match("Treatment:Time", rn), "Pr(>F)"]))
res_ox$P_GG <- c(NA, pf(res_ox$F[2:3], res_ox$df1[2:3] * eps, res_ox$df2[2:3] * eps, lower.tail = FALSE))
res_ox$GG_epsilon <- c(NA, eps, eps)
res_oxt <- do.call(rbind, lapply(times, function(t) {
  cc <- ox$Value[ox$Time == t & ox$Treatment == "Control"]; hh <- ox$Value[ox$Time == t & ox$Treatment == "Hg"]
  k <- t.test(hh, cc, var.equal = TRUE); kw <- t.test(hh, cc, var.equal = FALSE)
  data.frame(Time_d = t / 24, Control_mean = mean(cc), Hg_mean = mean(hh), Diff = mean(hh) - mean(cc),
             CI_low = k$conf.int[1], CI_high = k$conf.int[2], t = unname(k$statistic),
             df = unname(k$parameter), P = k$p.value, P_Welch = kw$p.value)
}))
# main: pooled-variance t tests (as for the biochemical endpoints); Welch's tests for comparison
res_oxt$P_Holm <- p.adjust(res_oxt$P, "holm"); res_oxt$P_Welch_Holm <- p.adjust(res_oxt$P_Welch, "holm")

# ---------------- Acute 96 h LC50: binomial probit on tank death counts ----------------
ac <- read_excel(xlsx, sheet = "S11_Acute_Mortality")
names(ac) <- c("Conc", "Tank", "N", "Dead", "Pct", "Src", "Cell")
acp <- subset(ac, Conc > 0)                       # zero-dose tanks (no deaths) are excluded from the log fit
acp$x <- log10(acp$Conc)
fit <- glm(cbind(Dead, N - Dead) ~ x, family = binomial(link = "probit"), data = acp)
theta <- -coef(fit)[1] / coef(fit)[2]
phi <- max(1, sum(residuals(fit, type = "pearson")^2) / fit$df.residual)
dev_at <- function(t0) {                           # deviance with the LC50 fixed at 10^t0 (slope free)
  deviance(glm(cbind(Dead, N - Dead) ~ 0 + I(x - t0), family = binomial(link = "probit"), data = acp))
}
bound <- function(t0) (dev_at(t0) - deviance(fit)) / phi - qchisq(0.95, 1)
lo <- uniroot(bound, c(theta - 3, theta))$root; hi <- uniroot(bound, c(theta, theta + 3))$root
res_lc50 <- data.frame(LC50_mg_L = 10^unname(theta), CI_low = 10^lo, CI_high = 10^hi, Dispersion = phi,
                       Intercept = unname(coef(fit)[1]), Slope_log10 = unname(coef(fit)[2]))

# ---------------- RT-qPCR versus RNA-seq: least-squares regression, 20 target-time pairs ----------------
qq <- read_excel(xlsx, sheet = "S10_qPCR_RNAseq_Comparison")
lf <- lm(`RT-qPCR mean log2FC` ~ `RNA-seq log2FC (Hg/C)`, data = qq)
res_qpcr <- data.frame(Pairs = nrow(qq), Slope = unname(coef(lf)[2]), Intercept = unname(coef(lf)[1]),
                       R2 = summary(lf)$r.squared,
                       Same_direction = sum(sign(qq$`RT-qPCR mean log2FC`) == sign(qq$`RNA-seq log2FC (Hg/C)`)))

out <- list(tissue_hg_vs_0h = res_base, tissue_hg_rm_anova = res_rm, tissue_hg_successive = res_step,
            gill_vs_dg_ratio = res_ratio, tissue_hg_21d_five_tissues = res_t5,
            tissue_hg_21d_tissue_pairs = res_t5p, oxygen_split_plot = res_ox, oxygen_by_time = res_oxt,
            acute_lc50 = res_lc50, qpcr_vs_rnaseq = res_qpcr)
for (nm in names(out)) {
  write.csv(out[[nm]], file.path(outdir, paste0(nm, ".csv")), row.names = FALSE)
  cat("\n==", nm, "\n"); print(out[[nm]], digits = 6, row.names = FALSE)
}
