# Per-time Hg vs control comparisons on tank values (two-sample t tests, pooled variance, Holm across
# the four times; Welch's tests for comparison) for the biochemical endpoints, the digestive-gland/gill
# tissue ratio and gill morphometry.
# Usage: Rscript pertime_ttests.R <biochem_animal_values.csv> <gill animal_means.csv> <outdir>
args <- commandArgs(TRUE)
a <- read.csv(args[1], stringsAsFactors = FALSE)
a <- a[!is.na(a$value) & a$time_h > 0, ]
out <- args[3]

tank_means <- function(x) aggregate(value ~ tissue + endpoint + treatment + time_h + tank, data = x, FUN = mean)
ttests <- function(tm) {
  r <- NULL
  for (ti in unique(tm$tissue)) for (ep in unique(tm$endpoint)) {
    s <- NULL
    for (t in c(24, 96, 168, 504)) {
      h <- tm$value[tm$tissue == ti & tm$endpoint == ep & tm$time_h == t & tm$treatment == "Hg"]
      c <- tm$value[tm$tissue == ti & tm$endpoint == ep & tm$time_h == t & tm$treatment == "Control"]
      tt <- t.test(h, c, var.equal = TRUE); tw <- t.test(h, c)
      s <- rbind(s, data.frame(analysis = "main", tissue = ti, endpoint = ep, time_h = t, n_Hg = length(h), n_Control = length(c),
        mean_Hg = mean(h), sd_Hg = sd(h), mean_Control = mean(c), sd_Control = sd(c), pct_of_control = 100 * mean(h) / mean(c),
        t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
        df_welch = unname(tw$parameter), p_welch = tw$p.value,
        hg_outside_control_range = min(h) > max(c) | max(h) < min(c)))
    }
    s$p_holm <- p.adjust(s$p, "holm"); s$p_holm_welch <- p.adjust(s$p_welch, "holm"); r <- rbind(r, s)
  }
  r
}
ratio_tests <- function(tm) {
  g <- tm[tm$tissue == "Gill", ]; dg <- tm[tm$tissue == "Digestive gland", ]
  m <- merge(g, dg, by = c("endpoint", "treatment", "time_h", "tank"), suffixes = c("_g", "_dg"))
  m$lr <- log(m$value_dg / m$value_g)
  r <- NULL
  for (ep in unique(m$endpoint)) {
    s <- NULL
    for (t in c(24, 96, 168, 504)) {
      h <- m$lr[m$endpoint == ep & m$time_h == t & m$treatment == "Hg"]
      c <- m$lr[m$endpoint == ep & m$time_h == t & m$treatment == "Control"]
      tt <- t.test(h, c, var.equal = TRUE)
      s <- rbind(s, data.frame(analysis = "main", endpoint = ep, time_h = t, n_Hg = length(h), n_Control = length(c),
        ratio_of_ratios = exp(mean(h) - mean(c)), t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value))
    }
    s$p_holm <- p.adjust(s$p, "holm"); r <- rbind(r, s)
  }
  r
}

tm <- tank_means(a)
write.csv(ttests(tm), file.path(out, "biochem_pertime_ttests.csv"), row.names = FALSE)
write.csv(ratio_tests(tm), file.path(out, "biochem_tissue_ratio_pertime_ttests.csv"), row.names = FALSE)

# gill morphometry: one clam per tank, so the clam value is the tank value
gm <- read.csv(args[2], stringsAsFactors = FALSE)
gm <- gm[gm$time != "0 h", ]
mr <- NULL
for (v in c("width", "gap")) {
  s <- NULL
  for (t in unique(gm$time)) {
    h <- gm[[v]][gm$time == t & gm$treatment == "Hg"]; h <- h[!is.na(h)]
    c <- gm[[v]][gm$time == t & gm$treatment == "Control"]; c <- c[!is.na(c)]
    tt2 <- t.test(h, c, var.equal = TRUE)
    s <- rbind(s, data.frame(variable = v, time = t, n_Hg = length(h), n_Control = length(c), mean_Hg = mean(h), mean_Control = mean(c),
      t = unname(tt2$statistic), df = unname(tt2$parameter), p = tt2$p.value))
  }
  s$p_holm <- p.adjust(s$p, "holm"); mr <- rbind(mr, s)
}
write.csv(mr, file.path(out, "gill_morph_pertime_ttests.csv"), row.names = FALSE)
cat("written\n")
