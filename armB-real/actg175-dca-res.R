# armB-real/actg175-dca-res.R -- decision curves on ACTG 175 over 50 splits.
# In: results/raw_actg175_dca.rds (actg175-dca.R)
# Out: results/figures/fig10_actg175_dca (treatment), figS_actg175_nb (prognostic) .pdf/.png, dca_actg175.csv
# Run from armB-real/:  Rscript actg175-dca-res.R
source("../R/res-utils.R"); suppressMessages(library(survival))
# average benefit at 2 years (KM, treated minus control): where treat-all and treat-none have equal value
data(ACTG175, package = "BART"); a <- subset(ACTG175, arms %in% 0:1)
ATE <- 100 * diff(summary(survfit(Surv(days / 365.25, cens) ~ arms, a), times = 2)$surv)
R <- readRDS("results/raw_actg175_dca.rds"); r <- R$raw; OUT <- "results/figures"
q <- function(p) function(v) quantile(v, p)
summ <- function(px) {
  d <- r[grepl(px, r$metric), ]; d$x <- as.integer(sub(".*_", "", d$metric))
  m <- aggregate(value ~ learner + metric + x, d, mean)
  m$lo <- aggregate(value ~ learner + metric + x, d, q(0.1))$value
  m$hi <- aggregate(value ~ learner + metric + x, d, q(0.9))$value
  m$pos <- aggregate(value ~ learner + metric + x, d, function(v) mean(v > 0))$value; m
}

# ---- treatment decision curve: gain against delta, one panel per learner -------------------
g <- summ("^gain_"); write.csv(g, file.path(OUT, "dca_actg175.csv"), row.names = FALSE)
g$model <- mf(g$learner); g$family <- fam(g$learner)
f10 <- ggplot(g, aes(x, 100 * value, colour = family, fill = family)) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_vline(xintercept = ATE, linetype = 2, colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = FAM_COL, name = NULL) + scale_fill_manual(values = FAM_COL, name = NULL) +
  scale_x_continuous(breaks = c(0, 10, 20)) +
  labs(x = "Cost of treatment (survival points at 2 years)", y = "Gain (points)") + th + sq(g$model)
save(f10, "fig10_actg175_dca", 6.5, 7.8)

# ---- prognostic decision curve: IPCW net benefit of flagging risk at 2 years ---------------
nb <- summ("^nb_"); na <- aggregate(value ~ x, summ("^nball_"), mean)
nb$family <- fam(nb$learner); nb$model <- mf(nb$learner)
fS <- ggplot(nb, aes(x, value)) + geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(data = na, linetype = 2, linewidth = 0.4, colour = "grey40") +  # no `model`: drawn in every panel
  geom_line(aes(colour = family), linewidth = 0.7) + scale_colour_manual(values = FAM_COL, name = NULL) +
  coord_cartesian(ylim = c(-0.05, 0.2)) +
  labs(x = "Risk threshold at 2 years, % (dashed: treat all)", y = "Net benefit") + th + sq(nb$model)
save(fS, "figS_actg175_nb", 6.5, 7.8)
