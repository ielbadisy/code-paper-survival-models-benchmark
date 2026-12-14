# armB-real/actg175-res.R -- tables and figures for the ACTG 175 illustration.
# In: results/raw_actg175_<n>splits.rds (actg175-run.R eval)
# Out: results/figures/tab_actg175.csv, fig6_actg175_km, fig7_actg175_metrics, fig8_actg175_calibration,
#      fig9_actg175_benefit_calibration, fig_actg175_panels (main text) (.pdf/.png)
# Run from armB-real/:  Rscript actg175-res.R [splits]

source("../R/res-utils.R")
a <- commandArgs(TRUE); N <- if (length(a)) a[1] else "50"
R <- readRDS(sprintf("results/raw_actg175_%ssplits.rds", N)); r <- R$raw
OUT <- "results/figures"; dir.create(OUT, showWarnings = FALSE)

# ---- table: mean (MCSE) over splits; calibration slopes as medians ---------
s <- r[!grepl("^cal[SB]_", r$metric), ]
W <- widen(s, c("ID", "learner"))
M <- c("ibs", "brier", "cindex", "uno_c", "dwrange", "benefit_spread", "treat_share", "policy_gain", "secs")
mn <- aggregate(W[M], W["learner"], mean, na.rm = TRUE)
se <- aggregate(W[M], W["learner"], function(v) sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))))
names(se)[-1] <- paste0(M, "_mcse")
tb <- merge(mn, se)
tb$cal_slope <- tapply(W$cal_slope, W$learner, median, na.rm = TRUE)[tb$learner]
tb$benefit_cal_slope <- tapply(W$benefit_cal_slope, W$learner, median, na.rm = TRUE)[tb$learner]
tb$fail <- tapply(is.na(W$ibs), W$learner, mean)[tb$learner]
tb <- tb[order(tb$ibs), ]; tb <- cbind(model = lab(tb$learner), tb)
num <- sapply(tb, is.numeric); out <- tb; out[num] <- lapply(out[num], round, 4)
write.csv(out, file.path(OUT, "tab_actg175.csv"), row.names = FALSE)

# ---- fig 7: do data metrics agree, and does prediction track benefit? -----
# benefit by observed spread, not |slope - 1|: shrunk predictions give slope ~1 without accuracy
rk <- within(tb, { r_ibs <- rank(ibs); r_c <- rank(-cindex); r_ben <- rank(-benefit_spread) })
rk$model <- lab(rk$learner); rk$family <- fam(rk$learner)
sc <- function(x, y, xl, yl, tt) ggplot(rk, aes(.data[[x]], .data[[y]], colour = family)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") + geom_point(size = 2.6) +
  ggrepel::geom_text_repel(aes(label = model), size = 2.5, show.legend = FALSE, seed = 1) +
  scale_colour_manual(values = FAM_COL, name = NULL) + coord_equal(xlim = c(1, nrow(rk)), ylim = c(1, nrow(rk))) +
  labs(x = xl, y = yl, title = tt) + th
f7 <- sc("r_ibs", "r_c", "Rank by IBS (1 = best)", "Rank by Harrell C", "A") +
  sc("r_ibs", "r_ben", "Rank by IBS (1 = best)",
     "Rank by observed benefit spread\n(top minus bottom quintile)", "B") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save(f7, "fig7_actg175_metrics", 6.5, 4)

# ---- calibration curves: bin means averaged over splits, 10-90% band -------
cal <- function(px) {
  c <- r[grepl(paste0("^", px, "_"), r$metric), ]
  c$what <- sub(paste0("^", px, "_(pred|obs)_.*"), "\\1", c$metric); c$bin <- as.integer(sub(".*_", "", c$metric))
  w <- widen(c, c("ID", "learner", "bin"), "what")
  q <- function(p) function(v) quantile(v, p, na.rm = TRUE)
  m <- aggregate(cbind(pred, obs) ~ learner + bin, w, mean)
  m$lo <- aggregate(obs ~ learner + bin, w, q(0.1))$obs; m$hi <- aggregate(obs ~ learner + bin, w, q(0.9))$obs
  m$model <- mf(m$learner); m$family <- fam(m$learner); m
}
cs <- cal("calS")
f8 <- ggplot(cs, aes(pred, obs, colour = family, fill = family)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.7) +
    geom_point(size = 1.3) +
  scale_colour_manual(values = FAM_COL, name = NULL) + scale_fill_manual(values = FAM_COL, name = NULL) +
  scale_x_continuous(breaks = c(0.4, 0.6, 0.8)) + scale_y_continuous(breaks = c(0.4, 0.6, 0.8, 1)) +
  coord_cartesian(xlim = c(0.3, 1), ylim = c(0.3, 1)) +
  labs(x = "Predicted event-free survival at 2 years (decile mean)",
       y = "Observed (Kaplan-Meier) in held-out third") + th + sq(cs$model)
save(f8, "fig8_actg175_calibration", 6.5, 7.8)

cb <- cal("calB")
f9 <- ggplot(cb, aes(pred * 100, obs * 100, colour = family, fill = family)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) + geom_hline(yintercept = 0,
    linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo * 100, ymax = hi * 100), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.7) +
  geom_point(size = 1.3) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_fill_manual(values = FAM_COL, name = NULL) +
  labs(x = "Predicted benefit of ZDV + ddI at 2 years (quintile mean, points)",
       y = "Observed benefit (KM difference, points)") + th + sq(cb$model)
save(f9, "fig9_actg175_benefit_calibration", 6.5, 7.8)

# ---- fig 6: Kaplan-Meier by arm, the average effect the learners are asked to individualise ----
suppressMessages(library(survival)); data(ACTG175, package = "BART"); A <- subset(ACTG175, arms %in% 0:1)
D <- data.frame(t = A$days / 365.25, s = A$cens, trt = as.integer(A$arms == 1))
km <- survfit(Surv(t, s) ~ trt, D); k2 <- summary(km, times = 2); dd <- diff(k2$surv); se <- sqrt(sum(k2$std.err^2))
hr <- exp(c(coef(cx <- coxph(Surv(t, s) ~ trt, D)), confint(cx)))
ARM <- c("ZDV alone", "ZDV + ddI")
kd <- rbind(data.frame(t = 0, s = 1, arm = ARM), data.frame(t = km$time, s = km$surv, arm = rep(ARM, km$strata)))
txt <- sprintf("At 2 years: +%.1f points (95%% CI %.1f to %.1f)\nHazard ratio %.2f (95%% CI %.2f to %.2f)",
               100 * dd, 100 * (dd - 1.96 * se), 100 * (dd + 1.96 * se), hr[1], hr[2], hr[3])
f6 <- ggplot(kd, aes(t, s, colour = arm)) + geom_step(linewidth = 0.6) +
  geom_vline(xintercept = 2, linetype = 2, colour = "grey60", linewidth = 0.4) +
  annotate("text", x = 0.05, y = 0.47, label = txt, hjust = 0, size = 2.8) +
  scale_colour_manual(values = setNames(c("grey45", "#1B7837"), ARM), name = NULL) +
  coord_cartesian(ylim = c(0.4, 1)) + labs(x = "Years since randomisation", y = "Event-free survival") + th
save(f6, "fig6_actg175_km", 5, 3.4)

# ---- main text: average effect, survival and benefit calibration, the six KEY learners in B and C ----
six <- function(d, k, xl, yl, tt) ggplot(d[d$learner %in% KEY, ],
                                         aes(k * pred, k * obs, colour = family, fill = family)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
  geom_ribbon(aes(ymin = k * lo, ymax = k * hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.7) +
  geom_point(size = 1.1) + facet_wrap(~ model, nrow = 1, labeller = WL) +
  scale_colour_manual(values = FAM_COL, name = NULL) + scale_fill_manual(values = FAM_COL, name = NULL) +
  labs(x = xl, y = yl, title = tt) + th + theme(aspect.ratio = 1)
pB <- six(cs, 100, "Predicted event-free survival at 2 years (%)", "Observed (%)", "B  Survival calibration") +
  coord_cartesian(xlim = c(40, 100), ylim = c(40, 100)) + scale_x_continuous(breaks = c(50, 75, 100))
pC <- six(cb, 100, "Predicted benefit at 2 years (points)", "Observed (points)", "C  Benefit calibration") +
  geom_hline(yintercept = 0, linewidth = 0.3) + coord_cartesian(xlim = c(-5, 35), ylim = c(-5, 35))
pA <- f6 + labs(title = "A  Average effect of treatment") +
  annotate("text", x = 3.35, y = c(0.56, 0.84), label = ARM, hjust = 1, size = 2.8,
           colour = c("grey45", "#1B7837")) +
  theme(legend.position = "none")
save(pA / (pB + theme(legend.position = "none")) / (pC + theme(strip.text = element_blank())) +
       plot_layout(heights = c(1.5, 1, 1)), "fig_actg175_panels", 7, 5.9)
