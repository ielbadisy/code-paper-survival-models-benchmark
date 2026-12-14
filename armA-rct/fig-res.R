# armA-rct/fig-res.R -- paper figures and tables for the Arm A v2 run (90 eval reps).
# Main text uses the core design (n = 200, 30% censoring, 24 base scenarios); S1 Fig 14 adds n, S1 Fig 15 the
# stressors against their matched base scenarios. Full-design tables (*_full.csv) go to S1.
# In: results/sim_raw_<tag>.rds, results/analysis_<tag>/*.csv (from explore-res.R)
# Out: results/figures_<tag>/fig{1..5}.{pdf,png}, tab1_core.csv, tab1_full.csv, tab2_core.csv, tab2_full.csv,
#      tab_cens.csv (30% vs 60% censoring)
# Run from armA-rct/:  Rscript fig-res.R [tag]

source("../R/res-utils.R")
a <- commandArgs(TRUE); TAG <- if (length(a)) a[1] else "v2_90reps"
IN <- sprintf("results/analysis_%s", TAG); OUT <- sprintf("results/figures_%s", TAG)
dir.create(OUT, showWarnings = FALSE)
rd <- function(f) read.csv(file.path(IN, f), stringsAsFactors = FALSE)


r <- readRDS(sprintf("results/sim_raw_%s.rds", TAG))
cell <- c("dataset", "hazard", "beta_trt", "n", "cens", "stress")
W <- widen(r, c(cell, "ID", "learner"))
Z95 <- qnorm(0.975)  # 95% Monte Carlo intervals: estimate +/- Z95 * MCSE
is_core <- function(d) d$stress == "none" & d$n == 200 & d$cens == 0.3
# paired difference from Cox PH within replicate: mean of scenario means and fixed-scenario MCSE by `by`
cx <- W[W$learner == "coxph", ]; ix <- match(do.call(paste, W[c(cell, "ID")]), do.call(paste, cx[c(cell, "ID")]))
pdiff <- function(keep, by, m) {
  D <- cbind(W[keep, c(cell, "learner")], d = W[keep, m] - cx[ix[keep], m]); D <- D[D$learner != "coxph", ]
  do.call(rbind, lapply(split(D, D[c(by, "learner")], drop = TRUE), function(d) {
    g <- do.call(paste, d[cell])
    setNames(data.frame(d[1, c(by, "learner")], smean(d$d, g), mcse(d$d, g)),
             c(by, "learner", m, paste0(m, "_mcse")))
  }))
}

# ---- Table 2: overall performance (mean over cells; slopes as median) ------
M1 <- c("mae_true", "ibs", "cindex", "dwrange", "benefit_rmse", "benefit_cindex", "policy_regret", "secs")
tab1 <- function(V) {
  cm <- aggregate(V[M1], V[c(cell, "learner")], mean, na.rm = TRUE)
  g <- do.call(paste, V[cell]); ii <- split(seq_len(nrow(V)), V$learner)
  se <- function(m) sapply(ii, function(i) mcse(V[i, m], g[i]))
  t1 <- aggregate(cm[M1], cm["learner"], mean, na.rm = TRUE)
  t1$cal_slope_true <- tapply(V$cal_slope_true, V$learner, median, na.rm = TRUE)[t1$learner]
  z <- !zero_ben(V)
  t1$benefit_cal_slope <- tapply(V$benefit_cal_slope[z], V$learner[z], median, na.rm = TRUE)[t1$learner]
  t1$rank_pred <- rank(t1$mae_true); t1$rank_benefit <- rank(t1$benefit_rmse)
  t1$mae_true_mcse <- signif(se("mae_true")[t1$learner], 2)
  t1$benefit_rmse_mcse <- signif(se("benefit_rmse")[t1$learner], 2)
  t1 <- t1[order(t1$mae_true), ]
  t1 <- cbind(model = lab(t1$learner), family = as.character(fam(t1$learner)), t1)
  num <- sapply(t1, is.numeric) & !grepl("mcse", names(t1)); t1[num] <- lapply(t1[num], round, 3); t1
}
write.csv(tab1(W), file.path(OUT, "tab1_full.csv"), row.names = FALSE)
t1 <- tab1(W[is_core(W), ]); write.csv(t1, file.path(OUT, "tab1_core.csv"), row.names = FALSE)

# ---- Censoring: 30% vs 60%, base scenarios at all n, ranks among the non-oracle learners ----
cm <- W[W$stress == "none" & W$learner != "cox_spec", ]
cm <- aggregate(cm[c("mae_true", "benefit_rmse")], cm[c(cell, "learner")], mean, na.rm = TRUE)
cm <- aggregate(cm[c("mae_true", "benefit_rmse")], cm[c("learner", "cens")], mean)
cm$rank_pred <- ave(cm$mae_true, cm$cens, FUN = rank)
cm$rank_benefit <- ave(cm$benefit_rmse, cm$cens, FUN = rank)
write.csv(cm, file.path(OUT, "tab_cens.csv"), row.names = FALSE)

# ---- S1 Fig 14: accuracy vs truth relative to Cox PH, by training size ---------
p1d <- pdiff(W$stress == "none" & W$cens == 0.3, "n", "mae_true")
write.csv(p1d, file.path(OUT, "fig1_data.csv"), row.names = FALSE)
p1d <- add_ref(p1d, "n", "mae_true")  # plot only, not in fig1_data.csv
p1d$model <- mf(p1d$learner, LABR); p1d$family <- fam(p1d$learner)
f1 <- ggplot(p1d, aes(factor(n), mae_true, group = model, colour = family)) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  geom_errorbar(aes(ymin = mae_true - Z95 * mae_true_mcse, ymax = mae_true + Z95 * mae_true_mcse), width = 0.15) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  labs(x = "Training trial size n", y = "Survival error minus that of Cox PH\n(below 0: better than Cox PH)") +
  th + sq(p1d$model)
save(f1, "fig1_accuracy_by_n", 6.5, 7.8)

# ---- S1 Fig 17: learner x metric biplot ----------------
# metrics sign-flipped so every arrow points to better performance
SIGN <- c(mae_true = -1, ibs = -1, cindex = 1, uno_c = 1, dwrange = -1, benefit_rmse = -1,
          benefit_cindex = 1, policy_regret = -1)
ML <- c(mae_true = "Low truth error", ibs = "Low IBS", cindex = "High Harrell C", uno_c = "High Uno C",
        dwrange = "Low decision loss", benefit_rmse = "Low benefit RMSE", benefit_cindex = "High c-for-benefit",
        policy_regret = "Low policy regret")
bm <- aggregate(W[is_core(W), names(SIGN)], W[is_core(W), c(cell, "learner")], mean, na.rm = TRUE)
bm <- aggregate(bm[names(SIGN)], bm["learner"], mean, na.rm = TRUE)
Z <- scale(sweep(as.matrix(bm[names(SIGN)]), 2, SIGN, `*`)); rownames(Z) <- bm$learner
pc <- prcomp(Z); ve <- pc$sdev^2 / sum(pc$sdev^2)
write.csv(data.frame(axis = seq_along(ve), var_explained = round(ve, 3)), file.path(OUT, "biplot_variance.csv"),
          row.names = FALSE)
sc <- data.frame(pc$x[, 1:2], learner = rownames(Z))
sc$model <- lab(sc$learner)
sc$family <- fam(sc$learner)
ld <- data.frame(pc$rotation[, 1:2] * max(abs(sc[1:2])) / max(abs(pc$rotation[, 1:2])) * 0.9,
                 metric = ML[rownames(pc$rotation)])
ld$type <- ifelse(grepl("^benefit|policy", rownames(pc$rotation)), "Benefit", "Prediction")
tx <- rbind(data.frame(x = sc$PC1, y = sc$PC2, label = sc$model, col = FAM_COL[as.integer(sc$family)]),
            data.frame(x = ld$PC1 * 1.05, y = ld$PC2 * 1.05, label = ld$metric, col = "grey20"))
fb <- ggplot() + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_segment(data = ld, aes(0, 0, xend = PC1, yend = PC2, linetype = type), colour = "grey35",
               arrow = arrow(length = unit(5, "pt"))) +
  geom_point(data = sc, aes(PC1, PC2, colour = family), size = 2.4) +
  # one repel layer for learner and measure labels so they avoid each other
  ggrepel::geom_text_repel(data = tx, aes(x, y, label = label), colour = tx$col, size = 2.5, seed = 1,
                           force = 4, box.padding = 0.4, min.segment.length = 0.2, segment.colour = "grey70",
                           max.overlaps = Inf) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.12, 0.05))) +
  scale_linetype_manual(values = c(Benefit = 1, Prediction = 2), name = NULL) + coord_equal() +
  labs(x = sprintf("Axis 1 (%.0f%%)", 100 * ve[1]), y = sprintf("Axis 2 (%.0f%%)", 100 * ve[2]),
       title = NULL) + th
save(fb, "figS_biplot", 6.5, 5.4)

# ---- Fig 2: (A) rank of each learner for prediction and for benefit, (B) rank agreement per scenario ----
rk <- rbind(data.frame(t1[c("model", "learner")], x = 1, rank = t1$rank_pred),
            data.frame(t1[c("model", "learner")], x = 2, rank = t1$rank_benefit))
rk$family <- fam(rk$learner)
f2a <- ggplot(rk, aes(x, rank, group = learner, colour = family)) + geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  geom_text(aes(x = x + ifelse(x == 1, -0.04, 0.04), hjust = ifelse(x == 1, 1, 0),
                label = ifelse(x == 1, paste0(model, "  ", rank), paste0(rank, "  ", model))),
            size = 2.9, show.legend = FALSE) +
  scale_colour_manual(values = FAM_COL, name = NULL) + scale_y_reverse(breaks = NULL) +
  scale_x_continuous(breaks = 1:2, labels = c("Rank for survival prediction", "Rank for benefit"),
                     limits = c(0.45, 2.55), position = "top") +
  labs(x = NULL, y = NULL, title = "A  Rank of each learner (1 = best)") + th +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 9, face = "bold", colour = "black"))
pb <- rd("pred_vs_benefit_rank_cor.csv"); pb <- pb[is_core(pb) | pb$stress != "none", ]
write.csv(aggregate(rho_rmse ~ beta_trt + stress, pb, median), file.path(OUT, "fig2b_medians.csv"),
          row.names = FALSE)
SC <- c("Log HR 0", "Log HR -0.4", "Log HR 0.8", "Non-linear", "Time-varying", "Dep. censoring")
pb$scenario <- factor(with(pb, ifelse(stress != "none", c(nle = SC[4], tve = SC[5], censdep = SC[6])[stress],
                                      paste("Log HR", beta_trt))), SC)
f2b <- ggplot(pb, aes(scenario, rho_rmse)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = dataset), position = position_jitter(width = 0.12, seed = 1), size = 1.8) +
  scale_colour_manual(values = c(pbc = "#1B9E77", prostate = "#7570B3"), labels = c("PBC", "Prostate"),
                      name = NULL) +
  labs(x = NULL, y = "Agreement between prediction\nand benefit ranks (Spearman)",
       title = "B  How far the two rankings agree, in each scenario") +
  th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
save(f2a / f2b + plot_layout(heights = c(1.7, 1)), "fig2_prediction_vs_benefit", 6.5, 7.4)

# ---- Fig 1: model selection by data metric ---------------------------------
sr <- rd("selection_raw.csv")
sc <- sr[is_core(sr), ]; gc <- do.call(paste, sc[cell])
s3 <- aggregate(cbind(rho, mae_loss, ben_loss) ~ by + hazard, sc, mean)
s3m <- function(v) mapply(function(b, h) { i <- sc$by == b & sc$hazard == h; mcse(sc[[v]][i], gc[i]) },
                          s3$by, s3$hazard)
s3$rho_mcse <- s3m("rho"); s3$mae_loss_mcse <- s3m("mae_loss")
s3$metric <- factor(c(ibs = "IBS", harrell_c = "Harrell C", uno_c = "Uno C",
                      dwrange = "Decision-weighted loss")[s3$by],
                    c("IBS", "Decision-weighted loss", "Uno C", "Harrell C"))
s3$hazard <- factor(c(dec = "Decreasing", const = "Constant", inc = "Increasing",
                      nph = "Non-PH (crossing)")[s3$hazard],
                    c("Decreasing", "Constant", "Increasing", "Non-PH (crossing)"))
MCOL <- c("IBS" = "#1B7837", "Decision-weighted loss" = "#5AAE61", "Uno C" = "#C2A5CF", "Harrell C" = "#762A83")
dg <- position_dodge(width = 0.3)
g3 <- function(y, yl, tt) ggplot(s3, aes(hazard, .data[[y]], colour = metric, shape = metric, group = metric)) +
  geom_line(linewidth = 0.7, position = dg) + geom_point(size = 2.4, position = dg) +
  geom_errorbar(aes(ymin = .data[[y]] - Z95 * .data[[paste0(y, "_mcse")]],
                    ymax = .data[[y]] + Z95 * .data[[paste0(y, "_mcse")]]), width = 0.2, position = dg) +
  scale_colour_manual(values = MCOL, name = "Metric") + scale_shape_manual(values = c(16, 17, 15, 18), name = "Metric") +
  scale_x_discrete(labels = function(x) sub("Non-PH (crossing)", "Crossing", x, fixed = TRUE)) +
  labs(x = "Baseline hazard shape", y = yl, title = tt) + th
f3 <- g3("rho", "Spearman correlation with the true ranking\n(higher is better)", "A  Does the metric rank learners well?") +
  g3("mae_loss", "Excess error of the learner it picks\n(lower is better)",
     "B  What does following it cost?") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save(f3, "fig3_model_selection", 6.5, 3.6)

# ---- S1 Fig 15: robustness under stress (benefit RMSE vs Cox PH) ---------------
# base = the 4 scenarios the stressors are layered on (n 200, 30% cens, beta -0.4, const/crossing)
p4 <- pdiff(W$n == 200 & W$cens == 0.3 & W$beta_trt == -0.4 & W$hazard %in% c("const", "nph"), "stress",
            "benefit_rmse")
write.csv(p4, file.path(OUT, "fig4_data.csv"), row.names = FALSE)
p4 <- add_ref(p4, "stress", "benefit_rmse")  # plot only, not in fig4_data.csv
BL <- "Matched base scenarios"
p4$stress <- factor(c(none = BL, nle = "Non-linear effects", tve = "Time-varying effect",
                      censdep = "Dependent censoring")[p4$stress],
                    c(BL, "Non-linear effects", "Time-varying effect", "Dependent censoring"))
p4$model <- mf(p4$learner, LABR); p4$family <- fam(p4$learner)
# the x axis lists separate scenarios: points and intervals, not joined by lines
f4 <- ggplot(p4, aes(stress, benefit_rmse, colour = family)) + geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_errorbar(aes(ymin = benefit_rmse - Z95 * benefit_rmse_mcse, ymax = benefit_rmse + Z95 * benefit_rmse_mcse),
                width = 0.15) + geom_point(size = 1.6) +
  scale_x_discrete(labels = setNames(c("Base", "Non-linear", "Time-varying", "Dep. cens."), levels(p4$stress))) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  labs(x = NULL, y = "Benefit error (RMSE) minus that of Cox PH\n(below 0: better than Cox PH)") + th + sq(p4$model) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save(f4, "fig4_stress_benefit", 6.5, 8.1)

# ---- S1 Fig 3: treatment rules without a cost (file fig5_policy) -------------------------------------------------
# prostate core scenarios only: in PBC the headroom is zero (Appendix A)
pr <- is_core(W) & W$dataset == "prostate"
p5 <- aggregate(cbind(policy_regret, policy_gain) ~ learner + beta_trt, W[pr, ], mean)
W5 <- W[pr, ]; g5 <- do.call(paste, W5[cell])
p5$gain_mcse <- mapply(function(l, b) { i <- W5$learner == l & W5$beta_trt == b & !is.na(W5$policy_gain)
  mcse(W5$policy_gain[i], g5[i]) }, p5$learner, p5$beta_trt)
hr <- rd("true_benefit_spread.csv")
hr <- aggregate(headroom ~ beta_trt, hr[hr$dataset == "prostate" & hr$cens == 0.3, ], mean)
write.csv(merge(p5, hr), file.path(OUT, "fig5_data.csv"), row.names = FALSE)
p5$model <- mf(p5$learner); p5$family <- fam(p5$learner)
EF <- function(b) factor(b, c(-0.4, 0, 0.8))
p5$effect <- EF(p5$beta_trt)  # headroom: in fig5_data.csv, not drawn
f5 <- ggplot(p5, aes(effect, policy_gain * 100, colour = family)) + geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_errorbar(aes(ymin = 100 * (policy_gain - Z95 * gain_mcse), ymax = 100 * (policy_gain + Z95 * gain_mcse)),
                width = 0.15) +
  geom_point(size = 1.6) + scale_x_discrete(limits = levels(p5$effect)) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  labs(x = "Treatment log HR",
       y = "Gain over the better of treat-all and treat-none\n(points of survival at t*)") + th + sq(p5$model)
save(f5, "fig5_policy", 6.5, 7.8)

# ---- S1 Tables 15 and 2: selection metrics, core (+ crossing hazards) and full design ----
tab2 <- function(S) {
  t <- aggregate(cbind(rho, mae_loss, ben_loss) ~ by, S, mean); g <- do.call(paste, S[cell])
  m <- function(v) sapply(t$by, function(b) mcse(S[[v]][S$by == b], g[S$by == b]))
  transform(t, rho_mcse = m("rho"), loss_mcse = m("mae_loss"))
}
write.csv(tab2(sr), file.path(OUT, "tab2_full.csv"), row.names = FALSE)
t2 <- tab2(sr[is_core(sr), ]); t2$metric <- s3$metric[match(t2$by, s3$by)]
nph <- s3[s3$hazard == "Non-PH (crossing)", ]; j <- match(t2$by, nph$by)
t2$rho_nph <- nph$rho[j]; t2$loss_nph <- nph$mae_loss[j]
write.csv(t2[order(t2$mae_loss), ], file.path(OUT, "tab2_core.csv"), row.names = FALSE)
