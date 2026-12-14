# armA-rct/fig-extra.R -- whole-design figures for the Arm A v2 run: heatmap of differences from
# Cox PH over all scenario groups, and distribution over the 144 base scenarios.
# In: results/sim_raw_<tag>.rds. Out: results/figures_<tag>/fig{H,N}_*.{pdf,png}
# Run from armA-rct/:  Rscript fig-extra.R [tag]

source("../R/res-utils.R")
a <- commandArgs(TRUE); TAG <- if (length(a)) a[1] else "v2_90reps"
OUT <- sprintf("results/figures_%s", TAG)
HZ <- c(dec = "Decr.", const = "Const.", inc = "Incr.", nph = "Crossing")
ST <- c(nle = "Non-linear", tve = "Time-varying", censdep = "Dep. censoring")

r <- readRDS(sprintf("results/sim_raw_%s.rds", TAG))
cell <- c("dataset", "hazard", "beta_trt", "n", "cens", "stress")
M <- c("mae_true", "ibs", "cindex", "uno_c", "dwrange", "benefit_rmse", "benefit_cindex", "policy_regret")
r <- r[r$metric %in% M, ]
cm <- aggregate(value ~ ., r[c(cell, "learner", "metric", "value")], mean)
cm <- widen(cm, c(cell, "learner"))
# within-cell difference from Cox PH
ref <- cm[cm$learner == "coxph", c(cell, M)]; names(ref)[-(1:6)] <- paste0(M, "_ref")
cm <- merge(cm, ref, by = cell)
for (m in M) cm[[paste0(m, "_d")]] <- cm[[m]] - cm[[paste0(m, "_ref")]]

# ---- Heatmap: learner x scenario group, error and benefit RMSE vs Cox PH --------------------
dl <- ifelse(cm$dataset == "pbc", "PBC", "Prostate")
cm$block <- ifelse(cm$stress == "none", paste0(dl, "\n", HZ[cm$hazard]), "Stressors\n(n = 200)")
cm$col <- ifelse(cm$stress == "none", paste0("n=", cm$n), paste(dl, ST[cm$stress]))
hd <- aggregate(cbind(mae_true_d, benefit_rmse_d) ~ learner + block + col, cm[cm$learner != "coxph", ], mean)
hd$block <- factor(hd$block, c(paste0("PBC\n", HZ), paste0("Prostate\n", HZ), "Stressors\n(n = 200)"))
hd$col <- factor(hd$col, c(paste0("n=", c(100, 200, 400)), outer(c("PBC", "Prostate"), ST, paste)))
hd <- hd[order(hd$block, hd$col), ]
ord <- rev(ORD[ORD %in% hd$learner])  # common order, first learner at the top
hd$model <- factor(lab(hd$learner), lab(ord))
L <- 0.04
hl <- function(v, tt) ggplot(hd, aes(col, model, fill = pmax(pmin(.data[[v]], L), -L))) +
  geom_tile(colour = "white", linewidth = 0.3) + facet_grid(~ block, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-L, L),
                       name = "Difference from Cox PH (blue = better, capped at \u00b10.04)  ",
                       guide = guide_colourbar(barwidth = unit(4, "cm"), title.vjust = 0.8)) +
  labs(x = NULL, y = NULL, title = tt) + th +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), panel.grid = element_blank(),
        strip.text = element_text(size = 7.5), panel.spacing = unit(2, "pt"),
        axis.text.y = element_text(colour = FAM_COL[as.integer(fam(ord))]))
fH <- hl("mae_true_d", "A  Survival error") /
  hl("benefit_rmse_d", "B  Benefit error (RMSE)") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save(fH, "figH_heatmap", 6.5, 7.5)

# ---- every base scenario: one dot each, difference from Cox PH, all learners ------------------
b <- cm[cm$stress == "none" & cm$learner != "coxph", ]
b$model <- factor(lab(b$learner), lab(ord)); b$family <- fam(b$learner)
sp <- function(v, xl, tt) ggplot(b, aes(.data[[v]], model, colour = family)) + geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_point(position = position_jitter(height = 0.22, width = 0, seed = 1), size = 0.5, alpha = 0.5) +
  stat_summary(fun = median, geom = "crossbar", width = 0.75, linewidth = 0.35, colour = "black") +
  scale_colour_manual(values = FAM_COL, name = NULL, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = xl, y = NULL, title = tt) + th
fN <- sp("mae_true_d", "Survival error minus that of Cox PH", "A  Survival prediction") +
  (sp("benefit_rmse_d", "Benefit error (RMSE) minus that of Cox PH", "B  Benefit") + theme(axis.text.y = element_blank())) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
save(fN, "figN_scenarios", 6.5, 5)
