# armA-rct/rmst-res.R -- secondary benefit scale: does the benefit scale (t* vs RMST) change the conclusions?
# In: results/rmst_raw_<reps>.rds. Out: printed tables + results/figures_v2_90reps/figS_rmst_sim.{pdf,png}
# Run from armA-rct/:  Rscript rmst-res.R <reps>

reps <- as.integer(commandArgs(TRUE)[1])
r <- readRDS(sprintf("results/rmst_raw_%d.rds", reps))$raw
r$hazard <- factor(r$hazard, c("dec", "const", "inc", "nph"))
cm <- function(m, by = c("learner")) { d <- r[r$metric == m, ]; tapply(d$value, d[by], mean, na.rm = TRUE) }
eff <- r$beta_trt != 0

# learner ranks by benefit RMSE on each scale, per cell, then rank correlation across scales
w <- aggregate(value ~ dataset + hazard + beta_trt + learner + metric,
               r[r$metric %in% c("S_benefit_rmse", "R_benefit_rmse"), ], mean)
w <- reshape(w, idvar = c("dataset", "hazard", "beta_trt", "learner"), timevar = "metric", direction = "wide")
ra <- by(w, w[c("dataset", "hazard", "beta_trt")], function(d)
  cor(d$value.S_benefit_rmse, d$value.R_benefit_rmse, method = "spearman"))
rk <- data.frame(expand.grid(dimnames(ra)), rho_learner_rank = as.vector(ra))

M <- c("S_benefit_rmse", "R_benefit_rmse", "S_benefit_cal_slope", "R_benefit_cal_slope",
       "S_benefit_cindex", "R_benefit_cindex", "S_policy_regret", "R_policy_regret", "rank_agree", "rule_agree")
tab <- sapply(M, function(m) { d <- r[r$metric == m & eff, ]; tapply(d$value, d$learner, mean, na.rm = TRUE) })
mr <- function(p) { d <- r[r$metric %in% paste0(p, c("m11", "m00", "m10")), ]
  a <- tapply(d$value, list(d$learner, d$metric), mean, na.rm = TRUE)
  a[, paste0(p, "m10")] / ((a[, paste0(p, "m11")] + a[, paste0(p, "m00")]) / 2) }

cat("Patient-level agreement between scales (effect cells), by hazard:\n")
for (m in c("rank_agree", "rule_agree", "true_rank_agree")) {
  d <- r[r$metric == m & eff, ]; print(round(tapply(d$value, d$hazard, mean, na.rm = TRUE), 3)) }
cat("\nLearner-rank agreement (Spearman of benefit RMSE across learners, per cell):\n")
print(round(tapply(rk$rho_learner_rank, rk$hazard, mean, na.rm = TRUE), 2))
print(rk[order(rk$rho_learner_rank), ][1:5, ], digits = 2)
cat("\nPer learner, effect cells (S = t* scale, R = RMST / t*):\n")
print(round(cbind(tab, rho_S = mr("S_"), rho_R = mr("R_")), 3))

source("../R/res-utils.R"); OUT <- "results/figures_v2_90reps"
HZ <- c(dec = "Decreasing", const = "Constant", inc = "Increasing", nph = "Crossing")
a <- data.frame(learner = rownames(tab), S = rank(cm("S_benefit_rmse")), R = rank(cm("R_benefit_rmse")))
a$Family <- fam(a$learner)
pA <- ggplot(a, aes(S, R, colour = Family)) + geom_abline(linetype = 2, colour = "grey50") + geom_point() +
  geom_text(aes(label = lab(learner), hjust = ifelse(S > nrow(a) - 2, 1.1, -0.1)), size = 2.3, show.legend = FALSE) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_x_continuous(limits = c(1, nrow(a) + 2.5), breaks = seq_len(nrow(a))) + scale_y_continuous(breaks = seq_len(nrow(a))) +
  labs(x = "Rank, benefit RMSE at t*", y = "Rank, benefit RMSE on the RMST scale", tag = "A") + th +
  theme(panel.grid.major = element_blank())
d <- r[r$metric == "rank_agree", ]; d$Hazard <- factor(HZ[as.character(d$hazard)], HZ)
pB <- ggplot(d, aes(Hazard, value)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3, fill = "grey90") +
  labs(x = "Baseline hazard", y = "Spearman, benefit at t* vs RMST", tag = "B") + th
save(pA + pB + plot_layout(widths = c(1.3, 1)), "figS_rmst_sim", 6.5, 3.4)
