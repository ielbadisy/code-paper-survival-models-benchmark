# armA-rct/dca-res.R -- treatment decision curves of the simulation (core scenarios, n = 200, 30% censoring):
# gain of "treat if predicted benefit > delta" over the better of treat-all and treat-none, against the
# optimal rule 1{b > delta} (headroom). Averaged over the four hazard shapes.
# In: results/dca_raw.rds (dca-run.R).
# Out: results/figures_v2_90reps/figD_dca.{pdf,png} (Fig 3, six learners, log HR -0.4),
#     figD_dca_{pbc,prostate}.{pdf,png} (S1, one panel per learner), dca_data.csv
# Run from armA-rct/:  Rscript dca-res.R
source("../R/res-utils.R")
OUT <- "results/figures_v2_90reps"
r <- readRDS("results/dca_raw.rds"); r$delta <- as.integer(sub("gain_", "", r$metric))
by <- c("dataset", "hazard", "beta_trt", "learner", "delta")
m <- aggregate(value ~ ., r[c(by, "value")], mean)
m$se <- aggregate(value ~ ., r[c(by, "value")], function(v) sd(v) / sqrt(length(v)))$value
# average over hazards; MCSE of an average over C scenarios: sqrt(sum MCSE^2) / C
a <- aggregate(cbind(value, se2 = se^2) ~ dataset + beta_trt + learner + delta, m, mean)
a$mcse <- sqrt(a$se2 / 4); a$se2 <- NULL
write.csv(a, file.path(OUT, "dca_data.csv"), row.names = FALSE)

# ---- main text: log HR -0.4, the six learners of every reduced figure, against the optimal rule ----
TR <- c(pbc = "PBC", prostate = "Prostate"); a$trial <- TR[a$dataset]
h <- a[a$beta_trt == -0.4 & a$learner %in% KEY, ]; h$model <- mf(h$learner); h$family <- fam(h$learner)
o <- a[a$beta_trt == -0.4 & a$learner == "optimal", c("trial", "delta", "value")]
f <- ggplot(h, aes(delta, 100 * value)) + geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(data = o, aes(linetype = "Optimal rule"), linewidth = 0.5) +
  geom_ribbon(aes(ymin = 100 * (value - 1.96 * mcse), ymax = 100 * (value + 1.96 * mcse), fill = family),
              alpha = 0.2) +
  geom_line(aes(colour = family), linewidth = 0.8) + facet_grid(trial ~ model, labeller = labeller(model = WL)) +
  scale_colour_manual(values = FAM_COL, name = NULL) + scale_fill_manual(values = FAM_COL, name = NULL) +
  scale_linetype_manual(values = 2, name = NULL) + scale_x_continuous(breaks = c(0, 5, 10)) +
  labs(x = "Cost of treatment (points of survival)",
       y = "Gain over the better of\ntreat-all and treat-none (points)") + th
save(f, "figD_dca", 7, 3.9)

# ---- one panel per learner, one figure per trial -------------------------------------------
a$effect <- factor(a$beta_trt, c(-0.4, 0, 0.8))
ECOL <- c("-0.4" = "#1B7837", "0" = "grey40", "0.8" = "#762A83")
l <- a[a$learner != "optimal", ]; l$model <- mf(l$learner)
for (k in c("pbc", "prostate")) {
  fk <- ggplot(l[l$dataset == k, ], aes(delta, 100 * value, colour = effect)) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    geom_ribbon(aes(ymin = 100 * (value - 1.96 * mcse), ymax = 100 * (value + 1.96 * mcse), fill = effect),
                alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) + scale_x_continuous(breaks = c(0, 5, 10)) +
    scale_colour_manual(values = ECOL, name = "Log HR") +
    scale_fill_manual(values = ECOL, name = "Log HR") +
    labs(x = expression("Cost of treatment " * delta * ", survival points at " * t^"*"),
         y = "Gain over the better of treat-all and treat-none (points)") + th + sq(l$model)
  save(fk, paste0("figD_dca_", k), 6.5, 7.8)
}
