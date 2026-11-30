# armA-rct/dca-res.R -- treatment decision curves of the simulation (core scenarios, n = 200, 30% censoring):
# gain of "treat if predicted benefit > delta" over the better of treat-all and treat-none, against the
# optimal rule 1{b > delta} (headroom). Averaged over the four hazard shapes.
# In: results/dca_raw.rds (dca-run.R).
# Out: results/figures_v2_90reps/figD_dca.{pdf,png} (Fig 5, all learners),
#     figD_dca_{pbc,prostate}.{pdf,png} (S1, one panel per learner), dca_data.csv
# Run from armA-rct/:  Rscript dca-res.R
source("../R/res-utils.R")
OUT <- "results/figures_v2_90reps"
# LAB below: the learners highlighted in figD_dca
LAB <- c(optimal = "Optimal rule (headroom)", coxph = "Cox PH", cox_spec = "Cox, true form",
         glmnet = "Ridge/lasso Cox",
         bart = "BART", rpsurv_tve = "Royston-Parmar TVE", rsf = "Random survival forest",
         survsvm = "Survival SVM", superlearner = "Super learner")
SCOL <- setNames(c("black", "grey30", "#009E73", "#56B4E9", "#D55E00", "#053061", "#CC79A7",
                   "#7B3294", "#E6AB02"), LAB)

r <- readRDS("results/dca_raw.rds"); r$delta <- as.integer(sub("gain_", "", r$metric))
by <- c("dataset", "hazard", "beta_trt", "learner", "delta")
m <- aggregate(value ~ ., r[c(by, "value")], mean)
m$se <- aggregate(value ~ ., r[c(by, "value")], function(v) sd(v) / sqrt(length(v)))$value
# average over hazards; MCSE of an average over C scenarios: sqrt(sum MCSE^2) / C
a <- aggregate(cbind(value, se2 = se^2) ~ dataset + beta_trt + learner + delta, m, mean)
a$mcse <- sqrt(a$se2 / 4); a$se2 <- NULL
write.csv(a, file.path(OUT, "dca_data.csv"), row.names = FALSE)
a$hi <- a$learner %in% names(LAB)
a$model <- factor(ifelse(a$hi, LAB[a$learner], "Other learners"), c(LAB, "Other learners"))
a$panel_r <- ifelse(a$dataset == "pbc", "PBC", "Prostate")
a$panel_c <- factor(paste("Log HR", a$beta_trt), paste("Log HR", c(0, -0.4, 0.8)))
h <- a[a$hi, ]
f <- ggplot(a, aes(delta, 100 * value, group = learner)) + geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(data = a[!a$hi, ], colour = "grey80", linewidth = 0.4) +
  geom_ribbon(data = h, aes(ymin = 100 * (value - 1.96 * mcse), ymax = 100 * (value + 1.96 * mcse), fill = model),
              alpha = 0.15, colour = NA) +
  geom_line(data = h, aes(colour = model, linetype = model), linewidth = 0.6) +
  facet_grid(panel_r ~ panel_c, scales = "free_y") +
  scale_colour_manual(values = SCOL, name = NULL) + scale_fill_manual(values = SCOL, guide = "none") +
  scale_linetype_manual(values = setNames(c(2, rep(1, length(LAB) - 1)), LAB), name = NULL) +
  labs(x = expression("Cost of treatment " * delta * ", survival points at " * t^"*"),
       y = "Gain over the better of\ntreat-all and treat-none (points)") + th +
  guides(colour = guide_legend(nrow = 3))
save(f, "figD_dca", 6.5, 5.3)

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
