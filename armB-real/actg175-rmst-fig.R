# armB-real/actg175-rmst-fig.R -- ACTG 175, benefit calibration at 2 years vs on the RMST scale (S1).
# In: results/raw_actg175_50splits.rds, results/rmst_actg175_50splits.rds
# Out: results/figures/figS_actg175_rmst.{pdf,png}, figS_actg175_rmst_curves.{pdf,png} (one panel per learner)
# Run from armB-real/:  Rscript actg175-rmst-fig.R
source("../R/res-utils.R")
OUT <- "results/figures"
S <- readRDS("results/raw_actg175_50splits.rds")$raw; R <- readRDS("results/rmst_actg175_50splits.rds")$raw
SC <- c("Survival at 2 years" = "grey60", "RMST up to 2 years" = "black")  # B, C use the family colours

sl <- function(d, m, s) { d <- d[d$metric == m, ]
  a <- aggregate(value ~ learner, d, function(v) quantile(v, c(.25, .5, .75), na.rm = TRUE))
  data.frame(learner = a$learner, a$value, scale = s, check.names = FALSE) }
p <- rbind(sl(S, "benefit_cal_slope", names(SC)[1]), sl(R, "rmst_cal_slope", names(SC)[2]))
names(p)[2:4] <- c("lo", "med", "hi")
p$Learner <- mf(p$learner); p$Learner <- factor(p$Learner, rev(levels(p$Learner)))  # first learner at the top
pA <- ggplot(p, aes(med, Learner, colour = scale)) +
  geom_vline(xintercept = c(0, 1), linetype = c(3, 2), colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.2, position = position_dodge(-0.6)) +
  scale_colour_manual(values = SC, name = NULL) + coord_cartesian(xlim = c(-0.7, 1.7)) +
  labs(x = "Calibration slope (median, IQR)", y = NULL, tag = "A") + th

# quintile means over splits, one line per learner
qc <- function(d, pp, po) { d <- d[grepl(paste0("^(", pp, "|", po, ")_"), d$metric), ]
  a <- aggregate(value ~ learner + metric, d, median)
  a$q <- sub(".*_", "", a$metric); a$what <- ifelse(startsWith(a$metric, pp), "pred", "obs")
  w <- reshape(a[c("learner", "q", "what", "value")], idvar = c("learner", "q"), timevar = "what",
               direction = "wide"); w$Family <- fam(w$learner); w }
cp <- function(w, k, x, tg) ggplot(w, aes(k * value.pred, k * value.obs, group = learner, colour = Family)) +
  geom_abline(linetype = 2, colour = "grey50") + geom_line(alpha = 0.5, linewidth = 0.4) +
  geom_point(size = 0.6, alpha = 0.7) + scale_colour_manual(values = FAM_COL, name = NULL) +
  labs(x = paste("Predicted", x), y = paste("Observed", x), tag = tg) + th
pB <- cp(qc(S, "calB_pred", "calB_obs"), 100, "benefit (points)", "B")
pC <- cp(qc(R, "calR_pred", "calR_obs"), 1, "benefit (months)", "C")
save(pA + (pB / pC) + plot_layout(widths = c(1.2, 1), guides = "collect") & theme(legend.position = "bottom"),
     "figS_actg175_rmst", 6.5, 5)

# RMST benefit calibration, one panel per learner: mean over splits and 10-90% band, as in fig 9
d <- R[grepl("^calR_(pred|obs)_", R$metric), ]
d$what <- sub("^calR_(pred|obs)_.*", "\\1", d$metric); d$bin <- as.integer(sub(".*_", "", d$metric))
w <- widen(d, c("ID", "learner", "bin"), "what")
q <- function(p) function(v) quantile(v, p, na.rm = TRUE)
m <- aggregate(cbind(pred, obs) ~ learner + bin, w, mean)
m$lo <- aggregate(obs ~ learner + bin, w, q(0.1))$obs; m$hi <- aggregate(obs ~ learner + bin, w, q(0.9))$obs
m$model <- mf(m$learner); m$family <- fam(m$learner)
fC <- ggplot(m, aes(pred, obs, colour = family, fill = family)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.7) +
  geom_point(size = 1.3) + scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_fill_manual(values = FAM_COL, name = NULL) +
  labs(x = "Predicted RMST benefit up to 2 years (quintile mean, months)", y = "Observed RMST benefit (months)") +
  th + sq(m$model)
save(fC, "figS_actg175_rmst_curves", 6.5, 7.8)
