# armA-rct/km-res.R -- observed Kaplan-Meier curves by arm in the two reference trials (description only:
# the simulation re-randomises treatment and draws new event times).
# In: survival::pbc, data-ref/adv_prostate_ca. Out: results/figures_v2_90reps/figS_ref_km.{pdf,png}
# Run from armA-rct/:  Rscript km-res.R
source("../R/dgp.R"); source("../R/res-utils.R")
OUT <- "results/figures_v2_90reps"
ARM <- c("Control", "Treated"); COL <- setNames(c("grey45", "#1B7837"), ARM)

# deaths only, as in Graf et al. (Table 1): the 19 PBC transplants are censored
p <- subset(survival::pbc, !is.na(trt))
v <- read.csv(file.path(DATA_REF, "adv_prostate_ca/adv_prostate_ca.csv"))
D <- list("PBC: D-penicillamine vs placebo" =
            with(p, data.frame(t = time / 365.25, s = +(status == 2), a = +(trt == 1))),
          "Prostate: higher doses of DES vs placebo or lowest dose" =
            with(v, data.frame(t = survtime / 12, s = cens, a = rx)))

panel <- function(n) {
  d <- D[[n]]; km <- survfit(Surv(t, s) ~ a, d); cx <- coxph(Surv(t, s) ~ a, d)
  kd <- rbind(data.frame(t = 0, s = 1, arm = ARM),
              data.frame(t = km$time, s = km$surv, arm = rep(ARM, km$strata)))
  hr <- exp(c(coef(cx), confint(cx)))
  txt <- sprintf("n = %d, %d deaths\nHazard ratio %.2f\n(95%% CI %.2f to %.2f)",
                 nrow(d), sum(d$s), hr[1], hr[2], hr[3])
  ggplot(kd, aes(t, s, colour = arm)) + geom_step(linewidth = 0.6) +
    annotate("text", x = 0, y = 0.12, label = txt, hjust = 0, size = 2.6) +
    scale_colour_manual(values = COL, name = NULL) + coord_cartesian(ylim = 0:1) +
    labs(x = "Years since randomisation", y = "Overall survival",
         title = paste(strwrap(n, 34), collapse = "\n")) +
    th + theme(plot.title = element_text(size = 8.5))
}
f <- wrap_plots(lapply(names(D), panel), guides = "collect") & theme(legend.position = "bottom")
save(f, "figS_ref_km", 6.5, 3.5)
