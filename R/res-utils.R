# R/res-utils.R -- shared by the *-res.R scripts: long-to-wide results, learner labels and families,
# plot theme, figure saving (pdf + png into OUT, set by the calling script).
suppressMessages({ library(ggplot2); library(patchwork) })
COX <- c("coxph", "cox_spec", "glmnet", "coxboost", "rpsurv", "rpsurv_tve", "cox_int")
LAB <- c(coxph = "Cox PH", cox_spec = "Oracle Cox", glmnet = "Penalised Cox", coxboost = "CoxBoost",
         rpsurv = "Royston-Parmar", rpsurv_tve = "Royston-Parmar TVE", nbsurv = "Naive Bayes",
         fastgbm = "GBM (fastgbm)", densemlp = "Neural net (MLP)", bart = "BART", xgboost = "XGBoost",
         rsf = "Random survival forest", orsf = "Oblique RSF", blackboost = "Tree boosting (mboost)",
         cox_int = "Cox, all trt interactions", survsvm = "Survival SVM", superlearner = "Superlearner")
FAM_COL <- c("Regression" = "#2166AC", "Machine learning" = "#D6604D", "Ensemble" = "#4D4D4D")
fam <- function(l) factor(ifelse(l %in% COX, "Regression", ifelse(l == "superlearner", "Ensemble", "Machine learning")),
                          names(FAM_COL))
lab <- function(l) unname(LAB[l])
# a figure shows all learners, or always these six: three regression, two machine learning, the ensemble
KEY <- c("coxph", "glmnet", "rpsurv_tve", "rsf", "bart", "superlearner")
# figures are saved at print size (6.5 in = text width), so base_size is the printed font size
th <- theme_bw(base_size = 9, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
        panel.border = element_rect(colour = "grey50", linewidth = 0.4), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), plot.title = element_text(face = "bold", size = 10),
        plot.title.position = "plot")
# facet labels wrapped to fit narrow panels; Royston-Parmar split at its hyphen
wl <- function(x) sub("Royston-", "Royston-\n",
                       vapply(strwrap(x, 12, simplify = FALSE), paste, "", collapse = "\n"))
WL <- as_labeller(wl)
# fixed learner order in all figures: oracle, regression, machine learning, ensemble, with similar
# learners side by side (Cox models; Royston-Parmar; forests; BART and boosting; others). ACTG 175 has no
# oracle: there cox_int takes the first place, so the other learners keep the same panel everywhere
ORD <- c("cox_spec", "cox_int", "coxph", "glmnet", "coxboost", "rpsurv", "rpsurv_tve",
         "rsf", "orsf", "bart", "blackboost", "fastgbm", "xgboost", "survsvm", "densemlp", "nbsurv", "superlearner")
stopifnot(setequal(ORD, names(LAB)))
LAB0 <- LAB  # dca-res.R redefines LAB
mf <- function(l, labels = LAB0) { o <- ORD[ORD %in% l]; factor(l, o, unname(labels[o])) }
# common layout of the per-learner figures: 16 learners (column `model`), one square panel each, 4 x 4
sq <- function(model) {
  stopifnot(length(unique(model)) == 16)
  list(facet_wrap(~ model, ncol = 4, labeller = WL), theme(aspect.ratio = 1))
}
# differences from Cox PH: add Cox PH itself (0 by construction, no interval) so that it has its own panel
REF <- "Cox PH (reference)"
add_ref <- function(d, by, m) {
  z <- unique(d[by]); z$learner <- "coxph"; z[[m]] <- 0; z[[paste0(m, "_mcse")]] <- NA_real_
  rbind(d, z[names(d)])
}
LABR <- replace(LAB0, "coxph", REF)
save <- function(p, f, w, h) {
  ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(f, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}
# MCSE of a mean of scenario means: scenarios g are design points, not a sample. Scenarios where v is
# never defined (c-for-benefit when the true benefit is 0 for every patient) are left out
mcse <- function(v, g) {
  k <- !is.na(v); v <- v[k]; g <- as.character(g[k])
  sqrt(sum(tapply(v, g, function(x) var(x) / length(x)))) / length(unique(g))
}
smean <- function(v, g) mean(tapply(v, as.character(g), mean, na.rm = TRUE), na.rm = TRUE)
# scenarios where the true benefit is exactly 0 for every patient: no benefit slope or c-for-benefit
zero_ben <- function(d) d$dataset == "pbc" & d$beta_trt == 0 & d$hazard != "nph"
# one column per metric, one row per id combination
widen <- function(d, id, tv = "metric") {
  w <- reshape(d[c(id, tv, "value")], idvar = id, timevar = tv, direction = "wide")
  names(w) <- sub("^value\\.", "", names(w)); w
}
