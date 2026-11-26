# R/res-utils.R -- shared by the *-res.R scripts: long-to-wide results, learner labels and families,
# plot theme, figure saving (pdf + png into OUT, set by the calling script).
suppressMessages({ library(ggplot2); library(patchwork) })
COX <- c("coxph", "cox_spec", "glmnet", "coxboost", "rpsurv", "rpsurv_tve", "cox_int")
LAB <- c(coxph = "Cox PH", cox_spec = "Cox, true form", glmnet = "Ridge/lasso Cox", coxboost = "CoxBoost",
         rpsurv = "Royston-Parmar", rpsurv_tve = "Royston-Parmar TVE", nbsurv = "Naive Bayes",
         fastgbm = "GBM (fastgbm)", densemlp = "Neural net (MLP)", bart = "BART", xgboost = "XGBoost",
         rsf = "Random survival forest", orsf = "Oblique RSF", blackboost = "Tree boosting (mboost)",
         cox_int = "Cox, all trt interactions", survsvm = "Survival SVM", superlearner = "Super learner")
FAM_COL <- c("Regression" = "#2166AC", "Machine learning" = "#D6604D", "Ensemble" = "#4D4D4D")
fam <- function(l) factor(ifelse(l %in% COX, "Regression", ifelse(l == "superlearner", "Ensemble", "Machine learning")),
                          names(FAM_COL))
lab <- function(l) unname(LAB[l])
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
save <- function(p, f, w, h) {
  ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(f, ".png")), p, width = w, height = h, dpi = 200, bg = "white")
}
# one column per metric, one row per id combination
widen <- function(d, id, tv = "metric") {
  w <- reshape(d[c(id, tv, "value")], idvar = id, timevar = tv, direction = "wide")
  names(w) <- sub("^value\\.", "", names(w)); w
}
