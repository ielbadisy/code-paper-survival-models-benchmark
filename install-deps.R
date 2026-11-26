# install-deps.R -- install the packages used for the runs. CRAN packages first, then the author's
# GitHub packages pinned to the commits used (2026-11-26: survsvm, super learner and nbsurv 0.6.1 refit).
# The main run of the 14 other learners used older versions, recorded in results/design_v2_90reps.rds.
# Run once from the bundle root:  Rscript install-deps.R

repos <- "https://cloud.r-project.org"
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = repos)
cran <- c("survival", "CoxBoost", "glmnet", "randomForestSRC", "aorsf", "mboost", "BART", "xgboost",
          "ggplot2", "ggrepel", "patchwork")
miss <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = repos)

GH <- c(basetable = "1.4.9@49c0490", functionals = "0.6.0.9000@4a1d453", unsurv = "0.7.3@47c232b",
        tvrmst = "0.0.9@d79cdcd", densemlp = "0.9.3@7a9cc5f", fastgbm = "0.7.4@fc607fd",
        rpsurv = "0.8.9@9ce5f90", nbsurv = "0.6.1@9dc4f1e", mcstatsim = "0.9.9@f3d6b54",
        survalis = "2.4.6@5fa0922")
ver <- sub("@.*", "", GH); sha <- sub(".*@", "", GH)
for (p in names(GH)) if (!requireNamespace(p, quietly = TRUE) || packageVersion(p) != ver[[p]])
  remotes::install_github(sprintf("ielbadisy/%s@%s", p, sha[[p]]), upgrade = "never", dependencies = TRUE)
for (p in names(GH)) cat(sprintf("%-12s %-11s %s\n", p, packageVersion(p),
                                 if (packageVersion(p) == ver[[p]]) "ok" else paste("expected", ver[[p]])))
