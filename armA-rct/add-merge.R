# armA-rct/add-merge.R -- folds the learners of add-run.R (survsvm, super learner) into the main results,
# and replaces the nbsurv rows by its refit with nbsurv 0.6.1 (prediction independent of the requested times).
# Checks that coxph_check reproduces coxph on every replicate (benefit_cindex excluded: it samples pairs,
# so it depends on the RNG position, not on the trial), then archives the 14-learner files.
# In: results/{sim_raw,add_raw,design}_v2_90reps.rds
# Out: results/{sim_raw,design}_v2_90reps.rds (+ csv), results/analysis_v2_90reps/sl_weights.csv,
#      results/archive/{sim_raw,design}_v2_90reps_14learners.rds
# Run from armA-rct/:  Rscript add-merge.R

source("common.R")
K <- c("dataset", "hazard", "beta_trt", "n", "cens", "stress", "cens_b", "ID")
f <- function(p) sprintf("results/%s_v2_90reps.rds", p)
# reruns start again from the archived 14-learner files
A <- function(p) sprintf("results/archive/%s_v2_90reps_14learners.rds", p)
g <- function(p) readRDS(if (file.exists(A(p))) A(p) else f(p))
m <- g("sim_raw"); a <- readRDS(f("add_raw")); d <- g("design")
x <- merge(m[m$learner == "coxph", c(K, "metric", "value")], a[a$learner == "coxph_check", c(K, "metric", "value")],
           by = c(K, "metric"))
x <- x[!x$metric %in% c("secs", "benefit_cindex"), ]
dev <- max(abs(x$value.x - x$value.y), na.rm = TRUE)
if (nrow(x) != sum(m$learner == "coxph" & !m$metric %in% c("secs", "benefit_cindex")) || dev > 1e-8)
  stop("add run does not reproduce the main trials: ", nrow(x), " rows, max deviation ", dev)

w <- a[a$learner == "superlearner" & startsWith(a$metric, "w_"), ]
w <- aggregate(value ~ dataset + hazard + beta_trt + n + cens + stress + metric, w, mean)
w$learner <- sub("^w_", "", w$metric); w$metric <- NULL; names(w)[names(w) == "value"] <- "weight"
write.csv(w, "results/analysis_v2_90reps/sl_weights.csv", row.names = FALSE)

dir.create("results/archive", showWarnings = FALSE)
for (p in c("sim_raw", "design")) if (!file.exists(A(p))) invisible(file.copy(f(p), A(p)))
r <- rbind(m[m$learner != "nbsurv", ],
           a[a$learner %in% c("nbsurv", "survsvm", "superlearner") & !startsWith(a$metric, "w_"), names(m)])
d$learners <- c(d$learners, "survsvm", "superlearner"); d$tuned <- readRDS("results/tuned_v2.rds")
d$superlearner <- list(library = SL_LIB, folds = SL_FOLDS, weights = "NNLS per time (survalis), IPCW")
d$add_check <- list(rows = nrow(x), maxdev = dev)
# nbsurv rows now all come from the add run; the other learners keep their main-run versions
d$versions_add <- vapply(names(d$versions), function(p) as.character(packageVersion(p)), "")
d$versions["nbsurv"] <- d$versions_add[["nbsurv"]]
saveRDS(r, f("sim_raw")); write.csv(r, "results/sim_raw_v2_90reps.csv", row.names = FALSE); saveRDS(d, f("design"))
