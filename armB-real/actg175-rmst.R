# armB-real/actg175-rmst.R -- secondary benefit scale: benefit on the RMST scale for ACTG 175, next to the t* scale.
# Same splits, learners and tuned HP as actg175-run.R. Individual benefit
#   b_S(x)    = S(t* | x, 1) - S(t* | x, 0),                   t* = 2 y (as in the paper)
#   b_RMST(x) = RMST(tau | x, 1) - RMST(tau | x, 0) in months,  tau = 2 y, monthly grid,
# RMST via survalis:::survmat_to_rmst (tvrmst). Observed group RMST by KM (survival::survfit rmean).
# Out: results/rmst_actg175_<n>splits.rds
# Run from armB-real/:  OMP_NUM_THREADS=1 Rscript actg175-rmst.R <cores> <splits>

source("actg175-run.R")
TAU <- 2; TG <- seq_len(12 * TAU) / 12   # exact 2 at the end, so match(TSTAR, TG) works
# survalis still calls the deprecated tvrmst names; silence those notes only
rmst <- function(S) 12 * suppressWarnings(survalis:::survmat_to_rmst(S, TG, tau = TAU))
kmr <- function(d) if (!nrow(d)) NA_real_ else
  12 * summary(survfit(Surv(time, status) ~ 1, d), rmean = TAU)$table[["rmean"]]
valr <- function(test, d) { p <- mean(d); a1 <- d & test$trt == 1; a0 <- !d & test$trt == 0
  p * kmr(test[if (any(a1)) a1 else test$trt == 1, ]) + (1 - p) * kmr(test[if (any(a0)) a0 else test$trt == 0, ]) }

score_rmst <- function(bs, br, test) {
  gb <- bins(br, 5)
  cb <- sapply(sort(unique(gb)), function(k) { d <- test[gb == k, ]
    c(mean(br[gb == k]), kmr(d[d$trt == 1, ]) - kmr(d[d$trt == 0, ]), nrow(d)) })
  c(rank_agree = cor(bs, br, method = "spearman"),
    rule_agree = mean((bs > 0) == (br > 0)),
    rmst_mean_pred = mean(br),
    rmst_cal_slope = unname(coef(lm(cb[2, ] ~ cb[1, ], weights = cb[3, ]))[2]),
    rmst_spread = cb[2, ncol(cb)] - cb[2, 1], rmst_treat_share = mean(br > 0),
    rmst_policy_gain = valr(test, br > 0) - max(kmr(test[test$trt == 1, ]), kmr(test[test$trt == 0, ])),
    setNames(cb[1, ], paste0("calR_pred_", seq_len(ncol(cb)))),
    setNames(cb[2, ], paste0("calR_obs_", seq_len(ncol(cb)))))
}

rmst_one <- function(dataset) {
  s <- split3(); d1 <- s$test; d1$trt <- 1L; d0 <- s$test; d0$trt <- 0L
  do.call(rbind, lapply(LEARNERS, function(l) {
    v <- tryCatch({
      f <- fitl(l, s$train, TUNED[[l]])
      S1 <- predict_any(f, d1, TG); S0 <- predict_any(f, d0, TG)
      bs <- S1[, match(TSTAR, TG)] - S0[, match(TSTAR, TG)]; br <- rmst(S1) - rmst(S0)
      if (anyNA(bs) || anyNA(br)) stop("NA predictions")
      score_rmst(bs, br, s$test)
    }, error = function(e) c(rank_agree = NA_real_))
    data.frame(learner = l, metric = names(v), value = unname(v))
  }))
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE); TUNED <- readRDS("results/tuned_actg175.rds"); n <- as.integer(a[2])
  raw <- runsim(n = n, grid_params = data.frame(dataset = "actg175"), sim_func = rmst_one, seed = 2028,
                num_cores = as.integer(a[1]), show_progress = FALSE, backend = "fork", on_error = "warn")
  saveRDS(list(raw = raw, tau = TAU, grid = TG, versions = pkg_versions()),
          sprintf("results/rmst_actg175_%dsplits.rds", n))
}
