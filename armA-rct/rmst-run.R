# armA-rct/rmst-run.R -- secondary benefit scale: benefit on two scales, same fits, same truth.
#   t* scale:   b_S = S(t* | x, 1) - S(t* | x, 0)
#   RMST scale: b_R = {RMST(t* | x, 1) - RMST(t* | x, 0)} / t*   (tau = t*, divided by t* so both
#               scales live in [-1, 1]; ranks and rules are unchanged by the division)
# RMST from S on a G-point grid on (0, t*] via survalis:::survmat_to_rmst (tvrmst), applied identically
# to predicted and true S, so discretisation error cancels in the comparison.
# Design: decomposition subset (n = 200, 30% censoring, 2 trials x 4 hazards x 3 log HRs = 24 cells).
# Metrics per scale: benefitmetrics() (rmse, bias, cal slope, c-for-benefit, regret, gain) and the
# moments of the Prop 1 decomposition; plus rank and rule agreement between the two predicted scales.
# In: common.R, results/tuned_v2.rds. Out: results/rmst_raw_<reps>.rds
# Run from armA-rct/:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript rmst-run.R <reps> <cores>

source("common.R")
G <- 40L
rmstp <- function(S, tg) suppressWarnings(survalis:::survmat_to_rmst(S, tg, tau = max(tg))) / max(tg)
mom <- function(e1, e0, p) setNames(c(mean(e1^2), mean(e0^2), mean(e1 * e0)), paste0(p, c("m11", "m00", "m10")))
pre <- function(v, p) setNames(v, paste0(p, names(v)))

sim_one <- function(dataset, hazard, beta_trt, n, cens, stress, cens_b) {
  ref <- REFS[[dataset]]; ts <- TIMES[[cell_key(dataset, hazard, beta_trt, stress, cens)]][5]
  tg <- ts * seq_len(G) / G; hp <- TUNED[[dataset]][[hazard]][[as.character(n)]]
  hp$superlearner <- list(hp = hp, times = TIMES[[cell_key(dataset, hazard, beta_trt, stress, cens)]])
  train <- simulate_stress(ref, n, beta_trt, hazard, stress, cens_b); attr(train, "truth") <- NULL
  test <- simulate_stress(ref, N_TEST, beta_trt, hazard, stress, cens_b)
  X <- attr(test, "truth")$X; attr(test, "truth") <- NULL
  T1 <- stress_true_surv(X, rep(1L, N_TEST), ref, beta_trt, hazard, stress, tg)
  T0 <- stress_true_surv(X, rep(0L, N_TEST), ref, beta_trt, hazard, stress, tg)
  R1 <- rmstp(T1, tg); R0 <- rmstp(T0, tg)
  d1 <- test; d1$trt <- 1L; d0 <- test; d0$trt <- 0L
  do.call(rbind, lapply(c(LEARNERS, "superlearner"), function(l) {
    v <- tryCatch({
      f <- fit_any(l, train, ref, hp[[l]])
      P1 <- predict_any(f, d1, tg); P0 <- predict_any(f, d0, tg)
      if (anyNA(P1) || anyNA(P0)) stop("NA predictions")
      bs <- P1[, G] - P0[, G]; r1 <- rmstp(P1, tg); r0 <- rmstp(P0, tg); br <- r1 - r0
      c(pre(benefitmetrics(bs, T1[, G], T0[, G]), "S_"), pre(benefitmetrics(br, R1, R0), "R_"),
        mom(P1[, G] - T1[, G], P0[, G] - T0[, G], "S_"), mom(r1 - R1, r0 - R0, "R_"),
        rank_agree = cor(bs, br, method = "spearman"), rule_agree = mean((bs > 0) == (br > 0)),
        true_rank_agree = cor(T1[, G] - T0[, G], R1 - R0, method = "spearman"))
    }, error = function(e) c(S_benefit_rmse = NA_real_))
    data.frame(learner = l, metric = names(v), value = unname(v))
  }))
}

a <- commandArgs(TRUE); reps <- as.integer(a[1]); cores <- as.integer(a[2])
TUNED <- readRDS("results/tuned_v2.rds")
grid <- prepare_grid(base_grid[base_grid$n == 200 & base_grid$cens == 0.3, ]); rownames(grid) <- NULL
TIMES <- grid_times(grid)
raw <- runsim(n = reps, grid_params = grid, sim_func = sim_one, seed = 3029, num_cores = cores,
              show_progress = FALSE, backend = "fork", on_error = "warn")
saveRDS(list(raw = raw, G = G, versions = pkg_versions()), sprintf("results/rmst_raw_%d.rds", reps))
