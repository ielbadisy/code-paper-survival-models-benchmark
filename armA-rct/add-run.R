# armA-rct/add-run.R -- learners added after the main run: survsvm and the super learner, scored on
# the same trials as sim-run.R. runsim gives each (replicate, scenario) job its own RNG stream, and
# both trials are drawn before any fit, so the grid, seed and replicate count of sim-run.R reproduce
# its trials exactly; coxph is refitted as "coxph_check" to verify this.
# Super learner: time-specific NNLS stacking of the 14 tuned non-oracle learners (common.R), weights
# from 5-fold out-of-fold predictions on the training trial, then applied to their full-data fits.
# Its mean weight per base learner at t* is kept as metric w_<learner>.
# nbsurv is refitted too: from nbsurv 0.6.1 its prediction at a time no longer depends on the other
# requested times, and its rows replace those of the main run (add-merge.R).
# Inputs: common.R, sim-run.R (score_all), results/tuned_v2.rds
# Outputs: results/add_raw_<tag>.rds
# Run from armA-rct/:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript add-run.R <reps> <cores>

source("sim-run.R")

add_one <- function(dataset, hazard, beta_trt, n, cens, stress, cens_b) {
  ref <- REFS[[dataset]]; times <- TIMES[[cell_key(dataset, hazard, beta_trt, stress, cens)]]
  hp <- TUNED[[dataset]][[hazard]][[as.character(n)]]
  train <- simulate_stress(ref, n, beta_trt, hazard, stress, cens_b); attr(train, "truth") <- NULL
  test <- simulate_stress(ref, N_TEST, beta_trt, hazard, stress, cens_b)
  tr <- attr(test, "truth"); attr(test, "truth") <- NULL
  S_true <- stress_true_surv(tr$X, tr$trt, ref, beta_trt, hazard, stress, times)
  S1 <- stress_true_surv(tr$X, rep(1L, N_TEST), ref, beta_trt, hazard, stress, times[5])[, 1]
  S0 <- stress_true_surv(tr$X, rep(0L, N_TEST), ref, beta_trt, hazard, stress, times[5])[, 1]
  y <- Surv(test$time, test$status)
  d1 <- test; d1$trt <- 1L; d0 <- test; d0$trt <- 0L
  sc <- function(S, P1, P0) tryCatch({
    if (anyNA(S) || anyNA(P1 - P0)) stop("NA predictions")
    score_all(S, S_true, y, times, P1 - P0, S1, S0) }, error = function(e) NA_ROW)
  row <- function(l, v, secs) { v["secs"] <- secs
    data.frame(learner = l, metric = names(v), value = unname(v)) }
  el <- function() proc.time()[["elapsed"]]
  # full-data fits of the library: test predictions with the observed arm and with trt set to 1, 0
  t0 <- el()
  fits <- lapply(setNames(SL_LIB, SL_LIB), function(l) tryCatch({
    t <- el(); f <- fit_any(l, train, ref, hp[[l]])
    list(S = predict_any(f, test, times), P1 = predict_any(f, d1, times[5]),
         P0 = predict_any(f, d0, times[5]), secs = el() - t) }, error = function(e) NULL))
  out <- lapply(c("coxph", "survsvm", "nbsurv"), function(l) { f <- fits[[l]]
    row(if (l == "coxph") "coxph_check" else l, if (is.null(f)) NA_ROW else sc(f$S, f$P1, f$P0),
        if (is.null(f)) NA else f$secs) })
  sl <- tryCatch({
    W <- sl_weights(oof_preds(train, ref, hp, times), train, times)
    W <- W[rownames(W) %in% names(Filter(Negate(is.null), fits)), , drop = FALSE]
    W <- sweep(W, 2, colSums(W), "/")
    g <- function(k) lapply(fits[rownames(W)], `[[`, k)
    v <- sc(sl_combine(W, g("S"), seq_along(times)), sl_combine(W, g("P1"), 5), sl_combine(W, g("P0"), 5))
    w <- setNames(rep(0, length(SL_LIB)), paste0("w_", SL_LIB)); w[paste0("w_", rownames(W))] <- W[, 5]
    c(v, w) }, error = function(e) NA_ROW)
  # super learner time = library full fits + cross-fitting
  do.call(rbind, c(out, list(row("superlearner", sl, el() - t0))))
}

if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  reps <- if (length(a) >= 1) as.integer(a[1]) else 90L
  cores <- if (length(a) >= 2) as.integer(a[2]) else 2L
  TUNED <- readRDS("results/tuned_v2.rds")
  grid <- prepare_grid(GRID); rownames(grid) <- NULL
  TIMES <- grid_times(grid)
  tag <- sprintf("v2_%dreps", reps)
  raw <- runsim(n = reps, grid_params = grid, sim_func = add_one, seed = 2028, num_cores = cores,
                show_progress = FALSE, backend = "fork", on_error = "warn",
                save_path = sprintf("results/add_checkpoint_%s.rds", tag), checkpoint_every = 5L)
  saveRDS(raw, sprintf("results/add_raw_%s.rds", tag))
}
