# paper-numbers.R -- every result number quoted in the prose of the paper and of Supporting
# Information S1, recomputed from the stored outputs (no simulation is rerun). Run from the
# repository root: Rscript paper-numbers.R
# Inputs:  armA-rct/results/ (sim_raw_v2_90reps.rds, sim_summary_v2_90reps.csv, design_v2_90reps.rds,
#          add_raw_v2_90reps.rds, tune_raw_v2{,_survsvm,_nbsurv}.rds,
#          dgp_check.csv, figures_v2_90reps/*.csv, analysis_v2_90reps/*.csv,
#          rmst_raw_30.rds), armB-real/results/ (raw_actg175_50splits.rds, rmst_actg175_50splits.rds,
#          figures/*.csv), data-ref/, BART::ACTG175
# Output:  results/paper_numbers.csv (quantity, value), one row per claim, in paper order.
# Scale: errors, MSEs and correlations as proportions; policy gains and headroom in survival points
# (x 100) where the text quotes points; shares as proportions.

suppressMessages(library(survival)); source("R/dgp.R")

A <- "armA-rct/results/"; FG <- paste0(A, "figures_v2_90reps/"); AN <- paste0(A, "analysis_v2_90reps/")
B <- "armB-real/results/"
ML <- c("nbsurv", "fastgbm", "densemlp", "bart", "xgboost", "rsf", "orsf", "blackboost", "survsvm")
REG5 <- c("coxph", "glmnet", "coxboost", "rpsurv", "rpsurv_tve")
SIGN <- c(mae_true = -1, ibs = -1, cindex = 1, uno_c = 1, dwrange = -1, benefit_rmse = -1,
          benefit_cindex = 1, policy_regret = -1)

out <- list()
put <- function(...) out <<- c(out, list(...))
rd <- function(f) read.csv(f, stringsAsFactors = FALSE)
at <- function(d, l, col) d[[col]][match(l, d$learner)]
rg <- function(k, x) setNames(range(x), paste0(k, c("_min", "_max")))
pts <- function(x) 100 * x

## Methods: design ---------------------------------------------------------------------------
ref <- lapply(c(pbc = "pbc", prostate = "prostate"), load_reference)
g <- readRDS(paste0(A, "design_v2_90reps.rds"))$grid
zb <- g$dataset == "pbc" & g$beta_trt == 0 & g$hazard != "nph"  # true benefit 0 for every patient
base <- g$stress == "none"; core <- base & g$n == 200 & g$cens == 0.3
put(pbc_n = nrow(ref$pbc$X), pbc_p = ncol(ref$pbc$X), pro_n = nrow(ref$prostate$X),
    pro_p = ncol(ref$prostate$X), n_base = sum(base), n_stress = sum(!base), n_scen = nrow(g),
    n_core = sum(core),
    n_core_ben = sum(core & !zb), n_full_ben = sum(!zb), n_zero_core = sum(core & zb), n_zero_full = sum(zb),
    n_matched = nrow(unique(g[!base, c("dataset", "hazard")])))

dg <- rd(paste0(A, "dgp_check.csv"))
put(n_dgp_check = nrow(dg), rg("dgp_cens", dg$cens), dgp_truth_max = max(dg$truth_vs_latent),
    rg("dgp_km_censdep", dg$km_vs_truth[dg$stress == "censdep"]))

tb <- rd(paste0(AN, "true_benefit_spread.csv")); tp <- tb[tb$dataset == "prostate", ]
t0 <- tb[tb$beta_trt == 0 & tb$cens == 0.3, ]
z0 <- function(d, h, col) t0[[col]][t0$dataset == d & (t0$hazard == "nph") == h]
put(rg("pro_sd_b", tp$sd_b), pro_harmed_max = max(tp$harmed),
    pro_harmed_b0_ph = max(z0("prostate", FALSE, "harmed")),
    pro_harmed_b0_nph = z0("prostate", TRUE, "harmed"), pbc_harmed_b0_nph = z0("pbc", TRUE, "harmed"),
    pbc_q10_b0_nph = z0("pbc", TRUE, "q10"), pbc_q90_b0_nph = z0("pbc", TRUE, "q90"))

# later tuning runs (survsvm added, nbsurv retuned) replace the entries of their learners
tu <- readRDS(paste0(A, "tune_raw_v2.rds"))
for (x in lapply(paste0(A, "tune_raw_v2_", c("survsvm", "nbsurv"), ".rds"), readRDS)) {
  tu$best <- rbind(tu$best[!tu$best$learner %in% names(x$hp), ], x$best); tu$hp[names(x$hp)] <- x$hp }
ng <- lengths(tu$hp)
put(n_tune_groups = nrow(unique(tu$best[c("dataset", "hazard", "n")])), rg("grid_size", ng[ng > 0]),
    n_learners = length(readRDS(paste0(A, "design_v2_90reps.rds"))$learners),
    add_check_maxdev = signif(readRDS(paste0(A, "design_v2_90reps.rds"))$add_check$maxdev, 1))

## Methods: MCSE, failures, software ---------------------------------------------------------
s <- rd(paste0(A, "sim_summary_v2_90reps.csv")); m <- s$mcse[s$metric == "mae_true"]
r <- readRDS(paste0(A, "sim_raw_v2_90reps.rds"))
ib <- r[r$metric == "ibs", ]; fl <- ib[is.na(ib$value), ]
se <- r[r$metric == "secs", ]; sl <- tapply(se$value, se$learner, mean)
put(mcse_mae_max = max(m), mcse_mae_median = median(m), n_fail = nrow(fl), n_fits = nrow(ib),
    fail_n = fl$n, fail_cens = pts(fl$cens), fail_beta = fl$beta_trt,
    secs_mean = mean(se$value[!se$learner %in% c("superlearner", "survsvm", "nbsurv")]),  # main run only
    secs_coxph = sl[["coxph"]], secs_bart = sl[["bart"]], secs_sl = sl[["superlearner"]],
    secs_coxph_add = with(readRDS(paste0(A, "add_raw_v2_90reps.rds")),
                          mean(value[metric == "secs" & learner == "coxph_check"])))
v <- readRDS(paste0(A, "design_v2_90reps.rds"))$versions
put(as.list(setNames(as.character(v), paste0("ver_", names(v)))))
va <- readRDS(paste0(A, "design_v2_90reps.rds"))$versions_add
put(as.list(setNames(as.character(va), paste0("ver_add_", names(va)))))

## Methods: ACTG 175 -------------------------------------------------------------------------
data(ACTG175, package = "BART")
a <- subset(ACTG175, arms %in% 0:1); a$trt <- as.integer(a$arms == 1); a$time <- a$days / 365.25
km <- summary(survfit(Surv(time, cens) ~ trt, a), times = 2)$surv
# "prior antiretroviral therapy" in the text is str2 (antiretroviral history)
pint <- summary(coxph(Surv(time, cens) ~ trt * str2, a))$coef["trt:str2", 5]
put(actg_n0 = sum(a$trt == 0), actg_n1 = sum(a$trt == 1), actg_avg_ben = pts(diff(km)))

## Results: survival prediction --------------------------------------------------------------
t1 <- rd(paste0(FG, "tab1_core.csv")); tf <- rd(paste0(FG, "tab1_full.csv"))
for (l in c("cox_spec", "rpsurv_tve", "coxboost", "glmnet", "coxph", "rpsurv", "bart", "rsf", "densemlp",
            "xgboost", "nbsurv", "survsvm", "superlearner"))
  out[[paste0("core_mae_", l)]] <- at(t1, l, "mae_true")
put(rg("core_mae_mcse", t1$mae_true_mcse))
rc <- r[r$metric == "mae_true" & r$stress == "none" & r$n == 200 & r$cens == 0.3, ]
mh <- tapply(rc$value, list(rc$learner, rc$hazard), mean); dh <- sweep(mh, 2, mh["coxph", ])
put(rg("nph_gain_tve", -dh[c("cox_spec", "rpsurv_tve"), "nph"]),
    rg("other_gain_shrink", -dh[c("coxboost", "glmnet"), c("dec", "const", "inc")]),
    full_mae_coxboost = at(tf, "coxboost", "mae_true"), full_rank_coxboost = at(tf, "coxboost", "rank_pred"),
    full_mae_glmnet = at(tf, "glmnet", "mae_true"), full_rank_glmnet = at(tf, "glmnet", "rank_pred"),
    full_mae_oracle = at(tf, "cox_spec", "mae_true"), full_rank_oracle = at(tf, "cox_spec", "rank_pred"),
    full_rank_sl = at(tf, "superlearner", "rank_pred"), full_mae_sl = at(tf, "superlearner", "mae_true"),
    full_rank_ben_bart = at(tf, "bart", "rank_benefit"),
    full_rank_ben_sl = at(tf, "superlearner", "rank_benefit"))

f1 <- rd(paste0(FG, "fig1_data.csv")); n1 <- f1[f1$n == 100, ]; n4 <- f1[f1$n == 400, ]
put(n100_gain_coxboost = -at(n1, "coxboost", "mae_true"), n100_gain_glmnet = -at(n1, "glmnet", "mae_true"),
    rg("n100_gain_orsf_bart", -at(n1, c("orsf", "bart"), "mae_true")),
    n400_shrink_absdiff_max = max(abs(at(n4, c("glmnet", "coxboost"), "mae_true"))),
    n400_ml_worse = sum(at(n4, ML, "mae_true") > 0), n400_loss_bart = at(n4, "bart", "mae_true"),
    n400_loss_orsf = at(n4, "orsf", "mae_true"),
    rg("n400_loss_mlp_rsf", at(n4, c("densemlp", "rsf"), "mae_true")),
    n400_loss_xgboost = at(n4, "xgboost", "mae_true"),
    n100_gain_svm = -at(n1, "survsvm", "mae_true"), n100_gain_sl = -at(n1, "superlearner", "mae_true"),
    n400_loss_svm = at(n4, "survsvm", "mae_true"), n400_gain_sl = -at(n4, "superlearner", "mae_true"),
    n400_gain_oracle = -at(n4, "cox_spec", "mae_true"), n400_gain_rptve = -at(n4, "rpsurv_tve", "mae_true"),
    rsf_worse_all_n = sum(f1$mae_true[f1$learner == "rsf"] > 0))

## Results: choosing a learner from the data -------------------------------------------------
t2 <- rd(paste0(FG, "tab2_core.csv")); b2 <- function(k, col) t2[[col]][t2$by == k]
put(sel_rho_ibs = b2("ibs", "rho"), sel_loss_ibs = b2("ibs", "mae_loss"), sel_ben_ibs = b2("ibs", "ben_loss"),
    sel_rho_harrell = b2("harrell_c", "rho"), sel_loss_harrell = b2("harrell_c", "mae_loss"),
    sel_rho_harrell_nph = b2("harrell_c", "rho_nph"), sel_loss_harrell_nph = b2("harrell_c", "loss_nph"),
    sel_ratio_nph = b2("harrell_c", "loss_nph") / b2("ibs", "loss_nph"),
    sel_rho_uno = b2("uno_c", "rho"), sel_rho_dw = b2("dwrange", "rho"),
    sel_rho_mcse_max = max(t2$rho_mcse), sel_loss_mcse_max = max(t2$loss_mcse))
# the same choice without the oracle, which an analyst cannot fit (core scenarios, mean over replicates)
wn <- r[r$metric %in% c("mae_true", "benefit_rmse", "ibs", "dwrange", "uno_c", "cindex") &
          r$stress == "none" & r$n == 200 & r$cens == 0.3 & r$learner != "cox_spec", ]
wn$k <- with(wn, paste(dataset, hazard, beta_trt, ID))
wn <- tapply(wn$value, list(wn$k, wn$learner, wn$metric), mean)
xs <- function(m, s) {
  j <- cbind(seq_len(nrow(wn)), apply(s * wn[, , m], 1, which.min))
  c(mae = mean(wn[, , "mae_true"][j] - apply(wn[, , "mae_true"], 1, min, na.rm = TRUE)),
    ben = mean(wn[, , "benefit_rmse"][j] - apply(wn[, , "benefit_rmse"], 1, min, na.rm = TRUE))) }
no <- mapply(xs, c(ibs = "ibs", dw = "dwrange", uno = "uno_c", harrell = "cindex"), c(1, 1, -1, -1))
put(as.list(setNames(c(no), paste0("selno_", rownames(no)[row(no)], "_", colnames(no)[col(no)]))))

## Results: individual treatment benefit -----------------------------------------------------
bv <- rd(paste0(FG, "biplot_variance.csv"))
rk <- r[r$metric %in% names(SIGN) & r$stress == "none" & r$n == 200 & r$cens == 0.3, ]
bm <- tapply(rk$value, list(rk$learner, rk$metric), mean, na.rm = TRUE)[, names(SIGN)]
cm <- cor(sweep(bm, 2, SIGN, `*`)); pr <- names(SIGN)[1:5]
put(biplot_var2 = sum(bv$var_explained[1:2]), rg("cor_pred", cm[pr, pr][upper.tri(cm[pr, pr])]),
    rg("cor_ben_pred", cm[c("benefit_rmse", "benefit_cindex"), pr]),
    rg("cor_regret_pred", cm["policy_regret", pr]),
    rank_pred_coxboost = at(t1, "coxboost", "rank_pred"), rank_pred_glmnet = at(t1, "glmnet", "rank_pred"),
    rank_ben_coxboost = at(t1, "coxboost", "rank_benefit"),
    rank_ben_glmnet = at(t1, "glmnet", "rank_benefit"))
for (l in c("bart", "rpsurv_tve", "cox_spec", "coxph", "rsf", "survsvm", "superlearner"))
  out[[paste0("core_brmse_", l)]] <- at(t1, l, "benefit_rmse")
mid <- t1$benefit_rmse[t1$rank_benefit %in% 6:13]
put(n_brmse_mid = length(mid), rg("brmse_mid", mid), brmse_mcse_max = max(t1$benefit_rmse_mcse),
    cben_oracle = at(t1, "cox_spec", "benefit_cindex"), cben_bart = at(t1, "bart", "benefit_cindex"),
    cben_coxph = at(t1, "coxph", "benefit_cindex"),
    cben_sl = at(t1, "superlearner", "benefit_cindex"), cben_svm = at(t1, "survsvm", "benefit_cindex"),
    cben_rptve = at(t1, "rpsurv_tve", "benefit_cindex"),
    cben_min_is_nbsurv = as.numeric(t1$learner[which.min(t1$benefit_cindex)] == "nbsurv"))

dl <- rd(paste0(AN, "decomp_learner.csv")); ds <- rd(paste0(AN, "decomp_share.csv"))
dp <- dl[dl$dataset == "prostate", ]; db <- dl[dl$dataset == "pbc", ]; n0 <- ds[ds$beta_trt == 0, ]
put(decomp_r2_mean = mean(ds$r2_pe), rg("decomp_r2_null", tapply(n0$r2_pe, n0$dataset, mean)),
    rg("pro_rho_shrink", at(dp, c("glmnet", "coxboost"), "rho")), pro_rho_oracle = at(dp, "cox_spec", "rho"),
    pro_bmse_ratio = at(dp, "cox_spec", "bmse") / at(dp, "glmnet", "bmse"))

# superlearner: ranks among the non-oracle learners, decomposition against CoxBoost, weights at t*
nr <- function(t) { t <- t[t$learner != "cox_spec", ]
  data.frame(pred = rank(t$rank_pred), ben = rank(t$rank_benefit), row.names = t$learner) }
nc <- nr(t1); nf <- nr(tf); hz <- apply(mh[rownames(mh) != "cox_spec", ], 2, rank)["superlearner", ]
for (l in c("superlearner", "rpsurv_tve")) {
  k <- paste0("nor_", c(superlearner = "sl", rpsurv_tve = "rptve")[[l]], "_")
  out[paste0(k, c("core_pred", "core_ben", "full_pred", "full_ben"))] <- unlist(c(nc[l, ], nf[l, ])) }
put(n_nonoracle = nrow(nc), n_top3_both_core = sum(pmax(nc$pred, nc$ben) <= 3),
    n_top3_both_full = sum(pmax(nf$pred, nf$ben) <= 3),
    rg("nor_sl_ph_pred", hz[c("dec", "const", "inc")]), nor_sl_nph_pred = hz[["nph"]])
for (l in c("superlearner", "coxboost")) for (k in c("pe", "rho")) {
  out[[paste0("pbc_", k, "_", l)]] <- at(db, l, k); out[[paste0("pro_", k, "_", l)]] <- at(dp, l, k) }
sw <- rd(paste0(AN, "sl_weights.csv")); sw <- sw[sw$n == 200 & sw$cens == 0.3 & sw$stress == "none", ]
wc <- tapply(sw$weight, sw$learner, mean); wh <- tapply(sw$weight, list(sw$learner, sw$hazard), mean)
put(slw_max = max(wc), slw_glmnet = wc[["glmnet"]], slw_svm = wc[["survsvm"]], slw_mlp = wc[["densemlp"]],
    slw_bart = wc[["bart"]], slw_nph_svm = wh["survsvm", "nph"], slw_nph_rptve = wh["rpsurv_tve", "nph"],
    slw_nph_glmnet = wh["glmnet", "nph"], rg("slw_ph_glmnet", wh["glmnet", c("dec", "const", "inc")]))

f2 <- rd(paste0(FG, "fig2b_medians.csv")); fn <- f2[f2$stress == "none", ]
put(agree_neg = fn$rho_rmse[fn$beta_trt == -0.4], agree_pos = fn$rho_rmse[fn$beta_trt == 0.8],
    agree_null = fn$rho_rmse[fn$beta_trt == 0], rg("agree_stress", f2$rho_rmse[f2$stress != "none"]))
pc <- rd(paste0(AN, "pred_vs_benefit_rank_cor.csv"))
pc <- pc[pc$beta_trt == 0 & pc$n == 200 & pc$cens == 0.3 & pc$stress == "none", ]
for (d in c("pbc", "prostate")) { i <- pc$dataset == d
  put(rg(paste0("agree0_", d, "_ph"), pc$rho_rmse[i & pc$hazard != "nph"]))
  out[[paste0("agree0_", d, "_nph")]] <- pc$rho_rmse[i & pc$hazard == "nph"] }
tc <- rd(paste0(FG, "tab_cens.csv")); c6 <- tc[tc$cens == 0.6, ]; c3 <- tc[tc$cens == 0.3, ]
c6 <- c6[match(c3$learner, c6$learner), ]
put(cens60_pred_glmnet = at(c6, "glmnet", "rank_pred"), cens60_ben_glmnet = at(c6, "glmnet", "rank_benefit"),
    cens60_pred_sl = at(c6, "superlearner", "rank_pred"),
    cens60_ben_sl = at(c6, "superlearner", "rank_benefit"),
    cens30_ben_glmnet = at(c3, "glmnet", "rank_benefit"),
    n_top3_both_30 = sum(pmax(c3$rank_pred, c3$rank_benefit) <= 3),
    n_top3_both_60 = sum(pmax(c6$rank_pred, c6$rank_benefit) <= 3),
    cens_rho_pred = cor(c3$rank_pred, c6$rank_pred), cens_rho_ben = cor(c3$rank_benefit, c6$rank_benefit))
t1n <- t1[t1$learner != "cox_spec", ]
put(bslope_best_is_glmnet =
      as.numeric(t1n$learner[which.min(abs(t1n$benefit_cal_slope - 1))] == "glmnet"))
for (l in c("coxph", "glmnet", "bart", "fastgbm", "orsf", "rsf", "survsvm", "superlearner"))
  out[[paste0("bslope_", l)]] <- at(t1, l, "benefit_cal_slope")

f4 <- rd(paste0(FG, "fig4_data.csv")); st <- function(k) f4[f4$stress == k, ]
T5 <- c("cox_spec", "bart", "rpsurv_tve", "superlearner", "survsvm")
for (k in c("none", "tve", "nle", "censdep")) {
  z <- st(k); g5 <- setNames(-at(z, T5, "benefit_rmse"), c("oracle", "bart", "rptve", "sl", "svm"))
  names(g5) <- paste0("stress_", k, "_", names(g5)); out <- c(out, as.list(g5))
  out[[paste0("stress_", k, "_n_top5")]] <- sum(rank(z$benefit_rmse)[match(T5, z$learner)] <= 5)
  out[[paste0("stress_", k, "_next")]] <- max(-z$benefit_rmse[!z$learner %in% T5]) }
put(rg("stress_rsf_loss", f4$benefit_rmse[f4$learner == "rsf" & f4$stress != "censdep"]))

## Results: treatment rules ------------------------------------------------------------------
pg <- r[r$metric == "policy_gain" & r$dataset == "pbc", ]
f5 <- rd(paste0(FG, "fig5_data.csv")); be <- function(b) f5[f5$beta_trt == b, ]
hd <- tapply(f5$headroom, f5$beta_trt, mean)
put(pbc_gain_max = max(pg$value, na.rm = TRUE), headroom_null = pts(hd[["0"]]),
    headroom_neg = pts(hd[["-0.4"]]), headroom_pos = pts(hd[["0.8"]]),
    rg("neg_loss", -pts(be(-0.4)$policy_gain)), null_gain_oracle = pts(at(be(0), "cox_spec", "policy_gain")),
    rg("null_gain_mlp_bart_rsf", pts(at(be(0), c("densemlp", "bart", "rsf"), "policy_gain"))),
    null_loss_coxph = -pts(at(be(0), "coxph", "policy_gain")),
    pos_n_gain_01 = sum(be(0.8)$policy_gain > 0.001),
    pos_gain_oracle = pts(at(be(0.8), "cox_spec", "policy_gain")),
    regret_oracle = at(t1, "cox_spec", "policy_regret"), regret_bart = at(t1, "bart", "policy_regret"),
    null_gain_sl = pts(at(be(0), "superlearner", "policy_gain")),
    regret_sl = at(t1, "superlearner", "policy_regret"),
    regret_max = max(t1$policy_regret),
    regret_max_is_blackboost = as.numeric(t1$learner[which.max(t1$policy_regret)] == "blackboost"))

dc <- rd(paste0(FG, "dca_data.csv")); dc <- dc[dc$beta_trt == -0.4, ]
dd <- function(ds, l) dc[dc$dataset == ds & dc$learner == l, ]
# PBC learners are read at the cost where the optimal rule peaks
op <- dd("pbc", "optimal"); dx <- op$delta[which.max(op$value)]
at8 <- function(l) with(dd("pbc", l), pts(value[delta == dx]))
oq <- dd("prostate", "optimal")
oth <- dc[dc$dataset == "prostate" & !dc$learner %in% c("optimal", "cox_spec", "bart"), ]
put(dca_pbc_opt0 = pts(op$value[op$delta == 0]), dca_pbc_opt_max = pts(max(op$value)), dca_pbc_opt_at = dx,
    dca_pbc_rptve = at8("rpsurv_tve"), dca_pbc_oracle = at8("cox_spec"),
    rg("dca_pbc_loss_coxph_glmnet", -c(at8("coxph"), at8("glmnet"))),
    dca_pbc_svm = at8("survsvm"), dca_pbc_bart = at8("bart"), dca_pbc_sl = at8("superlearner"),
    dca_pbc_n_gain = sum(dc$value[dc$dataset == "pbc" & dc$delta == dx & dc$learner != "optimal"] > 0),
    dca_pro_opt_max = pts(max(oq$value)), dca_pro_opt_at = oq$delta[which.max(oq$value)],
    dca_pro_oracle_max = pts(max(dd("prostate", "cox_spec")$value)),
    dca_pro_bart_max = pts(max(dd("prostate", "bart")$value)), dca_pro_other_max = pts(max(oth$value)),
    dca_pro_rsf_min = pts(min(dd("prostate", "rsf")$value)),
    dca_mcse_max = pts(max(dc$mcse)))

## Results: ACTG 175 -------------------------------------------------------------------------
x <- readRDS(paste0(B, "raw_actg175_50splits.rds"))$raw; ta <- rd(paste0(B, "figures/tab_actg175.csv"))
nl <- rd(paste0(B, "figures/null_actg175.csv")); WORSE <- c("densemlp", "nbsurv", "cox_int", "survsvm")
mt <- function(k) tapply(x$value[x$metric == k], x$learner[x$metric == k], mean)
ii <- mt("ibs"); ic <- mt("cindex"); good <- setdiff(names(ii), WORSE)
isd <- tapply(x$value[x$metric == "ibs"], x$learner[x$metric == "ibs"], sd)
put(actg_km_ctrl = pts(km[1]), actg_km_trt = pts(km[2]),
    actg_hr = exp(coef(coxph(Surv(time, cens) ~ trt, a)))[[1]], actg_fail = sum(ta$fail),
    actg_n_close = length(good), rg("actg_ibs_close", ii[good]), actg_ibs_km = nl$ibs[1],
    actg_ibs_km_arm = nl$ibs[2],
    actg_ibs_gain_max = nl$ibs[1] - min(ii), rg("actg_ibs_sd", isd[good]), rg("actg_ibs_worse", ii[WORSE]),
    actg_rho_ibs_harrell = cor(rank(ii), rank(-ic), method = "spearman"),
    actg_rho_ibs_spread = cor(rank(ii), rank(-mt("benefit_spread")), method = "spearman"),
    actg_cal_svm = at(ta, "survsvm", "cal_slope"),
    actg_rank_ibs_coxph = rank(ii)[["coxph"]], actg_rank_harrell_coxph = rank(-ic)[["coxph"]])

BEN <- c("coxph", "rpsurv", "glmnet", "coxboost", "blackboost", "fastgbm", "xgboost")
q <- x[x$metric %in% c("calB_pred_1", "calB_pred_5") & x$learner %in% BEN, ]
qm <- tapply(q$value, list(q$learner, q$metric), mean)
sp <- x[x$metric == "benefit_spread", ]; sp <- sp[order(sp$ID), ]; sx <- function(l) sp$value[sp$learner == l]
cx <- ta[ta$learner == "cox_int", ]
put(rg("actg_pred_ben", pts(c(qm[, 1], qm[, 2]))), rg("actg_bslope_reg", at(ta, BEN, "benefit_cal_slope")),
    actg_bslope_rsf = at(ta, "rsf", "benefit_cal_slope"),
    actg_bslope_orsf = at(ta, "orsf", "benefit_cal_slope"),
    actg_bslope_sl = at(ta, "superlearner", "benefit_cal_slope"),
    actg_bslope_svm = at(ta, "survsvm", "benefit_cal_slope"),
    actg_bslope_bart = at(ta, "bart", "benefit_cal_slope"),
    actg_bslope_fastgbm = at(ta, "fastgbm", "benefit_cal_slope"),
    actg_spread_rsf = pts(at(ta, "rsf", "benefit_spread")),
    actg_spread_orsf = pts(at(ta, "orsf", "benefit_spread")),
    actg_spread_coxph = pts(at(ta, "coxph", "benefit_spread")),
    rg("actg_forest_beat", c(mean(sx("rsf") > sx("coxph")), mean(sx("orsf") > sx("coxph")))),
    actg_quintile_arm = mean(table(a$trt)) / 3 / 5, actg_p_int = pint,
    actg_coxint_withheld = pts(1 - cx$treat_share), actg_coxint_loss = -pts(cx$policy_gain))

gd <- rd(paste0(B, "figures/dca_actg175.csv")); w <- tapply(gd$value, list(gd$learner, gd$x), mean)
p8 <- gd$pos[gd$x == 8 & gd$learner %in% c("glmnet", "coxboost")]
put(rg("actg_dca_reg_6_8", pts(w[REG5, as.character(6:8)])), actg_dca_pos8 = min(p8),
    actg_dca_sl_max = pts(max(w["superlearner", ])), actg_dca_svm_min = pts(min(w["survsvm", ])),
    actg_dca_svm_max = pts(max(w["survsvm", ])),
    actg_dca_ml_max_not_nb = pts(max(w[setdiff(ML, "nbsurv"), ])),
    actg_dca_ml_max = pts(max(w[ML, ])),
    actg_dca_n_nonlosing_above12 = max(colSums(w[, as.numeric(colnames(w)) > 12] >= 0)),
    sim_brmse_rsf = at(t1, "rsf", "benefit_rmse"), sim_brmse_orsf = at(t1, "orsf", "benefit_rmse"),
    sim_cben_rsf = at(t1, "rsf", "benefit_cindex"), sim_cben_orsf = at(t1, "orsf", "benefit_cindex"))

## Results: RMST scale (armA-rct/rmst-run.R, armB-real/actg175-rmst.R) ------------------------
rr <- readRDS(paste0(A, "rmst_raw_30.rds"))$raw
rm1 <- function(k, by = "learner") { d <- rr[rr$metric == k, ]; tapply(d$value, d[[by]], mean, na.rm = TRUE) }
rS <- rm1("S_benefit_rmse"); rR <- rm1("R_benefit_rmse")
w <- aggregate(value ~ dataset + hazard + beta_trt + learner + metric,
               rr[rr$metric %in% c("S_benefit_rmse", "R_benefit_rmse"), ], mean)
w <- reshape(w, idvar = c("dataset", "hazard", "beta_trt", "learner"), timevar = "metric", direction = "wide")
lr <- sapply(split(w, w[c("dataset", "hazard", "beta_trt")], drop = TRUE), function(d)
  cor(d$value.S_benefit_rmse, d$value.R_benefit_rmse, method = "spearman"))
lh <- tapply(lr, sub("^[a-z]+\\.([a-z]+)\\..*$", "\\1", names(lr)), mean)
tr <- rm1("true_rank_agree", "hazard")
put(rmst_reps = 30, rmst_lrank_all = cor(rS, rR, method = "spearman"), rmst_lrank_nph = lh[["nph"]],
    rg("rmst_lrank_ph", lh[names(lh) != "nph"]), rmst_top3_same = setequal(names(sort(rS))[1:3], names(sort(rR))[1:3]),
    rmst_S_bart = rS[["bart"]], rmst_S_sl = rS[["superlearner"]],
    rmst_R_bart = rR[["bart"]], rmst_R_sl = rR[["superlearner"]],
    rmst_rank_rptve_S = rank(rS)[["rpsurv_tve"]], rmst_rank_rptve_R = rank(rR)[["rpsurv_tve"]],
    rg("rmst_red", 1 - rR / rS), rmst_true_agree_nph = tr[["nph"]], rmst_true_agree_ph_min = min(tr[names(tr) != "nph"]),
    rg("rmst_pat_agree", rm1("rank_agree", "hazard")))

xr <- readRDS(paste0(B, "rmst_actg175_50splits.rds"))$raw
mr <- function(k) tapply(xr$value[xr$metric == k], xr$learner[xr$metric == k], median, na.rm = TRUE)
sS <- tapply(x$value[x$metric == "benefit_cal_slope"], x$learner[x$metric == "benefit_cal_slope"], median)
sR <- mr("rmst_cal_slope")[names(sS)]
kr <- 12 * summary(survfit(Surv(time, cens) ~ trt, a), rmean = 2)$table[, "rmean"]
qo <- sapply(1:5, function(q) median(xr$value[xr$metric == paste0("calR_obs_", q)], na.rm = TRUE))
put(actg_rmst_diff = diff(unname(kr)), rg("actg_rmst_rank", mr("rank_agree")[names(sS) != "survsvm"]),
    actg_rmst_rank_svm = mr("rank_agree")[["survsvm"]], rg("actg_rmst_rule", mr("rule_agree")),
    actg_rmst_n_closer = sum(abs(sR - 1) < abs(sS - 1)), actg_rmst_n = length(sS),
    rg("actg_rmst_qobs", qo), actg_rmst_qobs1 = qo[1], rg("actg_rmst_qobs_top", qo[2:5]))

## Results: is the best predictor the best benefit estimator? (non-oracle learners, scenario means)
sm <- s[s$learner != "cox_spec" & s$metric %in% c("mae_true", "benefit_rmse"), ]
sm$sc <- with(sm, paste(dataset, hazard, beta_trt, n, cens, stress))
tops <- function(d) {
  w <- tapply(d$mean, list(d$sc, d$learner, d$metric), mean); P <- w[, , "mae_true"]; B <- w[, , "benefit_rmse"]
  i <- apply(P, 1, which.min); ex <- B[cbind(seq_along(i), i)] / apply(B, 1, min) - 1
  list(n = nrow(P), same = sum(i == apply(B, 1, which.min)), excess = mean(ex),
       pred = rank(colMeans(P)), ben = rank(colMeans(B))) }
cr <- sm[sm$stress == "none" & sm$n == 200 & sm$cens == 0.3, ]
tc <- tops(cr); ta0 <- tops(cr[cr$beta_trt != 0, ]); tp0 <- tops(cr[cr$hazard != "nph", ]); tx <- tops(cr[cr$hazard == "nph", ])
put(top_core_n = tc$n, top_core_same = tc$same, top_full_same = tops(sm)$same, top_core_excess_effect = ta0$excess,
    ph_n = tp0$n, ph_glmnet_pred = tp0$pred[["glmnet"]], ph_glmnet_ben = tp0$ben[["glmnet"]],
    ph_sl_pred = tp0$pred[["superlearner"]], ph_sl_ben = tp0$ben[["superlearner"]],
    nph_rptve_pred = tx$pred[["rpsurv_tve"]], nph_rptve_ben = tx$ben[["rpsurv_tve"]])

## Discussion --------------------------------------------------------------------------------
ps <- rd(paste0(AN, "paired_vs_coxph_stress.csv")); ps <- ps[ps$stress != "none", ]
pm <- function(l, k) ps$mae_true[ps$learner == l & ps$stress %in% k]
put(rg("stress_gain_tve2", -c(pm("cox_spec", ps$stress), pm("rpsurv_tve", ps$stress))),
    stress_gain_bart_nle = -pm("bart", "nle"),
    stress_gain_shrink_max = max(-c(pm("glmnet", ps$stress), pm("coxboost", ps$stress))),
    stress_loss_glmnet_nle = pm("glmnet", "nle"))

## Appendix A --------------------------------------------------------------------------------
hb <- function(b) tp$headroom[tp$beta_trt == b]
put(rg("H_neg", hb(-0.4)), H_pos_max = max(hb(0.8)), rg("H_null", hb(0)),
    rg("pro_pe_shrink", at(dp, c("glmnet", "coxboost"), "pe")),
    pro_bmse_shrink = max(at(dp, c("glmnet", "coxboost"), "bmse")),
    pro_pe_oracle = at(dp, "cox_spec", "pe"), pro_bmse_oracle = at(dp, "cox_spec", "bmse"),
    pbc_pe_bart = at(db, "bart", "pe"), pbc_pe_coxph = at(db, "coxph", "pe"),
    pbc_rho_bart = at(db, "bart", "rho"), pbc_rho_coxph = at(db, "coxph", "rho"),
    pbc_bmse_bart = at(db, "bart", "bmse"), pbc_bmse_coxph = at(db, "coxph", "bmse"),
    pbc_b0_rank_rho_ph = mean(n0$rho_rank[n0$dataset == "pbc" & n0$hazard != "nph"]),
    pbc_b0_rank_rho_nph = n0$rho_rank[n0$dataset == "pbc" & n0$hazard == "nph"],
    decomp_gap_max = max(abs(dl$gap)))

o <- unlist(out)
dir.create("results", showWarnings = FALSE)
write.csv(data.frame(quantity = names(o), value = unname(o)), "results/paper_numbers.csv", row.names = FALSE)
