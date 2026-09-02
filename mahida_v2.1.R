# MAIHDA Estimation for HPC
# ====================================================================================
# CHANGE FROM v0.13:
#   School year (grade) is now included as a fixed-effect covariate in Model 2 and
#   Model 3, entered as a FACTOR (5 levels, reference = Year 7). 
#
# # Model 1 (null) is unchanged: outcome ~ (1 | stratum).
#   Model 2: outcome ~ year + gradef + (1 | stratum) + (1 | schoolid_anonymous)
#   Model 3: outcome ~ gender2 + ethnicity_5 + fas2_tertile + year + gradef +
#                      (1 | stratum) + (1 | schoolid_anonymous)
#
#   Model 2 fixed effects are now pooled and written out in full
#   (step5_pooled_fixed_effects_modelA.csv).
#
#   Interaction-effect (and stratum-prevalence) confidence intervals continue to be
#   obtained by SIMULATION via merTools::REsim: for each
#   imputation, REsim(modelB, n.sims = N_SIMS) gives, per stratum, the simulated
#   random-intercept mean and SD. 
#
# 
# ====================================================================================

# ── 1. Setup & Packages ──
user_lib <- file.path(Sys.getenv("HOME"), "R_libs")
if (!dir.exists(user_lib)) dir.create(user_lib, recursive = TRUE)
.libPaths(c(user_lib, .libPaths()))

pkgs <- c("lme4", "mice", "Metrics", "parallel", "dplyr", "haven", "merTools")
new_pkgs <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new_pkgs) > 0) {
  install.packages(new_pkgs, lib = user_lib, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(lme4)
  library(mice)
  library(Metrics)
  library(parallel)
  library(dplyr)
  library(haven)
  library(merTools)
})

# ── 2. Resource Management ──
Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")
Sys.setenv(OPENBLAS_NUM_THREADS = "1")

N_CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "10"))
cat(sprintf("Using %d cores for parallel estimation\n", N_CORES))

# ── 3. Configuration ──
BASEDIR  <- "/shared/home1/c.wppjw/SHRN/Gambling maihda"
DATADIR  <- file.path(BASEDIR, "Data")
V12DIR   <- file.path(BASEDIR, "Output", "v0.12")
OUTDIR   <- file.path(BASEDIR, "Output", "v0.15")   # NEW folder (grade-adjusted)
IMP_PATH <- file.path(V12DIR, "mice_object_m30.rds")

N_SIMS <- 1000          # REsim draws per imputation (matches cc_maihda_analysis.R)
set.seed(12345)         # reproducibility of the simulation

if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

out_ever   <- file.path(OUTDIR, "gamble_ever")
out_online <- file.path(OUTDIR, "gamble_online")
if (!dir.exists(out_ever))   dir.create(out_ever, recursive = TRUE)
if (!dir.exists(out_online)) dir.create(out_online, recursive = TRUE)

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
sigma2_e <- pi^2 / 3

t0 <- Sys.time()

# ── 4. Load mice object ──
cat("Loading mice object from v0.12...\n")
mice_obj <- readRDS(IMP_PATH)
m_imps <- mice_obj$m
dat_orig <- mice_obj$data
N_full <- nrow(dat_orig)
cat(sprintf("Loaded: %d imputations, N = %d\n", m_imps, N_full))

# ── 5. Identify bet98/bet99 respondents from source data ──
cat("Identifying bet98/bet99 respondents from source data...\n")
src <- read_dta(file.path(DATADIR, "Gambling_JW_2023_25 source data.dta"))
src <- as.data.frame(src)
src$year <- as.numeric(src$year)
src$grade <- as.numeric(src$grade)
src <- src[(src$year == 2025 & src$grade >= 7 & src$grade <= 11) |
           (src$year == 2023 & src$grade >= 10 & src$grade <= 11), ]

bet98_flag <- src$bet98 == 1
bet99_flag <- src$bet99 == 1
bet98_flag[is.na(bet98_flag)] <- FALSE
bet99_flag[is.na(bet99_flag)] <- FALSE
outcome_missing <- bet98_flag | bet99_flag

n_delete <- sum(outcome_missing)
n_keep   <- sum(!outcome_missing)
cat(sprintf("Cases to DELETE (bet98/bet99): %d\n", n_delete))
cat(sprintf("Cases to KEEP (observed outcomes): %d\n", n_keep))

keep_rows <- which(!outcome_missing)

# ── 6. Prepare imputed datasets with MID deletion ──
cat("Extracting imputed datasets and applying MID deletion...\n")
imp_datasets <- lapply(seq_len(m_imps), function(i) {
  d <- complete(mice_obj, i)

  d$fas2_tertile <- factor(d$fas2_tertile, ordered = FALSE)

  # School year (grade) as a factor; complete data, reference = Year 7.
  # Present in the v0.12 mice object as a non-imputed predictor.
  if (!"grade" %in% names(d)) d$grade <- dat_orig$grade
  d$gradef <- factor(d$grade)

  d$stratum <- as.integer(as.numeric(d$gender2))     * 100 +
               as.integer(as.numeric(d$ethnicity_5))  * 10  +
               as.integer(as.numeric(d$fas2_tertile))
  d$stratum <- factor(d$stratum)

  if (!"schoolid_anonymous" %in% names(d)) {
    d$schoolid_anonymous <- dat_orig$schoolid_anonymous
  }
  d$schoolid_anonymous <- factor(d$schoolid_anonymous)

  d$gender2      <- relevel(d$gender2,      ref = "Girl")
  d$ethnicity_5  <- relevel(d$ethnicity_5,  ref = "White British")
  d$fas2_tertile <- relevel(d$fas2_tertile, ref = "High")

  # MID: delete cases where outcome was originally missing
  d <- d[keep_rows, ]
  d$schoolid_anonymous <- droplevels(d$schoolid_anonymous)
  d$gradef <- droplevels(d$gradef)

  d
})

N_analysis <- nrow(imp_datasets[[1]])
n_schools  <- nlevels(imp_datasets[[1]]$schoolid_anonymous)
n_strata   <- nlevels(imp_datasets[[1]]$stratum)
cat(sprintf("Analysis N = %d, Schools = %d, Strata = %d\n", N_analysis, n_schools, n_strata))

cat("\nSurvey year x school year (analysis sample, imputation 1):\n")
print(table(imp_datasets[[1]]$year, imp_datasets[[1]]$gradef))
cat(sprintf("School year factor levels: %s (reference = Year %s)\n\n",
            paste(levels(imp_datasets[[1]]$gradef), collapse = ", "),
            levels(imp_datasets[[1]]$gradef)[1]))

# ── 6b. Write imputed long file for Table 1 (built downstream on the cluster) ──
cat("Writing imputed_dataset_m30_long.csv for Table 1...\n")
imputed_long <- complete(mice_obj, action = "long", include = TRUE)
write.csv(imputed_long, file.path(OUTDIR, "imputed_dataset_m30_long.csv"),
          row.names = FALSE)
rm(imputed_long); gc()
cat("Done.\n")

# ── 7. Model fitting function ──
fit_one_imp <- function(dat_imp, outcome_var, imp_id) {

  dat_imp$outcome <- dat_imp[[outcome_var]]

  # Model 1 (null): intercept + stratum RE only
  model1 <- glmer(outcome ~ (1 | stratum),
                  data = dat_imp, family = binomial, control = ctrl)
  vc_1 <- as.data.frame(VarCorr(model1))
  sigma2_stratum_1 <- vc_1$vcov[vc_1$grp == "stratum"]
  fe_1 <- summary(model1)$coefficients

  # Model A (Model 2): year + school year + stratum RE + school RE
  modelA <- glmer(outcome ~ year + gradef + (1 | stratum) + (1 | schoolid_anonymous),
                  data = dat_imp, family = binomial, control = ctrl)
  vc_A <- as.data.frame(VarCorr(modelA))
  sigma2_stratum_A <- vc_A$vcov[vc_A$grp == "stratum"]
  sigma2_school_A  <- vc_A$vcov[vc_A$grp == "schoolid_anonymous"]
  vpc_stratum_A <- sigma2_stratum_A / (sigma2_stratum_A + sigma2_school_A + sigma2_e)
  vpc_school_A  <- sigma2_school_A  / (sigma2_stratum_A + sigma2_school_A + sigma2_e)
  pwgm <- mean(predict(modelA, type = "response", re.form = NA))
  fe_A <- summary(modelA)$coefficients

  # Full Model 2 fixed-effect table (year + school year), so Table 2 can report
  # school-year odds ratios in the Model 2 column as well as Model 3.
  ci_wald_A <- confint(modelA, parm = "beta_", method = "Wald")
  fixed_effects_A <- data.frame(
    term     = rownames(fe_A),
    estimate = fe_A[, "Estimate"],
    se       = fe_A[, "Std. Error"],
    z        = fe_A[, "z value"],
    p        = fe_A[, "Pr(>|z|)"],
    ci_lower = ci_wald_A[, 1],
    ci_upper = ci_wald_A[, 2],
    OR       = exp(fe_A[, "Estimate"]),
    OR_lower = exp(ci_wald_A[, 1]),
    OR_upper = exp(ci_wald_A[, 2]),
    row.names = NULL
  )

  dat_imp$logit_stratum_A <- predict(modelA, type = "link", re.form = ~(1 | stratum))
  stratum_preds_A <- dat_imp %>%
    group_by(stratum) %>%
    summarise(logit_pred_A = mean(logit_stratum_A),
              prob_pred_A  = plogis(mean(logit_stratum_A)),
              .groups = "drop")

  # Model B (Model 3): additive main effects + year + school year + stratum and school REs
  modelB <- glmer(outcome ~ gender2 + ethnicity_5 + fas2_tertile + year + gradef +
                    (1 | stratum) + (1 | schoolid_anonymous),
                  data = dat_imp, family = binomial, control = ctrl)

  fe_summ <- summary(modelB)$coefficients
  ci_wald <- confint(modelB, parm = "beta_", method = "Wald")

  fixed_effects <- data.frame(
    term     = rownames(fe_summ),
    estimate = fe_summ[, "Estimate"],
    se       = fe_summ[, "Std. Error"],
    z        = fe_summ[, "z value"],
    p        = fe_summ[, "Pr(>|z|)"],
    ci_lower = ci_wald[, 1],
    ci_upper = ci_wald[, 2],
    OR       = exp(fe_summ[, "Estimate"]),
    OR_lower = exp(ci_wald[, 1]),
    OR_upper = exp(ci_wald[, 2]),
    row.names = NULL
  )

  vc_B <- as.data.frame(VarCorr(modelB))
  sigma2_stratum_B <- vc_B$vcov[vc_B$grp == "stratum"]
  sigma2_school_B  <- vc_B$vcov[vc_B$grp == "schoolid_anonymous"]
  vpc_stratum_B <- sigma2_stratum_B / (sigma2_stratum_B + sigma2_school_B + sigma2_e)
  vpc_school_B  <- sigma2_school_B  / (sigma2_stratum_B + sigma2_school_B + sigma2_e)
  pcv_1A <- (sigma2_stratum_1 - sigma2_stratum_A) / sigma2_stratum_1
  pcv_AB <- (sigma2_stratum_A - sigma2_stratum_B) / sigma2_stratum_A

  pred_full  <- predict(modelB, type = "response")
  pred_fixed <- plogis(model.matrix(modelB) %*% fixef(modelB))
  auc_full   <- auc(dat_imp$outcome, pred_full)
  auc_fixed  <- auc(dat_imp$outcome, as.numeric(pred_fixed))

  # Stratum predictions (Model B)
  dat_imp$logit_stratum_B <- predict(modelB, type = "link", re.form = ~(1 | stratum))
  dat_imp$logit_fixed_B   <- as.numeric(predict(modelB, type = "link", re.form = NA))

  stratum_preds <- dat_imp %>%
    group_by(stratum) %>%
    summarise(
      gender2      = first(gender2),
      ethnicity_5  = first(ethnicity_5),
      fas2_tertile = first(fas2_tertile),
      strataN      = n(),
      obs_mean     = mean(outcome),
      logit_pred_B  = mean(logit_stratum_B),
      logit_fixed_B = mean(logit_fixed_B),
      .groups = "drop"
    )

  stratum_preds$prob_pred_B  <- plogis(stratum_preds$logit_pred_B)
  stratum_preds$prob_fixed_B <- plogis(stratum_preds$logit_fixed_B)
  # BLUP of the stratum random intercept = logit_pred - logit_fixed
  stratum_preds$re_B <- stratum_preds$logit_pred_B - stratum_preds$logit_fixed_B

  # ── REsim: simulated SD of each stratum random intercept (merTools) ──
  re_sim  <- REsim(modelB, n.sims = N_SIMS)
  re_str  <- re_sim[re_sim$groupFctr == "stratum" & re_sim$term == "(Intercept)", ]
  midx    <- match(as.character(stratum_preds$stratum), as.character(re_str$groupID))
  stratum_preds$re_sd <- re_str$sd[midx]

  stratum_preds <- merge(stratum_preds, stratum_preds_A, by = "stratum")

  list(
    fixed_effects    = fixed_effects,
    fixed_effects_A  = fixed_effects_A,
    sigma2_stratum_1 = sigma2_stratum_1,
    vpc_stratum_1    = sigma2_stratum_1 / (sigma2_stratum_1 + sigma2_e),
    intercept_1      = fe_1[1, "Estimate"],
    intercept_1_se   = fe_1[1, "Std. Error"],
    sigma2_stratum_A = sigma2_stratum_A,
    sigma2_school_A  = sigma2_school_A,
    vpc_stratum_A    = vpc_stratum_A,
    vpc_school_A     = vpc_school_A,
    sigma2_stratum_B = sigma2_stratum_B,
    sigma2_school_B  = sigma2_school_B,
    vpc_stratum_B    = vpc_stratum_B,
    vpc_school_B     = vpc_school_B,
    pcv_1A           = pcv_1A,
    pcv_AB           = pcv_AB,
    auc_full         = auc_full,
    auc_fixed        = auc_fixed,
    pwgm             = pwgm,
    intercept_A      = fe_A["(Intercept)", "Estimate"],
    intercept_A_se   = fe_A["(Intercept)", "Std. Error"],
    year_coef_A      = fe_A["year2025", "Estimate"],
    year_coef_A_se   = fe_A["year2025", "Std. Error"],
    stratum_preds    = stratum_preds,
    conv_A           = length(modelA@optinfo$conv$lme4$messages) > 0,
    conv_B           = length(modelB@optinfo$conv$lme4$messages) > 0
  )
}

# ── 8. Run models in parallel ──
run_parallel_estimation <- function(outcome_var, outcome_label) {
  cat(sprintf("\n====== %s ======\n", outcome_label))
  cat(sprintf("Fitting 3 models x %d imputations in parallel (%d cores), N = %d per imp...\n",
              m_imps, N_CORES, N_analysis))

  t_out <- Sys.time()

  results <- mclapply(seq_len(m_imps), function(i) {
    cat(sprintf("  Starting imp %d [%s]...\n", i, outcome_var))
    res <- fit_one_imp(imp_datasets[[i]], outcome_var, i)
    cat(sprintf("  Completed imp %d [%s]\n", i, outcome_var))
    res
  }, mc.cores = N_CORES)

  errors <- sapply(results, function(r) inherits(r, "try-error") || is.null(r))
  if (any(errors)) {
    cat(sprintf("WARNING: %d imputations failed for %s\n", sum(errors), outcome_var))
    results <- results[!errors]
  }

  elapsed <- as.numeric(difftime(Sys.time(), t_out, units = "mins"))
  cat(sprintf("%s estimation done in %.1f minutes\n", outcome_label, elapsed))

  results
}

results_ever   <- run_parallel_estimation("gambleever", "Ever gambled")
results_online <- run_parallel_estimation("onlinegambling", "Online gambling")

saveRDS(results_ever,   file.path(out_ever, "per_imputation_results.rds"))
saveRDS(results_online, file.path(out_online, "per_imputation_results.rds"))

# ── 9. Pool with Rubin's rules (scalars / fixed effects) + simulation (strata) ──
cat("\n══════════════════════════════════════════════════════════════════════\n")
cat("  POOLING (MID): Rubin for fixed effects / VPC / PCV; REsim simulation for strata\n")
cat("══════════════════════════════════════════════════════════════════════\n\n")

rubins_rules <- function(estimates, within_vars = NULL, m = length(estimates)) {
  qbar <- mean(estimates)
  B    <- var(estimates)
  Wbar <- if (!is.null(within_vars)) mean(within_vars) else 0
  T_total <- Wbar + (1 + 1 / m) * B
  se      <- sqrt(T_total)
  if (Wbar > 0) {
    r  <- (1 + 1 / m) * B / Wbar
    df <- (m - 1) * (1 + 1 / r)^2
  } else {
    df <- m - 1
  }
  ci_lower <- qbar - qt(0.975, df) * se
  ci_upper <- qbar + qt(0.975, df) * se
  data.frame(estimate = qbar, se = se, ci_lower = ci_lower, ci_upper = ci_upper,
             B = B, W = Wbar, df = df)
}

# Helper: pull a per-stratum vector across imputations
grab <- function(results, s, field) {
  sapply(results, function(r) {
    idx <- which(r$stratum_preds$stratum == s)
    if (length(idx) == 1) r$stratum_preds[[field]][idx] else NA_real_
  })
}

pool_outcome <- function(results, outcome_label, out_dir) {

  cat(sprintf("\n── Pooling: %s ──\n", outcome_label))
  m <- length(results)

  # Pool fixed effects — Rubin's rules (applied to Model 3 and to Model 2)
  pool_fixed <- function(field) {
    fe_terms <- results[[1]][[field]]$term
    n_terms  <- length(fe_terms)
    out <- data.frame(term = fe_terms, stringsAsFactors = FALSE)
    for (i in seq_len(n_terms)) {
      ests <- sapply(results, function(r) r[[field]]$estimate[i])
      ses  <- sapply(results, function(r) r[[field]]$se[i])
      rr   <- rubins_rules(ests, within_vars = ses^2)
      out$estimate[i]  <- rr$estimate
      out$se[i]        <- rr$se
      out$ci_lower[i]  <- rr$ci_lower
      out$ci_upper[i]  <- rr$ci_upper
      out$OR[i]        <- exp(rr$estimate)
      out$OR_lower[i]  <- exp(rr$ci_lower)
      out$OR_upper[i]  <- exp(rr$ci_upper)
      out$df[i]        <- rr$df
      out$p[i]         <- 2 * pt(-abs(rr$estimate / rr$se), df = rr$df)
    }
    out
  }

  pooled_fe   <- pool_fixed("fixed_effects")     # Model 3
  pooled_fe_A <- pool_fixed("fixed_effects_A")   # Model 2 (year + school year)

  cat("Pooled fixed effects (Model 3):\n")
  print(pooled_fe[, c("term", "OR", "OR_lower", "OR_upper", "p")], row.names = FALSE)
  write.csv(pooled_fe, file.path(out_dir, "step5_pooled_fixed_effects.csv"),
            row.names = FALSE)

  cat("\nPooled fixed effects (Model 2):\n")
  print(pooled_fe_A[, c("term", "OR", "OR_lower", "OR_upper", "p")], row.names = FALSE)
  write.csv(pooled_fe_A, file.path(out_dir, "step5_pooled_fixed_effects_modelA.csv"),
            row.names = FALSE)

  # Pool scalars — Rubin's rules
  pool_scalar <- function(field) {
    vals <- sapply(results, function(r) r[[field]])
    rubins_rules(vals)
  }
  pool_scalar_se <- function(field_est, field_se) {
    ests <- sapply(results, function(r) r[[field_est]])
    ses  <- sapply(results, function(r) r[[field_se]])
    rubins_rules(ests, within_vars = ses^2)
  }

  scalar_fields <- c("sigma2_stratum_1", "vpc_stratum_1",
                     "sigma2_stratum_A", "sigma2_school_A",
                     "sigma2_stratum_B", "sigma2_school_B",
                     "vpc_stratum_A", "vpc_school_A",
                     "vpc_stratum_B", "vpc_school_B",
                     "pcv_1A", "pcv_AB",
                     "auc_full", "auc_fixed", "pwgm")

  pooled_scalars <- data.frame(statistic = scalar_fields, stringsAsFactors = FALSE)
  for (i in seq_along(scalar_fields)) {
    rr <- pool_scalar(scalar_fields[i])
    pooled_scalars$estimate[i]  <- rr$estimate
    pooled_scalars$se[i]        <- rr$se
    pooled_scalars$ci_lower[i]  <- rr$ci_lower
    pooled_scalars$ci_upper[i]  <- rr$ci_upper
  }

  rr_int1 <- pool_scalar_se("intercept_1", "intercept_1_se")
  rr_intA <- pool_scalar_se("intercept_A", "intercept_A_se")
  rr_yrA  <- pool_scalar_se("year_coef_A", "year_coef_A_se")

  pooled_scalars <- rbind(pooled_scalars,
    data.frame(statistic = c("intercept_1_logodds", "intercept_A_logodds", "year_coef_A_logodds"),
               estimate = c(rr_int1$estimate, rr_intA$estimate, rr_yrA$estimate),
               se = c(rr_int1$se, rr_intA$se, rr_yrA$se),
               ci_lower = c(rr_int1$ci_lower, rr_intA$ci_lower, rr_yrA$ci_lower),
               ci_upper = c(rr_int1$ci_upper, rr_intA$ci_upper, rr_yrA$ci_upper)))

  pooled_scalars <- rbind(pooled_scalars,
    data.frame(statistic = "sigma2_e_latent",
               estimate = sigma2_e, se = 0, ci_lower = sigma2_e, ci_upper = sigma2_e))

  cat("\nPooled summary statistics:\n")
  print(pooled_scalars[, c("statistic", "estimate", "se")], row.names = FALSE)
  write.csv(pooled_scalars, file.path(out_dir, "step5_pooled_fit_statistics.csv"),
            row.names = FALSE)

  # ── Pool stratum-level effects via STACKED REsim simulation ──
  cat("\n── Pooling stratum-level effects (REsim, stacked across imputations) ──\n")

  all_strata <- sort(unique(results[[1]]$stratum_preds$stratum))
  n_str <- length(all_strata)

  pooled_strata <- data.frame(stratum = all_strata, stringsAsFactors = FALSE)
  ref_preds <- results[[1]]$stratum_preds
  pooled_strata$gender2      <- ref_preds$gender2[match(all_strata, ref_preds$stratum)]
  pooled_strata$ethnicity_5  <- ref_preds$ethnicity_5[match(all_strata, ref_preds$stratum)]
  pooled_strata$fas2_tertile <- ref_preds$fas2_tertile[match(all_strata, ref_preds$stratum)]

  for (j in seq_len(n_str)) {
    s <- all_strata[j]

    strataN_vals <- grab(results, s, "strataN")
    obs_vals     <- grab(results, s, "obs_mean")
    lp_vals      <- grab(results, s, "logit_pred_B")
    lf_vals      <- grab(results, s, "logit_fixed_B")
    rsd_vals     <- grab(results, s, "re_sd")
    re_vals      <- grab(results, s, "re_B")
    predB_vals   <- grab(results, s, "prob_pred_B")
    fixedB_vals  <- grab(results, s, "prob_fixed_B")
    predA_vals   <- grab(results, s, "prob_pred_A")

    ok <- !is.na(lp_vals) & !is.na(lf_vals) & !is.na(rsd_vals)

    pooled_strata$strataN[j]       <- round(mean(strataN_vals, na.rm = TRUE))
    pooled_strata$obs_mean[j]      <- mean(obs_vals, na.rm = TRUE)
    pooled_strata$prob_pred_B[j]   <- mean(predB_vals, na.rm = TRUE)   # precision-weighted prevalence
    pooled_strata$prob_fixed_B[j]  <- mean(fixedB_vals, na.rm = TRUE)
    pooled_strata$prob_pred_A[j]   <- mean(predA_vals, na.rm = TRUE)
    pooled_strata$logit_fixed_B[j] <- mean(lf_vals, na.rm = TRUE)
    pooled_strata$re_B[j]          <- mean(re_vals, na.rm = TRUE)
    pooled_strata$logit_pred_B[j]  <- pooled_strata$logit_fixed_B[j] + pooled_strata$re_B[j]

    # Stack N_SIMS draws per imputation: re ~ N(BLUP, re_sd); map to probability scale
    tot_draws <- numeric(0)
    int_draws <- numeric(0)
    for (i in which(ok)) {
      re_draw  <- rnorm(N_SIMS, mean = (lp_vals[i] - lf_vals[i]), sd = rsd_vals[i])
      p_total  <- plogis(lf_vals[i] + re_draw)
      tot_draws <- c(tot_draws, p_total)
      int_draws <- c(int_draws, p_total - plogis(lf_vals[i]))
    }

    pooled_strata$prob_lower_B[j] <- as.numeric(quantile(tot_draws, 0.025))
    pooled_strata$prob_upper_B[j] <- as.numeric(quantile(tot_draws, 0.975))

    pooled_strata$prob_interaction[j]       <- pooled_strata$prob_pred_B[j] -
                                               pooled_strata$prob_fixed_B[j]
    pooled_strata$prob_interaction_lower[j] <- as.numeric(quantile(int_draws, 0.025))
    pooled_strata$prob_interaction_upper[j] <- as.numeric(quantile(int_draws, 0.975))
    pooled_strata$prob_interaction_sig[j]   <- ifelse(
      pooled_strata$prob_interaction_lower[j] > 0 |
      pooled_strata$prob_interaction_upper[j] < 0,
      "significant", "not significant")

    # Random effect on the log-odds scale (Rubin-style combination of REsim SDs)
    within  <- mean(rsd_vals[ok]^2)
    between <- if (sum(ok) > 1) var(re_vals[ok]) else 0
    re_se   <- sqrt(within + (1 + 1 / sum(ok)) * between)
    pooled_strata$re_B_se[j]    <- re_se
    pooled_strata$re_B_lower[j] <- pooled_strata$re_B[j] - 1.96 * re_se
    pooled_strata$re_B_upper[j] <- pooled_strata$re_B[j] + 1.96 * re_se
    pooled_strata$re_B_sig[j]   <- ifelse(
      pooled_strata$re_B_lower[j] > 0 | pooled_strata$re_B_upper[j] < 0,
      "significant", "not significant")
  }

  pooled_strata$rank_pred_B <- rank(pooled_strata$prob_pred_B)

  n_sig_re  <- sum(pooled_strata$re_B_sig == "significant")
  n_sig_int <- sum(pooled_strata$prob_interaction_sig == "significant")

  cat(sprintf("  Significant interactions (log-odds): %d / %d\n", n_sig_re, n_str))
  cat(sprintf("  Significant interactions (probability): %d / %d\n", n_sig_int, n_str))

  write.csv(pooled_strata, file.path(out_dir, "step7_pooled_stratum_dataset.csv"),
            row.names = FALSE)

  list(pooled_fe = pooled_fe, pooled_fe_A = pooled_fe_A, pooled_scalars = pooled_scalars,
       pooled_strata = pooled_strata, n_sig_int = n_sig_int)
}

res_ever   <- pool_outcome(results_ever,   "gambleever",      out_ever)
res_online <- pool_outcome(results_online, "onlinegambling",  out_online)

# ── 10. Build Merchant Table 2 CSV ──
cat("\n── Building Merchant Table 2 (MID) ──\n")

fmt_or <- function(or, lo, hi) sprintf("%.2f [%.2f, %.2f]", or, lo, hi)

get_pv    <- function(ps, stat) ps$estimate[ps$statistic == stat]
get_pv_se <- function(ps, stat) ps$se[ps$statistic == stat]
get_fe <- function(fedf, term_name) {
  row <- fedf[fedf$term == term_name, ]
  if (nrow(row) == 0) {
    warning(sprintf("Term not found in pooled fixed effects: %s", term_name))
    return(list(or = NA_real_, lo = NA_real_, hi = NA_real_,
                est = NA_real_, se = NA_real_))
  }
  list(or = row$OR, lo = row$OR_lower, hi = row$OR_upper,
       est = row$estimate, se = row$se)
}

rows <- list()
add_row <- function(stat, m1e, m2e, m3e, m1o, m2o, m3o) {
  rows[[length(rows) + 1]] <<- data.frame(
    Statistic = stat,
    `Ever M1` = m1e, `Ever M2` = m2e, `Ever M3` = m3e,
    `Online M1` = m1o, `Online M2` = m2o, `Online M3` = m3o,
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

ps_e <- res_ever$pooled_scalars;   fe_e <- res_ever$pooled_fe
ps_o <- res_online$pooled_scalars; fe_o <- res_online$pooled_fe

int1_e <- get_pv(ps_e, "intercept_1_logodds"); int1_e_se <- get_pv_se(ps_e, "intercept_1_logodds")
intA_e <- get_pv(ps_e, "intercept_A_logodds"); intA_e_se <- get_pv_se(ps_e, "intercept_A_logodds")
intB_e <- get_fe(fe_e, "(Intercept)")
int1_o <- get_pv(ps_o, "intercept_1_logodds"); int1_o_se <- get_pv_se(ps_o, "intercept_1_logodds")
intA_o <- get_pv(ps_o, "intercept_A_logodds"); intA_o_se <- get_pv_se(ps_o, "intercept_A_logodds")
intB_o <- get_fe(fe_o, "(Intercept)")

add_row("Fixed effects", "", "", "", "", "", "")
add_row("Intercept: exp(Coef.)",
  sprintf("%.2f [%.2f, %.2f]", exp(int1_e), exp(int1_e-1.96*int1_e_se), exp(int1_e+1.96*int1_e_se)),
  sprintf("%.2f [%.2f, %.2f]", exp(intA_e), exp(intA_e-1.96*intA_e_se), exp(intA_e+1.96*intA_e_se)),
  sprintf("%.2f [%.2f, %.2f]", intB_e$or, exp(intB_e$est-1.96*intB_e$se), exp(intB_e$est+1.96*intB_e$se)),
  sprintf("%.2f [%.2f, %.2f]", exp(int1_o), exp(int1_o-1.96*int1_o_se), exp(int1_o+1.96*int1_o_se)),
  sprintf("%.2f [%.2f, %.2f]", exp(intA_o), exp(intA_o-1.96*intA_o_se), exp(intA_o+1.96*intA_o_se)),
  sprintf("%.2f [%.2f, %.2f]", intB_o$or, exp(intB_o$est-1.96*intB_o$se), exp(intB_o$est+1.96*intB_o$se)))

add_row("Odds ratios:", "", "", "", "", "", "")

fe_e_A <- res_ever$pooled_fe_A     # Model 2 fixed effects, ever gambled
fe_o_A <- res_online$pooled_fe_A   # Model 2 fixed effects, higher-risk gambling

yrA_e <- get_fe(fe_e_A, "year2025"); yrB_e <- get_fe(fe_e, "year2025")
yrA_o <- get_fe(fe_o_A, "year2025"); yrB_o <- get_fe(fe_o, "year2025")

add_row("Year (ref: 2023)", "", "", "", "", "", "")
add_row("  2025", "--",
  fmt_or(yrA_e$or, yrA_e$lo, yrA_e$hi),
  fmt_or(yrB_e$or, yrB_e$lo, yrB_e$hi), "--",
  fmt_or(yrA_o$or, yrA_o$lo, yrA_o$hi),
  fmt_or(yrB_o$or, yrB_o$lo, yrB_o$hi))

# ── School year (grade): factor, in Models 2 and 3; reference = lowest year ──
grade_ref    <- levels(imp_datasets[[1]]$gradef)[1]
grade_terms  <- grep("^gradef", fe_e$term, value = TRUE)
grade_labels <- sub("^gradef", "", grade_terms)

add_row(sprintf("School year (ref: Year %s)", grade_ref), "", "", "", "", "", "")
for (k in seq_along(grade_terms)) {
  g_eA <- get_fe(fe_e_A, grade_terms[k]); g_eB <- get_fe(fe_e, grade_terms[k])
  g_oA <- get_fe(fe_o_A, grade_terms[k]); g_oB <- get_fe(fe_o, grade_terms[k])
  add_row(paste0("  Year ", grade_labels[k]), "--",
          fmt_or(g_eA$or, g_eA$lo, g_eA$hi),
          fmt_or(g_eB$or, g_eB$lo, g_eB$hi), "--",
          fmt_or(g_oA$or, g_oA$lo, g_oA$hi),
          fmt_or(g_oB$or, g_oB$lo, g_oB$hi))
}

add_row("Gender (ref: Girl)", "", "", "", "", "", "")
boy_e <- get_fe(fe_e, "gender2Boy"); boy_o <- get_fe(fe_o, "gender2Boy")
add_row("  Boy", "--", "--", fmt_or(boy_e$or, boy_e$lo, boy_e$hi),
        "--", "--", fmt_or(boy_o$or, boy_o$lo, boy_o$hi))
gd_e <- get_fe(fe_e, "gender2Neither"); gd_o <- get_fe(fe_o, "gender2Neither")
add_row("  Gender diverse", "--", "--", fmt_or(gd_e$or, gd_e$lo, gd_e$hi),
        "--", "--", fmt_or(gd_o$or, gd_o$lo, gd_o$hi))

add_row("Ethnicity (ref: White British)", "", "", "", "", "", "")
for (eth in c("Black/Black British", "Asian/Asian British", "Mixed/Multiple", "Other")) {
  term <- paste0("ethnicity_5", eth)
  fe_ee <- get_fe(fe_e, term); fe_oo <- get_fe(fe_o, term)
  add_row(paste0("  ", eth), "--", "--", fmt_or(fe_ee$or, fe_ee$lo, fe_ee$hi),
          "--", "--", fmt_or(fe_oo$or, fe_oo$lo, fe_oo$hi))
}

add_row("FAS tertile (ref: High)", "", "", "", "", "", "")
for (fas in c("Low", "Medium")) {
  term <- paste0("fas2_tertile", fas)
  fe_ee <- get_fe(fe_e, term); fe_oo <- get_fe(fe_o, term)
  add_row(paste0("  ", fas), "--", "--", fmt_or(fe_ee$or, fe_ee$lo, fe_ee$hi),
          "--", "--", fmt_or(fe_oo$or, fe_oo$lo, fe_oo$hi))
}

add_row("Random effects", "", "", "", "", "", "")
add_row("  Variance: stratum",
  sprintf("%.4f", get_pv(ps_e,"sigma2_stratum_1")), sprintf("%.4f", get_pv(ps_e,"sigma2_stratum_A")), sprintf("%.4f", get_pv(ps_e,"sigma2_stratum_B")),
  sprintf("%.4f", get_pv(ps_o,"sigma2_stratum_1")), sprintf("%.4f", get_pv(ps_o,"sigma2_stratum_A")), sprintf("%.4f", get_pv(ps_o,"sigma2_stratum_B")))
add_row("  Variance: school", "--",
  sprintf("%.4f", get_pv(ps_e,"sigma2_school_A")), sprintf("%.4f", get_pv(ps_e,"sigma2_school_B")), "--",
  sprintf("%.4f", get_pv(ps_o,"sigma2_school_A")), sprintf("%.4f", get_pv(ps_o,"sigma2_school_B")))

add_row("Summary statistics", "", "", "", "", "", "")
add_row("  VPC stratum (%)",
  sprintf("%.2f", 100*get_pv(ps_e,"vpc_stratum_1")), sprintf("%.2f", 100*get_pv(ps_e,"vpc_stratum_A")), sprintf("%.2f", 100*get_pv(ps_e,"vpc_stratum_B")),
  sprintf("%.2f", 100*get_pv(ps_o,"vpc_stratum_1")), sprintf("%.2f", 100*get_pv(ps_o,"vpc_stratum_A")), sprintf("%.2f", 100*get_pv(ps_o,"vpc_stratum_B")))
add_row("  VPC school (%)", "--",
  sprintf("%.2f", 100*get_pv(ps_e,"vpc_school_A")), sprintf("%.2f", 100*get_pv(ps_e,"vpc_school_B")), "--",
  sprintf("%.2f", 100*get_pv(ps_o,"vpc_school_A")), sprintf("%.2f", 100*get_pv(ps_o,"vpc_school_B")))
add_row("  PCV M1-M2 (%)", "--",
  sprintf("%.2f", 100*get_pv(ps_e,"pcv_1A")), "--", "--",
  sprintf("%.2f", 100*get_pv(ps_o,"pcv_1A")), "--")
add_row("  PCV M2-M3 (%)", "--", "--",
  sprintf("%.2f", 100*get_pv(ps_e,"pcv_AB")), "--", "--",
  sprintf("%.2f", 100*get_pv(ps_o,"pcv_AB")))

add_row("N", as.character(N_analysis), as.character(N_analysis), as.character(N_analysis),
        as.character(N_analysis), as.character(N_analysis), as.character(N_analysis))
add_row("Strata", "45", "45", "45", "45", "45", "45")
add_row("Schools", "--", as.character(n_schools), as.character(n_schools),
        "--", as.character(n_schools), as.character(n_schools))
add_row("Imputations", "30", "30", "30", "30", "30", "30")

tab2 <- do.call(rbind, rows)
write.csv(tab2, file.path(OUTDIR, "merchant_table2_MID.csv"), row.names = FALSE)
cat("Saved: merchant_table2_MID.csv\n")

# ── 11. Summary ──
t_end <- Sys.time()
total_mins <- as.numeric(difftime(t_end, t0, units = "mins"))

cat("\n======================================================================\n")
cat("  MAIHDA ESTIMATION COMPLETE — MID (Von Hippel 2007), REsim interaction CIs\n")
cat("======================================================================\n\n")
cat(sprintf("Total estimation time: %.1f minutes (%.1f hours)\n", total_mins, total_mins / 60))
cat(sprintf("N (full imputation) = %d\n", N_full))
cat(sprintf("N (analysis after MID deletion) = %d\n", N_analysis))
cat(sprintf("Deleted (bet98/bet99) = %d\n", n_delete))
cat(sprintf("Schools = %d | Strata = %d | Imputations = %d | REsim draws/imp = %d\n",
            n_schools, n_strata, m_imps, N_SIMS))

cat("\nEver gambled:\n")
cat(sprintf("  VPC stratum M1: %.2f%%\n", 100 * get_pv(ps_e, "vpc_stratum_1")))
cat(sprintf("  VPC stratum M3: %.2f%%\n", 100 * get_pv(ps_e, "vpc_stratum_B")))
cat(sprintf("  PCV M2-M3: %.2f%%\n", 100 * get_pv(ps_e, "pcv_AB")))
cat(sprintf("  Sig interactions (prob scale): %d / 45\n", res_ever$n_sig_int))

cat("\nOnline gambling:\n")
cat(sprintf("  VPC stratum M1: %.2f%%\n", 100 * get_pv(ps_o, "vpc_stratum_1")))
cat(sprintf("  VPC stratum M3: %.2f%%\n", 100 * get_pv(ps_o, "vpc_stratum_B")))
cat(sprintf("  PCV M2-M3: %.2f%%\n", 100 * get_pv(ps_o, "pcv_AB")))
cat(sprintf("  Sig interactions (prob scale): %d / 45\n", res_online$n_sig_int))

cat(sprintf("\nOutputs in: %s\n", OUTDIR))
