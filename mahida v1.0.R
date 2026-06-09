# Combined R Analysis Pipeline for Manuscript v0.12
# Intersectional MAIHDA of Adolescent Gambling 
#
# Pipeline order:
#   Part 1: Multiple imputation (HPC, 30 cores)
#   Part 2: MAIHDA estimation — MID / Von Hippel 2007 (HPC, 10+ cores)
#   Part 3: Tables and figures for manuscript (local)
#
# Parts 1–2 were run on Cardiff University HPC (SLURM).
# Part 3 was run locally on Windows with R 4.5.2.
#
# Source files:
#   Part 1: Syntax/HPC/maihda_imputation_v11.R
#   Part 2: Syntax/HPC/maihda_estimation_MID.R
#   Part 3: Results/Final/v0.12/create_all_tables_figures.R
#

################################################################################
                                                                              
PART 1: MULTIPLE IMPUTATION (HPC)                                           
30 imputations via futuremice, bet98/bet99 outcomes recoded to NA           
                                                                             
################################################################################

# ── 1. Setup & Packages ──
user_lib <- file.path(Sys.getenv("HOME"), "R_libs")
if (!dir.exists(user_lib)) dir.create(user_lib, recursive = TRUE)
.libPaths(c(user_lib, .libPaths()))

pkgs <- c("mice", "miceadds", "future", "furrr", "haven")
new_pkgs <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new_pkgs) > 0) {
  install.packages(new_pkgs, lib = user_lib, repos = "https://cloud.r-project.org")
}

library(mice)
library(miceadds)
library(future)
library(haven)

# ── 2. Resource Management ──
Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")
Sys.setenv(OPENBLAS_NUM_THREADS = "1")

N_CORES <- 30L
plan(multisession, workers = N_CORES)

# ── 3. Data Loading & Prep ──
BASEDIR <- "/shared/home1/c.wppjw/SHRN/Gambling maihda"
INFILE  <- file.path(BASEDIR, "Data", "Gambling_JW_2023_25 source data.dta")
OUTDIR  <- file.path(BASEDIR, "Output", "v0.11")
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

cat("Loading data...\n")
dat <- read_dta(INFILE)
dat <- as.data.frame(dat)
cat(sprintf("Raw dataset: %d rows, %d columns\n", nrow(dat), ncol(dat)))

# ── Clean gender: 98 → NA
dat$gender <- as.numeric(dat$gender)
n_g98 <- sum(dat$gender == 98, na.rm = TRUE)
dat$gender[dat$gender == 98] <- NA
dat$gender2 <- factor(dat$gender, levels = c(1, 2, 3),
                      labels = c("Boy", "Girl", "Neither"))
cat(sprintf("gender=98 recoded to NA: %d\n", n_g98))

# ── Clean qfassum: -9 → NA
dat$qfassum <- as.numeric(dat$qfassum)
n_fas9 <- sum(dat$qfassum == -9, na.rm = TRUE)
dat$qfassum[dat$qfassum == -9] <- NA
dat$fas2_tertile <- ordered(dat$qfassum, levels = c(1, 2, 3),
                            labels = c("Low", "Medium", "High"))
cat(sprintf("qfassum=-9 recoded to NA: %d\n", n_fas9))

# ── Ethnicity
dat$ethnicity_5 <- factor(as.numeric(dat$ethnicity_5), levels = 1:5,
                          labels = c("White British", "Black/Black British",
                                     "Asian/Asian British", "Mixed/Multiple", "Other"))

# ── Other variables
dat$gambleever      <- as.integer(dat$gambleever)
dat$onlinegambling  <- as.integer(dat$onlinegambling)
dat$year            <- factor(as.numeric(dat$year))
dat$grade           <- as.numeric(dat$grade)
dat$gamblesum       <- as.numeric(dat$gamblesum)
dat$bet98           <- as.integer(dat$bet98)
dat$bet99           <- as.integer(dat$bet99)
dat$schoolid_anonymous <- factor(as.numeric(dat$schoolid_anonymous))

# ── Subset: grade filter
n0 <- nrow(dat)
dat <- dat[(dat$year == "2025" & dat$grade >= 7 & dat$grade <= 11) |
           (dat$year == "2023" & dat$grade >= 10 & dat$grade <= 11), ]
cat(sprintf("Grade filter: %d -> %d\n", n0, nrow(dat)))

# ── Recode bet98/bet99 outcomes to NA
bet_mask <- (dat$bet98 == 1 | dat$bet99 == 1)
bet_mask[is.na(bet_mask)] <- FALSE
n_bet <- sum(bet_mask)
cat(sprintf("Recoding bet98/bet99 respondents to NA: %d (%.1f%%)\n",
            n_bet, 100 * n_bet / nrow(dat)))

dat$gambleever[bet_mask]     <- NA
dat$onlinegambling[bet_mask] <- NA
dat$gamblesum[bet_mask]      <- NA

cat(sprintf("\n*** MI analytic sample: %d ***\n", nrow(dat)))

# ── Missing data summary
cat("\nMissing data:\n")
for (v in c("gender2", "ethnicity_5", "fas2_tertile", "gambleever",
            "onlinegambling", "gamblesum", "year", "schoolid_anonymous")) {
  cat(sprintf("  %-20s %6d  (%.1f%%)\n", v, sum(is.na(dat[[v]])),
              100 * mean(is.na(dat[[v]]))))
}

# ── 4. Select variables for imputation ──
imp_vars <- c("gender2", "ethnicity_5", "fas2_tertile",
              "gambleever", "onlinegambling", "year", "grade",
              "gamblesum", "schoolid_anonymous")
dat_mice <- dat[, imp_vars]
dat_mice$schoolid_anonymous <- droplevels(dat_mice$schoolid_anonymous)
cat(sprintf("Schools in MI sample: %d\n", nlevels(dat_mice$schoolid_anonymous)))

# ── 5. Setup Predictor Matrix ──
ini  <- mice(dat_mice, maxit = 0, printFlag = FALSE)
meth <- ini$method
pred <- ini$predictorMatrix

# Override methods
meth["gender2"]        <- "polyreg"
meth["ethnicity_5"]    <- "polyreg"
meth["fas2_tertile"]   <- "polr"
meth["gambleever"]     <- "logreg"
meth["onlinegambling"] <- "logreg"
meth["gamblesum"]      <- "pmm"

# Do not impute year, grade, schoolid_anonymous
meth["year"]               <- ""
meth["grade"]              <- ""
meth["schoolid_anonymous"] <- ""

# year, grade: complete data, do not impute but use as predictors
pred["year", ]  <- 0
pred["grade", ] <- 0

# schoolid_anonymous: clustering variable, do not impute but use as predictor
pred["schoolid_anonymous", ] <- 0

# Ensure imputed variables use all predictors except themselves
imputed_vars <- c("gender2", "ethnicity_5", "fas2_tertile",
                  "gambleever", "onlinegambling", "gamblesum")
for (v in imputed_vars) {
  pred[v, ] <- 1
  pred[v, v] <- 0
}

cat("\nImputation specification:\n")
cat("  m = 30, maxit = 5\n")
cat("  Methods:\n")
for (v in names(meth)[meth != ""]) {
  cat(sprintf("    %-20s %s\n", v, meth[v]))
}

# ── 6. Run Parallel Imputation ──
cat(sprintf("\nStarting parallel imputation (m=30) on %d cores...\n", N_CORES))
t_start <- proc.time()

imp <- futuremice(
  dat_mice,
  m               = 30,
  maxit           = 5,
  method          = meth,
  predictorMatrix = pred,
  nnet.MaxNWts    = 5000,
  parallelseed    = 12345,
  n.core          = N_CORES
)

t_total <- (proc.time() - t_start)[3]
cat(sprintf("Done! Total time: %.2f minutes\n", t_total / 60))

# ── 7. Save Results ──
saveRDS(imp, file.path(OUTDIR, "mice_object_m30.rds"))
cat("Saved: mice_object_m30.rds\n")

imputed_long <- complete(imp, action = "long", include = TRUE)
write.csv(imputed_long, file.path(OUTDIR, "imputed_dataset_m30_long.csv"), row.names = FALSE)
cat("Saved: imputed_dataset_m30_long.csv\n")

# ── 8. Diagnostics ──
logged <- imp$loggedEvents
if (!is.null(logged) && nrow(logged) > 0) {
  cat(sprintf("\nWARNING: %d logged events during imputation:\n", nrow(logged)))
  print(head(logged, 20))
  write.csv(logged, file.path(OUTDIR, "mi_logged_events.csv"), row.names = FALSE)
} else {
  cat("\nNo logged events (clean imputation).\n")
}

pdf(file.path(OUTDIR, "convergence_m30.pdf"))
plot(imp)
dev.off()
cat("Saved: convergence_m30.pdf\n")

cat("\nImputation script completed successfully.\n")


#  PART 2: MAIHDA ESTIMATION — MID / VON HIPPEL 2007 (HPC)                    #
#  Uses existing v0.11 mice object (m=30, bet98/bet99 outcomes imputed).       #
#  For each completed dataset, DELETES cases where the outcome was originally  #
#  missing (bet98/bet99 respondents) before fitting models.                    #
#  Primary analysis for manuscript v0.12.                                      #


# ── 1. Setup & Packages ──
user_lib <- file.path(Sys.getenv("HOME"), "R_libs")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

pkgs <- c("lme4", "mice", "Metrics", "parallel", "dplyr", "haven")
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
V11DIR   <- file.path(BASEDIR, "Output", "v0.11")
OUTDIR   <- file.path(V11DIR, "MID")
IMP_PATH <- file.path(V11DIR, "mice_object_m30.rds")

out_ever   <- file.path(OUTDIR, "gamble_ever")
out_online <- file.path(OUTDIR, "gamble_online")
if (!dir.exists(out_ever))   dir.create(out_ever, recursive = TRUE)
if (!dir.exists(out_online)) dir.create(out_online, recursive = TRUE)

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
sigma2_e <- pi^2 / 3

t0 <- Sys.time()

# ── 4. Load mice object ──
cat("Loading mice object...\n")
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

  d
})

N_analysis <- nrow(imp_datasets[[1]])
n_schools  <- nlevels(imp_datasets[[1]]$schoolid_anonymous)
n_strata   <- nlevels(imp_datasets[[1]]$stratum)
cat(sprintf("Analysis N = %d, Schools = %d, Strata = %d\n", N_analysis, n_schools, n_strata))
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

  # Model A: year + stratum RE + school RE
  modelA <- glmer(outcome ~ year + (1 | stratum) + (1 | schoolid_anonymous),
                  data = dat_imp, family = binomial, control = ctrl)
  vc_A <- as.data.frame(VarCorr(modelA))
  sigma2_stratum_A <- vc_A$vcov[vc_A$grp == "stratum"]
  sigma2_school_A  <- vc_A$vcov[vc_A$grp == "schoolid_anonymous"]
  vpc_stratum_A <- sigma2_stratum_A / (sigma2_stratum_A + sigma2_school_A + sigma2_e)
  vpc_school_A  <- sigma2_school_A  / (sigma2_stratum_A + sigma2_school_A + sigma2_e)
  pwgm <- mean(predict(modelA, type = "response", re.form = NA))
  fe_A <- summary(modelA)$coefficients

  dat_imp$logit_stratum_A <- predict(modelA, type = "link", re.form = ~(1 | stratum))
  stratum_preds_A <- dat_imp %>%
    group_by(stratum) %>%
    summarise(logit_pred_A = mean(logit_stratum_A),
              prob_pred_A  = plogis(mean(logit_stratum_A)),
              .groups = "drop")

  # Model B: additive main effects + year + stratum RE + school RE
  modelB <- glmer(outcome ~ gender2 + ethnicity_5 + fas2_tertile + year +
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

  re_B <- ranef(modelB, condVar = TRUE)$stratum
  condvar <- attr(re_B, "postVar")[1, 1, ]

  stratum_preds$re_B <- re_B[as.character(stratum_preds$stratum), 1]
  stratum_preds$re_B_se <- sqrt(condvar[match(as.character(stratum_preds$stratum),
                                              rownames(re_B))])

  stratum_preds$prob_pred_B  <- plogis(stratum_preds$logit_pred_B)
  stratum_preds$prob_fixed_B <- plogis(stratum_preds$logit_fixed_B)
  stratum_preds$prob_interaction <- stratum_preds$prob_pred_B - stratum_preds$prob_fixed_B

  stratum_preds$prob_interaction_se <- stratum_preds$prob_pred_B *
    (1 - stratum_preds$prob_pred_B) * stratum_preds$re_B_se

  stratum_preds <- merge(stratum_preds, stratum_preds_A, by = "stratum")

  list(
    fixed_effects    = fixed_effects,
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

# ── 9. Pool with Rubin's rules ──
cat("\n══════════════════════════════════════════════════════════════════════\n")
cat("  POOLING WITH RUBIN'S RULES (MID)\n")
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

pool_outcome <- function(results, outcome_label, out_dir) {

  cat(sprintf("\n── Pooling: %s ──\n", outcome_label))
  m <- length(results)

  # Pool fixed effects (Model B)
  fe_terms <- results[[1]]$fixed_effects$term
  n_terms  <- length(fe_terms)

  pooled_fe <- data.frame(term = fe_terms, stringsAsFactors = FALSE)
  for (i in seq_len(n_terms)) {
    ests <- sapply(results, function(r) r$fixed_effects$estimate[i])
    ses  <- sapply(results, function(r) r$fixed_effects$se[i])
    rr   <- rubins_rules(ests, within_vars = ses^2)
    pooled_fe$estimate[i]  <- rr$estimate
    pooled_fe$se[i]        <- rr$se
    pooled_fe$ci_lower[i]  <- rr$ci_lower
    pooled_fe$ci_upper[i]  <- rr$ci_upper
    pooled_fe$OR[i]        <- exp(rr$estimate)
    pooled_fe$OR_lower[i]  <- exp(rr$ci_lower)
    pooled_fe$OR_upper[i]  <- exp(rr$ci_upper)
    pooled_fe$df[i]        <- rr$df
    pooled_fe$p[i]         <- 2 * pt(-abs(rr$estimate / rr$se), df = rr$df)
  }

  cat("Pooled fixed effects:\n")
  print(pooled_fe[, c("term", "OR", "OR_lower", "OR_upper", "p")], row.names = FALSE)

  write.csv(pooled_fe, file.path(out_dir, "step5_pooled_fixed_effects.csv"),
            row.names = FALSE)

  # Pool scalars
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

  # Pool stratum-level effects
  cat("\n── Pooling stratum-level effects ──\n")

  all_strata <- sort(unique(results[[1]]$stratum_preds$stratum))
  n_str <- length(all_strata)

  pooled_strata <- data.frame(stratum = all_strata, stringsAsFactors = FALSE)

  ref_preds <- results[[1]]$stratum_preds
  pooled_strata$gender2      <- ref_preds$gender2[match(all_strata, ref_preds$stratum)]
  pooled_strata$ethnicity_5  <- ref_preds$ethnicity_5[match(all_strata, ref_preds$stratum)]
  pooled_strata$fas2_tertile <- ref_preds$fas2_tertile[match(all_strata, ref_preds$stratum)]

  for (j in seq_len(n_str)) {
    s <- all_strata[j]

    strataN_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$strataN[idx] else NA
    })
    pooled_strata$strataN[j] <- round(mean(strataN_vals, na.rm = TRUE))

    obs_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$obs_mean[idx] else NA
    })
    pooled_strata$obs_mean[j] <- mean(obs_vals, na.rm = TRUE)

    re_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$re_B[idx] else NA
    })
    re_ses <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$re_B_se[idx] else NA
    })
    rr_re <- rubins_rules(re_vals[!is.na(re_vals)], within_vars = re_ses[!is.na(re_ses)]^2)
    pooled_strata$re_B[j]       <- rr_re$estimate
    pooled_strata$re_B_se[j]    <- rr_re$se
    pooled_strata$re_B_lower[j] <- rr_re$ci_lower
    pooled_strata$re_B_upper[j] <- rr_re$ci_upper
    pooled_strata$re_B_sig[j]   <- ifelse(rr_re$ci_lower > 0 | rr_re$ci_upper < 0,
                                           "significant", "not significant")

    int_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$prob_interaction[idx] else NA
    })
    int_ses <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$prob_interaction_se[idx] else NA
    })
    rr_int <- rubins_rules(int_vals[!is.na(int_vals)],
                           within_vars = int_ses[!is.na(int_ses)]^2)
    pooled_strata$prob_interaction[j]       <- rr_int$estimate
    pooled_strata$prob_interaction_se[j]    <- rr_int$se
    pooled_strata$prob_interaction_lower[j] <- rr_int$ci_lower
    pooled_strata$prob_interaction_upper[j] <- rr_int$ci_upper
    pooled_strata$prob_interaction_sig[j]   <- ifelse(rr_int$ci_lower > 0 |
                                                       rr_int$ci_upper < 0,
                                                       "significant", "not significant")

    pred_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$prob_pred_B[idx] else NA
    })
    pooled_strata$prob_pred_B[j] <- mean(pred_vals, na.rm = TRUE)

    fixed_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$prob_fixed_B[idx] else NA
    })
    pooled_strata$prob_fixed_B[j] <- mean(fixed_vals, na.rm = TRUE)

    logit_fixed_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$logit_fixed_B[idx] else NA
    })
    pooled_strata$logit_fixed_B[j] <- mean(logit_fixed_vals, na.rm = TRUE)
    pooled_strata$logit_pred_B[j]  <- pooled_strata$logit_fixed_B[j] + pooled_strata$re_B[j]
    pooled_strata$prob_lower_B[j]  <- plogis(pooled_strata$logit_fixed_B[j] +
                                              pooled_strata$re_B_lower[j])
    pooled_strata$prob_upper_B[j]  <- plogis(pooled_strata$logit_fixed_B[j] +
                                              pooled_strata$re_B_upper[j])

    predA_vals <- sapply(results, function(r) {
      idx <- which(r$stratum_preds$stratum == s)
      if (length(idx) == 1) r$stratum_preds$prob_pred_A[idx] else NA
    })
    pooled_strata$prob_pred_A[j] <- mean(predA_vals, na.rm = TRUE)
  }

  pooled_strata$rank_pred_B <- rank(pooled_strata$prob_pred_B)

  n_sig_re  <- sum(pooled_strata$re_B_sig == "significant")
  n_sig_int <- sum(pooled_strata$prob_interaction_sig == "significant")

  cat(sprintf("  Significant interactions (log-odds): %d / %d\n", n_sig_re, n_str))
  cat(sprintf("  Significant interactions (probability): %d / %d\n", n_sig_int, n_str))

  write.csv(pooled_strata, file.path(out_dir, "step7_pooled_stratum_dataset.csv"),
            row.names = FALSE)

  list(pooled_fe = pooled_fe, pooled_scalars = pooled_scalars,
       pooled_strata = pooled_strata, n_sig_int = n_sig_int)
}

res_ever   <- pool_outcome(results_ever,   "gambleever",      out_ever)
res_online <- pool_outcome(results_online, "onlinegambling",  out_online)

# ── 10. Build Merchant Table 2 CSV ──
cat("\n── Building Merchant Table 2 (MID) ──\n")

fmt_or <- function(or, lo, hi) sprintf("%.2f [%.2f, %.2f]", or, lo, hi)

get_pv <- function(ps, stat) ps$estimate[ps$statistic == stat]
get_pv_se <- function(ps, stat) ps$se[ps$statistic == stat]
get_fe <- function(fedf, term_name) {
  row <- fedf[fedf$term == term_name, ]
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

yrA_e <- get_pv(ps_e, "year_coef_A_logodds"); yrA_e_se <- get_pv_se(ps_e, "year_coef_A_logodds")
yrB_e <- get_fe(fe_e, "year2025")
yrA_o <- get_pv(ps_o, "year_coef_A_logodds"); yrA_o_se <- get_pv_se(ps_o, "year_coef_A_logodds")
yrB_o <- get_fe(fe_o, "year2025")

add_row("Year (ref: 2023)", "", "", "", "", "", "")
add_row("  2025", "--",
  fmt_or(exp(yrA_e), exp(yrA_e-1.96*yrA_e_se), exp(yrA_e+1.96*yrA_e_se)),
  fmt_or(yrB_e$or, yrB_e$lo, yrB_e$hi), "--",
  fmt_or(exp(yrA_o), exp(yrA_o-1.96*yrA_o_se), exp(yrA_o+1.96*yrA_o_se)),
  fmt_or(yrB_o$or, yrB_o$lo, yrB_o$hi))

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
cat("  MAIHDA ESTIMATION COMPLETE — MID (Von Hippel 2007)\n")
cat("  Imputed covariates, observed outcomes only\n")
cat("======================================================================\n\n")
cat(sprintf("Total estimation time: %.1f minutes (%.1f hours)\n", total_mins, total_mins / 60))
cat(sprintf("N (full imputation) = %d\n", N_full))
cat(sprintf("N (analysis after MID deletion) = %d\n", N_analysis))
cat(sprintf("Deleted (bet98/bet99) = %d\n", n_delete))
cat(sprintf("Schools = %d | Strata = %d | Imputations = %d\n", n_schools, n_strata, m_imps))

cat("\nEver gambled:\n")
cat(sprintf("  VPC stratum M1: %.2f%%\n", 100 * get_pv(ps_e, "vpc_stratum_1")))
cat(sprintf("  VPC stratum M3: %.2f%%\n", 100 * get_pv(ps_e, "vpc_stratum_B")))
cat(sprintf("  PCV M2-M3: %.2f%%\n", 100 * get_pv(ps_e, "pcv_AB")))
cat(sprintf("  Sig interactions: %d / 45\n", res_ever$n_sig_int))

cat("\nOnline gambling:\n")
cat(sprintf("  VPC stratum M1: %.2f%%\n", 100 * get_pv(ps_o, "vpc_stratum_1")))
cat(sprintf("  VPC stratum M3: %.2f%%\n", 100 * get_pv(ps_o, "vpc_stratum_B")))
cat(sprintf("  PCV M2-M3: %.2f%%\n", 100 * get_pv(ps_o, "pcv_AB")))
cat(sprintf("  Sig interactions: %d / 45\n", res_online$n_sig_int))

cat(sprintf("\nOutputs in: %s\n", OUTDIR))
cat("Done.\n")


################################################################################
#                                                                              #
#  PART 3: TABLES AND FIGURES FOR MANUSCRIPT (LOCAL)                           #
#  Uses pre-computed CSV files from HPC MID estimation (v0.12)                 #
#  Table 1 derived from v0.11 imputed data with bet98/bet99 rows deleted       #
#                                                                              #
################################################################################

library(dplyr)
library(ggplot2)
library(cowplot)
library(officer)
library(flextable)
base_dir <- "C:/Users/wppjw/OneDrive - Cardiff University/Papers/SHRN/Gambling MAHIDA/Results/Final/v0.12"
v11_dir  <- "C:/Users/wppjw/OneDrive - Cardiff University/Papers/SHRN/Gambling MAHIDA/Results/Final/v0.11"
out_dir  <- base_dir

# ══════════════════════════════════════════════════════════════════════════════
# TABLE 1: Sample characteristics (MID subsample)
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ TABLE 1: Sample characteristics (MID) ═══\n")

cat("Reading imputed long-format data from v0.11...\n")
long <- read.csv(file.path(v11_dir, "imputed_dataset_m30_long.csv"),
                 stringsAsFactors = FALSE)

# Identify outcome-missing cases from imp 0 (original data where bet98/bet99
# outcomes were recoded to NA during imputation setup)
orig_full <- long[long$.imp == 0, ]
outcome_na_ids <- orig_full$.id[is.na(orig_full$gambleever) | is.na(orig_full$onlinegambling)]
cat(sprintf("Excluding %d outcome-missing (bet98/bet99) respondents by .id\n",
            length(outcome_na_ids)))

# Apply MID deletion across all imputations
long <- long[!(long$.id %in% outcome_na_ids), ]

orig <- long[long$.imp == 0, ]
N <- nrow(orig)
cat(sprintf("MID analysis N = %d\n", N))

n_schools <- length(unique(orig$schoolid_anonymous))
cat(sprintf("Schools = %d\n", n_schools))

imp_only <- long[long$.imp > 0, ]
m_imps <- max(imp_only$.imp)

desc_list <- list()
for (v in c("gender2", "ethnicity_5", "fas2_tertile")) {
  tbl <- imp_only %>%
    group_by(.imp, !!sym(v)) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(!!sym(v)) %>%
    summarise(n = round(mean(n)), .groups = "drop") %>%
    mutate(pct = round(100 * n / N, 1),
           variable = v,
           category = as.character(!!sym(v))) %>%
    select(variable, category, n, pct)
  desc_list[[v]] <- tbl
}

yr_tbl <- orig %>%
  group_by(year) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(100 * n / N, 1),
         variable = "year",
         category = as.character(year)) %>%
  select(variable, category, n, pct)
desc_list[["year"]] <- yr_tbl

# Outcomes are observed (not imputed) in MID — same across all imputations
prev_ever <- imp_only %>%
  group_by(.imp) %>%
  summarise(prev = mean(gambleever, na.rm = TRUE), .groups = "drop")
avg_prev_ever <- mean(prev_ever$prev)
n_ever <- round(avg_prev_ever * N)

prev_online <- imp_only %>%
  group_by(.imp) %>%
  summarise(prev = mean(onlinegambling, na.rm = TRUE), .groups = "drop")
avg_prev_online <- mean(prev_online$prev)
n_online <- round(avg_prev_online * N)

prev_tbl <- data.frame(
  variable = c("gambleever", "onlinegambling"),
  category = c("Yes", "Yes"),
  n = c(n_ever, n_online),
  pct = c(round(100 * avg_prev_ever, 1), round(100 * avg_prev_online, 1))
)
desc_list[["outcomes"]] <- prev_tbl

desc_all <- bind_rows(desc_list)

cat("\nTable 1 descriptives:\n")
print(desc_all, n = 30)

write.csv(desc_all, file.path(out_dir, "table1_descriptives.csv"), row.names = FALSE)
cat("Saved: table1_descriptives.csv\n")

# Free memory
rm(long, imp_only)
gc()

# Build Table 1 flextable
t1_rows <- list()
add_t1 <- function(var, cat, n_val, pct_val) {
  t1_rows[[length(t1_rows) + 1]] <<- data.frame(
    Variable = var, Category = cat,
    n = format(n_val, big.mark = ","),
    `%` = sprintf("%.1f", pct_val),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

gender_order <- c("Boy", "Girl", "Gender diverse")
desc_gender <- desc_all %>% filter(variable == "gender2")
for (g in gender_order) {
  row <- desc_gender %>% filter(category == g)
  if (nrow(row) == 0) {
    row <- desc_gender %>% filter(category == "Neither")
    g <- "Gender diverse"
  }
  var_label <- ifelse(g == gender_order[1], "Gender identity", "")
  add_t1(var_label, g, row$n, row$pct)
}

eth_order <- c("White British", "Black/Black British", "Asian/Asian British",
               "Mixed/Multiple", "Other")
desc_eth <- desc_all %>% filter(variable == "ethnicity_5")
for (e in eth_order) {
  row <- desc_eth %>% filter(category == e)
  var_label <- ifelse(e == eth_order[1], "Ethnicity", "")
  add_t1(var_label, e, row$n, row$pct)
}

fas_order <- c("Low", "Medium", "High")
desc_fas <- desc_all %>% filter(variable == "fas2_tertile")
for (f in fas_order) {
  row <- desc_fas %>% filter(category == f)
  var_label <- ifelse(f == fas_order[1], "Family affluence (FAS III)", "")
  add_t1(var_label, f, row$n, row$pct)
}

desc_year <- desc_all %>% filter(variable == "year")
for (y in c("2023", "2025")) {
  row <- desc_year %>% filter(category == y)
  var_label <- ifelse(y == "2023", "Survey year", "")
  add_t1(var_label, y, row$n, row$pct)
}

row_ever <- desc_all %>% filter(variable == "gambleever")
add_t1("Ever gambled", "Yes", row_ever$n, row_ever$pct)

row_online <- desc_all %>% filter(variable == "onlinegambling")
add_t1("Online gambling", "Yes", row_online$n, row_online$pct)

t1_df <- do.call(rbind, t1_rows)

ft1 <- flextable(t1_df) %>%
  font(fontname = "Aptos", part = "all") %>%
  fontsize(size = 10, part = "body") %>%
  fontsize(size = 11, part = "header") %>%
  bold(part = "header") %>%
  align(j = 1:2, align = "left", part = "all") %>%
  align(j = 3:4, align = "center", part = "all") %>%
  padding(padding.top = 2, padding.bottom = 2,
          padding.left = 3, padding.right = 3, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body") %>%
  width(width = c(2.5, 2.0, 1.0, 0.8))

cat("Table 1 flextable built.\n")

# ══════════════════════════════════════════════════════════════════════════════
# TABLE 2: Combined model results
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ TABLE 2: Combined model results (MID) ═══\n")

merchant <- read.csv(file.path(base_dir, "merchant_table2_MID.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)

colnames(merchant) <- c("Statistic", "M1", "M2", "M3", "M1 ", "M2 ", "M3 ")

n_cols <- ncol(merchant)
data_cols <- 2:n_cols

is_section <- apply(merchant[, data_cols, drop = FALSE], 1, function(row) {
  all(trimws(row) == "")
})

ft2 <- flextable(merchant) %>%
  font(fontname = "Aptos", part = "all") %>%
  fontsize(size = 8, part = "body") %>%
  fontsize(size = 9, part = "header") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = data_cols, align = "center", part = "all") %>%
  padding(padding.top = 1, padding.bottom = 1,
          padding.left = 2, padding.right = 2, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body")

section_rows <- which(is_section)
if (length(section_rows) > 0) {
  ft2 <- ft2 %>% bold(i = section_rows, j = 1) %>%
    italic(i = section_rows, j = 1) %>%
    fontsize(i = section_rows, j = 1, size = 9)
}

ft2 <- ft2 %>%
  add_header_row(
    values = c("", "Ever gambled", "Online gambling"),
    colwidths = c(1, 3, 3),
    top = TRUE
  ) %>%
  bold(part = "header") %>%
  align(align = "center", part = "header") %>%
  align(j = 1, align = "left", part = "header") %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline(i = 1, border = fp_border(color = "black", width = 1), part = "header")

ft2 <- ft2 %>%
  vline(j = 4, border = fp_border(color = "grey70", width = 0.5), part = "all")

ft2 <- ft2 %>% width(width = c(2.2, 1.4, 1.4, 1.4, 1.4, 1.4, 1.4))

cat("Table 2 flextable built.\n")

# ══════════════════════════════════════════════════════════════════════════════
# TABLES S1 & S2: Stratum-level predicted prevalence
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ TABLES S1 & S2: Stratum predictions ═══\n")

build_stratum_table <- function(csv_path, table_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)

  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"

  dat <- dat %>% arrange(prob_pred_B)
  dat$rank <- 1:nrow(dat)

  tab <- data.frame(
    Rank = dat$rank,
    Gender = dat$gender2,
    Ethnicity = dat$ethnicity_5,
    FAS = dat$fas2_tertile,
    N = format(dat$strataN, big.mark = ","),
    `Obs %` = sprintf("%.1f", dat$obs_mean * 100),
    `Pred % (95% CI)` = sprintf("%.1f (%.1f, %.1f)",
                                 dat$prob_pred_B * 100,
                                 dat$prob_lower_B * 100,
                                 dat$prob_upper_B * 100),
    `Int. effect pp (95% CI)` = ifelse(
      dat$prob_interaction_sig == "significant",
      sprintf("%+.1f (%+.1f, %+.1f)*",
              dat$prob_interaction * 100,
              dat$prob_interaction_lower * 100,
              dat$prob_interaction_upper * 100),
      sprintf("%+.1f (%+.1f, %+.1f)",
              dat$prob_interaction * 100,
              dat$prob_interaction_lower * 100,
              dat$prob_interaction_upper * 100)
    ),
    stringsAsFactors = FALSE, check.names = FALSE
  )

  ft <- flextable(tab) %>%
    font(fontname = "Aptos", part = "all") %>%
    fontsize(size = 8, part = "body") %>%
    fontsize(size = 9, part = "header") %>%
    bold(part = "header") %>%
    align(j = 1, align = "center", part = "all") %>%
    align(j = 2:4, align = "left", part = "all") %>%
    align(j = 5:8, align = "center", part = "all") %>%
    padding(padding.top = 1, padding.bottom = 1,
            padding.left = 2, padding.right = 2, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body") %>%
    width(width = c(0.5, 1.1, 1.5, 0.6, 0.7, 0.6, 1.5, 2.0))

  cat(sprintf("  %s: %d strata\n", table_label, nrow(tab)))
  ft
}

ft_s1 <- build_stratum_table(
  file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
  "Table S1 (ever gambled)"
)

ft_s2 <- build_stratum_table(
  file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
  "Table S2 (online gambling)"
)

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 1: Tiled forest plots
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ FIGURE 1: Tiled forest plots ═══\n")

eth_short <- c("White British" = "White British", "Black/Black British" = "Black",
               "Asian/Asian British" = "Asian", "Mixed/Multiple" = "Mixed",
               "Other" = "Other")
fas_short <- c("Low" = "Low", "Medium" = "Med", "High" = "High")

make_forest <- function(csv_path, panel_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"
  dat$eth_part  <- eth_short[dat$ethnicity_5]
  dat$rest_part <- paste0(" ", dat$gender2, " ", fas_short[dat$fas2_tertile])
  dat$label_plain <- paste0(dat$eth_part, dat$rest_part)
  dat <- dat %>% arrange(prob_pred_B)
  dat$label_plain <- factor(dat$label_plain, levels = dat$label_plain)
  eth_ordered <- dat$eth_part
  rest_ordered <- dat$rest_part
  lvls <- levels(dat$label_plain)
  label_fn <- function(breaks) {
    lapply(breaks, function(b) {
      idx <- match(b, lvls)
      if (is.na(idx)) return(b)
      bquote(bold(.(eth_ordered[idx])) * .(rest_ordered[idx]))
    })
  }
  dat$gender_colour <- factor(dat$gender2, levels = c("Boy", "Girl", "Gender diverse"))
  dat$fas_shape <- factor(dat$fas2_tertile, levels = c("Low", "Medium", "High"))
  pwgm <- mean(dat$prob_pred_B)

  ggplot(dat, aes(x = prob_pred_B * 100, y = label_plain,
                  colour = gender_colour, shape = fas_shape)) +
    geom_vline(xintercept = pwgm * 100, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = prob_lower_B * 100, xmax = prob_upper_B * 100),
                    size = 0.5, linewidth = 0.45) +
    scale_colour_manual(values = c("Boy" = "#E41A1C", "Girl" = "#377EB8",
                                   "Gender diverse" = "#4DAF4A"),
                        name = "Gender") +
    scale_shape_manual(values = c("Low" = 15, "Medium" = 16, "High" = 17),
                       name = "FAS Tertile") +
    scale_y_discrete(labels = label_fn) +
    labs(x = "Predicted prevalence (%)", y = NULL,
         subtitle = panel_label) +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 9),
          axis.title.x = element_text(size = 10),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          legend.position = "right",
          legend.box = "vertical",
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 10),
          plot.subtitle = element_text(size = 12, face = "bold"),
          plot.margin = margin(5, 10, 5, 5))
}

p1a <- make_forest(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                   "A: Ever gambled")
p1b <- make_forest(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                   "B: Online gambling")

legend <- get_legend(p1a + theme(legend.position = "bottom",
                                  legend.box = "horizontal",
                                  legend.text = element_text(size = 10),
                                  legend.title = element_text(size = 11),
                                  legend.background = element_rect(fill = "white", colour = NA),
                                  legend.key = element_rect(fill = "white", colour = NA)))
p1a <- p1a + theme(legend.position = "none")
p1b <- p1b + theme(legend.position = "none")

fig1 <- plot_grid(
  plot_grid(p1a, p1b, ncol = 2, rel_widths = c(1, 1)),
  legend, ncol = 1, rel_heights = c(1, 0.05)
) + theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave(file.path(out_dir, "figure1_tiled_forest.png"), fig1,
       width = 11, height = 7.5, dpi = 300)
cat("Saved: figure1_tiled_forest.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 2: Tiled interaction plots
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ FIGURE 2: Tiled interaction plots ═══\n")

make_interaction <- function(csv_path, panel_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"

  if (!"label" %in% names(dat)) {
    dat$label <- paste0(
      eth_short[dat$ethnicity_5], " ",
      dat$gender2, " ",
      fas_short[dat$fas2_tertile]
    )
  }

  dat <- dat %>% arrange(prob_interaction)
  dat$rank <- 1:nrow(dat)
  dat$smart_label <- ifelse(dat$prob_interaction_sig == "significant",
                            dat$label, "")

  sig_dat <- dat %>% filter(smart_label != "")
  neg_sig <- sig_dat %>% filter(prob_interaction < 0) %>% arrange(prob_interaction)
  pos_sig <- sig_dat %>% filter(prob_interaction >= 0) %>% arrange(prob_interaction)
  n_neg <- nrow(neg_sig)
  n_pos <- nrow(pos_sig)

  if (n_neg > 0) {
    y_min <- min(neg_sig$prob_interaction * 100)
    neg_sig$y_target <- seq(from = y_min - 1, by = 1.6, length.out = n_neg)
  }
  if (n_pos > 0) {
    y_min_pos <- min(pos_sig$prob_interaction * 100)
    pos_sig$y_target <- seq(from = y_min_pos - 0.5, by = 1.6, length.out = n_pos)
  }

  p <- ggplot(dat, aes(x = rank, y = prob_interaction * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(ymin = prob_interaction_lower * 100,
                        ymax = prob_interaction_upper * 100,
                        colour = prob_interaction_sig), size = 0.45, linewidth = 0.4) +
    scale_colour_manual(values = c("significant" = "red", "not significant" = "grey40"),
                        name = "Interaction")

  x_left_anchor  <- -8
  x_right_anchor <- 55

  if (n_neg > 0) {
    p <- p +
      geom_segment(data = neg_sig,
                   aes(x = rank, xend = x_left_anchor + 1,
                       y = prob_interaction * 100, yend = y_target),
                   colour = "grey50", linewidth = 0.2) +
      geom_text(data = neg_sig,
                aes(x = x_left_anchor, y = y_target, label = smart_label),
                size = 2.7, fontface = "bold", hjust = 1, colour = "black")
  }

  if (n_pos > 0) {
    p <- p +
      geom_segment(data = pos_sig,
                   aes(x = rank, xend = x_right_anchor - 1,
                       y = prob_interaction * 100, yend = y_target),
                   colour = "grey50", linewidth = 0.2) +
      geom_text(data = pos_sig,
                aes(x = x_right_anchor, y = y_target, label = smart_label),
                size = 2.7, fontface = "bold", hjust = 0, colour = "black")
  }

  p +
    scale_x_continuous(breaks = seq(0, 45, 10)) +
    labs(x = "Stratum rank", y = "Interaction effect (percentage points)",
         subtitle = panel_label) +
    theme_minimal(base_size = 11) +
    coord_cartesian(xlim = c(-22, 68), clip = "off") +
    theme(axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          legend.position = "bottom",
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 10),
          plot.subtitle = element_text(size = 12, face = "bold"),
          plot.margin = margin(5, 10, 5, 10))
}

p2a <- make_interaction(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                        "A: Ever gambled")
p2b <- make_interaction(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                        "B: Online gambling")

fig2 <- plot_grid(p2a, p2b, ncol = 1, rel_heights = c(1, 1))

ggsave(file.path(out_dir, "figure2_tiled_interactions.png"), fig2,
       width = 11, height = 7.5, dpi = 300)
cat("Saved: figure2_tiled_interactions.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S1: Shrinkage histograms
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ FIGURE S1: Shrinkage histograms ═══\n")

make_triptych <- function(csv_path, row_label) {
  strat_dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  strat_dat$diff <- strat_dat$prob_pred_B - strat_dat$prob_fixed_B

  mean_fixed <- mean(strat_dat$prob_fixed_B)
  mean_total <- mean(strat_dat$prob_pred_B)
  mean_diff  <- mean(strat_dat$diff)

  pA <- ggplot(strat_dat, aes(x = prob_fixed_B)) +
    geom_histogram(fill = "grey70", colour = "grey40", bins = 15) +
    geom_vline(xintercept = mean_fixed, colour = "red", linewidth = 0.8) +
    labs(x = "Predicted probability", y = "Count",
         subtitle = paste0(row_label, " — A: Fixed effects")) +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(10, 10, 5, 5))

  pB <- ggplot(strat_dat, aes(x = prob_pred_B)) +
    geom_histogram(fill = "grey70", colour = "grey40", bins = 15) +
    geom_vline(xintercept = mean_total, colour = "red", linewidth = 0.8) +
    labs(x = "Predicted probability", y = "Count",
         subtitle = "B: Total model (with random effects)") +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(10, 10, 5, 5))

  pC <- ggplot(strat_dat, aes(x = diff)) +
    geom_histogram(fill = "grey70", colour = "grey40", bins = 15) +
    geom_vline(xintercept = mean_diff, colour = "red", linewidth = 0.8) +
    labs(x = "Difference (total - fixed)", y = "Count",
         subtitle = "C: Difference") +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(10, 10, 5, 5))

  plot_grid(pA, pB, pC, ncol = 3, rel_widths = c(1, 1, 1))
}

row_ever   <- make_triptych(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                            "Ever gambled")
row_online <- make_triptych(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                            "Online gambling")

figS1 <- plot_grid(
  row_ever, row_online,
  ncol = 1, rel_heights = c(1, 1)
) + theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave(file.path(out_dir, "figureS1_shrinkage_histograms.png"), figS1,
       width = 11, height = 6, dpi = 300)
cat("Saved: figureS1_shrinkage_histograms.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# ASSEMBLE WORD DOCUMENT
# ══════════════════════════════════════════════════════════════════════════════
cat("\n═══ ASSEMBLING WORD DOCUMENT ═══\n")

N_fmt <- format(N, big.mark = ",")

doc <- read_docx()

# ── Table 1 ──
doc <- doc %>%
  body_add_par(
    paste0("Table 1. Sample characteristics (N = ", N_fmt, ")"),
    style = "heading 2"
  ) %>%
  body_add_flextable(ft1) %>%
  body_add_par(
    paste0("FAS III = Family Affluence Scale III."),
    style = "Normal"
  ) %>%
  body_add_par("", style = "Normal")

# ── Table 2 ──
doc <- doc %>%
  body_end_section_portrait() %>%
  body_add_par(
    paste0("Table 2. Logistic MAIHDA model results for gambling among ",
           "high-school students at the intersection of gender, ethnicity ",
           "and household-level affluence (N = ", N_fmt, ")"),
    style = "heading 2"
  ) %>%
  body_add_flextable(ft2) %>%
  body_add_par(
    paste0("Model 1 = null (intercept + stratum RE). ",
           "Model 2 = year (fixed) + stratum and school REs. ",
           "Model 3 = additive main effects + year (fixed) + stratum and school REs. ",
           "Intercept shown as exponentiated coefficient [95% CI]. ",
           "Odds ratios shown as OR [95% CI]. ",
           "Reference categories: Girl, White British, High FAS, Year 2023. ",
           "VPC = variance partition coefficient. ",
           "PCV = proportional change in variance. ",
           "Multiple imputation then deletion (MID; Von Hippel, 2007) with ",
           "m = 30 imputations."),
    style = "Normal"
  ) %>%
  body_end_section_landscape()

# ── Figure 1 ──
doc <- doc %>%
  body_add_par("Figure 1. Predicted prevalence by intersectional stratum (Model 3)",
               style = "heading 2") %>%
  body_add_img(file.path(out_dir, "figure1_tiled_forest.png"),
               width = 7, height = 5) %>%
  body_add_par(
    paste0("Panel A: ever gambled. Panel B: online gambling. Each point ",
           "represents one of 45 intersectional strata, ranked by predicted ",
           "prevalence. Horizontal lines show 95% confidence intervals. The ",
           "dashed vertical line indicates the precision-weighted grand mean. ",
           "Point colour indicates gender identity (red = boy, blue = girl, ",
           "green = gender diverse); point shape indicates FAS tertile ",
           "(square = low, circle = medium, triangle = high); bold axis ",
           "labels indicate ethnicity."),
    style = "Normal"
  ) %>%
  body_add_par("", style = "Normal")

# ── Figure 2 ──
doc <- doc %>%
  body_add_par("Figure 2. Interaction effects on the probability scale (Model 3)",
               style = "heading 2") %>%
  body_add_img(file.path(out_dir, "figure2_tiled_interactions.png"),
               width = 7, height = 5) %>%
  body_add_par(
    paste0("Panel A: ever gambled. Panel B: online gambling. Each point ",
           "represents the difference between the total predicted probability ",
           "(fixed plus stratum random effect) and the additive-only prediction ",
           "for each stratum, in percentage points. Vertical lines show 95% ",
           "confidence intervals. Red points indicate strata with significant ",
           "intersectional interaction effects (95% CI excluding zero). ",
           "Labelled strata are identified by their intersectional composition."),
    style = "Normal"
  ) %>%
  body_add_par("", style = "Normal")

# ── Supplementary heading ──
doc <- doc %>%
  body_add_par("Supplementary material", style = "heading 1")

# ── Table S1 ──
doc <- doc %>%
  body_end_section_portrait() %>%
  body_add_par(
    paste0("Table S1. Predicted prevalence and interaction effects for all ",
           "45 intersectional strata: ever gambled (Model 3)"),
    style = "heading 2"
  ) %>%
  body_add_flextable(ft_s1) %>%
  body_add_par(
    paste0("Notes: Ranked by predicted prevalence from Model 3 (lowest to highest). ",
           "Pred % = predicted prevalence with 95% confidence interval. ",
           "Int. effect = interaction effect on the probability scale in ",
           "percentage points (difference between total predicted probability ",
           "and additive-only prediction). * = significant interaction. ",
           "Obs % = observed prevalence. FAS = Family Affluence Scale III tertile."),
    style = "Normal"
  ) %>%
  body_end_section_landscape()

# ── Table S2 ──
doc <- doc %>%
  body_add_par(
    paste0("Table S2. Predicted prevalence and interaction effects for all ",
           "45 intersectional strata: online gambling (Model 3)"),
    style = "heading 2"
  ) %>%
  body_add_flextable(ft_s2) %>%
  body_add_par(
    paste0("Notes: Ranked by predicted prevalence from Model 3 (lowest to highest). ",
           "Pred % = predicted prevalence with 95% confidence interval. ",
           "Int. effect = interaction effect on the probability scale in ",
           "percentage points (difference between total predicted probability ",
           "and additive-only prediction). * = significant interaction. ",
           "Obs % = observed prevalence. FAS = Family Affluence Scale III tertile."),
    style = "Normal"
  ) %>%
  body_end_section_landscape()

# ── Figure S1 ──
doc <- doc %>%
  body_add_par(
    paste0("Figure S1. Predicted probabilities of gambling from Model 3 ",
           "fixed effects and total model estimates"),
    style = "heading 2"
  ) %>%
  body_add_img(file.path(out_dir, "figureS1_shrinkage_histograms.png"),
               width = 7, height = 4) %>%
  body_add_par(
    paste0("Notes: Histograms of predicted probabilities estimated from the ",
           "(A) fixed effects and (B) total model (fixed plus random effects) ",
           "portions of Model 3, and (C) the difference between total model ",
           "and fixed effects estimates. Panel A represents the additive-only ",
           "predictions based on gender identity, ethnicity, family affluence, ",
           "and survey year. Panel B incorporates the stratum-level random ",
           "intercept, which adjusts predictions toward the grand mean ",
           "(shrinkage). Panel C illustrates the magnitude and direction of ",
           "these adjustments: values near zero indicate strata well-described ",
           "by additive main effects alone, while larger deviations indicate ",
           "intersectional interaction effects. The red vertical line indicates ",
           "the mean across all 45 strata. The tighter distribution in Panel B ",
           "relative to Panel A reflects the shrinkage property of the ",
           "multilevel model."),
    style = "Normal"
  )

docx_path <- file.path(out_dir, "manuscript_tables_figures_v0.12.docx")
print(doc, target = docx_path)
cat(sprintf("\n══════════════════════════════════════════════════════════════════\n"))
cat(sprintf("  SAVED: %s\n", docx_path))
cat(sprintf("══════════════════════════════════════════════════════════════════\n"))
