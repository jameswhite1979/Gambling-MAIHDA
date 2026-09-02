################################################################################
# Complete-case MAIHDA analysis with FAS tertiles — grade-adjusted (v2.1)
#
# CHANGE FROM cc_maihda_analysis.R (v0.13):
#   School year (grade) is now included as a fixed-effect covariate in Model 2
#   and Model 3, entered as a FACTOR (reference = lowest year present, Year 7),
#   so this complete-case sensitivity analysis matches the model specification
#   in mahida_v2.1.R (the multiply-imputed main analysis).
#
#     Model 1: outcome ~ (1 | stratum)                                [unchanged]
#     Model 2: outcome ~ year + gradef + (1 | stratum) + (1 | schoolid_anonymous)
#     Model 3: outcome ~ gender2 + ethnicity_5 + fas2_tertile + year + gradef +
#                        (1 | stratum) + (1 | schoolid_anonymous)
#
#   Model 2 fixed effects are now tabulated in full (Wald CIs), so Table 2 can
#   report school-year odds ratios in the Model 2 column as well as Model 3.
#
# Runs both outcomes: gambleever + onlinegambling
# Outputs: Merchant Table 2 CSV, supplementary tables, Word document
################################################################################

library(lme4)
library(merTools)
library(haven)
library(dplyr)
library(officer)
library(flextable)

base_dir   <- "C:/Users/wppjw/OneDrive - Cardiff University/Papers/SHRN/Gambling MAHIDA"
data_path  <- file.path(base_dir, "Data", "Gambling_JW_2023_25 source data.dta")
out_dir    <- file.path(base_dir, "Results", "Final", "v0.15")  # grade-adjusted
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

sigma2_e <- pi^2 / 3
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))

# ══════════════════════════════════════════════════════════════════════════════
# DATA PREPARATION
# ══════════════════════════════════════════════════════════════════════════════
cat("Loading and cleaning data...\n")
dat <- read_dta(data_path)

dat$gender <- as.numeric(dat$gender)
dat$gender[dat$gender == 98] <- NA
dat$gender2 <- factor(dat$gender, levels = c(1, 2, 3),
                      labels = c("Boy", "Girl", "Neither"))

dat$year  <- as.numeric(dat$year)
dat$grade <- as.numeric(dat$grade)
dat <- dat[(dat$year == 2025 & dat$grade >= 7 & dat$grade <= 11) |
           (dat$year == 2023 & dat$grade >= 10 & dat$grade <= 11), ]

dat$bet98 <- as.integer(dat$bet98)
dat$bet99 <- as.integer(dat$bet99)
bet_mask <- (dat$bet98 == 1 | dat$bet99 == 1)
bet_mask[is.na(bet_mask)] <- FALSE
dat <- dat[!bet_mask, ]

cat(sprintf("After grade filter + bet exclusion: %d\n", nrow(dat)))

# Ethnicity
dat$ethnicity_5 <- factor(as.numeric(dat$ethnicity_5),
                          levels = c(1, 2, 3, 4, 5),
                          labels = c("White British", "Black/Black British",
                                     "Asian/Asian British", "Mixed/Multiple", "Other"))

# FAS tertiles from continuous fas score
dat$fas <- as.numeric(dat$fas)
fas_valid <- dat$fas[!is.na(dat$fas)]
cuts <- quantile(fas_valid, probs = c(1/3, 2/3), na.rm = TRUE)
cat(sprintf("FAS tertile cut-points: %.1f and %.1f\n", cuts[1], cuts[2]))

dat$fas2_tertile <- cut(dat$fas,
                        breaks = c(-Inf, cuts[1], cuts[2], Inf),
                        labels = c("Low", "Medium", "High"),
                        right = TRUE)

cat("FAS distribution (before listwise deletion):\n")
print(table(dat$fas2_tertile, useNA = "always"))

dat$gambleever <- as.integer(dat$gambleever)
dat$onlinegambling <- as.integer(dat$onlinegambling)
dat$schoolid_anonymous <- factor(as.numeric(dat$schoolid_anonymous))
dat$year <- factor(dat$year)

# School year (grade) as a factor; reference = lowest year present (Year 7)
dat$gradef <- factor(dat$grade)

# Listwise deletion on ALL axis variables + BOTH outcomes + year + school year + school
axis_vars <- c("gender2", "ethnicity_5", "fas2_tertile")
dat <- dat[complete.cases(dat[, c(axis_vars, "gambleever", "onlinegambling",
                                   "year", "gradef", "schoolid_anonymous")]), ]
dat$schoolid_anonymous <- droplevels(dat$schoolid_anonymous)
dat$gradef <- droplevels(dat$gradef)

N <- nrow(dat)
n_schools <- nlevels(dat$schoolid_anonymous)
cat(sprintf("\nComplete-case N: %d\n", N))
cat(sprintf("Schools: %d\n", n_schools))

cat("\nFAS distribution (after listwise deletion):\n")
print(table(dat$fas2_tertile))

cat("\nSurvey year x school year (complete-case sample):\n")
print(table(dat$year, dat$gradef))
grade_ref <- levels(dat$gradef)[1]
cat(sprintf("School year factor levels: %s (reference = Year %s)\n",
            paste(levels(dat$gradef), collapse = ", "), grade_ref))

# Strata
dat$stratum <- as.integer(as.numeric(dat$gender2)) * 100 +
               as.integer(as.numeric(dat$ethnicity_5)) * 10 +
               as.integer(as.numeric(dat$fas2_tertile))
dat$stratum <- factor(dat$stratum)

n_strata <- nlevels(dat$stratum)
cat(sprintf("Strata: %d\n", n_strata))

strata_summary <- dat %>%
  group_by(stratum) %>%
  summarise(gender2 = first(gender2),
            ethnicity_5 = first(ethnicity_5),
            fas2_tertile = first(fas2_tertile),
            strataN = n(), .groups = "drop") %>%
  arrange(stratum)

# Reference levels
dat$gender2 <- relevel(dat$gender2, ref = "Girl")
dat$ethnicity_5 <- relevel(dat$ethnicity_5, ref = "White British")
dat$fas2_tertile <- relevel(dat$fas2_tertile, ref = "High")

# ══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════
fmt_or <- function(or, lo, hi) sprintf("%.2f [%.2f, %.2f]", or, lo, hi)

# Fixed-effect table (log-odds, Wald CIs, odds ratios) from a fitted glmer
fe_table <- function(mod) {
  fe <- summary(mod)$coefficients
  ci <- confint(mod, parm = "beta_", method = "Wald")
  data.frame(
    term     = rownames(fe),
    estimate = fe[, "Estimate"],
    se       = fe[, "Std. Error"],
    z        = fe[, "z value"],
    p        = fe[, "Pr(>|z|)"],
    ci_lower = ci[, 1],
    ci_upper = ci[, 2],
    OR       = exp(fe[, "Estimate"]),
    OR_lower = exp(ci[, 1]),
    OR_upper = exp(ci[, 2]),
    row.names = NULL
  )
}

run_maihda <- function(outcome_var, outcome_label) {
  cat(sprintf("\n══════ %s ══════\n", toupper(outcome_label)))

  # ── Model 1 (null: intercept + stratum RE only) ──
  cat("Fitting Model 1 (null)...\n")
  f1 <- as.formula(paste0(outcome_var, " ~ (1 | stratum)"))
  m1 <- glmer(f1, data = dat, family = binomial, control = ctrl)
  fe_m1 <- summary(m1)$coefficients
  vc_m1 <- as.data.frame(VarCorr(m1))

  m1_int <- fe_m1[1, "Estimate"]
  m1_int_se <- fe_m1[1, "Std. Error"]
  m1_s2u <- vc_m1$vcov[1]

  # ── Model 2 (year + school year + stratum + school REs) ──
  cat("Fitting Model 2 (year + school year)...\n")
  f2 <- as.formula(paste0(outcome_var,
    " ~ year + gradef + (1 | stratum) + (1 | schoolid_anonymous)"))
  m2 <- glmer(f2, data = dat, family = binomial, control = ctrl)
  fe_m2 <- summary(m2)$coefficients
  vc_m2 <- as.data.frame(VarCorr(m2))
  m2_s2s <- vc_m2$vcov[vc_m2$grp == "stratum"]
  m2_s2sc <- vc_m2$vcov[vc_m2$grp == "schoolid_anonymous"]
  m2_int <- fe_m2["(Intercept)", "Estimate"]
  m2_int_se <- fe_m2["(Intercept)", "Std. Error"]

  # Full Model 2 fixed-effect table (year + school year), so Table 2 can report
  # school-year odds ratios in the Model 2 column as well as Model 3.
  fixed_effects_A <- fe_table(m2)

  cat("Model 2 fixed effects:\n")
  print(fixed_effects_A[, c("term", "OR", "OR_lower", "OR_upper", "p")], row.names = FALSE)

  # ── Model 3 (additive main effects + year + school year + stratum and school REs) ──
  cat("Fitting Model 3...\n")
  f3 <- as.formula(paste0(outcome_var,
    " ~ gender2 + ethnicity_5 + fas2_tertile + year + gradef + (1 | stratum) + (1 | schoolid_anonymous)"))
  m3 <- glmer(f3, data = dat, family = binomial, control = ctrl)
  vc_m3 <- as.data.frame(VarCorr(m3))
  m3_s2s <- vc_m3$vcov[vc_m3$grp == "stratum"]
  m3_s2sc <- vc_m3$vcov[vc_m3$grp == "schoolid_anonymous"]

  fixed_effects <- fe_table(m3)

  cat("Model 3 fixed effects:\n")
  print(fixed_effects[, c("term", "OR", "OR_lower", "OR_upper", "p")], row.names = FALSE)

  # ── VPC / PCV ──
  vpc <- function(s2s, s2sc = 0) s2s / (s2s + s2sc + sigma2_e)
  vpc_m1 <- vpc(m1_s2u)
  vpc_m2s <- vpc(m2_s2s, m2_s2sc)
  vpc_m2sc <- m2_s2sc / (m2_s2s + m2_s2sc + sigma2_e)
  vpc_m3s <- vpc(m3_s2s, m3_s2sc)
  vpc_m3sc <- m3_s2sc / (m3_s2s + m3_s2sc + sigma2_e)
  pcv_m1m2 <- (m1_s2u - m2_s2s) / m1_s2u
  pcv_m2m3 <- (m2_s2s - m3_s2s) / m2_s2s

  cat(sprintf("\nVPC stratum: M1=%.2f%% M2=%.2f%% M3=%.2f%%\n",
              100*vpc_m1, 100*vpc_m2s, 100*vpc_m3s))
  cat(sprintf("PCV M1→M2: %.2f%%, PCV M2→M3: %.2f%%\n", 100*pcv_m1m2, 100*pcv_m2m3))

  # ── Stratum predictions ──
  cat("Computing stratum predictions with REsim...\n")
  dat$logit_stratum_B <- predict(m3, type = "link", re.form = ~(1 | stratum))
  dat$logit_fixed_B <- as.numeric(predict(m3, type = "link", re.form = NA))

  re_sim <- REsim(m3, n.sims = 1000)
  re_stratum_sim <- re_sim[re_sim$groupFctr == "stratum", ]
  re_stratum_sim$stratum <- re_stratum_sim$groupID
  re_stratum_sim$sig <- ifelse(
    re_stratum_sim$median - 1.96 * re_stratum_sim$sd > 0 |
    re_stratum_sim$median + 1.96 * re_stratum_sim$sd < 0,
    "significant", "not significant")

  stratum_preds <- dat %>%
    group_by(stratum) %>%
    summarise(logit_pred_B = mean(logit_stratum_B),
              logit_fixed_B = mean(logit_fixed_B),
              obs_mean = mean(.data[[outcome_var]]),
              .groups = "drop")

  stratum_preds <- merge(stratum_preds,
    re_stratum_sim[, c("stratum", "mean", "median", "sd", "sig")],
    by = "stratum", all.x = TRUE)
  names(stratum_preds)[names(stratum_preds) == "mean"] <- "re_mean"
  names(stratum_preds)[names(stratum_preds) == "median"] <- "re_median"
  names(stratum_preds)[names(stratum_preds) == "sd"] <- "re_sd"

  stratum_preds$logit_lower_B <- stratum_preds$logit_fixed_B +
    stratum_preds$re_mean - 1.96 * stratum_preds$re_sd
  stratum_preds$logit_upper_B <- stratum_preds$logit_fixed_B +
    stratum_preds$re_mean + 1.96 * stratum_preds$re_sd

  stratum_preds$prob_pred_B  <- plogis(stratum_preds$logit_pred_B)
  stratum_preds$prob_lower_B <- plogis(stratum_preds$logit_lower_B)
  stratum_preds$prob_upper_B <- plogis(stratum_preds$logit_upper_B)
  stratum_preds$prob_fixed_B <- plogis(stratum_preds$logit_fixed_B)

  stratum_preds <- merge(strata_summary, stratum_preds, by = "stratum")
  stratum_preds$rank_pred_B <- rank(stratum_preds$prob_pred_B)

  # ── Simulation-based interaction effects (probability scale) ──
  cat("Computing interaction effects on probability scale...\n")
  set.seed(12345)
  n_sims <- 1000

  sim_data <- stratum_preds[, c("stratum", "logit_pred_B", "logit_lower_B",
                                 "logit_upper_B", "logit_fixed_B")]
  sim_data$se_logit <- (sim_data$logit_pred_B - sim_data$logit_lower_B) / 1.96

  sim_expanded <- sim_data[rep(1:nrow(sim_data), each = n_sims), ]
  sim_expanded$sim_id <- rep(1:n_sims, times = nrow(sim_data))
  sim_expanded$logit_sim <- sim_expanded$logit_pred_B +
    rnorm(nrow(sim_expanded), mean = 0, sd = sim_expanded$se_logit)
  sim_expanded$prob_total <- plogis(sim_expanded$logit_sim)
  sim_expanded$prob_additive <- plogis(sim_expanded$logit_fixed_B)
  sim_expanded$prob_interaction <- sim_expanded$prob_total - sim_expanded$prob_additive

  sim_results <- sim_expanded %>%
    group_by(stratum) %>%
    summarise(
      prob_interaction_mean  = mean(prob_interaction),
      prob_interaction_lower = quantile(prob_interaction, 0.025),
      prob_interaction_upper = quantile(prob_interaction, 0.975),
      .groups = "drop") %>%
    mutate(sig = ifelse(prob_interaction_lower > 0 | prob_interaction_upper < 0,
                        "significant", "not significant"))

  # Merge interaction effects into stratum predictions
  stratum_preds <- merge(stratum_preds,
    sim_results[, c("stratum", "prob_interaction_mean",
                     "prob_interaction_lower", "prob_interaction_upper", "sig")],
    by = "stratum", all.x = TRUE)
  names(stratum_preds)[names(stratum_preds) == "prob_interaction_mean"] <- "prob_interaction"
  names(stratum_preds)[names(stratum_preds) == "sig.y"] <- "prob_interaction_sig"
  if ("sig.x" %in% names(stratum_preds)) {
    names(stratum_preds)[names(stratum_preds) == "sig.x"] <- "re_sig"
  }

  n_sig_interactions <- sum(sim_results$sig == "significant")
  cat(sprintf("Significant interactions: %d / %d\n", n_sig_interactions, nrow(sim_results)))

  # Return everything needed
  list(
    fixed_effects = fixed_effects,
    fixed_effects_A = fixed_effects_A,
    m1_int = m1_int, m1_int_se = m1_int_se, m1_s2u = m1_s2u,
    m2_int = m2_int, m2_int_se = m2_int_se,
    m2_s2s = m2_s2s, m2_s2sc = m2_s2sc,
    m3_s2s = m3_s2s, m3_s2sc = m3_s2sc,
    vpc_m1 = vpc_m1, vpc_m2s = vpc_m2s, vpc_m2sc = vpc_m2sc,
    vpc_m3s = vpc_m3s, vpc_m3sc = vpc_m3sc,
    pcv_m1m2 = pcv_m1m2, pcv_m2m3 = pcv_m2m3,
    stratum_preds = stratum_preds
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN BOTH OUTCOMES
# ══════════════════════════════════════════════════════════════════════════════
res_ever   <- run_maihda("gambleever", "Gambled in the past seven days")
res_online <- run_maihda("onlinegambling", "Higher-risk gambling")

# ══════════════════════════════════════════════════════════════════════════════
# BUILD MERCHANT TABLE 2
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══════ BUILDING TABLE 2 ══════\n")

get_fe <- function(fedf, term_name) {
  row <- fedf[fedf$term == term_name, ]
  if (nrow(row) == 0) {
    warning(sprintf("Term not found in fixed effects: %s", term_name))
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

fe_e   <- res_ever$fixed_effects      # Model 3 fixed effects, ever gambled
fe_o   <- res_online$fixed_effects    # Model 3 fixed effects, higher-risk gambling
fe_e_A <- res_ever$fixed_effects_A    # Model 2 fixed effects, ever gambled
fe_o_A <- res_online$fixed_effects_A  # Model 2 fixed effects, higher-risk gambling

add_row("Fixed effects", "", "", "", "", "", "")

# Intercept
intB_e <- get_fe(fe_e, "(Intercept)")
intB_o <- get_fe(fe_o, "(Intercept)")
add_row("Intercept: exp(Coef.)",
  sprintf("%.2f [%.2f, %.2f]", exp(res_ever$m1_int),
    exp(res_ever$m1_int - 1.96*res_ever$m1_int_se),
    exp(res_ever$m1_int + 1.96*res_ever$m1_int_se)),
  sprintf("%.2f [%.2f, %.2f]", exp(res_ever$m2_int),
    exp(res_ever$m2_int - 1.96*res_ever$m2_int_se),
    exp(res_ever$m2_int + 1.96*res_ever$m2_int_se)),
  sprintf("%.2f [%.2f, %.2f]", intB_e$or,
    exp(intB_e$est - 1.96*intB_e$se), exp(intB_e$est + 1.96*intB_e$se)),
  sprintf("%.2f [%.2f, %.2f]", exp(res_online$m1_int),
    exp(res_online$m1_int - 1.96*res_online$m1_int_se),
    exp(res_online$m1_int + 1.96*res_online$m1_int_se)),
  sprintf("%.2f [%.2f, %.2f]", exp(res_online$m2_int),
    exp(res_online$m2_int - 1.96*res_online$m2_int_se),
    exp(res_online$m2_int + 1.96*res_online$m2_int_se)),
  sprintf("%.2f [%.2f, %.2f]", intB_o$or,
    exp(intB_o$est - 1.96*intB_o$se), exp(intB_o$est + 1.96*intB_o$se)))

add_row("Odds ratios:", "", "", "", "", "", "")

# Year — reported for Models 2 and 3
add_row("Year (ref: 2023)", "", "", "", "", "", "")
yrA_e <- get_fe(fe_e_A, "year2025"); yrB_e <- get_fe(fe_e, "year2025")
yrA_o <- get_fe(fe_o_A, "year2025"); yrB_o <- get_fe(fe_o, "year2025")
add_row("  2025", "--",
  fmt_or(yrA_e$or, yrA_e$lo, yrA_e$hi),
  fmt_or(yrB_e$or, yrB_e$lo, yrB_e$hi), "--",
  fmt_or(yrA_o$or, yrA_o$lo, yrA_o$hi),
  fmt_or(yrB_o$or, yrB_o$lo, yrB_o$hi))

# ── School year (grade): factor, in Models 2 and 3; reference = lowest year ──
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

# Gender
add_row("Gender (ref: Girl)", "", "", "", "", "", "")
boy_e <- get_fe(fe_e, "gender2Boy")
boy_o <- get_fe(fe_o, "gender2Boy")
add_row("  Boy", "--", "--", fmt_or(boy_e$or, boy_e$lo, boy_e$hi),
        "--", "--", fmt_or(boy_o$or, boy_o$lo, boy_o$hi))

gd_e <- get_fe(fe_e, "gender2Neither")
gd_o <- get_fe(fe_o, "gender2Neither")
add_row("  Gender diverse", "--", "--", fmt_or(gd_e$or, gd_e$lo, gd_e$hi),
        "--", "--", fmt_or(gd_o$or, gd_o$lo, gd_o$hi))

# Ethnicity
add_row("Ethnicity (ref: White British)", "", "", "", "", "", "")
for (eth in c("Black/Black British", "Asian/Asian British", "Mixed/Multiple", "Other")) {
  term <- paste0("ethnicity_5", eth)
  fe_ee <- get_fe(fe_e, term)
  fe_oo <- get_fe(fe_o, term)
  add_row(paste0("  ", eth), "--", "--", fmt_or(fe_ee$or, fe_ee$lo, fe_ee$hi),
          "--", "--", fmt_or(fe_oo$or, fe_oo$lo, fe_oo$hi))
}

# FAS
add_row("FAS tertile (ref: High)", "", "", "", "", "", "")
for (fas in c("Low", "Medium")) {
  term <- paste0("fas2_tertile", fas)
  fe_ee <- get_fe(fe_e, term)
  fe_oo <- get_fe(fe_o, term)
  add_row(paste0("  ", fas), "--", "--", fmt_or(fe_ee$or, fe_ee$lo, fe_ee$hi),
          "--", "--", fmt_or(fe_oo$or, fe_oo$lo, fe_oo$hi))
}

# Random effects
add_row("Random effects", "", "", "", "", "", "")
add_row("  Variance: stratum",
  sprintf("%.4f", res_ever$m1_s2u), sprintf("%.4f", res_ever$m2_s2s),
  sprintf("%.4f", res_ever$m3_s2s),
  sprintf("%.4f", res_online$m1_s2u), sprintf("%.4f", res_online$m2_s2s),
  sprintf("%.4f", res_online$m3_s2s))
add_row("  Variance: school", "--",
  sprintf("%.4f", res_ever$m2_s2sc), sprintf("%.4f", res_ever$m3_s2sc),
  "--", sprintf("%.4f", res_online$m2_s2sc), sprintf("%.4f", res_online$m3_s2sc))

# Summary statistics
add_row("Summary statistics", "", "", "", "", "", "")
add_row("  VPC stratum (%)",
  sprintf("%.2f", 100*res_ever$vpc_m1), sprintf("%.2f", 100*res_ever$vpc_m2s),
  sprintf("%.2f", 100*res_ever$vpc_m3s),
  sprintf("%.2f", 100*res_online$vpc_m1), sprintf("%.2f", 100*res_online$vpc_m2s),
  sprintf("%.2f", 100*res_online$vpc_m3s))
add_row("  VPC school (%)", "--",
  sprintf("%.2f", 100*res_ever$vpc_m2sc), sprintf("%.2f", 100*res_ever$vpc_m3sc),
  "--", sprintf("%.2f", 100*res_online$vpc_m2sc), sprintf("%.2f", 100*res_online$vpc_m3sc))
add_row("  PCV M1-M2 (%)", "--",
  sprintf("%.2f", 100*res_ever$pcv_m1m2), "--",
  "--", sprintf("%.2f", 100*res_online$pcv_m1m2), "--")
add_row("  PCV M2-M3 (%)", "--", "--",
  sprintf("%.2f", 100*res_ever$pcv_m2m3),
  "--", "--", sprintf("%.2f", 100*res_online$pcv_m2m3))

add_row("N", as.character(N), as.character(N), as.character(N),
        as.character(N), as.character(N), as.character(N))
add_row("Strata", as.character(n_strata), as.character(n_strata), as.character(n_strata),
        as.character(n_strata), as.character(n_strata), as.character(n_strata))
add_row("Schools", "--", as.character(n_schools), as.character(n_schools),
        "--", as.character(n_schools), as.character(n_schools))

tab2 <- do.call(rbind, rows)
write.csv(tab2, file.path(out_dir, "cc_table2_merchant.csv"), row.names = FALSE)
cat("Saved: cc_table2_merchant.csv\n")

# ══════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY TABLES S1 & S2
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══════ SUPPLEMENTARY TABLES ══════\n")

build_supp_csv <- function(stratum_preds, label) {
  sp <- stratum_preds
  sp$gender2 <- as.character(sp$gender2)
  sp$gender2[sp$gender2 == "Neither"] <- "Gender diverse"
  sp <- sp %>% arrange(prob_pred_B)
  sp$rank <- 1:nrow(sp)

  tab <- data.frame(
    Rank = sp$rank,
    Gender = sp$gender2,
    Ethnicity = sp$ethnicity_5,
    Affluence = sp$fas2_tertile,
    N = sp$strataN,
    `Obs %` = sprintf("%.1f", sp$obs_mean * 100),
    `Pred % (95% CI)` = sprintf("%.1f (%.1f, %.1f)",
      sp$prob_pred_B * 100, sp$prob_lower_B * 100, sp$prob_upper_B * 100),
    `Int. effect pp (95% CI)` = sprintf("%.1f (%.1f, %.1f)%s",
      sp$prob_interaction * 100,
      sp$prob_interaction_lower * 100,
      sp$prob_interaction_upper * 100,
      ifelse(sp$prob_interaction_sig == "significant", "*", "")),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  cat(sprintf("  %s: %d strata\n", label, nrow(tab)))
  tab
}

s1 <- build_supp_csv(res_ever$stratum_preds, "Table S1 (ever)")
write.csv(s1, file.path(out_dir, "cc_table_s1_ever.csv"), row.names = FALSE)

s2 <- build_supp_csv(res_online$stratum_preds, "Table S2 (online)")
write.csv(s2, file.path(out_dir, "cc_table_s2_online.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# WORD DOCUMENT — sensitivity tables (Arial 11pt)
# ══════════════════════════════════════════════════════════════════════════════
cat("\n══════ BUILDING WORD DOCUMENT ══════\n")

FONT_NAME <- "Arial"
FONT_SIZE <- 11

fix_ci <- function(dat) {
  dat[] <- lapply(dat, function(col) {
    if (is.character(col)) gsub("\\[([^]]+)\\]", "(\\1)", col)
    else col
  })
  dat
}

# ── Table 2 flextable ──
dat2 <- fix_ci(tab2)
names(dat2) <- c("Statistic", "Model 1", "Model 2", "Model 3",
                 "Model 1 ", "Model 2 ", "Model 3 ")

n_cols2 <- ncol(dat2)
data_cols2 <- 2:n_cols2

is_section2 <- apply(dat2[, data_cols2, drop = FALSE], 1, function(row) {
  all(is.na(row) | trimws(row) == "")
})

ft2 <- flextable(dat2) %>%
  font(fontname = FONT_NAME, part = "all") %>%
  fontsize(size = FONT_SIZE, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = data_cols2, align = "center", part = "all") %>%
  padding(padding.top = 1, padding.bottom = 1,
          padding.left = 2, padding.right = 2, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body")

ft2 <- ft2 %>%
  add_header_row(
    values = c("", "Gambled in the past seven days",
               "Higher-risk gambling in past seven days"),
    colwidths = c(1, 3, 3), top = TRUE) %>%
  bold(part = "header") %>%
  align(j = 2:7, align = "center", part = "header") %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline(i = 1, border = fp_border(color = "black", width = 1), part = "header")

section_rows2 <- which(is_section2)
if (length(section_rows2) > 0) {
  ft2 <- ft2 %>% bold(i = section_rows2, j = 1) %>%
    italic(i = section_rows2, j = 1)
}

ft2 <- ft2 %>%
  vline(j = 4, border = fp_border(color = "grey70", width = 0.5), part = "all") %>%
  width(width = c(2.2, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1))

# ── Supplementary flextables ──
build_supp_ft <- function(csv_path) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  dat <- fix_ci(dat)
  ft <- flextable(dat) %>%
    font(fontname = FONT_NAME, part = "all") %>%
    fontsize(size = FONT_SIZE, part = "all") %>%
    bold(part = "header") %>%
    align(j = 1, align = "center", part = "all") %>%
    align(j = 2:4, align = "left", part = "all") %>%
    align(j = 5:ncol(dat), align = "center", part = "all") %>%
    padding(padding.top = 1, padding.bottom = 1,
            padding.left = 2, padding.right = 2, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body") %>%
    width(width = c(0.5, 1.1, 1.5, 0.8, 0.7, 0.6, 1.5, 2.0))
  ft
}

ft_s1 <- build_supp_ft(file.path(out_dir, "cc_table_s1_ever.csv"))
ft_s2 <- build_supp_ft(file.path(out_dir, "cc_table_s2_online.csv"))

# ── Assemble document ──
add_bold_para <- function(doc, text) {
  fpar_obj <- fpar(ftext(text, prop = fp_text(font.family = FONT_NAME,
                                               font.size = FONT_SIZE, bold = TRUE)))
  doc <- body_add_fpar(doc, fpar_obj, style = "Normal")
  doc
}

add_notes_para <- function(doc, text) {
  fpar_obj <- fpar(ftext(text, prop = fp_text(font.family = FONT_NAME,
                                               font.size = FONT_SIZE, bold = FALSE)))
  doc <- body_add_fpar(doc, fpar_obj, style = "Normal")
  doc
}

N_fmt <- format(N, big.mark = ",")

doc <- read_docx()

# Table 2
doc <- add_bold_para(doc, paste0(
  "Table 2. MAIHDA model results — complete-case analysis (N = ", N_fmt, ")"))
doc <- body_add_flextable(doc, ft2)
doc <- add_notes_para(doc, paste0(
  "Complete-case analysis (listwise deletion on gender identity, ethnicity, family ",
  "affluence, and both outcomes). Model 1 = null (intercept + stratum RE). ",
  "Model 2 = survey year and school year (fixed) + stratum and school REs. ",
  "Model 3 = additive main effects + survey year and school year (fixed) + stratum ",
  "and school REs. School year is entered as a factor. ",
  "Intercept shown as exponentiated coefficient (95% CI). ",
  "Odds ratios shown as OR (95% CI). ",
  "Reference categories: Girl, White British, High FAS, Year 2023, school year ",
  grade_ref, ". ",
  "FAS tertiles computed from continuous FAS III score using 33rd/67th percentile ",
  "cut-points. VPC = variance partition coefficient. PCV = proportional change in ",
  "variance. Because the 2023 survey sampled school years 10 and 11 only, the ",
  "survey-year contrast in Models 2 and 3 is identified from that overlap. ",
  "Higher-risk gambling comprised spending own money in the past seven days ",
  "on either a gambling machine in a betting shop, a casino, or on the web or an app."))

doc <- body_end_section_landscape(doc)

# Table S1
doc <- add_bold_para(doc, paste0(
  "Table S1. Predicted prevalence and interaction effects for all 45 intersectional ",
  "strata: gambled in the past seven days — complete-case analysis (Model 3)"))
doc <- body_add_flextable(doc, ft_s1)
doc <- add_notes_para(doc, paste0(
  "Notes: Complete-case analysis, adjusted for survey year and school year. Ranked by ",
  "predicted prevalence from Model 3 (lowest to highest). Pred % = predicted prevalence ",
  "with 95% confidence interval. Int. effect ",
  "= interaction effect on the probability scale in percentage points (difference between ",
  "total predicted probability and additive-only prediction). * = significant interaction. ",
  "Obs % = observed prevalence. Affluence = Family Affluence Scale III tertile."))

doc <- body_end_section_landscape(doc)

# Table S2
doc <- add_bold_para(doc, paste0(
  "Table S2. Predicted prevalence and interaction effects for all 45 intersectional ",
  "strata: higher-risk gambling — complete-case analysis (Model 3)"))
doc <- body_add_flextable(doc, ft_s2)
doc <- add_notes_para(doc, paste0(
  "Notes: Complete-case analysis, adjusted for survey year and school year. Ranked by ",
  "predicted prevalence from Model 3 (lowest to highest). Pred % = predicted prevalence ",
  "with 95% confidence interval. Int. effect ",
  "= interaction effect on the probability scale in percentage points (difference between ",
  "total predicted probability and additive-only prediction). * = significant interaction. ",
  "Obs % = observed prevalence. Affluence = Family Affluence Scale III tertile. ",
  "Higher-risk gambling comprised gambling using machine in a betting shop, a casino, ",
  "or on the web or an app."))

doc <- body_end_section_landscape(doc)

docx_path <- file.path(out_dir, "cc_sensitivity_tables.docx")
print(doc, target = docx_path)
cat(sprintf("\nSAVED: %s\n", docx_path))
cat("Done.\n")
