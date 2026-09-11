# MAIHDA Imputation v0.12 — PARALLEL (HPC)
# 30 imputations via futuremice, bet98/bet99 outcomes recoded to NA
# CHANGE FROM v0.11: FAS tertiles computed from continuous fas score
# using percentile cut-points (33rd/67th) on the full analysis sample,
# replacing the pre-computed qfassum variable.
# ====================================================================================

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
OUTDIR  <- file.path(BASEDIR, "Output", "v0.12")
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

# ── Clean FAS: continuous score, -9 → NA, then compute tertiles
dat$fas <- as.numeric(dat$fas)
n_fas9 <- sum(dat$fas == -9, na.rm = TRUE)
dat$fas[dat$fas == -9] <- NA
cat(sprintf("fas=-9 recoded to NA: %d\n", n_fas9))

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

# ── Compute FAS tertiles on full analysis sample (before MID deletion)
fas_observed <- dat$fas[!is.na(dat$fas)]
fas_cuts <- quantile(fas_observed, probs = c(1/3, 2/3))
cat(sprintf("FAS tertile cut-points (33rd, 67th percentile): %.1f, %.1f\n",
            fas_cuts[1], fas_cuts[2]))

dat$fas2_tertile <- cut(dat$fas,
                        breaks = c(-Inf, fas_cuts[1], fas_cuts[2], Inf),
                        labels = c("Low", "Medium", "High"),
                        include.lowest = TRUE, right = TRUE)
dat$fas2_tertile <- ordered(dat$fas2_tertile, levels = c("Low", "Medium", "High"))

cat("FAS tertile distribution (analysis sample, observed only):\n")
print(table(dat$fas2_tertile, useNA = "always"))
cat(sprintf("FAS tertile proportions:\n"))
print(round(prop.table(table(dat$fas2_tertile)), 3))

# Save cut-points for reference
writeLines(
  c(sprintf("FAS tertile cut-points computed on analysis sample (N=%d, observed=%d)",
            nrow(dat), length(fas_observed)),
    sprintf("33rd percentile: %g", fas_cuts[1]),
    sprintf("67th percentile: %g", fas_cuts[2]),
    sprintf("Low: fas <= %g", fas_cuts[1]),
    sprintf("Medium: %g < fas <= %g", fas_cuts[1], fas_cuts[2]),
    sprintf("High: fas > %g", fas_cuts[2])),
  file.path(OUTDIR, "fas_tertile_cutpoints.txt")
)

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
