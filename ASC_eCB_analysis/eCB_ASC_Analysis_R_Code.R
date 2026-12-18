# =====================================================================
# ECB and heat pain sensitivity
# Full reproducible analysis script
#
# Primary hypotheses (both a priori):
#   H1: baseline 2-AG moderates the temperature-pain slope
#   H2: baseline FAAH substrates moderate the temperature-pain slope
#
# Structure (model names m1-m5 and m4a follow Table 6 of the manuscript):
#   0   Setup
#   PCA Data reduction: FAAH substrate composite (Supplementary Tables S1-S2)
#   1   Load and prepare
#   2   Design checks
#   3   Descriptives
#   4   Model set
#   5   Model comparison (targeted LRTs; ML-based AIC/BIC for Table 6)
#   6   Type III tests and profile confidence intervals (Tables 2-3)
#   6b  Bonferroni pairwise comparisons of Site
#   7   Simple slopes
#   8   Variance in temperature sensitivity explained
#   9   Residual diagnostics and boundary/censoring sensitivity
#   10  Two-stage (slopes-as-outcomes) convergent validation (Table S6A)
#   11  Outlier and calibration-confound sensitivity (Table S6B)
#   12  FAAH C385A genotype validation
#   12b EXPLORATORY: individual NAE substrates (Tables 4-5, S3-S4)
#   12c EXPLORATORY: effect sizes for individual NAE substrates
#   12d Sex: overall pain level and temperature-pain slope
#   12e Group comparisons of baseline eCB/NAE levels (genotype, sex, cannabis)
#   13  Cross-validation with shared folds (Table S5)
#   14  Power and equivalence bounds
#   15  Session info
#
# NOTES
#  - Sections 4-7 test the two a priori hypotheses. Sections 8-13 are
#    robustness and validation analyses. Sections 12b-12c are exploratory
#    and are labelled as such in the manuscript.
#  - Runtime: sections 6, 11, 12c, 13 and 14 are slow (profile CIs,
#    48 leave-one-out refits, 90 cross-validation fits). Expect several
#    minutes in total.
# =====================================================================


# ---------------------------------------------------------------------
# 0  SETUP
# ---------------------------------------------------------------------
library(lme4)
library(lmerTest)
library(emmeans)

# Simple slopes use Kenward-Roger df (Methods), which emmeans computes via
# the pbkrtest package.
if (!requireNamespace("pbkrtest", quietly = TRUE))
  stop("Package 'pbkrtest' is required for Kenward-Roger df: install.packages(\"pbkrtest\")")

# Data file: eCB_ASC_LMM_FINAL_long_format_data.csv (long format: one row per
# trial, 24 trials x 48 participants = 1,152 rows, 16 columns). The README
# explains the columns and abbreviations. Baseline
# 2-AG, AEA, PEA and OEA are given as raw concentrations ("Baseline 2AG",
# "Baseline AEA", "Baseline PEA", "Baseline OEA") and as z-scores (z2AG,
# zAEA, zPEA, zOEA; standardised across the 48 participants), repeated on
# each participant's 24 rows. Models use the z-scores; t-tests and group
# descriptives use the raw values.
# In this repository the data file is in ASC_data/ and this script is in
# ASC_analysis/. In RStudio, open this script and choose Session > Set Working
# Directory > To Source File Location, then run it. (A copy of the CSV in the
# same folder as the script also works, or set DATA_PATH to its full path.)
DATA_PATH <- file.path("..", "ASC_data", "eCB_ASC_LMM_FINAL_long_format_data.csv")
if (!file.exists(DATA_PATH) && file.exists("eCB_ASC_LMM_FINAL_long_format_data.csv"))
  DATA_PATH <- "eCB_ASC_LMM_FINAL_long_format_data.csv"

# Check that the data file can be found
if (!file.exists(DATA_PATH)) {
  if (interactive()) {
    message("Data file not found at '", DATA_PATH, "' (working dir: ", getwd(),
            "). Please select eCB_ASC_LMM_FINAL_long_format_data.csv.")
    DATA_PATH <- file.choose()
  } else {
    stop("Data file not found: '", DATA_PATH, "'. Working directory is '",
         getwd(), "'. Set DATA_PATH to the full path of the CSV.")
  }
}
cat("Using data file:", basename(DATA_PATH), "\n")
cat("  last modified:", format(file.info(DATA_PATH)$mtime), "\n")

# Read the data. read.csv() turns spaces in column names into dots, e.g.
# "Pain Rating" -> Pain.Rating, "Baseline 2AG" -> Baseline.2AG
read_data <- function(path) read.csv(path)

set.seed(123)

# =====================================================================
# PCA of baseline FAAH substrates (AEA, PEA, OEA) -> 'FAAH substrates'
# composite, as described in Methods > Data Reduction.
#
#   1. One row per participant (baseline measures are person-level constants)
#   2. Use z-scored AEA, PEA, OEA (zAEA, zPEA, zOEA in the data file)
#   3. Check suitability: KMO > 0.5 and Bartlett's test of sphericity p < .05
#   4. Retain components with eigenvalue > 1 (Kaiser criterion)
#   5. If > 1 component is retained, apply varimax rotation
#   6. Save component score(s) as the 'FAAH substrates' composite
#
# Requires: psych  (install.packages("psych") if needed)
# =====================================================================

library(psych)

df <- read_data(DATA_PATH)

# ---------------------------------------------------------------------
# PCA.1  Participant-level data
# ---------------------------------------------------------------------
pt <- df[!duplicated(df$ID), c("ID", "zAEA", "zPEA", "zOEA")]
pt <- pt[complete.cases(pt), ]
X  <- pt[, c("zAEA", "zPEA", "zOEA")]
cat(sprintf("Participants: %d\n", nrow(X)))

# Check: inputs are z-scores (mean ~0, SD ~1)
print(round(sapply(X, function(v) c(mean = mean(v), sd = sd(v))), 3))

# ---------------------------------------------------------------------
# PCA.2  Correlations among substrates (Table S1 reports Spearman)
# ---------------------------------------------------------------------
cat("\n-- Pearson correlations --\n");  print(round(cor(X), 3))
cat("\n-- Spearman correlations --\n"); print(round(cor(X, method = "spearman"), 3))

# ---------------------------------------------------------------------
# PCA.3  Suitability for PCA (Table S2)
# ---------------------------------------------------------------------
R <- cor(X)

kmo <- KMO(R)
cat(sprintf("\nKMO (overall MSA) = %.3f   [criterion > 0.5]\n", kmo$MSA))
print(round(kmo$MSAi, 3))   # per-variable MSA

bart <- cortest.bartlett(R, n = nrow(X))
cat(sprintf("Bartlett's test of sphericity: X2(%d) = %.3f, p = %.3g   [criterion p < .05]\n",
            bart$df, bart$chisq, bart$p.value))

# ---------------------------------------------------------------------
# PCA.4  Eigenvalues and number of components to retain
# ---------------------------------------------------------------------
ev <- eigen(R)$values
cat("\n-- Eigenvalues --\n")
print(data.frame(component = seq_along(ev), eigenvalue = round(ev, 3),
                 pct_var = round(100 * ev / sum(ev), 1),
                 cum_pct = round(cumsum(100 * ev / sum(ev)), 1)))
n_comp <- sum(ev > 1)
cat(sprintf("Components with eigenvalue > 1: %d\n", n_comp))

# ---------------------------------------------------------------------
# PCA.5  PCA (varimax applies only if more than one component is retained)
# ---------------------------------------------------------------------
pca <- principal(X, nfactors = n_comp,
                 rotate = if (n_comp > 1) "varimax" else "none",
                 scores = TRUE)
cat("\n-- Loadings --\n"); print(pca$loadings, cutoff = 0)
cat(sprintf("Variance explained: %.1f%%\n", 100 * pca$Vaccounted["Proportion Var", 1]))

# ---------------------------------------------------------------------
# PCA.6  Composite score(s): 'FAAH substrates'
# ---------------------------------------------------------------------
# principal() returns standardised regression-method component scores
# (mean 0, SD 1), matching the z-scaled composite used in the models.
pt$FAAH_substrates_PC1 <- as.numeric(pca$scores[, 1])

# Sign check: higher composite should mean higher substrate levels
if (cor(pt$FAAH_substrates_PC1, rowMeans(X)) < 0) pt$FAAH_substrates_PC1 <- -pt$FAAH_substrates_PC1

# ---------------------------------------------------------------------
# PCA.7  Check against the composite in the data file
# ---------------------------------------------------------------------
file_comp <- df$Baseline.FAAH.Substrates[match(pt$ID, df$ID)]
cat(sprintf("\nCorrelation with data file 'Baseline FAAH Substrates': r = %.6f\n",
            cor(pt$FAAH_substrates_PC1, file_comp)))
cat(sprintf("Max absolute difference: %.6f\n", max(abs(pt$FAAH_substrates_PC1 - file_comp))))

# Optional: save participant-level scores
# write.csv(pt, "FAAH_substrates_PCA_scores.csv", row.names = FALSE)

cat("\n-- Session info --\n")
cat(R.version.string, "\n"); cat("psych", as.character(packageVersion("psych")), "\n")

# ---------------------------------------------------------------------
# 1  LOAD AND PREPARE
# ---------------------------------------------------------------------
df <- read_data(DATA_PATH)

# Confirm that all required columns are present
required_cols <- c("ID", "Site", "Sex", "SNP", "DFAQ",
                   "Temperature", "Pain.Rating",
                   "Baseline.2AG", "Baseline.AEA", "Baseline.PEA", "Baseline.OEA",
                   "Baseline.FAAH.Substrates", "z2AG", "zAEA", "zPEA", "zOEA")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0)
  stop("Column(s) missing from the data file: ", paste(missing_cols, collapse = ", "))
cat(sprintf("Loaded %d rows x %d columns; all %d required columns present\n",
            nrow(df), ncol(df), length(required_cols)))

df$SNP     <- as.factor(df$SNP)
df$Sex     <- as.factor(df$Sex)
df$Site    <- as.factor(df$Site)
df$ID      <- as.factor(df$ID)
df$DFAQ    <- as.factor(df$DFAQ)

# Reference level so the C385A coefficient is the carrier effect
df$SNP <- relevel(df$SNP, ref = "NOT C385A")

# 2-AG enters the models as z2AG from the data file: standardised across the
# 48 participants, like zAEA, zPEA and zOEA. (Raw 2-AG is kept for t-tests,
# the two-stage regression and the 2-AG sensitivity checks.)
df$AG2_z         <- df$z2AG

# Standardise the other continuous predictors (across all rows)
df$FAAH_subs_z   <- as.numeric(scale(df$Baseline.FAAH.Substrates))
df$Temperature_z <- as.numeric(scale(df$Temperature))

# Scaling constants, used to convert coefficients to raw units
SD_TEMP   <- sd(df$Temperature, na.rm = TRUE)
MEAN_TEMP <- mean(df$Temperature, na.rm = TRUE)
cat(sprintf("Temperature: mean %.3f, SD %.4f\n", MEAN_TEMP, SD_TEMP))

# Complete-case dataset. All models are fitted to this so that AIC, BIC and
# likelihood ratio tests are comparable.
model_vars <- c("Pain.Rating", "AG2_z", "FAAH_subs_z", "Temperature_z",
                "Sex", "Site", "ID")
df_cc <- df[stats::complete.cases(df[, model_vars]), ]

cat(sprintf("Full data: %d rows, %d participants\n",
            nrow(df), length(unique(df$ID))))
cat(sprintf("Complete cases: %d rows, %d participants\n",
            nrow(df_cc), length(unique(df_cc$ID))))


# ---------------------------------------------------------------------
# 2  DESIGN CHECKS
# ---------------------------------------------------------------------
# Balanced design: every participant is tested at every site.
cat("\n-- Design balance --\n")
bal <- table(df$ID, df$Site)
rownames(bal) <- paste0("participant_", seq_len(nrow(bal)))  # hide IDs in output
print(bal[1:5, ])
cat("rows per participant:\n");        print(table(table(df$ID)))
cat("sites per participant:\n");       print(table(tapply(df$Site, df$ID, function(x) length(unique(x)))))

cat("\n-- Missingness in model variables --\n")
print(colSums(is.na(df[, c("Baseline.2AG", "Baseline.FAAH.Substrates",
                           "Temperature", "Pain.Rating")])))

# Baseline measures are person-level constants (level 2)
cat("\n-- Within-participant SD of baseline measures (should be 0) --\n")
cat("  2-AG :", max(tapply(df$Baseline.2AG, df$ID, sd), na.rm = TRUE), "\n")
cat("  FAAH :", max(tapply(df$Baseline.FAAH.Substrates, df$ID, sd), na.rm = TRUE), "\n")
for (v in c("Baseline.AEA", "Baseline.PEA", "Baseline.OEA"))
  cat(sprintf("  %-4s : %g\n", sub("Baseline.", "", v, fixed = TRUE),
              max(tapply(df[[v]], df$ID, sd), na.rm = TRUE)))

# The z-scores are the raw values standardised across the 48 participants
# (sample SD)
cat("\n-- z-scores vs raw values (max |difference|, should be ~0) --\n")
p1 <- df[!duplicated(df$ID), ]
for (v in c("2AG", "AEA", "PEA", "OEA")) {
  raw <- p1[[paste0("Baseline.", v)]]
  cat(sprintf("  z%s: %.2e\n", v, max(abs((raw - mean(raw)) / sd(raw) - p1[[paste0("z", v)]]))))
}


# ---------------------------------------------------------------------
# 3  DESCRIPTIVES
# ---------------------------------------------------------------------
cat("\n-- Descriptives --\n")
summary(df$Temperature)
summary(df$Pain.Rating)
cat("distinct pain rating values:", length(unique(df$Pain.Rating)), "\n")
print(table(df$Pain.Rating))

# Participant-level table (one row per participant)
subj <- df[!duplicated(df$ID), ]
cat("\nSex:\n");  print(table(subj$Sex))
cat("SNP:\n");    print(table(subj$SNP))
cat("\n2-AG (participant level):\n"); print(summary(subj$Baseline.2AG))
cat("FAAH substrates (participant level):\n"); print(summary(subj$Baseline.FAAH.Substrates))
for (v in c("AEA", "PEA", "OEA")) {
  cat(sprintf("%s (participant level, raw):\n", v)); print(summary(subj[[paste0("Baseline.", v)]]))
}

# Within-participant temperature range
cat("\nMean within-participant temperature range:",
    mean(tapply(df$Temperature, df$ID, function(x) diff(range(x)))), "\n")


# ---------------------------------------------------------------------
# 4  MODEL SET
# ---------------------------------------------------------------------
# All models share: + Sex + Site + (1 + Temperature_z | ID)
# The random slope is retained throughout because the hypotheses concern
# between-participant variation in the temperature slope. Omitting it
# makes cross-level interaction tests anticonservative.

f_temp     <- Pain.Rating ~ Temperature_z + Sex + Site + (1 + Temperature_z | ID)
f_ag2      <- Pain.Rating ~ AG2_z * Temperature_z + Sex + Site + (1 + Temperature_z | ID)
f_faah_mn  <- Pain.Rating ~ FAAH_subs_z + Temperature_z + Sex + Site + (1 + Temperature_z | ID)
f_faah     <- Pain.Rating ~ FAAH_subs_z * Temperature_z + Sex + Site + (1 + Temperature_z | ID)
f_full     <- Pain.Rating ~ AG2_z * Temperature_z + FAAH_subs_z * Temperature_z +
  Sex + Site + (1 + Temperature_z | ID)
f_threeway <- Pain.Rating ~ AG2_z * FAAH_subs_z * Temperature_z +
  Sex + Site + (1 + Temperature_z | ID)

# Model names follow Table 6 of the manuscript
m1  <- lmer(f_temp,     data = df_cc)   # m1:  temperature-only
m2  <- lmer(f_ag2,      data = df_cc)   # m2:  2-AG moderation
m3  <- lmer(f_threeway, data = df_cc)   # m3:  three-way
m4a <- lmer(f_faah_mn,  data = df_cc)   # m4a: FAAH main effect only
m4  <- lmer(f_faah,     data = df_cc)   # m4:  FAAH moderation
m5  <- lmer(f_full,     data = df_cc)   # m5:  PRIMARY, both interactions

summary(m5)
VarCorr(m5)
cat("\nn obs:", nobs(m5), "| n groups:", ngrps(m5), "\n")
cat("singular fit:", isSingular(m5), "\n")

# Optional convergence check across optimisers.
# af <- lme4::allFit(m5); summary(af)


# ---------------------------------------------------------------------
# 5  MODEL COMPARISON  (targeted likelihood ratio tests)
# ---------------------------------------------------------------------
# Nested models are compared in pairs. The 2-AG and FAAH moderation models are
# not nested in one another, so they are not compared directly.
#
# The FAAH interaction is tested with a 1-df comparison against the model
# containing the corresponding main effect.

cat("\n== H1: 2-AG main effect and interaction vs temperature-only ==\n")
print(anova(m1, m2))                # 2 df

cat("\n== FAAH main effect ==\n")
print(anova(m1, m4a))            # 1 df

cat("\n== H2: FAAH interaction, 1-df test ==\n")
print(anova(m4a, m4))            # 1 df; primary test of H2

cat("\n== FAAH block (main + interaction), 2-df version for reference ==\n")
print(anova(m1, m4))               # 2 df

cat("\n== 2-AG main effect and interaction added to the FAAH model ==\n")
print(anova(m4, m5))               # 2 df

cat("\n== Three-way interaction ==\n")
print(anova(m5, m3))           # 2 df

# Consistency check: the H2 test above (m4a vs m4) omits the 2-AG terms,
# whereas the exploratory AEA/PEA/OEA tests in 12b keep AG2_z * Temperature_z
# in the model. This repeats the composite test with the same structure as 12b.
cat("\n== H2 within the full model structure (same approach as 12b) ==\n")
f_full_mn <- Pain.Rating ~ AG2_z * Temperature_z + FAAH_subs_z + Sex + Site + (1 + Temperature_z | ID)
m5a <- lmer(f_full_mn, data = df_cc)
print(anova(m5a, m5))                      # 1 df

# Information criteria (Table 6). AIC() and BIC() on a REML fit return
# REML-based values, which are not comparable across models with different
# fixed effects, so every model is explicitly refitted by ML first.
cat("\n== AIC / BIC from ML fits (Table 6) ==\n")
ml_fits <- lapply(list(m1 = m1, m2 = m2, m3 = m3, m4a = m4a, m4 = m4, m5 = m5), refitML)
ic <- data.frame(
  model  = names(ml_fits),
  npar   = sapply(ml_fits, function(m) attr(logLik(m), "df")),
  logLik = sapply(ml_fits, function(m) as.numeric(logLik(m))),
  AIC    = sapply(ml_fits, AIC),
  BIC    = sapply(ml_fits, BIC),
  row.names = NULL)
ic$dAIC <- ic$AIC - min(ic$AIC)
ic$dBIC <- ic$BIC - min(ic$BIC)
print(ic, digits = 6)
cat(sprintf("  Three-way (m3): dAIC = %+.1f vs m5 (the model it extends); %+.1f vs the best-AIC model\n",
            AIC(ml_fits$m3) - AIC(ml_fits$m5), ic$dAIC[ic$model == "m3"]))


# ---------------------------------------------------------------------
# 6  TYPE III TESTS AND PROFILE CONFIDENCE INTERVALS
# ---------------------------------------------------------------------
cat("\n== Type III ANOVA (Satterthwaite) on the primary model ==\n")
print(anova(m5))     # includes the omnibus F for Site

cat("\n== Profile likelihood CIs (slow: minutes) ==\n")
ci95 <- confint(m5, method = "profile")
print(ci95)

# confint() labels random-effect parameters .sig01 / .sig02 / .sig03.
# For (1 + Temperature_z | ID) these map onto VarCorr as:
#   .sig01 = SD(Intercept), .sig02 = correlation, .sig03 = SD(Temperature_z)


# ---------------------------------------------------------------------
# 6b  BONFERRONI PAIRWISE COMPARISONS OF SITE
# ---------------------------------------------------------------------
# Significant categorical factors with more than two levels are followed by
# Bonferroni-adjusted pairwise t-tests (Methods: Post-Hoc Analyses). Site
# (8 levels) is the only such factor.
cat("\n== Site: Bonferroni-adjusted pairwise comparisons (m5) ==\n")
site_emm <- emmeans(m5, ~ Site, lmer.df = "satterthwaite")
print(pairs(site_emm, adjust = "bonferroni"))


# ---------------------------------------------------------------------
# 7  SIMPLE SLOPES
# ---------------------------------------------------------------------
# Slope of FAAH substrates at low / mean / high temperature.
# Kenward-Roger df, as stated in the Methods.
cat("\n== Simple slopes of FAAH across temperature ==\n")
emt <- emtrends(m5, ~ Temperature_z, var = "FAAH_subs_z",
                at = list(Temperature_z = c(-1, 0, 1)),
                lmer.df = "kenward-roger")
print(summary(emt, infer = TRUE))


# ---------------------------------------------------------------------
# 8  VARIANCE IN TEMPERATURE SENSITIVITY EXPLAINED
# ---------------------------------------------------------------------
# Compare the by-participant temperature-slope variance across models.
# Variance components in mixed models do not decompose additively, and adding
# a predictor can increase a variance component, so the result is reported as
# a range alongside the coefficient-based effect size.

slope_var <- function(m, term = "Temperature_z") {
  vc <- as.data.frame(VarCorr(m))
  vc$vcov[vc$grp == "ID" & vc$var1 == term & is.na(vc$var2)]
}

v_temp <- slope_var(m1)
v_faah <- slope_var(m4)
v_full <- slope_var(m5)

cat("\n== Temperature-slope variance across models ==\n")
cat(sprintf("  temperature-only : %.5f\n", v_temp))
cat(sprintf("  FAAH moderation  : %.5f  (%.1f%% reduction)\n",
            v_faah, 100 * (v_temp - v_faah) / v_temp))
cat(sprintf("  full model       : %.5f  (%.1f%% reduction)\n",
            v_full, 100 * (v_temp - v_full) / v_temp))
cat(sprintf("  adding 2-AG changed the estimate by %.1f%%\n",
            100 * (v_full - v_faah) / v_faah))

# Coefficient-based effect size
b_int <- fixef(m5)["Temperature_z:FAAH_subs_z"]
b_tmp <- fixef(m5)["Temperature_z"]
ci_int <- ci95[grep("FAAH_subs_z$", rownames(ci95))[
  grepl("Temperature", rownames(ci95)[grep("FAAH_subs_z$", rownames(ci95))])], ]

mean_range <- mean(tapply(df_cc$Temperature, df_cc$ID, function(x) diff(range(x))))
cat(sprintf("\nInteraction = %.1f%% attenuation of the temperature slope per SD FAAH\n",
            100 * abs(b_int) / b_tmp))
cat(sprintf("In raw units: %.4f rating points per degC per SD FAAH\n", b_int / SD_TEMP))
cat(sprintf("Across the mean within-participant range (%.1f degC): %.2f rating points\n",
            mean_range, abs(b_int / SD_TEMP * mean_range)))


# ---------------------------------------------------------------------
# 9  RESIDUAL DIAGNOSTICS AND BOUNDARY SENSITIVITY
# ---------------------------------------------------------------------
plot(m5)
qqnorm(resid(m5)); qqline(resid(m5))

# Diagonal banding in residual-vs-fitted plots is an artefact of the
# discrete outcome (residual = observed - fitted, so each distinct rating
# value traces a line of slope -1). The bounded envelope reflects floor and
# ceiling effects.

# Pain was rated on a 0-10 vNRS (Methods). Ratings >= 9 are treated as
# ceiling responses (Table S6B note).
cat("\n== Fitted values outside the 0-10 scale ==\n")
oor <- mean(fitted(m5) < 0 | fitted(m5) > 10)
cat(sprintf("  %.4f (%d of %d observations)\n", oor,
            round(oor * nobs(m5)), nobs(m5)))

cat("\n== Boundary responses in the raw data ==\n")
cat(sprintf("  at ceiling (>=9): %.1f%%   at floor (=0): %.1f%%\n",
            100 * mean(df_cc$Pain.Rating >= 9),
            100 * mean(df_cc$Pain.Rating <= 0)))

# Censoring sensitivity: if high-FAAH participants hit the ceiling more
# often, censoring would flatten their observed slopes and could produce
# the interaction. This is tested in section 10.


# ---------------------------------------------------------------------
# 10  TWO-STAGE (SLOPES-AS-OUTCOMES) CONVERGENT VALIDATION
# ---------------------------------------------------------------------
# The cross-level interaction asks whether a participant's temperature-pain
# slope depends on their baseline endocannabinoid levels. Estimating each
# slope by OLS and regressing those slopes on the baseline measures addresses
# the same question by a second method. Participants are weighted equally
# here, whereas the mixed model weights by precision and applies shrinkage.

build_subject_table <- function(data) {
  ids <- unique(as.character(data$ID))
  out <- lapply(ids, function(i) {
    g <- data[as.character(data$ID) == i, ]
    if (length(unique(g$Temperature)) < 3) return(NULL)
    fit <- lm(Pain.Rating ~ Temperature, data = g)
    data.frame(
      ID       = i,
      slope    = unname(coef(fit)[2]),
      intercept= unname(coef(fit)[1]),
      FAAH     = g$Baseline.FAAH.Substrates[1],
      AG2      = g$Baseline.2AG[1],
      AEA      = g$zAEA[1],
      PEA      = g$zPEA[1],
      OEA      = g$zOEA[1],
      AEA_raw  = g$Baseline.AEA[1],
      PEA_raw  = g$Baseline.PEA[1],
      OEA_raw  = g$Baseline.OEA[1],
      SNP      = as.character(g$SNP[1]),
      Sex      = as.character(g$Sex[1]),
      mean_temp= mean(g$Temperature),
      mean_pain= mean(g$Pain.Rating),
      p_ceiling= mean(g$Pain.Rating >= 9),
      p_floor  = mean(g$Pain.Rating <= 0),
      p_bound  = mean(g$Pain.Rating >= 8 | g$Pain.Rating <= 1),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

sj <- build_subject_table(df_cc)
cat("\n== Two-stage: participant slopes ==\n")
cat(sprintf("  n = %d | mean %.3f | SD %.3f | range %.3f to %.3f rating/degC\n",
            nrow(sj), mean(sj$slope), sd(sj$slope), min(sj$slope), max(sj$slope)))

cat("\n== Slopes-as-outcomes regression ==\n")
two_stage <- lm(slope ~ FAAH + AG2 + Sex + mean_temp, data = sj)
print(summary(two_stage))

cat("\n== Zero-order correlations with slope ==\n")
for (v in c("FAAH", "AG2")) {
  ct <- cor.test(sj[[v]], sj$slope)
  cs <- suppressWarnings(cor.test(sj[[v]], sj$slope, method = "spearman"))
  cat(sprintf("  %-5s Pearson r = %+.3f p = %.3f | Spearman rho = %+.3f p = %.3f\n",
              v, ct$estimate, ct$p.value, cs$estimate, cs$p.value))
}

cat("\n== Censoring sensitivity ==\n")
# FAAH substrates vs proportion of boundary ratings
for (v in c("p_ceiling", "p_floor", "p_bound")) {
  ct <- cor.test(sj$FAAH, sj[[v]])
  cat(sprintf("  FAAH x %-10s r = %+.3f  p = %.3f\n", v, ct$estimate, ct$p.value))
}
# FAAH-slope association, partialling out boundary ratings
pr <- lm(slope ~ p_bound, data = sj)$residuals
pf <- lm(FAAH ~ p_bound, data = sj)$residuals
ct <- cor.test(pf, pr)
cat(sprintf("  partial FAAH x slope | censoring: r = %+.3f  p = %.3f\n",
            ct$estimate, ct$p.value))


# ---------------------------------------------------------------------
# 11  OUTLIER AND CALIBRATION-CONFOUND SENSITIVITY
# ---------------------------------------------------------------------
# 2-AG is strongly right-skewed at the participant level.
cat("\n== 2-AG distribution (participant level) ==\n")
print(summary(sj$AG2))

cat("\n-- 2-AG x slope: raw, log-transformed, extreme values removed --\n")
ct <- cor.test(sj$AG2, sj$slope);              cat(sprintf("  raw 2-AG        r = %+.3f p = %.3f\n", ct$estimate, ct$p.value))
ct <- cor.test(log(sj$AG2), sj$slope);         cat(sprintf("  log 2-AG        r = %+.3f p = %.3f\n", ct$estimate, ct$p.value))
keep <- sj$AG2 < 10
ct <- cor.test(sj$AG2[keep], sj$slope[keep]);  cat(sprintf("  extremes removed r = %+.3f p = %.3f (n = %d)\n",
                                                           ct$estimate, ct$p.value, sum(keep)))

# Calibration confound: temperatures were individually calibrated, so
# participants differ in mean stimulus temperature. Confounding would require
# mean temperature to be related to both the slope and the biomarkers.
cat("\n-- Calibration confound --\n")
ct <- cor.test(sj$mean_temp, sj$slope); cat(sprintf("  mean temp x slope r = %+.3f p = %.3f\n", ct$estimate, ct$p.value))
ct <- cor.test(sj$AG2,  sj$mean_temp);  cat(sprintf("  2-AG x mean temp  r = %+.3f p = %.3f\n", ct$estimate, ct$p.value))
ct <- cor.test(sj$FAAH, sj$mean_temp);  cat(sprintf("  FAAH x mean temp  r = %+.3f p = %.3f\n", ct$estimate, ct$p.value))

# Leave-one-participant-out influence on the FAAH interaction.
# Slow: refits the primary model 48 times.
cat("\n== Leave-one-participant-out influence (slow) ==\n")
ids  <- unique(as.character(df_cc$ID))
loo  <- sapply(ids, function(i) {
  d <- droplevels(df_cc[as.character(df_cc$ID) != i, ])
  fit <- tryCatch(lmer(f_full, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  unname(fixef(fit)["Temperature_z:FAAH_subs_z"])
})
cat(sprintf("  full-sample estimate : %+.4f\n", b_int))
cat(sprintf("  LOO range            : %+.4f to %+.4f\n", min(loo, na.rm = TRUE), max(loo, na.rm = TRUE)))
cat(sprintf("  LOO negative in %d / %d refits\n", sum(loo < 0, na.rm = TRUE), sum(!is.na(loo))))
print(round(sort(unname(loo)), 4))   # IDs dropped from output


# ---------------------------------------------------------------------
# 12  FAAH C385A GENOTYPE VALIDATION
# ---------------------------------------------------------------------
# Genotype is upstream of substrate levels in the causal chain
#   genotype -> enzyme function -> substrate levels -> pain sensitivity
# so it is used for validation only and is not a covariate in the primary
# model.

cat("\n== A. Assay validity: C385A and substrate levels ==\n")
print(tapply(sj$FAAH, sj$SNP, function(x) c(n = length(x), mean = mean(x), sd = sd(x))))
tt <- t.test(FAAH ~ SNP, data = sj); print(tt)
# Cohen's d (pooled)
d_pooled <- function(x, y) {
  (mean(x) - mean(y)) / sqrt(((length(x)-1)*var(x) + (length(y)-1)*var(y)) /
                             (length(x) + length(y) - 2))
}
a <- sj$FAAH[sj$SNP == "C385A"]; b <- sj$FAAH[sj$SNP != "C385A"]
cat(sprintf("  Cohen d = %+.2f\n",
            d_pooled(a, b)))

# Sex x Genotype interaction on the FAAH composite (Results; Figure 3 legend)
cat("\n== Sex x Genotype interaction on FAAH substrates ==\n")
sxg <- anova(lm(FAAH ~ Sex * SNP, data = sj))
print(sxg)
cat(sprintf("  Sex x Genotype: F(%d, %d) = %.2f, p = %.3f\n",
            sxg["Sex:SNP", "Df"], sxg["Residuals", "Df"],
            sxg["Sex:SNP", "F value"], sxg["Sex:SNP", "Pr(>F)"]))

cat("\n== B. Pathway specificity: C385A and 2-AG ==\n")
print(t.test(AG2 ~ SNP, data = sj))
# 2-AG is degraded principally by MGL rather than FAAH

cat("\n== C. Individual substrates by genotype (raw values) ==\n")
for (v in c("AEA", "PEA", "OEA")) {
  tt <- t.test(sj[[paste0(v, "_raw")]] ~ sj$SNP)
  cat(sprintf("  %-4s t = %+.2f  p = %.3f\n", v, tt$statistic, tt$p.value))
}

cat("\n== D. Convergent (reduced-form) test: C385A -> slope ==\n")
tt <- t.test(slope ~ SNP, data = sj); print(tt)
a <- sj$slope[sj$SNP == "C385A"]; b <- sj$slope[sj$SNP != "C385A"]
cat(sprintf("  Cohen d = %+.2f\n", d_pooled(a, b)))

# Implied indirect effect, for comparison with the observed reduced form
r_a <- d_pooled(sj$FAAH[sj$SNP == "C385A"], sj$FAAH[sj$SNP != "C385A"])
r_a <- r_a / sqrt(r_a^2 + 4)                       # d -> r
r_b <- cor(sj$FAAH, sj$slope)
cat(sprintf("\n  path a (SNP->FAAH) r = %+.3f ; path b (FAAH->slope) r = %+.3f\n", r_a, r_b))
cat(sprintf("  implied indirect r = %+.3f (-> d = %+.2f)\n",
            r_a * r_b, 2 * (r_a * r_b) / sqrt(1 - (r_a * r_b)^2)))

# Power of the reduced-form test to detect the implied indirect effect
# (Results and Discussion report this as approximately 10%)
d_implied <- 2 * (r_a * r_b) / sqrt(1 - (r_a * r_b)^2)
n_c  <- sum(sj$SNP == "C385A"); n_nc <- sum(sj$SNP != "C385A")
n_h  <- 2 / (1 / n_c + 1 / n_nc)          # harmonic mean group size
pw   <- power.t.test(n = n_h, delta = abs(d_implied), sd = 1, sig.level = .05)$power
cat(sprintf("  power of the reduced-form test for d = %.2f (n = %d vs %d): %.0f%%\n",
            d_implied, n_c, n_nc, 100 * pw))

# ---------------------------------------------------------------------
# 12b  EXPLORATORY POST-HOC: INDIVIDUAL NAE SUBSTRATES (AEA / PEA / OEA)
# ---------------------------------------------------------------------
# FAAH_subs_z is a PCA composite of AEA, PEA, OEA. This block substitutes
# each individual (z-scored) substrate into the PRIMARY model structure
# (f_full), in place of FAAH_subs_z, to see which component(s) of the
# composite contribute to the Temperature interaction in m5.
#
# Exploratory; not pre-registered. The AG2_z * Temperature_z term is retained
# throughout, as in f_full. Each interaction is tested with a 1-df LRT against
# a model containing the corresponding main effect, as in Section 5. The three
# tests are corrected jointly.

f_aea_mn <- Pain.Rating ~ AG2_z * Temperature_z + zAEA + Sex + Site + (1 + Temperature_z | ID)
f_aea    <- Pain.Rating ~ AG2_z * Temperature_z + zAEA * Temperature_z + Sex + Site + (1 + Temperature_z | ID)

f_pea_mn <- Pain.Rating ~ AG2_z * Temperature_z + zPEA + Sex + Site + (1 + Temperature_z | ID)
f_pea    <- Pain.Rating ~ AG2_z * Temperature_z + zPEA * Temperature_z + Sex + Site + (1 + Temperature_z | ID)

f_oea_mn <- Pain.Rating ~ AG2_z * Temperature_z + zOEA + Sex + Site + (1 + Temperature_z | ID)
f_oea    <- Pain.Rating ~ AG2_z * Temperature_z + zOEA * Temperature_z + Sex + Site + (1 + Temperature_z | ID)

m_aea_mn <- lmer(f_aea_mn, data = df_cc); m_aea <- lmer(f_aea, data = df_cc)
m_pea_mn <- lmer(f_pea_mn, data = df_cc); m_pea <- lmer(f_pea, data = df_cc)
m_oea_mn <- lmer(f_oea_mn, data = df_cc); m_oea <- lmer(f_oea, data = df_cc)

cat("\n== Exploratory: individual NAE x Temperature interactions ==\n")

cat("\n-- AEA --\n"); lrt_aea <- anova(m_aea_mn, m_aea); print(lrt_aea)
cat("\n-- PEA --\n"); lrt_pea <- anova(m_pea_mn, m_pea); print(lrt_pea)
cat("\n-- OEA --\n"); lrt_oea <- anova(m_oea_mn, m_oea); print(lrt_oea)

# Pull estimate / SE / Wald p (Satterthwaite) alongside the LRT p for each
get_row <- function(m, lrt, label, coef_name) {
  s <- summary(m)$coefficients
  data.frame(
    substrate = label,
    estimate  = s[coef_name, "Estimate"],
    SE        = s[coef_name, "Std. Error"],
    p_wald    = s[coef_name, "Pr(>|t|)"],
    p_LRT     = lrt$`Pr(>Chisq)`[2]
  )
}

posthoc <- rbind(
  get_row(m_aea, lrt_aea, "AEA", "Temperature_z:zAEA"),
  get_row(m_pea, lrt_pea, "PEA", "Temperature_z:zPEA"),
  get_row(m_oea, lrt_oea, "OEA", "Temperature_z:zOEA")
)

# Multiple comparison correction across the 3 exploratory tests:
# Hochberg step-up on the LRT p-values (Methods: Post-Hoc Analyses).
# The step-by-step version is shown in the Hochberg block after 12c.
posthoc$p_hochberg <- p.adjust(posthoc$p_LRT, method = "hochberg")

cat("\n== Post-hoc NAE substrate table (exploratory, corrected) ==\n")
print(posthoc, digits = 4)

# Correlation among the three substrates (the three tests are not independent)
cat("\n-- Correlation among substrates (participant level) --\n")
print(cor(sj[, c("AEA", "PEA", "OEA")], use = "complete.obs"))

# ---------------------------------------------------------------------
# 12c  EMMs / SIMPLE SLOPES AND EFFECT SIZES FOR INDIVIDUAL NAE SUBSTRATES
# ---------------------------------------------------------------------
# Mirrors Section 7 (emtrends) and Section 8 (coefficient-based effect
# size) for m5, applied to the individual-substrate models from 12b.
# Each substrate gets an identical block, in the order AEA -> PEA -> OEA:
#   - simple slopes, effect sizes, two-stage correlation
#   1. Wald row for the interaction
#   2. Profile CI for the interaction
#   3. Main-effect specificity check (vs m_base_ag2; mirrors m1 vs
#      m4a in Section 5, but with AG2_z*Temperature_z held constant,
#      as it is retained throughout the 12b design)
#   4. Temperature-slope variance vs m1 (same baseline as Section 8)
#   - main-effect Wald row, % attenuation CI, Type III ANOVA,
#     coefficient table, full profile CIs
#
# Exploratory; not pre-registered.
#
# Requires: df_cc, sj, SD_TEMP, slope_var(), m1, and the 12b models
#   m_aea_mn, m_aea, m_pea_mn, m_pea, m_oea_mn, m_oea.

# Set FALSE to skip the full-model profile CIs (slow)
RUN_FULL_PROFILE <- TRUE

# Interaction term name, whichever order lme4 assigns it
# (with AG2_z * Temperature_z entered first it is "Temperature_z:zXXX").
int_name <- function(m, var) {
  nm  <- names(fixef(m))
  hit <- intersect(c(paste0("Temperature_z:", var), paste0(var, ":Temperature_z")), nm)
  if (length(hit) != 1) stop("Interaction term for ", var, " not found")
  hit
}

# Simple slopes + coefficient-based effect size + two-stage correlation.
# Rating points across the mean range use the Section 8 formula,
# b_int / SD_TEMP * mean_range (Temperature_z is in SD units, so the
# /SD_TEMP conversion is needed to get rating points per degC).
nae_effsize <- function(m, var, label, df_cc, sj_col) {

  # -- Simple slopes of the substrate across temperature (as in Section 7) --
  emt <- emtrends(m, ~ Temperature_z, var = var,
                  at = list(Temperature_z = c(-1, 0, 1)),
                  lmer.df = "kenward-roger")
  cat(sprintf("\n== Simple slopes of %s across temperature ==\n", label))
  print(summary(emt, infer = TRUE))

  # -- Coefficient-based effect size (as in Section 8) --
  int_term   <- int_name(m, var)
  b_int      <- unname(fixef(m)[int_term])
  b_tmp      <- unname(fixef(m)["Temperature_z"])
  mean_range <- mean(tapply(df_cc$Temperature, df_cc$ID, function(x) diff(range(x))))

  cat(sprintf("\n%s interaction = %.1f%% attenuation of the temperature slope per SD %s\n",
              label, 100 * abs(b_int) / b_tmp, label))
  cat(sprintf("In raw units: %.4f rating points per degC per SD %s\n",
              b_int / SD_TEMP, label))
  cat(sprintf("Across the mean within-participant range (%.1f degC): %.2f rating points\n",
              mean_range, abs(b_int / SD_TEMP * mean_range)))

  # -- Zero-order correlation with two-stage slope (as in Section 10/11) --
  ct <- cor.test(sj[[sj_col]], sj$slope)
  cat(sprintf("\nTwo-stage: %s x slope, Pearson r = %+.3f, p = %.3f\n",
              label, ct$estimate, ct$p.value))

  invisible(list(b_int = b_int, b_tmp = b_tmp, mean_range = mean_range,
                 emt = emt, cor = ct))
}

# Shared baselines for checks 3 and 4
f_base_ag2 <- Pain.Rating ~ AG2_z * Temperature_z + Sex + Site + (1 + Temperature_z | ID)
m_base_ag2 <- lmer(f_base_ag2, data = df_cc)   # no substrate, AG2 term retained
v_temp     <- slope_var(m1)                 # Section 8 baseline


# =====================================================================
# AEA
# =====================================================================
cat("\n\n############ AEA follow-up ############\n")

aea_results <- nae_effsize(m_aea, "zAEA", "AEA", df_cc, "AEA")
aea_int     <- int_name(m_aea, "zAEA")

# 1. Wald estimate/SE/t/df/p
print(summary(m_aea)$coefficients[aea_int, ])

# 2. Profile CI
ci_aea_int <- confint(m_aea, method = "profile", parm = aea_int)
print(ci_aea_int)

# 3. AEA main effect, with the 2-AG terms retained
lrt_aea_main <- anova(m_base_ag2, m_aea_mn)
print(lrt_aea_main)

# 4. Variance component comparison (against m1, as in Section 8)
v_aea <- slope_var(m_aea)
cat(sprintf("Slope variance: m1 %.5f | m_aea %.5f (%.1f%% reduction)\n",
            v_temp, v_aea, 100 * (v_temp - v_aea) / v_temp))

# Main effect Wald row for AEA
print(summary(m_aea)$coefficients["zAEA", ])

# % attenuation CI: profile CI on the interaction scaled by b_tmp
b_tmp_aea <- fixef(m_aea)["Temperature_z"]
print(100 * ci_aea_int / b_tmp_aea)

print(anova(m_aea))   # Type III, Satterthwaite

print(summary(m_aea)$coefficients)

if (RUN_FULL_PROFILE) print(confint(m_aea, method = "profile"))   # slow


# =====================================================================
# PEA
# =====================================================================
cat("\n\n############ PEA follow-up ############\n")

pea_results <- nae_effsize(m_pea, "zPEA", "PEA", df_cc, "PEA")
pea_int     <- int_name(m_pea, "zPEA")

# 1. Wald estimate/SE/t/df/p
print(summary(m_pea)$coefficients[pea_int, ])

# 2. Profile CI
ci_pea_int <- confint(m_pea, method = "profile", parm = pea_int)
print(ci_pea_int)

# 3. PEA main effect, with the 2-AG terms retained
lrt_pea_main <- anova(m_base_ag2, m_pea_mn)
print(lrt_pea_main)

# 4. Variance component comparison (against m1, as in Section 8)
v_pea <- slope_var(m_pea)
cat(sprintf("Slope variance: m1 %.5f | m_pea %.5f (%.1f%% reduction)\n",
            v_temp, v_pea, 100 * (v_temp - v_pea) / v_temp))

# Main effect Wald row for PEA
print(summary(m_pea)$coefficients["zPEA", ])

# % attenuation CI: profile CI on the interaction scaled by b_tmp
b_tmp_pea <- fixef(m_pea)["Temperature_z"]
print(100 * ci_pea_int / b_tmp_pea)

print(anova(m_pea))   # Type III, Satterthwaite

print(summary(m_pea)$coefficients)

if (RUN_FULL_PROFILE) print(confint(m_pea, method = "profile"))   # slow


# =====================================================================
# OEA
# =====================================================================
cat("\n\n############ OEA follow-up ############\n")

oea_results <- nae_effsize(m_oea, "zOEA", "OEA", df_cc, "OEA")
oea_int     <- int_name(m_oea, "zOEA")

# 1. Wald estimate/SE/t/df/p
print(summary(m_oea)$coefficients[oea_int, ])

# 2. Profile CI
ci_oea_int <- confint(m_oea, method = "profile", parm = oea_int)
print(ci_oea_int)

# 3. OEA main effect, with the 2-AG terms retained
lrt_oea_main <- anova(m_base_ag2, m_oea_mn)
print(lrt_oea_main)

# 4. Variance component comparison (against m1, as in Section 8)
v_oea <- slope_var(m_oea)
cat(sprintf("Slope variance: m1 %.5f | m_oea %.5f (%.1f%% reduction)\n",
            v_temp, v_oea, 100 * (v_temp - v_oea) / v_temp))

# Main effect Wald row for OEA
print(summary(m_oea)$coefficients["zOEA", ])

# % attenuation CI: profile CI on the interaction scaled by b_tmp
b_tmp_oea <- fixef(m_oea)["Temperature_z"]
print(100 * ci_oea_int / b_tmp_oea)

print(anova(m_oea))   # Type III, Satterthwaite

print(summary(m_oea)$coefficients)

if (RUN_FULL_PROFILE) print(confint(m_oea, method = "profile"))   # slow

# ---------------------------------------------------------------------
# HOCHBERG STEP-UP CORRECTION ACROSS THE 3 NAE x TEMPERATURE TESTS
# ---------------------------------------------------------------------
# Family: AEA, PEA, OEA x Temperature (m = 3), using the targeted 1-df LRT
# p-values (p_LRT), as reported in the Results. Order p(1) <= p(2) <= p(3);
# working down from the largest, find the largest k with
# p(k) <= alpha / (m - k + 1) and reject H(1)..H(k).
# Thresholds for m = 3: p(3) <= .050, p(2) <= .025, p(1) <= .0167.

hb       <- posthoc[order(posthoc$p_LRT), c("substrate", "p_LRT", "p_hochberg")]
m_hb     <- nrow(hb)
hb$rank  <- seq_len(m_hb)
hb$threshold <- .05 / (m_hb - hb$rank + 1)
k_hb     <- suppressWarnings(max(which(hb$p_LRT <= hb$threshold)))
hb$significant <- if (is.finite(k_hb)) ifelse(hb$rank <= k_hb, "yes", "no") else "no"

cat("\n== Hochberg step-up: NAE x Temperature interactions (m = 3, LRT p) ==\n")
print(data.frame(rank = hb$rank, substrate = hb$substrate,
                 p_LRT = round(hb$p_LRT, 4), threshold = round(hb$threshold, 4),
                 p_hochberg = round(hb$p_hochberg, 4), significant = hb$significant),
      row.names = FALSE)

# Sensitivity: the same correction on the Satterthwaite Wald p-values
cat("\n  Wald-p sensitivity (Hochberg):\n")
print(data.frame(substrate = posthoc$substrate, p_wald = round(posthoc$p_wald, 4),
                 p_hochberg_wald = round(p.adjust(posthoc$p_wald, method = "hochberg"), 4)),
      row.names = FALSE)

# =====================================================================
# SIDE-BY-SIDE SUMMARY (built from the objects above; no refitting)
# =====================================================================
nae_row <- function(label, m, int, ci, res, lrt_main, v_sub) {
  s <- summary(m)$coefficients
  data.frame(
    substrate     = label,
    estimate      = res$b_int,
    CI_low        = ci[1], CI_high = ci[2],
    p_wald        = s[int, "Pr(>|t|)"],
    pct_atten     = 100 * abs(res$b_int) / res$b_tmp,
    pct_CI_low    = 100 * ci[1] / res$b_tmp, pct_CI_high = 100 * ci[2] / res$b_tmp,
    rating_pts    = abs(res$b_int / SD_TEMP * res$mean_range),
    p_main_effect = lrt_main$`Pr(>Chisq)`[2],
    slope_var_red = 100 * (v_temp - v_sub) / v_temp,
    two_stage_r   = unname(res$cor$estimate), two_stage_p = res$cor$p.value,
    row.names = NULL
  )
}

nae_summary <- rbind(
  nae_row("AEA", m_aea, aea_int, ci_aea_int, aea_results, lrt_aea_main, v_aea),
  nae_row("PEA", m_pea, pea_int, ci_pea_int, pea_results, lrt_pea_main, v_pea),
  nae_row("OEA", m_oea, oea_int, ci_oea_int, oea_results, lrt_oea_main, v_oea)
)
cat("\n== NAE follow-up summary (exploratory) ==\n")
print(nae_summary, digits = 3)


# =====================================================================
# 12d SEX: overall pain level and temperature-pain slope
# =====================================================================
# 1. Overall pain (primary model; reference = Female, so SexMale = Male - Female)
sex_term <- grep("^Sex", names(fixef(m5)), value = TRUE)
cat("\n== Sex: overall pain level (m5) ==\n")
print(summary(m5)$coefficients[sex_term, , drop = FALSE])   # b, SE, df, t, p
print(ci95[sex_term, , drop = FALSE])                            # profile 95% CI
print(anova(m5)["Sex", ])                                    # Type III F

# 2. Temperature-pain slope (two-stage, adjusted for FAAH, 2-AG, mean temp)
#    Slopes are in raw units: rating points per degC
cat("\n== Sex: two-stage slope (adjusted) ==\n")
ts <- summary(two_stage)$coefficients
print(ts[grep("^Sex", rownames(ts)), , drop = FALSE])
cat(sprintf("  residual df = %d\n", two_stage$df.residual))

# 3. Unadjusted slope comparison (Welch), with group means
cat("\n== Sex: two-stage slope (unadjusted) ==\n")
print(tapply(sj$slope, sj$Sex, function(x) c(n = length(x), mean = mean(x), sd = sd(x))))
print(t.test(slope ~ Sex, data = sj))

# ---------------------------------------------------------------------
# 12e  GROUP COMPARISONS OF BASELINE eCB / NAE LEVELS
#      (FAAH C385A genotype, sex, cannabis use)
# ---------------------------------------------------------------------
# Participant-level, two-group comparisons. Test selection rule, applied
# identically to every comparison:
#   1. Normality: Shapiro-Wilk within EACH group (alpha = .05).
#      Either group non-normal  -> Mann-Whitney U (wilcox.test)
#   2. Both groups normal -> equality of variances, Brown-Forsythe
#      (median-centred Levene) test, which is robust to non-normality.
#      Variances equal   -> Student's t-test (df = n1 + n2 - 2)
#      Variances unequal -> Welch's t-test (fractional df)
# Parametric and non-parametric results are both printed; the summary table
# uses the test selected by this rule.
#
# Effect sizes: rank-biserial r for Mann-Whitney (2U/(n1*n2) - 1; positive
# = first-listed group higher); Cohen's d for t-tests (pooled SD for
# Student, average-variance SD for Welch).
#
# Multiple comparisons: Hochberg step-up correction within each grouping
# factor, across the three related FAAH substrates (AEA, PEA, OEA; m = 3).
# 2-AG is not part of the family and is reported uncorrected (MGL rather
# than FAAH pathway). The FAAH composite (genotype only) is the primary
# assay-validity check and is also reported uncorrected. See part D.
#
# Group order is set so U and the sign of t match the reporting in the
# Results: C385A vs non-carriers, Male vs Female, Never vs Use.
#
# UNITS: 2-AG, AEA, PEA and OEA are compared as raw concentrations, so the
# medians, means and SDs below are in the assay's units. (t, U, p, d and the
# Shapiro-Wilk/Brown-Forsythe checks are unchanged by a linear rescaling, so
# the tests give identical results to the z-scores.) The FAAH composite is a
# principal-component score and has no raw-unit version.

# --- Participant-level table ------------------------------------------
pt <- df_cc[!duplicated(df_cc$ID), ]
pt$SNP_grp  <- factor(as.character(pt$SNP), levels = c("C385A", "NOT C385A"))
pt$Sex_grp  <- factor(as.character(pt$Sex), levels = c("Male", "Female"))
pt$Cannabis <- factor(as.character(pt$DFAQ), levels = c("Never", "Use"))

cat("\n== 12e participant-level groups ==\n")
cat(sprintf("  n = %d participants\n", nrow(pt)))
print(table(pt$SNP_grp)); print(table(pt$Sex_grp)); print(table(pt$Cannabis))

analytes <- c("FAAH composite" = "Baseline.FAAH.Substrates",
              "2-AG"           = "Baseline.2AG",
              "AEA"            = "Baseline.AEA",
              "PEA"            = "Baseline.PEA",
              "OEA"            = "Baseline.OEA")
NAE_FAMILY <- c("AEA", "PEA", "OEA")

# --- Helpers ------------------------------------------------------------
# Brown-Forsythe test: one-way ANOVA on absolute deviations from group medians
bf_levene <- function(y, g) {
  dev <- abs(y - ave(y, g, FUN = median))
  a   <- anova(lm(dev ~ g))
  list(F = a$`F value`[1], df1 = a$Df[1], df2 = a$Df[2], p = a$`Pr(>F)`[1])
}

compare_groups <- function(y, g, label, alpha = .05) {
  g  <- droplevels(g)
  x  <- split(y, g); lv <- names(x)
  n1 <- length(x[[1]]); n2 <- length(x[[2]])

  cat(sprintf("\n-- %s: %s (n = %d) vs %s (n = %d) --\n", label, lv[1], n1, lv[2], n2))

  # Descriptives (figures use median [IQR] or mean +/- SD)
  for (k in lv) {
    q <- quantile(x[[k]], c(.25, .5, .75))
    cat(sprintf("  %-10s median [Q1, Q3] = %.3f [%.3f, %.3f] | mean (SD) = %.3f (%.3f)\n",
                k, q[2], q[1], q[3], mean(x[[k]]), sd(x[[k]])))
  }

  # 1. Normality within each group
  sw <- sapply(x, function(z) shapiro.test(z)$p.value)
  cat(sprintf("  Shapiro-Wilk: %s p = %.3f | %s p = %.3f\n", lv[1], sw[1], lv[2], sw[2]))
  normal <- all(sw >= alpha)

  # 2. Equality of variances
  lev <- bf_levene(y, g)
  cat(sprintf("  Brown-Forsythe: F(%d, %d) = %.2f, p = %.3f\n", lev$df1, lev$df2, lev$F, lev$p))
  eq_var <- lev$p >= alpha

  # Parametric and non-parametric tests
  mw <- suppressWarnings(wilcox.test(x[[1]], x[[2]]))      # exact p when no ties
  U  <- unname(mw$statistic)
  r_rb <- 2 * U / (n1 * n2) - 1
  st <- t.test(x[[1]], x[[2]], var.equal = TRUE)
  wt <- t.test(x[[1]], x[[2]], var.equal = FALSE)
  d_pool <- (mean(x[[1]]) - mean(x[[2]])) /
    sqrt(((n1 - 1) * var(x[[1]]) + (n2 - 1) * var(x[[2]])) / (n1 + n2 - 2))
  d_avg  <- (mean(x[[1]]) - mean(x[[2]])) / sqrt((var(x[[1]]) + var(x[[2]])) / 2)

  cat(sprintf("  Mann-Whitney: U = %g, p = %.3f, rank-biserial r = %+.2f\n", U, mw$p.value, r_rb))
  cat(sprintf("  Student t:    t(%d) = %.3f, p = %.3f, d = %+.2f\n",
              as.integer(st$parameter), st$statistic, st$p.value, d_pool))
  cat(sprintf("  Welch t:      t(%.2f) = %.3f, p = %.3f, d = %+.2f\n",
              wt$parameter, wt$statistic, wt$p.value, d_avg))

  # Rule-based selection
  if (!normal) {
    sel <- data.frame(test = "Mann-Whitney U", stat = U, df = NA, p = mw$p.value,
                      effect = r_rb, effect_type = "r_rb")
  } else if (eq_var) {
    sel <- data.frame(test = "Student t", stat = unname(st$statistic), df = unname(st$parameter),
                      p = st$p.value, effect = d_pool, effect_type = "d")
  } else {
    sel <- data.frame(test = "Welch t", stat = unname(wt$statistic), df = unname(wt$parameter),
                      p = wt$p.value, effect = d_avg, effect_type = "d")
  }
  cat(sprintf("  >> Selected: %s\n", sel$test))

  cbind(analyte = label, groups = paste(lv, collapse = " vs "), sel,
        sw_min_p = min(sw), bf_p = lev$p)
}

run_comparisons <- function(group_var, title, include = names(analytes)) {
  cat(sprintf("\n\n==================== %s ====================\n", title))
  res <- do.call(rbind, lapply(include, function(a)
    compare_groups(pt[[analytes[a]]], pt[[group_var]], a)))
  rownames(res) <- NULL

  cat(sprintf("\n== Summary: %s ==\n", title))
  out <- data.frame(
    analyte = res$analyte, test = res$test,
    stat    = round(res$stat, 3),
    df      = ifelse(is.na(res$df), "", sprintf("%.2f", res$df)),
    p       = round(res$p, 4),
    effect  = sprintf("%s = %+.2f", res$effect_type, res$effect))
  print(out, row.names = FALSE)
  cat(sprintf("  Groups: %s\n", res$groups[1]))
  invisible(res)
}

# --- A. FAAH C385A genotype ---------------------------------------------
res_snp <- run_comparisons("SNP_grp", "FAAH C385A genotype")

# --- B. Sex -------------------------------------------------------------
res_sex <- run_comparisons("Sex_grp", "Sex", include = c("2-AG", NAE_FAMILY))

# --- C. Cannabis use (DFAQ: Never vs Use) --------------------------------
res_can <- run_comparisons("Cannabis", "Cannabis use", include = c("2-AG", NAE_FAMILY))


# --- D. Hochberg step-up correction across AEA, PEA, OEA ----------------
# Applied separately within each grouping factor (genotype, sex, cannabis),
# to the p-values of the tests selected above. m = 3.
#
# Procedure: order the p-values p(1) <= p(2) <= p(3). Working down from the
# largest, find the largest k with p(k) <= alpha / (m - k + 1); reject
# H(1)..H(k). Thresholds for m = 3: p(3) <= .050, p(2) <= .025, p(1) <= .0167.
# Adjusted p (as from p.adjust(method = "hochberg")): starting from the
# largest, p_adj(k) = min((m - k + 1) * p(k), p_adj(k + 1)), capped at 1.
# Reject where p_adj <= alpha.

hochberg_nae <- function(res, title, family = NAE_FAMILY, alpha = .05) {
  fam <- res[res$analyte %in% family, c("analyte", "test", "p")]
  m   <- nrow(fam)
  fam <- fam[order(fam$p), ]
  fam$rank      <- seq_len(m)
  fam$threshold <- alpha / (m - fam$rank + 1)

  # Step-up decision: largest k with p(k) <= threshold(k); reject 1..k
  k <- suppressWarnings(max(which(fam$p <= fam$threshold)))
  fam$significant <- if (is.finite(k)) fam$rank <= k else FALSE

  # Adjusted p, computed by hand and checked against p.adjust()
  adj <- (m - fam$rank + 1) * fam$p
  for (i in (m - 1):1) adj[i] <- min(adj[i], adj[i + 1])
  fam$p_hochberg <- pmin(adj, 1)
  stopifnot(isTRUE(all.equal(fam$p_hochberg,
                             unname(p.adjust(fam$p, method = "hochberg")))))

  cat(sprintf("\n== Hochberg step-up (m = %d: %s) -- %s ==\n",
              m, paste(family, collapse = ", "), title))
  out <- data.frame(rank = fam$rank, analyte = fam$analyte, test = fam$test,
                    p = round(fam$p, 4), threshold = round(fam$threshold, 4),
                    p_hochberg = round(fam$p_hochberg, 4),
                    significant = ifelse(fam$significant, "yes", "no"))
  print(out, row.names = FALSE)
  invisible(fam)
}

hoch_snp <- hochberg_nae(res_snp, "FAAH C385A genotype")
hoch_sex <- hochberg_nae(res_sex, "Sex")
hoch_can <- hochberg_nae(res_can, "Cannabis use")

# 2-AG: uncorrected (not part of the FAAH-substrate family)
cat("\n== 2-AG (uncorrected) ==\n")
for (r in list(res_snp, res_sex, res_can)) {
  a <- r[r$analyte == "2-AG", ]
  cat(sprintf("  %-22s %s: stat = %g, p = %.3f\n", a$groups, a$test, a$stat, a$p))
}

# ---------------------------------------------------------------------
# 13  CROSS-VALIDATION WITH SHARED FOLDS
# ---------------------------------------------------------------------
# Folds are assigned BY PARTICIPANT, and the same folds are reused across
# models so the comparison is fair.
#
# Cross-validation is used to assess coefficient stability, not for model
# selection:
#  - Training sets overlap, so fold SDs are not standard errors.
#  - The interaction accounts for about 1% of MSE (computed below), so the
#    expected RMSE difference is small relative to fold-to-fold variability.
#  - Held-out participants receive population-level predictions (random
#    effects set to zero).

make_folds <- function(data, k, id_col = "ID") {
  ids   <- sample(unique(as.character(data[[id_col]])))
  folds <- cut(seq_along(ids), breaks = k, labels = FALSE)
  split(ids, folds)
}

run_kfold_cv <- function(data, fold_list, form,
                         id_col = "ID", outcome = "Pain.Rating") {
  lapply(seq_along(fold_list), function(i) {
    test_ids <- fold_list[[i]]
    idv      <- as.character(data[[id_col]])
    train <- droplevels(data[!idv %in% test_ids, ])
    test  <-            data[ idv %in% test_ids, ]

    fit <- tryCatch(lmer(form, data = train),
                    error = function(e) { warning(conditionMessage(e)); NULL })
    if (is.null(fit)) return(list(fold = i, rmse = NA_real_, coefs = NULL, singular = NA))

    preds <- predict(fit, newdata = test, allow.new.levels = TRUE)
    obs   <- test[[outcome]]
    ok    <- stats::complete.cases(obs, preds)
    list(fold     = i,
         rmse     = sqrt(mean((obs[ok] - preds[ok])^2)),
         coefs    = fixef(fit),
         singular = isSingular(fit))
  })
}

set.seed(123)
folds5  <- make_folds(df_cc, 5)
folds10 <- make_folds(df_cc, 10)

cv5  <- run_kfold_cv(df_cc, folds5,  f_full)
cv10 <- run_kfold_cv(df_cc, folds10, f_full)

rmse5  <- sapply(cv5,  function(x) x$rmse)
rmse10 <- sapply(cv10, function(x) x$rmse)
cat(sprintf("\n5-fold  RMSE mean %.4f SD %.4f\n", mean(rmse5,  na.rm = TRUE), sd(rmse5,  na.rm = TRUE)))
cat(sprintf("10-fold RMSE mean %.4f SD %.4f\n", mean(rmse10, na.rm = TRUE), sd(rmse10, na.rm = TRUE)))
cat("singular fits:", sum(unlist(lapply(cv5, `[[`, "singular")), na.rm = TRUE), "/5 and",
    sum(unlist(lapply(cv10, `[[`, "singular")), na.rm = TRUE), "/10\n")

coef5  <- do.call(rbind, lapply(cv5,  function(x) x$coefs))
coef10 <- do.call(rbind, lapply(cv10, function(x) x$coefs))

cat("\n== Coefficient stability ==\n")
stab <- function(M) {
  data.frame(mean = colMeans(M), sd = apply(M, 2, sd),
             n_neg = colSums(M < 0), n_folds = nrow(M))
}
print(round(stab(coef5), 4))
print(round(stab(coef10), 4))

cat("\nSign consistency of the key terms (10-fold):\n")
for (tm in c("Temperature_z:FAAH_subs_z", "AG2_z:Temperature_z")) {
  if (tm %in% colnames(coef10))
    cat(sprintf("  %-28s negative in %d/%d folds\n", tm, sum(coef10[, tm] < 0), nrow(coef10)))
}

# Cross-validated RMSE across the model set (Table S5B), on IDENTICAL folds.
# Order and labels follow Table S5B; m4a was not cross-validated.
model_forms <- list(m1 = f_temp, m4 = f_faah, m2 = f_ag2, m5 = f_full, m3 = f_threeway)
cv_all <- lapply(model_forms, function(fo)
  list(k5 = run_kfold_cv(df_cc, folds5, fo), k10 = run_kfold_cv(df_cc, folds10, fo)))

rmse_summ <- function(res) {
  r <- sapply(res, `[[`, "rmse")
  sprintf("%.3f (%.3f)", mean(r, na.rm = TRUE), sd(r, na.rm = TRUE))
}
cat("\n== CV RMSE by model, mean (SD) across folds (Table S5B) ==\n")
print(data.frame(model       = names(cv_all),
                 rmse_5fold  = sapply(cv_all, function(x) rmse_summ(x$k5)),
                 rmse_10fold = sapply(cv_all, function(x) rmse_summ(x$k10)),
                 row.names = NULL))

# Sign consistency of the three-way term in m3 (Results; Table S5A note)
tw_coefs <- do.call(rbind, lapply(cv_all$m3$k10, `[[`, "coefs"))
tw_term  <- grep("^AG2_z:FAAH_subs_z:Temperature_z$", colnames(tw_coefs), value = TRUE)
cat(sprintf("\nThree-way term (%s) negative in %d/%d folds (10-fold)\n",
            tw_term, sum(tw_coefs[, tw_term] < 0), nrow(tw_coefs)))

# Share of MSE attributable to the
# FAAH x Temperature term, defined as the variance of that term's fitted
# contribution in m5 relative to the 10-fold cross-validated MSE of m5,
# and the RMSE change expected if the term were removed.
int_contrib <- var(as.numeric(b_int) * df_cc$FAAH_subs_z * df_cc$Temperature_z)
rmse_m5_k10 <- sapply(cv_all$m5$k10, `[[`, "rmse")
rmse_m5_k5  <- sapply(cv_all$m5$k5,  `[[`, "rmse")
mse_m5      <- mean(rmse_m5_k10, na.rm = TRUE)^2
cat(sprintf("\nFAAH x Temperature share of MSE: %.1f%%; expected RMSE difference: %.3f\n",
            100 * int_contrib / mse_m5, sqrt(mse_m5) - sqrt(mse_m5 - int_contrib)))
cat(sprintf("Fold-to-fold SD of RMSE for m5: %.3f (5-fold), %.3f (10-fold)\n",
            sd(rmse_m5_k5, na.rm = TRUE), sd(rmse_m5_k10, na.rm = TRUE)))


# ---------------------------------------------------------------------
# 14  POWER AND EQUIVALENCE BOUNDS
# ---------------------------------------------------------------------
# The cross-level interactions are powered by participants, not trials.

n_subj <- nrow(sj)

# Power for a between-participant correlation, and n required (Fisher z
# approximation)
n_for_r <- function(r, power = .80, alpha = .05)
  ceiling(((qnorm(1 - alpha/2) + qnorm(power)) / atanh(abs(r)))^2 + 3)
power_r <- function(r, n, alpha = .05) {
  z <- atanh(abs(r)) * sqrt(n - 3)
  pnorm(z - qnorm(1 - alpha/2)) + pnorm(-z - qnorm(1 - alpha/2))
}

r_obs <- cor(sj$FAAH, sj$slope)
cat(sprintf("\n== Power ==\n  observed FAAH-slope r = %+.3f at n = %d -> power = %.0f%%\n",
            r_obs, n_subj, 100 * power_r(r_obs, n_subj)))
for (r in c(.20, .22, .25, .28, .30, .35, .39))
  cat(sprintf("   true r = %.2f -> n = %3d (80%%)  n = %3d (90%%)\n",
              r, n_for_r(r, .80), n_for_r(r, .90)))

# --- Equivalence bounds for the 2-AG null -----------------------------
# Additional check, not part of the reported analyses. Compares the 90% CI for
# the 2-AG interaction (equivalent to two one-sided tests at alpha = .05) with
# an illustrative bound of +/- 10% of the temperature slope.
EQ_BOUND <- 0.10 * fixef(m5)["Temperature_z"]

ci90 <- confint(m5, method = "profile", level = 0.90)
row_ag2 <- grep("AG2_z:Temperature_z", rownames(ci90))
cat("\n== Equivalence assessment for the 2-AG interaction ==\n")
cat(sprintf("  equivalence bound (+/-): %.4f\n", abs(EQ_BOUND)))
print(ci90[row_ag2, , drop = FALSE])
cat("  Equivalent if the 90% CI lies entirely within +/- the bound.\n")


# ---------------------------------------------------------------------
# 15  SESSION INFO
# ---------------------------------------------------------------------
cat("\n== Session info ==\n")
print(R.version.string)
cat("Data file:", basename(DATA_PATH), "\n")
for (p in c("lme4", "lmerTest", "emmeans", "pbkrtest", "psych"))
  cat(sprintf("  %-10s %s\n", p, as.character(packageVersion(p))))
sessionInfo()
