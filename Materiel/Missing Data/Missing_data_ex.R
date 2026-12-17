# ============================================================
# HANDLING MISSING DATA IN CLINICAL TRIALS
# Complete Case vs LOCF vs Multiple Imputation vs IPW
# ============================================================

# Install packages if necessary
if (!requireNamespace("mice", quietly = TRUE)) {
  install.packages("mice")
}

library(mice)

set.seed(123)

# ============================================================
# 1. SIMULATE A CLINICAL TRIAL
# ============================================================

n <- 200

data <- data.frame(
  id = 1:n,
  treatment = rep(c(0, 1), each = n / 2),
  age = rnorm(n, 55, 10),
  baseline = rnorm(n, 100, 15)
)

# Weight at Month 3
data$month3 <- data$baseline -
  3 * data$treatment +
  rnorm(n, -2, 4)

# True weight at Month 6
data$month6_true <- data$month3 -
  3 * data$treatment +
  rnorm(n, -2, 4)

# True treatment effect on change from baseline
true_effect <- with(
  data,
  mean(month6_true[treatment == 1] -
         baseline[treatment == 1]) -
    mean(month6_true[treatment == 0] -
           baseline[treatment == 0])
)

# ============================================================
# 2. INTRODUCE MISSING DATA (MAR)
# ============================================================

# Patients with higher Month 3 weight
# have a higher probability of dropout.

p_missing <- plogis(
  qlogis(0.20) +
    0.08 * (data$month3 - mean(data$month3))
)

data$observed <- rbinom(
  n,
  size = 1,
  prob = 1 - p_missing
)

data$month6 <- data$month6_true
data$month6[data$observed == 0] <- NA

cat("Missing data rate:",
    round(mean(is.na(data$month6)) * 100, 1),
    "%\n")

# ============================================================
# 3. COMPLETE-CASE ANALYSIS
# ============================================================

cc <- subset(data, !is.na(month6))

cc$change <- cc$month6 - cc$baseline

model_cc <- lm(
  change ~ treatment,
  data = cc
)

effect_cc <- coef(model_cc)["treatment"]


# ============================================================
# 4. SIMPLE IMPUTATION: LOCF
# ============================================================

locf <- data

# Replace missing Month 6 weight with Month 3 weight
locf$month6[is.na(locf$month6)] <-
  locf$month3[is.na(locf$month6)]

locf$change <- locf$month6 - locf$baseline

model_locf <- lm(
  change ~ treatment,
  data = locf
)

effect_locf <- coef(model_locf)["treatment"]


# ============================================================
# 5. MULTIPLE IMPUTATION
# ============================================================

# Keep only variables relevant for imputation
mi_data <- data[, c(
  "treatment",
  "age",
  "baseline",
  "month3",
  "month6"
)]

# Multiple imputation using predictive mean matching
imp <- mice(
  mi_data,
  m = 30,
  method = "pmm",
  seed = 123,
  printFlag = FALSE
)

# Analyze each imputed dataset
# Use baseline-adjusted ANCOVA for Month 6 weight

fit_mi <- with(
  imp,
  lm(month6 ~ treatment + baseline)
)

# Pool estimates using Rubin's rules
pooled <- pool(fit_mi)

mi_results <- summary(pooled)

effect_mi <- mi_results$estimate