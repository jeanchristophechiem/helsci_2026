# ============================================================
# HANDLING MISSING DATA IN CLINICAL TRIALS
# Complete Case vs LOCF vs Multiple Imputation vs IPW
# ============================================================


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
data$change_true <- data$month6_true - data$baseline

y1 <- data$change_true[data$treatment == 1]
y0 <- data$change_true[data$treatment == 0]

# Treatment effect
effect <- mean(y1) - mean(y0)

# Standard error
se <- sqrt(var(y1)/length(y1) + var(y0)/length(y0))

# Z-test
z <- effect / se

# Two-sided p-value
p_value <- 2 * pnorm(-abs(z))

# 95% confidence interval
ci <- effect + c(-1, 1) * qnorm(0.975) * se

res= data.frame(
  Effect = effect,
  SE = se,
  Z = z,
  P_value = p_value,
  CI_lower = ci[1],
  CI_upper = ci[2]
)
#more test could assess variability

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

# 1. Keep only complete cases
cc <- subset(data, !is.na(month6))

# 2. Calculate weight change
cc$change <- cc$month6 - cc$baseline

# 3. Extract treatment groups
y1 <- cc$change[cc$treatment == 1]
y0 <- cc$change[cc$treatment == 0]

# 4. Estimate treatment effect
effect_cc <- mean(y1) - mean(y0)

# 5. Calculate standard error
se_cc <- sqrt(var(y1)/length(y1) +
                var(y0)/length(y0))

# 6. Z-test (large-sample approximation)
z_cc <- effect_cc / se_cc
p_cc <- 2 * pnorm(-abs(z_cc))

# 7. 95% confidence interval
ci_cc <- effect_cc + c(-1, 1) * qnorm(0.975) * se_cc

# 8. Results
cc_res=data.frame(
  N = nrow(cc),
  Effect = effect_cc,
  SE = se_cc,
  Z = z_cc,
  P_value = p_cc,
  CI_lower = ci_cc[1],
  CI_upper = ci_cc[2]
)


# ============================================================
# 4. SIMPLE IMPUTATION: LOCF
# ============================================================

# 1. Create LOCF dataset
locf <- data

# 2. Replace missing Month 6 weights with Month 3 weights
locf$month6[is.na(locf$month6)] <-
  locf$month3[is.na(locf$month6)]

# 3. Calculate weight change
locf$change <- locf$month6 - locf$baseline

# 4. Extract treatment groups
y1 <- locf$change[locf$treatment == 1]
y0 <- locf$change[locf$treatment == 0]

# 5. Estimate treatment effect
effect_locf <- mean(y1) - mean(y0)

# 6. Calculate standard error
se_locf <- sqrt(var(y1)/length(y1) +
                  var(y0)/length(y0))

# 7. Z-test (large-sample approximation)
z_locf <- effect_locf / se_locf
p_locf <- 2 * pnorm(-abs(z_locf))

# 8. 95% confidence interval
ci_locf <- effect_locf +
  c(-1, 1) * qnorm(0.975) * se_locf

# 9. Results
locf_res=data.frame(
  N = nrow(locf),
  Effect = effect_locf,
  SE = se_locf,
  Z = z_locf,
  P_value = p_locf,
  CI_lower = ci_locf[1],
  CI_upper = ci_locf[2]
)

# ============================================================
# 5. MULTIPLE IMPUTATION (MI)
# ============================================================

# 1. Select variables for imputation
mi_data <- data[, c("treatment", "age", "baseline",
                    "month3", "month6")]

# 2. Perform 30 imputations using predictive mean matching
set.seed(123)

imp <- mice(
  mi_data,
  m = 30,
  method = "pmm",
  printFlag = FALSE
)

# 3. Estimate treatment effect in each imputed dataset
# Difference in mean weight change between treatment groups
fit_mi <- with(
  imp,
  lm(I(month6 - baseline) ~ treatment)
)

# 4. Pool results automatically
pooled <- pool(fit_mi)

# 5. Extract pooled treatment effect
results <- summary(pooled, conf.int = TRUE)

treatment_result <- results[results$term == "treatment", ]

# 6. Store results
mi_res <- data.frame(
  N = nrow(data),
  Effect = treatment_result$estimate,
  SE = treatment_result$std.error,
  Z = treatment_result$statistic,
  P_value = treatment_result$p.value,
  CI_lower = treatment_result[[6]],
  CI_upper = treatment_result[[7]]
)

# ============================================================
# 6. INVERSE PROBABILITY WEIGHTING (IPW)
# ============================================================

# 1. Model probability of having observed Month 6 weight (= logit model)
model_ipw <- glm(
  observed ~ treatment + age + baseline + month3,
  data = data,
  family = binomial
)

# 2. Predict probability of being observed
data$p_observed <- predict(
  model_ipw,
  type = "response"
)

# 3. Keep patients with observed Month 6 weight
ipw <- subset(data, observed == 1)

# 4. Calculate inverse probability weights (I-P-W)
ipw$weight <- 1 / ipw$p_observed

# 5. Calculate weight change
ipw$change <- ipw$month6 - ipw$baseline

# 6. Estimate treatment effect using weighted regression
fit_ipw <- lm(
  change ~ treatment,
  data = ipw,
  weights = weight
)

# 7. Extract treatment effect
effect_ipw <- coef(fit_ipw)["treatment"]

# 8. Calculate robust standard error
library(sandwich)
library(lmtest)

robust_se <- sqrt(diag(vcovHC(fit_ipw, type = "HC0")))

se_ipw <- robust_se["treatment"]

# 9. Z-test and 95% confidence interval
z_ipw <- effect_ipw / se_ipw

p_ipw <- 2 * pnorm(-abs(z_ipw))

ci_ipw <- effect_ipw +
  c(-1, 1) * qnorm(0.975) * se_ipw

# 10. Store results
ipw_res <- data.frame(
  N = nrow(ipw),
  Effect = unname(effect_ipw),
  SE = unname(se_ipw),
  Z = unname(z_ipw),
  P_value = unname(p_ipw),
  CI_lower = unname(ci_ipw[1]),
  CI_upper = unname(ci_ipw[2])
)

# 11. Compare all methods
comparison <- rbind(
  True = cbind(N = nrow(data), res),
  Complete_Case = cc_res,
  LOCF = locf_res,
  Multiple_Imputation = mi_res,
  IPW = ipw_res
)

# 12. Difference from true treatment effect (bias)
comparison$Bias <- comparison$Effect - res$Effect

print(comparison)