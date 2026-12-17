# ============================================================
# PRACTICAL SESSION: PROPENSITY SCORE METHODS
# ============================================================

# 0. PACKAGES
# ============================================================

packages <- c("MatchIt", "cobalt", "survey", "sandwich", "lmtest")

library(MatchIt)
library(cobalt)
library(survey)
library(sandwich)
library(lmtest)


# PART I. CLINICAL SCENARIO
# ============================================================

set.seed(123)

n <- 1000

data <- data.frame(
  id = 1:n,
  age = rnorm(n, 60, 10),
  baseline_sbp = rnorm(n, 150, 15),
  diabetes = rbinom(n, 1, 0.30)
)

# Treatment assignment mechanism
lp <- -0.5 +
  -0.04 * (data$age - 60) +
  0.04 * (data$baseline_sbp - 150) +
  0.7 * data$diabetes

prob_treatment <- plogis(lp)

data$treatment <- rbinom(n, 1, prob_treatment)

# Outcome mechanism
# True treatment effect = -5 mmHg

true_effect <- -5

data$outcome <- (
  -5 +
    true_effect * data$treatment +
    0.15 * (data$age - 60) +
    0.20 * (data$baseline_sbp - 150) +
    2 * data$diabetes +
    rnorm(n, 0, 8)
)

# Inspect dataset

head(data)

table(data$treatment)

summary(data)


# PART II. EXERCISE 1: ESTIMATING PROPENSITY SCORES
# ============================================================

ps_model <- glm(
  treatment ~ age + baseline_sbp + diabetes,
  data = data,
  family = binomial(link = "logit")
)

summary(ps_model)

data$ps <- predict(
  ps_model,
  type = "response"
)

summary(data$ps)

# Visualize propensity score distributions

hist(
  data$ps[data$treatment == 1],
  breaks = 20,
  col = rgb(1, 0, 0, 0.4),
  xlim = c(0, 1),
  ylim= c(0,90),
  main = "Propensity Score Distribution",
  xlab = "Propensity Score"
)

hist(
  data$ps[data$treatment == 0],
  breaks = 20,
  col = rgb(0, 0, 1, 0.4),
  add = TRUE
)

legend(
  "topright",
  legend = c("Treatment", "Control"),
  fill = c("red", "blue")
)


# PART III. EXERCISE 2: PROPENSITY SCORE MATCHING
# ============================================================

#Helper function
# Extract treatment effect and robust uncertainty
# from a fitted linear regression model.

extract_result <- function(model, vcov_matrix, N) {
  
  beta <- coef(model)["treatment"]
  
  se <- sqrt(
    vcov_matrix["treatment", "treatment"]
  )
  
  z <- beta / se
  
  p <- 2 * pnorm(-abs(z))
  
  match=data.frame(
    N = N,
    Effect = beta,
    SE = se,
    Z = z,
    P_value = p,
    CI_lower = beta - 1.96 * se,
    CI_upper = beta + 1.96 * se
  )
}


# UNADJUSTED ANALYSIS (i;e. without PSM)
# ===================

model_unadjusted <- lm(
  outcome ~ treatment,
  data = data
)

unadjusted_res <- extract_result(
  model_unadjusted,
  vcovHC(model_unadjusted, type = "HC3"),
  nrow(data)
)

print(unadjusted_res)


# PROPENSITY SCORE MATCHING
# =========================

match_model <- matchit(
  treatment ~ age + baseline_sbp + diabetes,
  data = data,
  method = "nearest",
  distance = data$ps,
  link = "linear.logit",
  estimand = "ATT",
  ratio = 1,
  replace = FALSE,
  caliper = 0.2,
  std.caliper = TRUE
)

summary(match_model)

matched_data <- match.data(match_model)

# Balance diagnostics

bal.tab(
  match_model,
  un = TRUE,
  thresholds = c(m = 0.1)
)

love.plot(
  match_model,
  threshold = 0.1,
  abs = TRUE
)

# Treatment effect in matched sample (i.e. after PSM)

# MatchIt provides subclass identifiers for matched pairs.
# Use cluster-robust SE at the matched-pair level.

model_matching <- lm(
  outcome ~ treatment,
  data = matched_data,
  weights = weights
)

vcov_matching <- vcovCL(
  model_matching,
  cluster = matched_data$subclass,
  type = "HC1"
)

matching_res <- extract_result(
  model_matching,
  vcov_matching,
  nrow(matched_data)
)

print(matching_res)


# PART IV.  IPTW
# ============================================================

data$iptw <- ifelse(
  data$treatment == 1,
  1 / data$ps,
  1 / (1 - data$ps)
)

summary(data$iptw)

hist(
  data$iptw,
  breaks = 30,
  main = "IPTW Weight Distribution",
  xlab = "IPTW Weight"
)

# Covariate balance

bal.tab(
  treatment ~ age + baseline_sbp + diabetes,
  data = data,
  weights = data$iptw,
  method = "weighting",
  estimand = "ATE",
  un = TRUE,
  thresholds = c(m = 0.1)
)

# Weighted regression with robust variance

design_iptw <- svydesign(
  ids = ~1,
  weights = ~iptw,
  data = data
)

model_iptw <- svyglm(
  outcome ~ treatment,
  design = design_iptw
)

iptw_beta <- coef(model_iptw)["treatment"]
iptw_se <- sqrt(vcov(model_iptw)["treatment", "treatment"])

iptw_res <- data.frame(
  N = nrow(data),
  Effect = iptw_beta,
  SE = iptw_se,
  Z = iptw_beta / iptw_se,
  P_value = 2 * pnorm(-abs(iptw_beta / iptw_se)),
  CI_lower = iptw_beta - 1.96 * iptw_se,
  CI_upper = iptw_beta + 1.96 * iptw_se
)

print(iptw_res)


# PART V. PROPENSITY SCORE STRATIFICATION
# ============================================================

# Create five strata using PS ranks.
# This avoids problems caused by duplicated quantile cutoffs.

data$stratum <- as.integer(
  cut(
    rank(data$ps, ties.method = "first"),
    breaks = 5,
    labels = FALSE
  )
)

table(data$stratum, data$treatment)

# Estimate treatment effects within strata

stratum_results <- lapply(1:5, function(s) {
  
  d <- subset(data, stratum == s)
  
  if (length(unique(d$treatment)) < 2) {
    stop(paste("Both treatment groups are needed in stratum", s))
  }
  
  model <- lm(
    outcome ~ treatment,
    data = d
  )
  
  v <- vcovHC(model, type = "HC3")
  
  data.frame(
    Stratum = s,
    N = nrow(d),
    Effect = coef(model)["treatment"],
    SE = sqrt(v["treatment", "treatment"])
  )
})

stratum_results <- do.call(
  rbind,
  stratum_results
)

print(stratum_results)

# Combine stratum-specific effects.
# Weight by stratum size to target the full study population.

stratum_weights <- stratum_results$N /
  sum(stratum_results$N)

strat_effect <- sum(
  stratum_weights * stratum_results$Effect
)

# Independent strata: variance of weighted sum

strat_se <- sqrt(
  sum(
    stratum_weights^2 *
      stratum_results$SE^2
  )
)

strat_res <- data.frame(
  N = nrow(data),
  Effect = strat_effect,
  SE = strat_se,
  Z = strat_effect / strat_se,
  P_value = 2 * pnorm(-abs(strat_effect / strat_se)),
  CI_lower = strat_effect - 1.96 * strat_se,
  CI_upper = strat_effect + 1.96 * strat_se
)

print(strat_res)


#PART VI. REGRESSION ADJUSTMENT USING PS
# ============================================================

model_ps_regression <- lm(
  outcome ~ treatment + ps,
  data = data
)

ps_reg_res <- extract_result(
  model_ps_regression,
  vcovHC(model_ps_regression, type = "HC3"),
  nrow(data)
)

print(ps_reg_res)


# PART VII. FINAL: COMPARING METHODS
# ============================================================

comparison <- rbind(
  Unadjusted = unadjusted_res,
  Matching = matching_res,
  IPTW = iptw_res,
  Stratification = strat_res,
  PS_Regression = ps_reg_res
)

# Difference from the known true treatment effect

comparison$Difference_from_Truth <-
  comparison$Effect - true_effect

comparison$Absolute_Error <-
  abs(comparison$Difference_from_Truth)

comparison$CI_Width <-
  comparison$CI_upper - comparison$CI_lower

comparison$Covers_Truth <-
  comparison$CI_lower <= true_effect &
  comparison$CI_upper >= true_effect

comparison <- round(
  comparison,
  3
)

print(comparison)


# VISUAL COMPARISON
# ============================================================

methods <- rownames(comparison)

effects <- comparison$Effect

lower <- comparison$CI_lower
upper <- comparison$CI_upper

plot(
  effects,
  seq_along(effects),
  xlim = range(c(lower, upper, true_effect)),
  ylim = c(0.5, length(effects) + 0.5),
  yaxt = "n",
  pch = 19,
  xlab = "Estimated Treatment Effect (mmHg)",
  ylab = "",
  main = "Comparison of Propensity Score Methods"
)

axis(
  2,
  at = seq_along(methods),
  labels = methods,
  las = 1
)

segments(
  lower,
  seq_along(effects),
  upper,
  seq_along(effects)
)

abline(
  v = true_effect,
  col = "red",
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  legend = "True treatment effect",
  col = "red",
  lty = 2,
  bty = "n"
)