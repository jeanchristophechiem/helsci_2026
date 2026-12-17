#2026 Jean-Christophe Chiem O2T
library(survival)
library(survminer)

set.seed(123)

# Parameters
n <- 500                 # Patients per group
HR <- 0.6
lambda_control <- 0.18
lambda_treatment <- lambda_control * HR
followup <- 5

# Generate survival times
data <- data.frame(
  id = 1:(2*n),
  group = rep(c("Control", "Treatment"), each = n),
  time = c(
    rexp(n, rate = lambda_control),
    rexp(n, rate = lambda_treatment)
  )
)

# Administrative censoring at 5 years
data$event <- as.integer(data$time <= followup)
data$time <- pmin(data$time, followup)

# Kaplan-Meier curves
fit <- survfit(Surv(time, event) ~ group, data = data)

ggsurvplot(
  fit,
  data = data,
  risk.table = TRUE,
  conf.int = FALSE,
  xlim = c(0, 5),
  xlab = "Time (years)",
  ylab = "Survival probability",
  legend.title = "Group"
)

# Estimate HR using Cox regression
cox <- coxph(Surv(time, event) ~ group, data = data)
summary(cox)