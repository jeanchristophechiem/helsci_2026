library(ggplot2)
set.seed(123)

# Données fictives
data <- data.frame(
  group = factor(rep(c("A", "B", "C", "D"), each = 20)),
  outcome = c(
    rnorm(20, 3, 8),
    rnorm(20, 7, 8),
    rnorm(20, 10, 8),
    rnorm(20, 12, 8)
  )
)

ggplot(data, aes(x = group, y = outcome, fill = group)) +
  geom_boxplot(alpha = 0.4, width = 0.5) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  labs(
    title = "Reduction in Systolic Blood Pressure by Treatment Group",
    x = "Treatment Group",
    y = "Reduction in Systolic Blood Pressure (mmHg)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# ANOVA
model <- aov(outcome ~ group, data = data)

summary(model)

# Comparaisons sans correction
pairwise.t.test(
  data$outcome,
  data$group,
  p.adjust.method = "none",
  pool.sd = TRUE
)

# Bonferroni
pairwise.t.test(
  data$outcome,
  data$group,
  p.adjust.method = "bonferroni",
  pool.sd = TRUE
)

# Tukey
TukeyHSD(model)