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