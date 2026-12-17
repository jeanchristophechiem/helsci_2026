

library(tidyverse)

# 1. Reproducibility
set.seed(123)

# 2. Sample size
n <- 20

# 3. Simulation of individual observations
A <- rnorm(n, mean = 3, sd = 8)
B <- rnorm(n, mean = 7, sd = 8)
C <- rnorm(n, mean = 10, sd = 8)
D <- rnorm(n, mean = 12, sd = 8)

# 4. Create a dataset with four columns
data <- data.frame(A, B, C, D)

# Display the simulated observations
print(data)

# 5. Descriptive statistics
data.frame(
  Group = c("A", "B", "C", "D"),
  Mean = sapply(data, mean),
  SD = sapply(data, sd)
)

# 6. Graphical representation
boxplot(
  data,
  main = "Reduction in systolic blood pressure after 12 weeks",
  xlab = "Treatment groups",
  ylab = "Reduction (mmHg)",
  col = c("lightblue", "lightgreen", "lightpink", "lightyellow")
)

# Add individual observations
stripchart(
  data,
  vertical = TRUE,
  method = "jitter",
  pch = 19,
  col = "darkblue",
  add = TRUE
)
