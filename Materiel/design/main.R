calculate_sample_size <- function(sigma, delta, alpha, power, dropout = 0) {
  
  # Sample size using the two-sample t-test
  result <- power.t.test(
    delta = delta,
    sd = sigma,
    sig.level = alpha,
    power = power,
    type = "two.sample",
    alternative = "two.sided"
  )
  
  # Round up to the next integer
  n_per_arm <- ceiling(result$n)
  
  # Adjust for dropout
  n_adjusted <- ceiling(n_per_arm / (1 - dropout))
  
  # Return results
  return(list(
    n_per_arm = n_per_arm,
    n_total = 2 * n_per_arm,
    n_adjusted_per_arm = n_adjusted,
    n_adjusted_total = 2 * n_adjusted
  ))
}