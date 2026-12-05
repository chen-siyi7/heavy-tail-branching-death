options(stringsAsFactors = FALSE)
lambda <- 1
mu <- 0.3
validation_file <- grep("^--file=", commandArgs(), value = TRUE)
validation_dir <- if (exists("script_dir", inherits = FALSE)) {
  script_dir
} else if (length(validation_file)) {
  dirname(normalizePath(sub("^--file=", "", validation_file[1])))
} else getwd()
for (expression in parse(file.path(validation_dir, "simulation_audit.R"))) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      is.call(expression[[3]]) && identical(expression[[3]][[1]], as.name("function"))) {
    eval(expression)
  }
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

kernel_errors <- c()
for (p_up in c(0.1, 0.499999999, 0.5, 0.500000001, 0.9)) {
  for (upper in c(2, 7, 31)) {
    interior <- upper - 1
    matrix_A <- diag(interior)
    if (interior > 1) {
      for (j in seq_len(interior - 1)) {
        matrix_A[j, j + 1] <- -p_up
        matrix_A[j + 1, j] <- -(1 - p_up)
      }
    }
    boundary <- numeric(interior)
    boundary[interior] <- p_up
    numerical <- solve(matrix_A, boundary)
    exact <- walk_exit_probability(
      rep(log((1 - p_up) / p_up), interior), seq_len(interior),
      rep(upper, interior)
    )
    kernel_errors <- c(kernel_errors, abs(numerical - exact))
  }
}
stopifnot(max(kernel_errors) < 1e-11)

n <- 20000L
checks <- do.call(rbind, lapply(seq_along(c(0.5, 1, 1 + 1e-9, 2)), function(i) {
  birth <- c(0.5, 1, 1 + 1e-9, 2)[i]
  rate <- rep(birth / (1 - mu), n)
  target <- conditional_escape_probability(rate[1], 1, 40)
  standard_error <- sqrt(target * (1 - target) / n)
  set.seed(20261116L + i)
  individual <- mean(simulate_embedded_escape(rate, 1, 40, block_start = Inf)$hit)
  set.seed(20261216L + i)
  accelerated <- mean(simulate_embedded_escape(rate, 1, 40, block_start = 1)$hit)
  data.frame(birth = birth, death = 1, threshold = 40, n_rep = n,
             exact = target, individual = individual, accelerated = accelerated,
             z_individual = (individual - target) / standard_error,
             z_accelerated = (accelerated - target) / standard_error)
}))
stopifnot(all(abs(checks$z_individual) < 6), all(abs(checks$z_accelerated) < 6))

for (birth in c(1 - 1e-9, 1, 1 + 1e-9)) {
  upper <- 40L
  p_up <- birth / (birth + 1)
  matrix_A <- diag(upper - 1L)
  for (j in seq_len(upper - 2L)) {
    matrix_A[j, j + 1L] <- -p_up
    matrix_A[j + 1L, j] <- -(1 - p_up)
  }
  boundary <- numeric(upper - 1L)
  boundary[upper - 1L] <- p_up
  independent <- solve(matrix_A, boundary)[1]
  reference <- conditional_escape_probability(birth / (1 - mu), 1, upper)
  stopifnot(abs(reference - independent) < 1e-12)
}
stopifnot(all(conditional_survival(c(0, 1, 100), 0) == 1),
          conditional_survival(0, 1) == 0,
          conditional_survival(1 / (1 - mu), 1) == 0)

birth <- c(1 + 1e-9, 1.0001, 1.01, 1.2, 2, 100, 1e8)
epsilon <- 1 / (10 * n)
log_q <- log1p((1 - birth) / birth)
threshold <- pmax(2, ceiling(log(epsilon) / log_q))
stopifnot(all(exp(threshold * log_q) <= epsilon * (1 + 1e-12)),
          all(threshold == 2 | exp((threshold - 1) * log_q) > epsilon))

stopifnot(all(adaptive_survival(c(0, 1, 100), 0, n)$survived))
set.seed(20261316L)
subcritical <- adaptive_survival(rep(c(0, 0.5, 1) / (1 - mu), each = 1000), 1, n)
stopifnot(!any(subcritical$survived), all(is.infinite(subcritical$threshold)))

dir.create("simulation_audit_output", showWarnings = FALSE)
write.csv(checks, "simulation_audit_output/survival_simulator_validation.csv", row.names = FALSE)
writeLines(c(
  sprintf("Maximum finite-walk recurrence error: %.3e", max(kernel_errors)),
  sprintf("Individual-event maximum |z|: %.3f", max(abs(checks$z_individual))),
  sprintf("First-exit acceleration maximum |z|: %.3f", max(abs(checks$z_accelerated))),
  "Threshold grid, zero-death, pure-death, critical and subcritical checks passed."
), "simulation_audit_output/survival_validation.txt")
print(checks)
cat("All independent survival-simulator checks passed.\n")
