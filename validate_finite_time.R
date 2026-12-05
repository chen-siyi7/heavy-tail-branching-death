options(stringsAsFactors = FALSE)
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

yule <- transition_parameters(40, 0, 1)
stopifnot(abs(yule$log_success + 40) < 1e-13,
          abs(yule$success / exp(-40) - 1) < 1e-13,
          yule$nonzero == 1,
          abs(yule$log_beta / (-exp(-40)) - 1) < 1e-13)
pure_death <- transition_parameters(0, 1e-12, 1e15)
stopifnot(pure_death$log_nonzero == -1000, pure_death$success == 1,
          pure_death$beta == 0)
initial <- transition_parameters(c(0, 0, 1, 40), c(0, 1, 1, 0), 0)
stopifnot(all(initial$success == 1), all(initial$nonzero == 1),
          all(initial$beta == 0), all(initial$p_zero == 0))
static <- transition_parameters(0, 0, 1e300)
stopifnot(static$success == 1, static$nonzero == 1)

near_birth <- c(1 - 1e-11, 1, 1 + 1e-11)
near <- transition_parameters(near_birth, 1, 1e10)
near_mean <- exp(near$log_nonzero - near$log_success)
near_expected <- exp((near_birth - 1) * 1e10)
stopifnot(max(abs(near_mean / near_expected - 1)) < 1e-13)

expect_error <- function(expression, pattern) {
  message <- tryCatch({ force(expression); "NO ERROR" }, error = conditionMessage)
  stopifnot(grepl(pattern, message, fixed = TRUE))
}
check_finite_time_count_range(c(0, 1, 2^53 - 1))
expect_error(check_finite_time_count_range(2^53), "exact-integer range")
expect_error(check_finite_time_count_range(Inf), "exact-integer range")
set.seed(20261117L)
expect_error(sample_linear_birth_death(1000, 0, 1), "underflows")

grid <- data.frame(birth = c(2, 0.8, 0), death = c(0, 0.8, 2),
                   time = c(0.8, 2, 0.5))
n_rep <- 30000L
checks <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  row <- grid[i, ]
  set.seed(20261117L + i)
  draw <- sample_linear_birth_death(rep(row$birth, n_rep), row$death, row$time)
  mean_exact <- exp((row$birth - row$death) * row$time)
  variance_exact <- if (row$birth == row$death) {
    2 * row$birth * row$time
  } else {
    (row$birth + row$death) / (row$birth - row$death) * mean_exact *
      (mean_exact - 1)
  }
  data.frame(row, n_rep = n_rep, empirical_mean = (sum(draw) / length(draw)),
             exact_mean = mean_exact,
             z = ((sum(draw) / length(draw)) - mean_exact) / sqrt(variance_exact / n_rep))
}))
stopifnot(max(abs(checks$z)) < 6)
dir.create("simulation_audit_output", showWarnings = FALSE)
write.csv(checks, "simulation_audit_output/finite_time_simulator_validation.csv",
          row.names = FALSE)
writeLines(c(
  "Direct success/log-probability checks passed; no probability floor is used.",
  "Pure-birth b=40,d=0,t=1 retains success exp(-40), below machine epsilon.",
  "Pure-death long-time, zero-time, static and near-critical drift checks passed.",
  "Unrepresentable counts and underflowing success probabilities raise explicit errors.",
  sprintf("Finite-variance sampling maximum |z|: %.3f", max(abs(checks$z))),
  "These checks do not assert exact unbiasedness for finite-precision simulation."
), "simulation_audit_output/finite_time_validation.txt")
print(checks)
cat("All targeted finite-time transition checks passed.\n")
