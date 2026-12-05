options(stringsAsFactors = FALSE, scipen = 6)

lambda <- 1
mu <- 0.3
t_star <- lambda / (1 - mu)
master_seed <- 20260902L
audit_dir <- "simulation_audit_output"
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
publish <- "--publish" %in% commandArgs(trailingOnly = TRUE)
dir.create(audit_dir, showWarnings = FALSE, recursive = TRUE)

nature_colors <- c(
  vermillion = "#E64B35",
  cyan = "#4DBBD5",
  green = "#00A087",
  navy = "#3C5488",
  salmon = "#F39B7F",
  slate = "#8491B4",
  mint = "#91D1C2",
  red = "#DC0000",
  brown = "#7E6148",
  taupe = "#B09C85"
)
palette <- unname(nature_colors[c("navy", "vermillion", "green", "brown")])
nature_ink <- "#262626"
nature_midgray <- "#737373"
nature_lightgray <- "#BDBDBD"
nature_lty <- c(1, 5, 2, 3)
nature_pch <- c(21, 22, 24, 23)

nature_pdf <- function(filename, width, height) {
  if (Sys.info()[["sysname"]] == "Darwin") {
    quartz(type = "pdf", file = filename, width = width, height = height,
           family = "Helvetica", pointsize = 10.5, bg = "white")
  } else {
    cairo_pdf(filename, width = width, height = height, family = "sans",
              pointsize = 10.5, bg = "white")
  }
}

nature_par <- function(mar = c(3.5, 3.9, 0.6, 0.45), ...) {
  par(
    mar = mar, bty = "l", las = 1, mgp = c(2.35, 0.72, 0),
    tcl = -0.3, cex.axis = 0.95, cex.lab = 1.05,
    col.axis = nature_ink, col.lab = nature_ink, fg = nature_ink,
    lend = "round", ljoin = "round", lwd = 1.05,
    xaxs = "r", yaxs = "r", ...
  )
}

nature_panel_label <- function(label) {
  mtext(label, side = 3, line = 0.05, adj = 0, font = 2, cex = 1.15)
}

analytic_exponential_mean <- function(t, death) {
  stopifnot(all(t >= 0), all(death >= 0))
  denominator <- lambda - (1 - mu) * t
  ifelse(denominator > 0,
         exp(-death * t) * lambda / denominator,
         Inf)
}

log_one_minus_exp <- function(log_p) {
  stopifnot(all(log_p <= 0))
  result <- numeric(length(log_p))
  near_one <- log_p > -log(2)
  result[near_one] <- log(-expm1(log_p[near_one]))
  result[!near_one] <- log1p(-exp(log_p[!near_one]))
  result
}

log_one_plus_product <- function(x, y) {
  log_product <- log(x) + log(y)
  result <- numeric(length(log_product))
  large <- log_product > 0
  result[large] <- log_product[large] + log1p(exp(-log_product[large]))
  result[!large] <- log1p(exp(log_product[!large]))
  result
}

transition_parameters <- function(birth, death, t) {
  birth <- as.numeric(birth)
  if (length(death) == 1L) {
    death <- rep(as.numeric(death), length(birth))
  } else {
    death <- as.numeric(death)
  }
  stopifnot(length(birth) == length(death),
            length(t) == 1L, is.finite(t), t >= 0,
            all(is.finite(birth)), all(is.finite(death)),
            all(birth >= 0), all(death >= 0))

  difference <- birth - death
  critical <- difference == 0
  supercritical <- difference > 0
  subcritical <- difference < 0
  log_nonzero <- log_success <- numeric(length(birth))

  if (any(supercritical)) {
    idx <- which(supercritical)
    r <- difference[idx]
    rt <- r * t
    denominator <- r + death[idx] * (-expm1(-rt))
    log_nonzero[idx] <- pmin(0, log(r) - log(denominator))
    log_success[idx] <- log_nonzero[idx] - rt
  }
  if (any(subcritical)) {
    idx <- which(subcritical)
    r <- -difference[idx]
    rt <- r * t
    denominator <- r + birth[idx] * (-expm1(-rt))
    log_success[idx] <- pmin(0, log(r) - log(denominator))
    log_nonzero[idx] <- log_success[idx] - rt
  }
  if (any(critical)) {
    idx <- which(critical)
    log_nonzero[idx] <- log_success[idx] <-
      -log_one_plus_product(birth[idx], t)
  }
  list(
    p_zero = -expm1(log_nonzero),
    beta = -expm1(log_success),
    nonzero = exp(log_nonzero),
    success = exp(log_success),
    log_nonzero = log_nonzero,
    log_success = log_success,
    log_beta = log_one_minus_exp(log_success)
  )
}

check_finite_time_count_range <- function(count) {
  if (any(!is.finite(count) | count < 0 | count > 2^53 - 1 |
          count != floor(count))) {
    stop(paste("Finite-time count exceeds the supported exact-integer range",
               "0 to 2^53-1. Use log-count or arbitrary-precision methods;",
               "no count was clipped or resampled."))
  }
  invisible(TRUE)
}

sample_linear_birth_death <- function(birth, death, t) {
  pars <- transition_parameters(birth, death, t)
  alive <- log(runif(length(birth))) < pars$log_nonzero
  success <- pars$success[alive]
  if (any(!is.finite(success) | success <= 0)) {
    stop(paste("Geometric success probability underflows at these parameters.",
               "Use log-count or arbitrary-precision methods;",
               "no probability floor was applied."))
  }
  count <- numeric(length(birth))
  count[alive] <- 1 + rgeom(sum(alive), prob = success)
  check_finite_time_count_range(count)
  count
}

birth_death_variance <- function(birth, death, t) {
  birth <- as.numeric(birth)
  death <- rep(as.numeric(death), length.out = length(birth))
  difference <- birth - death
  critical <- difference == 0
  result <- numeric(length(difference))
  result[critical] <- 2 * birth[critical] * t
  idx <- which(!critical)
  result[idx] <- (birth[idx] + death[idx]) / difference[idx] *
    exp(difference[idx] * t) * expm1(difference[idx] * t)
  result
}

sample_truncated_exponential <- function(n, rate, upper) {
  u <- runif(n)
  -log1p(-u * (1 - exp(-rate * upper))) / rate
}

analytic_truncated_mean <- function(t, death, upper = 2) {
  k <- (1 - mu) * t - lambda
  integral <- ifelse(
    abs(k) < 1e-10,
    upper,
    expm1(k * upper) / k
  )
  exp(-death * t) * lambda * integral /
    (1 - exp(-lambda * upper))
}

E1_scalar <- function(x) {
  if (x == 0) {
    return(Inf)
  }
  stopifnot(x > 0)
  integrate(function(u) exp(-u) / u, lower = x, upper = Inf,
            rel.tol = 1e-11, subdivisions = 2000L)$value
}

E1 <- function(x) vapply(x, E1_scalar, numeric(1))

analytic_survival <- function(death) {
  result <- numeric(length(death))
  zero <- death == 0
  result[zero] <- 1
  if (any(!zero)) {
    x <- lambda * death[!zero] / (1 - mu)
    result[!zero] <- exp(-x) - x * E1(x)
  }
  result
}

conditional_survival <- function(rate, death) {
  if (death == 0) return(rep(1, length(rate)))
  c_threshold <- death / (1 - mu)
  ifelse(rate > c_threshold, 1 - c_threshold / rate, 0)
}

conditional_count_tail <- function(n, rate, death, t) {
  pars <- transition_parameters((1 - mu) * rate, death, t)
  if (n == 0) return(pars$nonzero)
  exp(pars$log_nonzero + n * pars$log_beta)
}

annealed_count_tail <- function(n, t, death) {
  integrate(
    function(a) conditional_count_tail(n, a, death, t) *
      lambda * exp(-lambda * a),
    lower = 0, upper = Inf, rel.tol = 1e-8, subdivisions = 2000L
  )$value
}

tail_asymptotic_constant <- function(t, death) {
  nu <- lambda / ((1 - mu) * t)
  gamma(nu + 1) * exp(-lambda * death / (1 - mu))
}

log_expm1_positive <- function(x) {
  ifelse(x > 50, x + log1p(-exp(-x)), log(expm1(x)))
}

conditional_escape_probability <- function(rate, death, threshold) {
  birth <- (1 - mu) * rate
  result <- numeric(length(rate))
  if (death == 0) {
    result[birth > 0] <- 1
    return(result)
  }

  valid <- birth > 0
  rho <- rep(Inf, length(rate))
  rho[valid] <- death / birth[valid]
  log_rho <- log(rho[valid])
  critical <- log_rho == 0
  below_one <- log_rho < 0
  above_one <- log_rho > 0
  valid_idx <- which(valid)

  if (any(critical)) {
    result[valid_idx[critical]] <- 1 / threshold
  }
  if (any(below_one)) {
    lr <- log_rho[below_one]
    result[valid_idx[below_one]] <-
      (-expm1(lr)) / (-expm1(threshold * lr))
  }
  if (any(above_one)) {
    lr <- log_rho[above_one]
    log_probability <- log_expm1_positive(lr) -
      log_expm1_positive(threshold * lr)
    result[valid_idx[above_one]] <- exp(log_probability)
  }
  result
}

walk_exit_probability <- function(log_ratio, x, m) {
  stopifnot(length(log_ratio) == length(x), length(x) == length(m),
            all(x >= 0), all(m >= x), all(m > 0))
  result <- numeric(length(x))
  critical <- log_ratio == 0
  up_drift <- log_ratio < 0
  down_drift <- log_ratio > 0
  result[critical] <- x[critical] / m[critical]
  result[up_drift] <- expm1(x[up_drift] * log_ratio[up_drift]) /
    expm1(m[up_drift] * log_ratio[up_drift])
  result[down_drift] <-
    exp((x[down_drift] - m[down_drift]) * log_ratio[down_drift]) *
    (-expm1(-x[down_drift] * log_ratio[down_drift])) /
    (-expm1(-m[down_drift] * log_ratio[down_drift]))
  stopifnot(all(is.finite(result)), all(result >= 0), all(result <= 1))
  result
}

simulate_embedded_escape <- function(rate, death, threshold, block_start = 64) {
  birth <- (1 - mu) * rate
  n_rep <- length(birth)
  threshold <- rep(threshold, length.out = n_rep)
  stopifnot(length(death) == 1L, death >= 0, all(birth >= 0),
            all(threshold >= 2), all(is.finite(threshold) | birth <= death))
  if (death == 0) return(list(hit = birth > 0, decisions = rep(0, n_rep)))
  state <- rep(1, n_rep)
  state[birth == 0] <- 0
  p_birth <- birth / (birth + death)
  log_ratio <- rep(Inf, n_rep)
  positive <- birth > 0
  log_ratio[positive] <- log(death / birth[positive])
  decisions <- rep(0, n_rep)
  active <- which(state > 0)
  while (length(active) > 0L) {
    small <- active[state[active] < block_start]
    large <- active[state[active] >= block_start]
    if (length(small)) {
      up <- runif(length(small)) < p_birth[small]
      state[small] <- state[small] + ifelse(up, 1, -1)
    }
    if (length(large)) {
      lower <- floor(state[large] / 2)
      upper <- pmin(2 * state[large], threshold[large])
      probability <- walk_exit_probability(
        log_ratio[large], state[large] - lower, upper - lower
      )
      up <- runif(length(large)) < probability
      state[large] <- ifelse(up, upper, lower)
    }
    decisions[active] <- decisions[active] + 1
    active <- active[state[active] > 0 & state[active] < threshold[active]]
  }
  stopifnot(all(state == 0 | state == threshold))
  list(hit = state > 0, decisions = decisions)
}

adaptive_survival <- function(rate, death, n_rep) {
  birth <- (1 - mu) * rate
  epsilon <- 1 / (10 * n_rep)
  threshold <- rep(Inf, length(rate))
  residual_extinction <- numeric(length(rate))
  if (death == 0) {
    return(list(survived = rep(TRUE, length(rate)), threshold = threshold,
                residual_extinction = residual_extinction,
                decisions = rep(0, length(rate)), epsilon = epsilon))
  }
  supercritical <- birth > death
  log_q <- log1p((death - birth[supercritical]) / birth[supercritical])
  threshold[supercritical] <- pmax(2, ceiling(log(epsilon) / log_q))
  stopifnot(all(threshold[supercritical] < 2^52))
  too_small <- threshold[supercritical] * log_q > log(epsilon)
  threshold[which(supercritical)[too_small]] <-
    threshold[which(supercritical)[too_small]] + 1
  residual_extinction[supercritical] <-
    exp(threshold[supercritical] * log_q)
  stopifnot(all(residual_extinction <= epsilon * (1 + 1e-12)))
  path <- simulate_embedded_escape(rate, death, threshold)
  list(survived = path$hit, threshold = threshold,
       residual_extinction = residual_extinction,
       decisions = path$decisions, epsilon = epsilon)
}

analytic_random_death_mean <- function(t, delta) {
  analytic_exponential_mean(t, 0) * delta / (delta + t)
}

check_grid <- expand.grid(
  birth = c(0, 0.2, 0.8, 2),
  death = c(0, 0.2, 0.8, 2),
  time = c(0.1, 0.8, 2)
)

transition_check <- do.call(rbind, lapply(seq_len(nrow(check_grid)), function(i) {
  row <- check_grid[i, ]
  pars <- transition_parameters(row$birth, row$death, row$time)
  implied_mean <- pars$nonzero / pars$success
  geometric_mean <- 1 / pars$success
  geometric_variance <- pars$beta / pars$success^2
  implied_second_moment <- pars$nonzero *
    (geometric_variance + geometric_mean^2)
  implied_variance <- implied_second_moment - implied_mean^2
  exact_mean <- exp((row$birth - row$death) * row$time)
  exact_variance <- birth_death_variance(row$birth, row$death, row$time)
  data.frame(
    birth = row$birth,
    death = row$death,
    time = row$time,
    mean_relative_error = abs(implied_mean - exact_mean) /
      pmax(1, abs(exact_mean)),
    variance_relative_error = abs(implied_variance - exact_variance) /
      pmax(1, abs(exact_variance))
  )
}))

mean_integral_grid <- expand.grid(
  fraction = c(0.1, 0.5, 0.9),
  death = c(0, 0.5, 2)
)
mean_integral_check <- do.call(rbind, lapply(
  seq_len(nrow(mean_integral_grid)),
  function(i) {
    row <- mean_integral_grid[i, ]
    t <- row$fraction * t_star
    numerical <- integrate(
      function(a) lambda * exp(
        -row$death * t + ((1 - mu) * t - lambda) * a
      ),
      lower = 0, upper = Inf, rel.tol = 1e-10
    )$value
    analytic <- analytic_exponential_mean(t, row$death)
    data.frame(
      fraction = row$fraction,
      death = row$death,
      relative_error = abs(numerical - analytic) / analytic
    )
  }
))

survival_death_grid <- seq(0, 2, by = 0.25)
survival_integral_check <- do.call(rbind, lapply(
  survival_death_grid,
  function(death) {
    numerical <- if (death == 0) {
      1
    } else {
      c_threshold <- death / (1 - mu)
      integrate(
        function(a) (1 - c_threshold / a) * lambda * exp(-lambda * a),
        lower = c_threshold, upper = Inf, rel.tol = 1e-10
      )$value
    }
    analytic <- analytic_survival(death)
    data.frame(
      death = death,
      numerical = numerical,
      analytic = analytic,
      absolute_error = abs(numerical - analytic)
    )
  }
))

bounded_check_grid <- expand.grid(
  time = c(0.1, 1 / (1 - mu), 2, 3.5),
  death = c(0.5, 1.4, 2)
)
bounded_integral_check <- do.call(rbind, lapply(
  seq_len(nrow(bounded_check_grid)),
  function(i) {
    row <- bounded_check_grid[i, ]
    numerical <- integrate(
      function(a) exp(((1 - mu) * a - row$death) * row$time) *
        lambda * exp(-lambda * a) / (1 - exp(-2 * lambda)),
      lower = 0, upper = 2, rel.tol = 1e-11
    )$value
    analytic <- analytic_truncated_mean(row$time, row$death, 2)
    data.frame(
      time = row$time,
      death = row$death,
      relative_error = abs(numerical - analytic) / analytic
    )
  }
))

random_check_grid <- expand.grid(
  fraction = c(0.1, 0.5, 0.9),
  delta = c(0.5, 1, 2)
)
random_integral_check <- do.call(rbind, lapply(
  seq_len(nrow(random_check_grid)),
  function(i) {
    row <- random_check_grid[i, ]
    t <- row$fraction * t_star
    birth_factor <- integrate(
      function(a) lambda * exp(((1 - mu) * t - lambda) * a),
      lower = 0, upper = Inf, rel.tol = 1e-10
    )$value
    death_factor <- integrate(
      function(d) exp(-d * t) * row$delta * exp(-row$delta * d),
      lower = 0, upper = Inf, rel.tol = 1e-10
    )$value
    numerical <- birth_factor * death_factor
    analytic <- analytic_random_death_mean(t, row$delta)
    data.frame(
      fraction = row$fraction,
      delta = row$delta,
      relative_error = abs(numerical - analytic) / analytic
    )
  }
))

tail_check_grid <- expand.grid(
  fraction = c(0.8, 0.9),
  death = c(0, 0.5, 1),
  n = 10000
)
tail_asymptotic_check <- do.call(rbind, lapply(
  seq_len(nrow(tail_check_grid)),
  function(i) {
    row <- tail_check_grid[i, ]
    t <- row$fraction * t_star
    nu <- lambda / ((1 - mu) * t)
    scaled_tail <- annealed_count_tail(row$n, t, row$death) * row$n^nu
    limit <- tail_asymptotic_constant(t, row$death)
    data.frame(
      fraction = row$fraction,
      death = row$death,
      n = row$n,
      nu = nu,
      scaled_tail = scaled_tail,
      asymptotic_limit = limit,
      relative_discrepancy = abs(scaled_tail - limit) / limit
    )
  }
))

stopifnot(
  max(transition_check$mean_relative_error) < 1e-10,
  max(transition_check$variance_relative_error) < 1e-9,
  max(mean_integral_check$relative_error) < 1e-8,
  max(survival_integral_check$absolute_error) < 1e-9,
  max(bounded_integral_check$relative_error) < 1e-9,
  max(random_integral_check$relative_error) < 1e-8,
  max(tail_asymptotic_check$relative_discrepancy) < 0.08
)

write.csv(transition_check,
          file.path(audit_dir, "transition_sampler_checks.csv"),
          row.names = FALSE)
write.csv(mean_integral_check,
          file.path(audit_dir, "analytic_mean_checks.csv"),
          row.names = FALSE)
write.csv(survival_integral_check,
          file.path(audit_dir, "survival_formula_checks.csv"),
          row.names = FALSE)
write.csv(bounded_integral_check,
          file.path(audit_dir, "bounded_formula_checks.csv"),
          row.names = FALSE)
write.csv(random_integral_check,
          file.path(audit_dir, "random_death_formula_checks.csv"),
          row.names = FALSE)
write.csv(tail_asymptotic_check,
          file.path(audit_dir, "tail_asymptotic_checks.csv"),
          row.names = FALSE)

death_rates <- c(0, 0.5, 1, 2)
n_annealed <- 20000L
time_fractions <- c(0.035, 0.175, 0.35, 0.50, 0.525, 0.70, 0.82,
                    0.90, 0.94, 0.95, 0.97, 0.98, 0.985, 0.992)
table_fractions <- c(0.50, 0.90, 0.95, 0.98, 0.992)

annealed_results <- do.call(rbind, lapply(seq_along(death_rates), function(di) {
  death <- death_rates[di]
  do.call(rbind, lapply(seq_along(time_fractions), function(ti) {
    fraction <- time_fractions[ti]
    t <- fraction * t_star
    set.seed(master_seed + 1000L * di + ti)
    rate <- rexp(n_annealed, rate = lambda)
    count <- sample_linear_birth_death((1 - mu) * rate, death, t)
    empirical <- sum(count) / length(count)
    analytic <- analytic_exponential_mean(t, death)
    data.frame(
      death = death,
      fraction = fraction,
      time = t,
      n_rep = n_annealed,
      empirical = empirical,
      analytic = analytic,
      ratio = empirical / analytic
    )
  }))
}))

write.csv(annealed_results,
          file.path(audit_dir, "fig1_annealed_results.csv"),
          row.names = FALSE)
write.csv(annealed_results[
  annealed_results$fraction %in% table_fractions, ],
  file.path(audit_dir, "table1_annealed.csv"),
  row.names = FALSE)

dense_t <- seq(0, 0.995 * t_star, length.out = 500)
analytic_dense <- unlist(lapply(
  death_rates, function(death) analytic_exponential_mean(dense_t, death)
))
all_y <- c(annealed_results$empirical, analytic_dense)

nature_pdf(file.path(audit_dir, "fig1_annealed_mean.pdf"),
           width = 6.8, height = 6.2)
nature_par(mar = c(3.4, 4.0, 0.8, 0.35), mfrow = c(2, 1))
plot(NA, xlim = c(0, 1.02 * t_star), ylim = c(0, max(all_y)),
     xlab = expression("Time, " * italic(t)),
     ylab = expression("Annealed mean, " * E[X[1](t)]))
nature_panel_label("a")
  abline(v = t_star, lty = 2, col = nature_midgray, lwd = 1.25)
for (i in seq_along(death_rates)) {
  death <- death_rates[i]
  lines(dense_t, analytic_exponential_mean(dense_t, death),
        col = palette[i], lwd = 2.25, lty = nature_lty[i])
  block <- annealed_results[annealed_results$death == death, ]
  points(block$time, block$empirical, pch = nature_pch[i], bg = "white",
         col = palette[i], lwd = 1.25, cex = 0.95)
}

plot(NA, xlim = c(0, 1.02 * t_star),
     ylim = range(all_y[is.finite(all_y) & all_y > 0]), log = "y",
     xlab = expression("Time, " * italic(t)),
     ylab = expression("Annealed mean, " * E[X[1](t)]))
nature_panel_label("b")
abline(v = t_star, lty = 2, col = nature_midgray, lwd = 1.25)
for (i in seq_along(death_rates)) {
  death <- death_rates[i]
  lines(dense_t, analytic_exponential_mean(dense_t, death),
        col = palette[i], lwd = 2.25, lty = nature_lty[i])
  block <- annealed_results[annealed_results$death == death, ]
  points(block$time, block$empirical, pch = nature_pch[i], bg = "white",
         col = palette[i], lwd = 1.25, cex = 0.95)
}
legend("topleft", legend = paste0("d = ", death_rates),
       col = palette, lwd = 2.25, lty = nature_lty,
       pch = nature_pch, pt.bg = "white", pt.cex = 0.95,
       bty = "n", cex = 0.90, seg.len = 2.5)
dev.off()

survival_death_rates <- seq(0, 2, by = 0.25)
n_survival <- 20000L
survival_results <- do.call(rbind, lapply(
  seq_along(survival_death_rates), function(i) {
    death <- survival_death_rates[i]
    set.seed(master_seed + 100000L + i)
    rate <- rexp(n_survival, rate = lambda)
    set.seed(master_seed + 110000L + i)
    path <- adaptive_survival(rate, death, n_survival)
    empirical <- sum(path$survived) / length(path$survived)
    analytic <- analytic_survival(death)
    standard_error <- sqrt(empirical * (1 - empirical) / n_survival)
    finite_threshold <- path$threshold[is.finite(path$threshold)]
    data.frame(
      death = death, n_rep = n_survival, empirical = empirical,
      analytic = analytic, naive = exp(-lambda * death / (1 - mu)),
      standard_error = standard_error, margin_95 = 1.96 * standard_error,
      z_survival = if (standard_error > 0) {
        (empirical - analytic) / standard_error
      } else NA_real_,
      epsilon = path$epsilon,
      survival_bias_upper_bound = if (death == 0) 0 else path$epsilon,
      batch_expected_false_survival_bound = if (death == 0) 0 else {
        n_survival * path$epsilon
      },
      max_residual_extinction = max(path$residual_extinction),
      n_supercritical = sum((1 - mu) * rate > death),
      n_classified_surviving = sum(path$survived),
      n_extinct = sum(!path$survived),
      threshold_min = if (length(finite_threshold)) min(finite_threshold) else NA,
      threshold_median = if (length(finite_threshold)) median(finite_threshold) else NA,
      threshold_max = if (length(finite_threshold)) max(finite_threshold) else NA,
      max_sampled_walk_decisions = max(path$decisions)
    )
  }
))
stopifnot(
  sum(is.finite(survival_results$z_survival)) == 8L,
  all(is.na(survival_results$z_survival[survival_results$death == 0])),
  all(survival_results$empirical[survival_results$death == 0] == 1),
  all(survival_results$max_residual_extinction <= 1 / (10 * n_survival)),
  all(survival_results$n_extinct + survival_results$n_classified_surviving == n_survival)
)
write.csv(survival_results, file.path(audit_dir, "table2_survival.csv"), row.names = FALSE)

dense_death <- seq(0, 2, length.out = 201)
dense_survival <- analytic_survival(dense_death)
dense_naive <- exp(-lambda * dense_death / (1 - mu))

nature_pdf(file.path(audit_dir, "fig2_survival.pdf"),
           width = 5.2, height = 4.0)
nature_par()
plot(dense_death, dense_survival, type = "l", lwd = 2.4,
     col = palette[1], ylim = c(0, 1),
     xlab = expression("Death rate, " * italic(d)),
     ylab = "Eventual survival probability")
lines(dense_death, dense_naive, lwd = 2.1,
      col = palette[2], lty = 5)
points(survival_results$death, survival_results$empirical,
       pch = 21, bg = "white", col = nature_ink, lwd = 1.25, cex = 1.05)
nonzero_margin <- survival_results$margin_95 > 0
arrows(
  survival_results$death[nonzero_margin],
  pmax(0, survival_results$empirical[nonzero_margin] -
         survival_results$margin_95[nonzero_margin]),
  survival_results$death[nonzero_margin],
  pmin(1, survival_results$empirical[nonzero_margin] +
         survival_results$margin_95[nonzero_margin]),
  angle = 90, code = 3, length = 0.028,
  col = nature_midgray, lwd = 1.2
)
legend("topright",
       legend = c("analytic survival", "supercritical rate probability",
                  "adaptive trajectory simulation"),
       col = c(palette[1], palette[2], nature_ink),
       lty = c(1, 5, NA), pch = c(NA, NA, 21),
       pt.bg = c(NA, NA, "white"), lwd = c(2.4, 2.1, NA),
       pt.cex = c(NA, NA, 1.05), bty = "n", cex = 0.90,
       seg.len = 2.5)
dev.off()

bounded_upper <- 2
bounded_death_rates <- c(0.5, 1.4, 2)
bounded_times <- seq(0.1, 2.5 * t_star, length.out = 20)
bounded_table_indices <- c(1, 5, 10, 14, 19)
n_bounded <- 3000L

bounded_results <- do.call(rbind, lapply(
  seq_along(bounded_death_rates),
  function(di) {
    death <- bounded_death_rates[di]
    do.call(rbind, lapply(seq_along(bounded_times), function(ti) {
      t <- bounded_times[ti]
      set.seed(master_seed + 200000L + 1000L * di + ti)
      rate <- sample_truncated_exponential(
        n_bounded, lambda, bounded_upper
      )
      count <- sample_linear_birth_death((1 - mu) * rate, death, t)
      empirical <- sum(count) / length(count)
      analytic <- analytic_truncated_mean(t, death, bounded_upper)
      standard_error <- sd(count) / sqrt(n_bounded)
      data.frame(
        death = death,
        regime = if (death < 1.4) {
          "d < d*"
        } else if (death > 1.4) {
          "d > d*"
        } else {
          "d = d*"
        },
        time_index = ti,
        time = t,
        n_rep = n_bounded,
        empirical = empirical,
        analytic = analytic,
        standard_error = standard_error,
        z = if (standard_error > 0) {
          (empirical - analytic) / standard_error
        } else {
          NA_real_
        }
      )
    }))
  }
))

write.csv(bounded_results,
          file.path(audit_dir, "fig3_bounded_results.csv"),
          row.names = FALSE)
write.csv(bounded_results[
  bounded_results$time_index %in% bounded_table_indices, ],
  file.path(audit_dir, "table3_bounded.csv"),
  row.names = FALSE)

dense_bounded_time <- seq(0, 2.5 * t_star, length.out = 400)
bounded_y <- c(
  bounded_results$empirical,
  unlist(lapply(bounded_death_rates, function(death) {
    analytic_truncated_mean(dense_bounded_time, death, bounded_upper)
  }))
)

nature_pdf(file.path(audit_dir, "fig3_bounded.pdf"),
           width = 5.2, height = 4.25)
layout(matrix(c(1, 2), nrow = 2), heights = c(0.14, 0.86))
par(mar = c(0, 3.9, 0, 0.45), xpd = NA)
plot.new()
bounded_death_labels <- as.expression(lapply(
  bounded_death_rates, function(death) bquote(d == .(death))
))
legend("center", legend = bounded_death_labels,
       col = palette[seq_along(bounded_death_rates)],
       lwd = 2.3, lty = nature_lty[seq_along(bounded_death_rates)],
       pch = nature_pch[seq_along(bounded_death_rates)],
       pt.bg = "white", pt.cex = 1.0,
       bty = "n", cex = 0.90, seg.len = 2.2,
       horiz = TRUE, x.intersp = 0.8)
nature_par(mar = c(3.5, 3.9, 0.2, 0.45), xpd = FALSE)
plot(NA, xlim = range(dense_bounded_time),
     ylim = range(bounded_y[bounded_y > 0]), log = "y",
     xlab = expression("Time, " * italic(t)),
     ylab = expression("Annealed mean, " * E[X[1](t)]))
abline(v = t_star, lty = 2, col = nature_midgray, lwd = 1.25)
for (i in seq_along(bounded_death_rates)) {
  death <- bounded_death_rates[i]
  lines(
    dense_bounded_time,
    analytic_truncated_mean(dense_bounded_time, death, bounded_upper),
    col = palette[i], lwd = 2.3, lty = nature_lty[i]
  )
  block <- bounded_results[bounded_results$death == death, ]
  points(block$time, block$empirical, pch = nature_pch[i], bg = "white",
         col = palette[i], lwd = 1.25, cex = 1.0)
}
dev.off()

random_deltas <- c(0.5, 1, 2)
random_times <- seq(0.05, 0.95 * t_star, length.out = 14)
n_random <- 4000L

random_results <- do.call(rbind, lapply(
  seq_along(random_deltas),
  function(di) {
    delta <- random_deltas[di]
    do.call(rbind, lapply(seq_along(random_times), function(ti) {
      t <- random_times[ti]
      set.seed(master_seed + 300000L + 1000L * di + ti)
      rate <- rexp(n_random, rate = lambda)
      death <- rexp(n_random, rate = delta)
      count <- sample_linear_birth_death((1 - mu) * rate, death, t)
      empirical <- sum(count) / length(count)
      analytic <- analytic_random_death_mean(t, delta)
      data.frame(
        delta = delta,
        time = t,
        fraction = t / t_star,
        n_rep = n_random,
        empirical = empirical,
        analytic = analytic,
        ratio = empirical / analytic
      )
    }))
  }
))

write.csv(random_results,
          file.path(audit_dir, "fig5_random_death_results.csv"),
          row.names = FALSE)

dense_random_time <- seq(0, 0.995 * t_star, length.out = 400)
random_y <- c(
  random_results$empirical,
  unlist(lapply(random_deltas, function(delta) {
    analytic_random_death_mean(dense_random_time, delta)
  }))
)

nature_pdf(file.path(audit_dir, "fig5_random_death.pdf"),
           width = 5.2, height = 4.0)
nature_par()
plot(NA, xlim = c(0, 1.02 * t_star),
     ylim = range(random_y[random_y > 0]), log = "y",
     xlab = expression("Time, " * italic(t)),
     ylab = expression("Annealed mean, " * E[X[1](t)]))
abline(v = t_star, lty = 2, col = nature_midgray, lwd = 1.25)
for (i in seq_along(random_deltas)) {
  delta <- random_deltas[i]
  lines(dense_random_time,
        analytic_random_death_mean(dense_random_time, delta),
        col = palette[i], lwd = 2.3, lty = nature_lty[i])
  block <- random_results[random_results$delta == delta, ]
  points(block$time, block$empirical, pch = nature_pch[i], bg = "white",
         col = palette[i], lwd = 1.25, cex = 1.0)
}
random_delta_labels <- as.expression(lapply(
  random_deltas, function(delta) bquote(delta == .(delta))
))
legend("topleft", legend = random_delta_labels,
       col = palette[seq_along(random_deltas)], lwd = 2.3,
       lty = nature_lty[seq_along(random_deltas)],
       pch = nature_pch[seq_along(random_deltas)],
       pt.bg = "white", pt.cex = 1.0,
       bty = "n", cex = 0.90, seg.len = 2.5)
dev.off()

bias_time <- 0.9 * t_star
bias_index <- lambda / ((1 - mu) * bias_time)
bias_sample_sizes <- c(200L, 500L, 1000L, 2000L, 5000L, 10000L,
                       20000L, 50000L)
bias_trials <- 200L
bias_analytic <- analytic_exponential_mean(bias_time, 0)

bias_results <- do.call(rbind, lapply(
  seq_along(bias_sample_sizes),
  function(i) {
    n <- bias_sample_sizes[i]
    do.call(rbind, lapply(seq_len(bias_trials), function(trial) {
      set.seed(master_seed + 400000L + 1000L * i + trial)
      rate <- rexp(n, rate = lambda)
      count <- sample_linear_birth_death(
        (1 - mu) * rate, 0, bias_time
      )
      empirical <- sum(count) / length(count)
      data.frame(
        n_rep = n,
        trial = trial,
        empirical = empirical,
        analytic = bias_analytic,
        ratio = empirical / bias_analytic
      )
    }))
  }
))

bias_summary <- do.call(rbind, lapply(
  split(bias_results, bias_results$n_rep),
  function(block) {
    data.frame(
      n_rep = block$n_rep[1],
      trials = nrow(block),
      mean_ratio = mean(block$ratio),
      median_ratio = median(block$ratio),
      q025 = unname(quantile(block$ratio, 0.025)),
      q10 = unname(quantile(block$ratio, 0.10)),
      q90 = unname(quantile(block$ratio, 0.90)),
      q975 = unname(quantile(block$ratio, 0.975)),
      fraction_below_one = mean(block$ratio < 1),
      maximum_ratio = max(block$ratio)
    )
  }
))
bias_summary <- bias_summary[order(bias_summary$n_rep), ]

write.csv(bias_results,
          file.path(audit_dir, "fig4_finite_sample_trials.csv"),
          row.names = FALSE)
write.csv(bias_summary,
          file.path(audit_dir, "fig4_finite_sample_summary.csv"),
          row.names = FALSE)

nature_pdf(file.path(audit_dir, "fig4_finite_sample_instability.pdf"),
           width = 5.2, height = 4.0)
nature_par(mar = c(3.7, 4.1, 0.6, 0.45))
plot(bias_summary$n_rep, bias_summary$median_ratio,
     log = "x", type = "n",
     ylim = range(c(0.35, 1, bias_summary$q025, bias_summary$q975)),
     xlab = expression("Sample size, " * n[rep]),
     ylab = "Empirical mean / analytic mean")
abline(h = 1, lty = 2, col = nature_midgray, lwd = 1.25)
segments(bias_summary$n_rep, bias_summary$q025,
         bias_summary$n_rep, bias_summary$q975,
         col = nature_midgray, lwd = 1.45)
segments(0.94 * bias_summary$n_rep, bias_summary$q025,
         1.06 * bias_summary$n_rep, bias_summary$q025,
         col = nature_midgray, lwd = 1.45)
segments(0.94 * bias_summary$n_rep, bias_summary$q975,
         1.06 * bias_summary$n_rep, bias_summary$q975,
         col = nature_midgray, lwd = 1.45)
lines(bias_summary$n_rep, bias_summary$median_ratio,
      col = palette[1], lwd = 2.4)
points(bias_summary$n_rep, bias_summary$median_ratio,
       pch = 21, bg = "white", col = palette[1], lwd = 1.25, cex = 1.05)
legend("topright",
       legend = c("median over 200 trials", "2.5%-97.5% interval",
                  "ratio = 1"),
       col = c(palette[1], nature_midgray, nature_midgray),
       lty = c(1, 1, 2), pch = c(21, NA, NA),
       pt.bg = c("white", NA, NA), lwd = c(2.4, 1.45, 1.25),
       pt.cex = 1.05, bty = "n", cex = 0.90, seg.len = 2.5)
dev.off()

figure_files <- list.files(audit_dir, pattern = "^fig.*[.]pdf$", full.names = TRUE)
stopifnot(length(figure_files) == 5L)

write_table_variants <- function(lines, filename) {
  clean_path <- file.path(audit_dir, filename)
  writeLines(lines, clean_path)

  tracked_lines <- lines
  centering_line <- which(tracked_lines == "\\centering")[1]
  tracked_lines <- append(
    tracked_lines, "\\color{revisionblue}", after = centering_line
  )
  caption_line <- grep("^\\\\caption\\{", tracked_lines)[1]
  tracked_lines[caption_line] <- sub(
    "^\\\\caption\\{", "\\\\revcaption{", tracked_lines[caption_line]
  )
  tracked_name <- sub("\\.tex$", "_tracked.tex", filename)
  writeLines(tracked_lines, file.path(audit_dir, tracked_name))
}

survival_table_lines <- c(
  "% Generated by simulation_audit.R",
  "\\begin{table}[ht]",
  "\\centering",
  paste0(
    "\\caption{Population-trajectory estimates of type-1 survival ",
    "($\\lambda=1$, $\\mu=0.3$, $n_{\\mathrm{rep}}=20{,}000$). ",
    "Parentheses give $\\pm1.96\\,\\mathrm{s.e.}$, with ",
    "$\\mathrm{s.e.}=\\{\\widehat p(1-\\widehat p)/n_{\\mathrm{rep}}\\}^{1/2}$. ",
    "The additional upward cutoff bias is at most $5\\times10^{-6}$. ",
    "Here $z=(\\widehat p-p_{\\mathrm{analytic}})/\\mathrm{s.e.}$; ",
    "NA denotes an undefined $z$ at $d=0$, where survival is certain.}"
  ),
  "\\label{tab:survival}",
  "\\begin{tabular}{rcccc}",
  "\\toprule",
  "$d$ & Empirical & Analytic & $\\Pr(A>c)$ & $z$ \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(survival_results))) {
  row <- survival_results[i, ]
  survival_table_lines <- c(
    survival_table_lines,
    sprintf(
      "%.2f & $%.4f\\;(\\pm %.4f)$ & $%.4f$ & $%.4f$ & $%s$ \\\\",
      row$death, row$empirical, row$margin_95, row$analytic,
      row$naive, if (is.finite(row$z_survival)) {
        sprintf("%+.2f", row$z_survival)
      } else {
        "\\mathrm{NA}"
      }
    )
  )
}
survival_table_lines <- c(
  survival_table_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", ""
)
write_table_variants(survival_table_lines, "table2_survival.tex")

annealed_table_data <- annealed_results[
  annealed_results$fraction %in% table_fractions, ]
annealed_table_lines <- c(
  "% Generated by simulation_audit.R",
  "\\begin{table}[ht]",
  "\\centering",
  paste0(
    "\\caption{Annealed mean $\\mathbb{E}[X_1(t)]$ at times concentrated ",
    "near $t_*$ for four fixed death rates $d$ ($\\lambda=1$, $\\mu=0.3$, ",
    "$n_{\\mathrm{rep}}=20{,}000$). The column $t/t_*$ shows proximity ",
    "to the common moment boundary. Ratio is the empirical mean ",
    "divided by the analytic mean.}"
  ),
  "\\label{tab:annealed}",
  "\\begin{tabular}{S[table-format=1.2] S[table-format=1.3] S[table-format=1.3] S[table-format=2.3] S[table-format=3.3] S[table-format=1.3]}",
  "\\toprule",
  "{$d$} & {$t/t_*$} & {$t$} & {Empirical} & {Analytic} & {Ratio} \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(annealed_table_data))) {
  row <- annealed_table_data[i, ]
  if (i > 1 && row$death != annealed_table_data$death[i - 1]) {
    annealed_table_lines <- c(annealed_table_lines, "\\midrule")
  }
  annealed_table_lines <- c(
    annealed_table_lines,
    sprintf(
      "%.2f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\",
      row$death, row$fraction, row$time, row$empirical,
      row$analytic, row$ratio
    )
  )
}
annealed_table_lines <- c(
  annealed_table_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", ""
)
write_table_variants(annealed_table_lines, "table1_annealed.tex")

table3_data <- bounded_results[
  bounded_results$time_index %in% bounded_table_indices, ]
table3_lines <- c(
  "% Generated by simulation_audit.R",
  "\\begin{table}[ht]",
  "\\centering",
  paste0(
    "\\caption{Annealed mean $\\mathbb{E}[X_1(t)]$ under a ",
    "truncated-exponential birth rate on $[0,a_{\\max}]$, with ",
    "$a_{\\max}=2$, $\\lambda=1$, $\\mu=0.3$, and ",
    "$n_{\\mathrm{rep}}=3000$. The critical death rate is ",
    "$d^*=(1-\\mu)a_*=1.40$.}"
  ),
  "\\label{tab:bounded}",
  "\\begin{tabular}{S[table-format=1.3] S[table-format=1.2] l S[table-format=1.3] S[table-format=1.3]}",
  "\\toprule",
  "{$t$} & {$d$} & Regime & {Empirical} & {Analytic} \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(table3_data))) {
  row <- table3_data[i, ]
  if (i > 1 && row$death != table3_data$death[i - 1]) {
    table3_lines <- c(table3_lines, "\\midrule")
  }
  regime_tex <- if (row$death < 1.4) {
    "$d<d^*$"
  } else if (row$death > 1.4) {
    "$d>d^*$"
  } else {
    "$d=d^*$"
  }
  table3_lines <- c(
    table3_lines,
    sprintf(
      "%.3f & %.2f & %s & %.3f & %.3f \\\\",
      row$time, row$death, regime_tex, row$empirical, row$analytic
    )
  )
}
table3_lines <- c(
  table3_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}", ""
)
write_table_variants(table3_lines, "table3_bounded.tex")

audit_lines <- c(
  "COMPLETE R SIMULATION AUDIT",
  sprintf("Timestamp: %s", format(Sys.time(), tz = "America/Chicago")),
  sprintf("R version: %s", R.version.string),
  sprintf("Master seed: %d", master_seed),
  "",
  "DETERMINISTIC CHECKS",
  sprintf("Transition-law mean max relative error: %.3e",
          max(transition_check$mean_relative_error)),
  sprintf("Transition-law variance max relative error: %.3e",
          max(transition_check$variance_relative_error)),
  sprintf("Exponential-mixture mean max relative error: %.3e",
          max(mean_integral_check$relative_error)),
  sprintf("Survival formula max absolute error: %.3e",
          max(survival_integral_check$absolute_error)),
  sprintf("Bounded-support mean max relative error: %.3e",
          max(bounded_integral_check$relative_error)),
  sprintf("Random-death mean max relative error: %.3e",
          max(random_integral_check$relative_error)),
  sprintf("Tail asymptotic max relative discrepancy at n=10000: %.3e",
          max(tail_asymptotic_check$relative_discrepancy)),
  "",
  "STOCHASTIC CHECKS",
  "Zero-standard-error cases have undefined z and are recorded as NA.",
  sprintf("Non-degenerate survival comparisons: %d",
          sum(is.finite(survival_results$z_survival))),
  sprintf("Adaptive population-trajectory survival max |z|: %.3f",
          max(abs(survival_results$z_survival), na.rm = TRUE)),
  sprintf("Per-trajectory residual-extinction bound: %.3e", 1 / (10 * n_survival)),
  sprintf("Observed maximum residual-extinction probability: %.12e",
          max(survival_results$max_residual_extinction)),
  sprintf("Expected false-survival labels per death-rate batch: at most %.3f",
          max(survival_results$batch_expected_false_survival_bound)),
  sprintf("Maximum sampled adaptive threshold: %.0f",
          max(survival_results$threshold_max, na.rm = TRUE)),
  sprintf("Bounded-support simulation max |z|: %.3f",
          max(abs(bounded_results$z), na.rm = TRUE)),
  sprintf("Figure 1 median empirical/analytic ratio: %.3f",
          median(annealed_results$ratio)),
  sprintf("Random-death median empirical/analytic ratio: %.3f",
          median(random_results$ratio)),
  "",
  "HEAVY-TAIL FINITE-SAMPLE CHECK",
  sprintf("Tail index at t=0.9 t*: %.6f", bias_index),
  "The ideal sample mean is unbiased under the mathematical law.",
  "Finite-precision simulation is not claimed to preserve the entire unbounded tail.",
  "Its finite-sample distribution is highly right-skewed and has infinite",
  "variance at this time; typical (median) experiments underestimate the",
  "analytic mean; rare extreme outcomes restore unbiasedness in the ideal law.",
  sprintf("Median ratio range over sample sizes: %.3f to %.3f",
          min(bias_summary$median_ratio),
          max(bias_summary$median_ratio)),
  sprintf("Mean ratio range over 200-trial batches: %.3f to %.3f",
          min(bias_summary$mean_ratio),
          max(bias_summary$mean_ratio)),
  sprintf("Fraction-below-one range: %.3f to %.3f",
          min(bias_summary$fraction_below_one),
          max(bias_summary$fraction_below_one)),
  "",
  "CONCLUSION",
  "Analytic formulas and the stable transition implementation passed their checks.",
  "The large-count tail comparison is an asymptotic diagnostic.",
  "Survival is estimated from embedded birth-death population trajectories.",
  "Supercritical clones use individual extinction-controlled cutoffs;",
  "critical/subcritical clones run to extinction. No eventual-survival",
  "Bernoulli indicator is sampled. Large excursions use exact first-exit steps.",
  "The manuscript correctly describes the near-boundary behavior as",
  "'finite-sample instability' and 'typical underestimation'."
)

writeLines(audit_lines, file.path(audit_dir, "audit_summary.txt"))

if (publish) {
  figure_map <- c(
    fig1_annealed_mean.pdf = "fig1_annealed_mean.pdf",
    fig2_survival.pdf = "fig2_survival.pdf",
    fig3_bounded.pdf = "fig3_bounded.pdf",
    fig4_finite_sample_instability.pdf = "fig4_finite_sample_instability.pdf",
    fig5_random_death.pdf = "fig5_random_death.pdf"
  )
  copied_figures <- mapply(
    function(source_name, destination_name) {
      file.copy(
        file.path(audit_dir, source_name),
        destination_name,
        overwrite = TRUE
      )
    },
    names(figure_map), unname(figure_map)
  )
  stopifnot(all(copied_figures))

  table_names <- c(
    "table1_annealed.tex", "table2_survival.tex",
    "table3_bounded.tex",
    "table1_annealed_tracked.tex", "table2_survival_tracked.tex",
    "table3_bounded_tracked.tex"
  )
  copied_tables <- file.copy(
    file.path(audit_dir, table_names),
    table_names,
    overwrite = TRUE
  )
  stopifnot(all(copied_tables))
  message("Published audited figures and tables to the manuscript directory.")
}

message(paste(audit_lines, collapse = "\n"))
