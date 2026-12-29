# Adaptive Phase II longitudinal trial | protocol v1.0
# Module 2: final efficacy test and fixed-design reference validation.
# Requires base R and simulate_trial.R. No simulation is triggered by source().
# In RStudio, set the working directory to the folder containing BOTH scripts:
# source("simulate_trial.R")
# source("final_analysis.R")
# result <- run_week1_validation(B = 5000L, output_dir = "week1_results")

# Final Week 24 known-variance z-test. All randomized patients must have
# reached the final visit. The function deliberately rejects incomplete data.
# For an adaptive trial that has stopped for futility, do NOT call this as
# an efficacy analysis; its design-level success indicator is FALSE.
final_analysis <- function(full_data, design = trial_design()) {
  required <- c("id", "arm", "visit_week", "outcome")
  if (!is.data.frame(full_data) || !all(required %in% names(full_data)))
    stop("full_data must contain id, arm, visit_week, outcome.")
  if (!is.numeric(full_data$visit_week) || anyNA(full_data$visit_week))
    stop("Invalid visit_week.")
  last <- full_data[full_data$visit_week == design$endpoint, , drop = FALSE]
  if (nrow(last) != design$n_total || anyNA(last$id) ||
      anyDuplicated(last$id) || anyNA(last$arm) ||
      !all(last$arm %in% c("placebo", "treatment")) ||
      !is.numeric(last$outcome) || any(!is.finite(last$outcome)))
    stop("Final data must have one finite Week 24 outcome per planned patient.")
  yt <- last$outcome[last$arm == "treatment"]
  yp <- last$outcome[last$arm == "placebo"]
  if (length(yt) != design$n_per_arm || length(yp) != design$n_per_arm)
    stop("Final sample must have the planned number in BOTH arms.")
  if (!setequal(last$id, unique(full_data$id)))
    stop("Some randomized IDs have no final observation.")
  mt <- mean(yt)
  mp <- mean(yp)
  estimate <- mt - mp
  # SD here is the known marginal Week 24 SD, NOT the SD of pair differences.
  se <- sqrt(design$Sigma[3, 3] * (1 / length(yt) + 1 / length(yp)))
  z <- estimate / se
  critical_z <- qnorm(1 - design$alpha)
  p <- pnorm(z, lower.tail = FALSE)
  list(n_treatment = length(yt), n_placebo = length(yp),
       mean_treatment = mt, mean_placebo = mp,
       estimate = estimate, se = se, z = z, p_value = p,
       critical_difference = critical_z * se,
       success = z > critical_z)
}

# Analytical probability of final rejection at a specified raw contrast
# (equal to the standardized effect when sd = 1).
fixed_rejection_probability <- function(delta, design = trial_design()) {
  if (!is.numeric(delta) || any(!is.finite(delta))) stop("Invalid delta.")
  se <- sqrt(2 * design$Sigma[3, 3] / design$n_per_arm)
  pnorm(delta / se - qnorm(1 - design$alpha))
}

# Normal-theory sample size per arm for a one-sided known-SD test.
required_n_per_arm <- function(delta = 0.4, sd = 1, alpha = 0.025,
                               power = 0.80) {
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) ||
      delta <= 0 || !is.numeric(sd) || length(sd) != 1L ||
      !is.finite(sd) || sd <= 0 || !is.numeric(alpha) ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5 ||
      !is.numeric(power) || length(power) != 1L || !is.finite(power) ||
      power <= .5 || power >= 1) stop("Invalid sample-size assumptions.")
  ceiling(2 * sd^2 * (qnorm(1 - alpha) + qnorm(power))^2 / delta^2)
}

# Test a hand-built final data set and failure modes before simulations.
validate_final_analysis <- function() {
  d <- trial_design()
  tr <- simulate_trial("global_null", d, seed = 20261226L)
  x <- tr$full_data
  x$outcome <- ifelse(x$arm == "treatment", 0.4, 0)
  fit <- final_analysis(x, d)
  expected_se <- sqrt(2 / 100)
  stopifnot(abs(fit$estimate - 0.4) < 1e-12,
            abs(fit$se - expected_se) < 1e-12,
            abs(fit$z - 0.4 / expected_se) < 1e-12,
            abs(fit$p_value - pnorm(0.4 / expected_se, lower.tail = FALSE)) < 1e-12,
            fit$success,
            abs(fixed_rejection_probability(0, d) - 0.025) < 1e-12,
            required_n_per_arm() == 99,
            fixed_rejection_probability(0.4, d) > .80)
  x$outcome <- -x$outcome
  stopifnot(!final_analysis(x, d)$success,
            inherits(try(final_analysis(tr$interim$observations, d),
                         silent = TRUE), "try-error"))
  missing <- tr$full_data[-which(tr$full_data$visit_week == 24)[1L], ]
  dupe <- tr$full_data
  final_rows <- which(dupe$visit_week == 24)
  dupe$id[final_rows[2L]] <- dupe$id[final_rows[1L]]
  stopifnot(inherits(try(final_analysis(missing, d), silent = TRUE), "try-error"),
            inherits(try(final_analysis(dupe, d), silent = TRUE), "try-error"))
  TRUE
}

# Fixed-sample reference operating characteristics under every scenario.
# Each replicate uses the SAME longitudinal simulator as the adaptive study.
# These are reference simulations, not adaptive operating characteristics.
# Four-MCSE tolerance uses theoretical p; reported MCSE uses empirical p.
# B = 5000 is for Week 1 validation only. Pilot, calibration and evaluation
# must later use separate seed streams and identical trials across designs.
validate_fixed_design <- function(B = 5000L, design = trial_design(),
                                  seed = 20261227L) {
  if (!is_whole(B) || B < 1000) stop("Use B >= 1000 for reference validation.")
  scenarios <- scenario_table()
  set.seed(seed)
  output <- vector("list", nrow(scenarios))
  for (j in seq_len(nrow(scenarios))) {
    sc <- scenarios$scenario[j]
    delta <- scenarios$week24[j]
    # The four scenarios are independent streams in this validation run.
    estimates <- numeric(B)
    successes <- logical(B)
    for (b in seq_len(B)) {
      tr <- simulate_trial(sc, design)
      fit <- final_analysis(tr$full_data, design)
      estimates[b] <- fit$estimate
      successes[b] <- fit$success
    }
    analytic <- fixed_rejection_probability(delta, design)
    empirical <- mean(successes)
    mcse <- sqrt(empirical * (1 - empirical) / B)
    expected_mcse <- sqrt(analytic * (1 - analytic) / B)
    # Avoid zero numerical tolerance if a nondefault design has extreme p.
    tolerance <- max(4 * expected_mcse, 1 / B)
    mean_se <- sqrt(2 * design$Sigma[3, 3] / design$n_per_arm / B)
    output[[j]] <- data.frame(
      scenario = sc, role = scenarios$role[j], B = B,
      true_delta = delta, mean_estimate = mean(estimates),
      analytic_rejection = analytic, empirical_rejection = empirical,
      mcse = mcse, difference = empirical - analytic,
      tolerance = tolerance, rejection_pass = abs(empirical - analytic) <= tolerance,
      mean_pass = abs(mean(estimates) - delta) <= 4 * mean_se,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, output)
}

# Run the Week 1 milestone. Export compact QC results and an example data cut.
# No packages, internet access, or private data are required.
run_week1_validation <- function(B = 5000L, output_dir = "week1_results",
                                 seed_data = 20261224L,
                                 seed_reference = 20261227L) {
  design <- trial_design()
  qc <- validate_simulation(B = 100L, seed = seed_data)
  final_ok <- validate_final_analysis()
  oc <- validate_fixed_design(B = B, design = design, seed = seed_reference)
  passed <- isTRUE(qc$passed) && isTRUE(final_ok) &&
    all(oc$rejection_pass & oc$mean_pass)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  tr <- qc$example
  # CSVs from a simulated example, not real patient data.
  write.csv(tr$full_data, file.path(output_dir, "example_full_trial.csv"),
            row.names = FALSE)
  write.csv(tr$interim$patients, file.path(output_dir, "example_interim_patients.csv"),
            row.names = FALSE)
  write.csv(tr$interim$observations,
            file.path(output_dir, "example_interim_observations.csv"),
            row.names = FALSE)
  write.csv(as.data.frame(qc$counts), file.path(output_dir, "interim_counts.csv"),
            row.names = FALSE)
  write.csv(scenario_table(), file.path(output_dir, "scenarios.csv"), row.names = FALSE)
  write.csv(qc$empirical_means, file.path(output_dir, "empirical_means.csv"))
  write.csv(qc$empirical_cov, file.path(output_dir, "empirical_covariance.csv"))
  write.csv(qc$empirical_cor, file.path(output_dir, "empirical_correlation.csv"))
  write.csv(oc, file.path(output_dir, "fixed_design_validation.csv"),
            row.names = FALSE)
  write.csv(data.frame(stage = c("example", "covariance_qc", "reference"),
                       seed = c(seed_data, seed_data + 1L, seed_reference),
                       replicates = c(1L, qc$B, B)),
            file.path(output_dir, "seed_manifest.csv"), row.names = FALSE)
  png(file.path(output_dir, "interim_mean_trajectories.png"),
      width = 1000, height = 700, res = 120)
  tryCatch(plot_interim_trajectory(tr$interim), finally = dev.off())
  log <- c("Phase II longitudinal trial protocol v1.0 | Week 1 validation",
           paste("Overall pass:", passed),
           paste("Simulation checks:", qc$passed),
           paste("Final analysis checks:", final_ok),
           paste("Required per arm:", required_n_per_arm()),
           paste("Analytic fixed power:", fixed_rejection_probability(.4, design)),
           paste("Interim calendar week:", design$interim_time),
           paste("Fixed trial duration:", design$fixed_duration),
           "", capture.output(print(interim_summary(tr$interim))),
           "", capture.output(print(oc, row.names = FALSE)),
           "", capture.output(sessionInfo()))
  writeLines(log, file.path(output_dir, "validation_log.txt"))
  print(oc, row.names = FALSE)
  message("Week 1 validation: ", if (passed) "PASS" else "CHECK FAILURE",
          " | Outputs: ", normalizePath(output_dir))
  if (!passed) warning("Review the failed checks before implementing PPoS.")
  invisible(list(passed = passed, fixed_oc = oc, example = tr, simulation_qc = qc))
}
