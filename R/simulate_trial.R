# Adaptive Phase II longitudinal trial | protocol v1.0 
# Module 1: randomized accrual, longitudinal outcomes and interim data cut.
# Requires base R only. source() defines functions without executing simulations.
# All outcomes are standardized changes from baseline; higher is better.

# Scalar checks shared by both modules.
is_whole <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
}

# Fixed scenarios: placebo trajectory is zero in the primary simulation.
scenario_table <- function() {
  data.frame(
    scenario = c("global_null", "gradual", "delayed", "transient"),
    week8   = c(0, 0.15, 0, 0.45),
    week16  = c(0, 0.30, 0.05, 0.20),
    week24  = c(0, 0.40, 0.40, 0),
    role = c("final_null", "alternative", "alternative", "final_null"),
    stringsAsFactors = FALSE
  )
}

# AR(1) residual covariance: Sigma[j,k] = sd^2 * rho^abs(j-k).
# j and k index the ORDER of visits (1, 2, 3), not calendar weeks.
ar1_cov <- function(rho = 0.6, sd = 1, n_visits = 3L) {
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) ||
      abs(rho) >= 1) stop("rho must be a scalar strictly between -1 and 1.")
  if (!is.numeric(sd) || length(sd) != 1L || !is.finite(sd) ||
      sd <= 0) stop("sd must be a positive finite scalar.")
  if (!is_whole(n_visits) || n_visits < 1) stop("Invalid n_visits.")
  k <- seq_len(n_visits)
  sd^2 * rho^abs(outer(k, k, "-"))
}

# Central, prespecified design configuration. rho and sd refer to the
# known data-generating AND working covariance in the primary study.
# Covariance misspecification is not implemented at this stage.
trial_design <- function(n_total = 200L, interim_n = 132L,
                         accrual_rate = 3, rho = 0.6, sd = 1,
                         alpha = 0.025) {
  if (!is_whole(n_total) || n_total < 4 || n_total %% 2 != 0)
    stop("n_total must be an even integer >= 4.")
  if (!is_whole(interim_n) || interim_n < 2 ||
      interim_n > n_total || interim_n %% 2 != 0)
    stop("interim_n must be even and within 2,...,n_total.")
  if (!is.numeric(accrual_rate) || length(accrual_rate) != 1L ||
      !is.finite(accrual_rate) || accrual_rate <= 0)
    stop("accrual_rate must be positive and finite.")
  if (!is.numeric(alpha) || length(alpha) != 1L ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("alpha must lie strictly between 0 and 0.5.")
  visits <- c(8, 16, 24)
  Sigma <- ar1_cov(rho, sd, length(visits))
  dimnames(Sigma) <- list(paste0("w", visits), paste0("w", visits))
  list(n_total = as.integer(n_total), n_per_arm = as.integer(n_total / 2),
       interim_n = as.integer(interim_n), accrual_rate = accrual_rate,
       visits = visits, endpoint = 24, rho = rho, sd = sd, alpha = alpha,
       Sigma = Sigma, prior_mean = 0, prior_sd = 10,
       # first pair enrolls at week 0; the 66th pair at week 43 1/3
       interim_time = (interim_n / 2 - 1) * 2 / accrual_rate,
       fixed_duration = (n_total / 2 - 1) * 2 / accrual_rate + 24)
}

# Assign one active and one placebo patient per pair, with random order.
# IDs are unique within each replicate. Both members enroll at the same time.
generate_patients <- function(design) {
  n_pairs <- design$n_per_arm
  first_arm <- sample(c("placebo", "treatment"), n_pairs, replace = TRUE)
  second_arm <- ifelse(first_arm == "placebo", "treatment", "placebo")
  data.frame(
    id = seq_len(design$n_total),
    pair_id = rep(seq_len(n_pairs), each = 2L),
    arm = as.vector(rbind(first_arm, second_arm)),
    enroll_week = rep((seq_len(n_pairs) - 1) * 2 / design$accrual_rate,
                      each = 2L),
    stringsAsFactors = FALSE
  )
}

# Construct the ONLY data object that should later enter the interim model.
# Enrolled people with no visit yet remain in patients but not observations.
# No simulated pending outcome or identity of a not-yet-enrolled patient is
# included. Planned future arm counts are derivable from the design.
make_interim_data <- function(full_data, patients, design) {
  tol <- 1e-9  # include scheduled observations exactly at the time of the look
  enrolled <- patients[patients$enroll_week <= design$interim_time + tol, ,
                       drop = FALSE]
  observed <- full_data[
    full_data$id %in% enrolled$id &
      full_data$obs_week <= design$interim_time + tol, , drop = FALSE]
  rownames(enrolled) <- rownames(observed) <- NULL
  list(patients = enrolled, observations = observed,
       interim_time = design$interim_time,
       n_total = design$n_total, n_per_arm = design$n_per_arm,
       visits = design$visits)
}

# Generate the complete hypothetical trial ONCE. A row of E contains the
# three correlated residuals for one independent patient. With U=chol(Sigma),
# Cov(Z %*% U) = t(U) %*% U = Sigma.
# The optional seed sets R's RNG explicitly; leave NULL in repeated simulation.
simulate_trial <- function(scenario = "global_null", design = trial_design(),
                           placebo_mean = c(0, 0, 0), seed = NULL) {
  scenarios <- scenario_table()
  if (!is.character(scenario) || length(scenario) != 1L ||
      is.na(scenario) || !scenario %in% scenarios$scenario)
    stop("Unknown scenario. Use scenario_table() for allowed names.")
  if (!is.numeric(placebo_mean) || length(placebo_mean) != 3L ||
      any(!is.finite(placebo_mean))) stop("placebo_mean must have 3 finite values.")
  if (!is.null(seed)) set.seed(seed)
  delta <- as.numeric(unlist(scenarios[scenarios$scenario == scenario,
                                      c("week8", "week16", "week24")],
                             use.names = FALSE))
  patients <- generate_patients(design)
  active <- as.numeric(patients$arm == "treatment")
  mu <- matrix(placebo_mean, nrow = design$n_total, ncol = 3L, byrow = TRUE) +
    outer(active, delta)
  E <- matrix(rnorm(design$n_total * 3L), nrow = design$n_total,
              ncol = 3L) %*% chol(design$Sigma)
  Y <- mu + E
  # Long format: each patient contributes exactly three scheduled visits.
  full_data <- patients[rep(seq_len(nrow(patients)), each = 3L), , drop = FALSE]
  full_data$visit_week <- rep(design$visits, times = design$n_total)
  full_data$obs_week <- full_data$enroll_week + full_data$visit_week
  full_data$outcome <- as.vector(t(Y))
  rownames(full_data) <- NULL
  interim <- make_interim_data(full_data, patients, design)
  # Keep simulation truth separate. Never pass the entire trial to PPoS.
  list(full_data = full_data, patients = patients, interim = interim,
       design = design, truth = list(scenario = scenario, delta = delta,
                                    placebo_mean = placebo_mean))
}

# Counts of OBSERVED outcomes (not the number randomized).
interim_counts <- function(interim) {
  d <- interim$observations
  table(arm = factor(d$arm, levels = c("placebo", "treatment")),
        visit_week = factor(d$visit_week, levels = interim$visits))
}

# Summarize an example trial for inspection. Includes patients with zero
# observed visits by reporting the number randomized separately.
interim_summary <- function(interim) {
  list(interim_time = interim$interim_time,
       n_randomized = nrow(interim$patients),
       randomized_by_arm = table(interim$patients$arm),
       observed_by_arm_visit = interim_counts(interim),
       n_with_no_visits = sum(!interim$patients$id %in% interim$observations$id))
}

# Plot sample mean observed treatment trajectories for ONE data cut.
# Plot only interim data by default; no future outcomes are displayed.
plot_interim_trajectory <- function(interim) {
  d <- interim$observations
  if (!nrow(d)) stop("No observed visits at this interim.")
  means <- aggregate(outcome ~ arm + visit_week, d, mean)
  yr <- range(means$outcome)
  if (diff(yr) == 0) yr <- yr + c(-0.1, 0.1)
  plot(interim$visits, rep(NA_real_, length(interim$visits)), type = "n",
       ylim = yr, xaxt = "n", xlab = "Scheduled visit (week)",
       ylab = "Mean standardized change from baseline",
       main = "Observed mean trajectories at interim")
  axis(1, at = interim$visits)
  for (a in c("placebo", "treatment")) {
    z <- means[means$arm == a, , drop = FALSE]
    z <- z[order(z$visit_week), , drop = FALSE]
    lines(z$visit_week, z$outcome, type = "o", pch = if (a == "placebo") 1 else 19,
          col = if (a == "placebo") "#606060" else "#1261A0", lwd = 2)
  }
  legend("topleft", legend = c("Placebo", "Treatment"),
         col = c("#606060", "#1261A0"), pch = c(1, 19), lty = 1, bty = "n")
  invisible(means)
}

# Deterministic and empirical data-generation checks (base R).
# Uses separate seed from the fixed-design operating-characteristic check.
validate_simulation <- function(B = 100L, seed = 20261224L) {
  if (!is_whole(B) || B < 50) stop("Use B >= 50 for covariance checks.")
  d <- trial_design()
  example <- simulate_trial("gradual", d, seed = seed)
  same <- simulate_trial("gradual", d, seed = seed)
  obs <- example$interim$observations
  counts <- interim_counts(example$interim)
  stopifnot(identical(example, same),
            nrow(example$patients) == 200,
            all(table(example$patients$arm) == 100),
            all(table(example$patients$pair_id, example$patients$arm) == 1),
            nrow(example$full_data) == 600,
            !anyDuplicated(example$full_data[c("id", "visit_week")]),
            nrow(example$interim$patients) == 132,
            all(table(example$interim$patients$arm) == 66),
            all(counts["placebo", ] == c(54, 42, 30)),
            all(counts["treatment", ] == c(54, 42, 30)),
            nrow(obs) == 252L,
            all(obs$obs_week <= d$interim_time + 1e-9),
            all(obs$id %in% example$interim$patients$id),
            sum(!example$interim$patients$id %in% obs$id) == 24L,
            abs(d$interim_time - 130/3) < 1e-9,
            all(eigen(d$Sigma, symmetric = TRUE, only.values = TRUE)$values > 0),
            isTRUE(all.equal(unname(d$Sigma),
              matrix(c(1, .6, .36, .6, 1, .6, .36, .6, 1), 3, 3))))
  # Change ALL unobserved outcomes. The interim object must be unchanged.
  changed <- example$full_data
  pending <- changed$obs_week > d$interim_time + 1e-9
  changed$outcome[pending] <- changed$outcome[pending] + 10000
  stopifnot(identical(make_interim_data(changed, example$patients, d),
                      example$interim))
  # True observed zero is a valid outcome, not missing.
  idx <- which(changed$obs_week <= d$interim_time + 1e-9)[1L]
  changed$outcome[idx] <- 0
  zero_cut <- make_interim_data(changed, example$patients, d)
  stopifnot(nrow(zero_cut$observations) == nrow(obs),
            zero_cut$observations$outcome[
              zero_cut$observations$id == changed$id[idx] &
              zero_cut$observations$visit_week == changed$visit_week[idx]] == 0)
  # Early look before any follow-up and late look after all randomized:
  # late look at last enrollment still does NOT imply all final visits observed.
  early <- simulate_trial("global_null", trial_design(interim_n = 2L))
  late <- simulate_trial("global_null", trial_design(interim_n = 200L))
  stopifnot(nrow(early$interim$observations) == 0,
            nrow(early$interim$patients) == 2,
            nrow(late$interim$patients) == 200,
            nrow(late$interim$observations) < 600)
  # Repeated full trials: compare means, covariance and correlations with truth.
  set.seed(seed + 1L)
  sums <- vector("list", B)
  for (i in seq_len(B)) {
    tr <- simulate_trial("gradual", d)
    y <- matrix(tr$full_data$outcome, ncol = 3L, byrow = TRUE)
    z <- y - outer(as.numeric(tr$patients$arm == "treatment"), tr$truth$delta)
    sums[[i]] <- cbind(active = as.numeric(tr$patients$arm == "treatment"), y, z)
  }
  M <- do.call(rbind, sums)
  Y <- M[, 2:4, drop = FALSE]
  E <- M[, 5:7, drop = FALSE]
  emp_mean_p <- colMeans(Y[M[, 1] == 0, , drop = FALSE])
  emp_mean_t <- colMeans(Y[M[, 1] == 1, , drop = FALSE])
  empirical_cov <- cov(E)
  empirical_cor <- cor(E)
  # Four-SE checks for means and conservative 0.06 tolerance for covariance.
  stopifnot(max(abs(emp_mean_p)) < 4 / sqrt(B * d$n_per_arm),
            max(abs(emp_mean_t - c(.15, .30, .40))) < 4 / sqrt(B * d$n_per_arm),
            max(abs(empirical_cov - d$Sigma)) < 0.06,
            max(abs(empirical_cor - cov2cor(d$Sigma))) < 0.06)
  list(passed = TRUE, example = example, counts = counts,
       empirical_means = rbind(placebo = emp_mean_p, treatment = emp_mean_t),
       empirical_cov = empirical_cov, empirical_cor = empirical_cor,
       B = B, seed = seed)
}

# Example (run after source):
# d <- trial_design()
# tr <- simulate_trial("gradual", d, seed = 20261224)
# interim_summary(tr$interim)
# plot_interim_trajectory(tr$interim)
# validate_simulation()
