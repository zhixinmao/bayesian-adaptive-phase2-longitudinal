# Adaptive Phase II longitudinal trial | protocol v1.0
# Module 3: exact Bayesian predictive probability of success (PPoS).
# Source simulate_trial.R, final_analysis.R, then this file.
# Base R only. No simulations run merely by sourcing this file.
#
# IMPORTANT: supply trial$interim, NEVER the full simulated trial or its truth.
# Both methods predict the SAME final known-SD one-sided Week 24 z-test.
# "mature" uses only observed Week 24 outcomes; "longitudinal" uses all
# available visits with separate mean parameters per arm and visit.
# Working covariance is fixed and known; no trajectory-shape constraint.

# Validate and convert the interim long data into a patient x visit matrix.
# Observed values are retained (including zeros); NA indicates not observed.
ppos_prepare <- function(interim, design = trial_design(),
                         method = c("mature", "longitudinal")) {
  method <- match.arg(method)
  if (!is.list(interim) || !all(c("patients", "observations", "interim_time",
                                "n_total", "n_per_arm", "visits") %in% names(interim)))
    stop("Supply the interim object created by make_interim_data().")
  p <- interim$patients
  o <- interim$observations
  if (!is.data.frame(p) || !all(c("id", "arm", "enroll_week") %in% names(p)) ||
      !is.data.frame(o) || !all(c("id", "arm", "visit_week", "obs_week",
                                "outcome") %in% names(o)))
    stop("Invalid interim patient or observation table.")
  if (!is.numeric(interim$interim_time) || length(interim$interim_time) != 1L ||
      !is.finite(interim$interim_time) ||
      interim$n_total != design$n_total || interim$n_per_arm != design$n_per_arm ||
      !identical(as.numeric(interim$visits), as.numeric(design$visits)))
    stop("Interim metadata and design do not match.")
  if (!is.numeric(p$enroll_week) || any(!is.finite(p$enroll_week)) ||
      anyNA(p$id) || anyDuplicated(p$id) || anyNA(p$arm) ||
      !all(p$arm %in% c("placebo", "treatment")) ||
      any(p$enroll_week > interim$interim_time + 1e-9))
    stop("Invalid enrolled patients or enrollment after interim.")
  if (any(table(factor(p$arm, levels = c("placebo", "treatment"))) >
          design$n_per_arm)) stop("Enrolled arm exceeds planned arm size.")
  if (!is.numeric(o$outcome) || any(!is.finite(o$outcome)) ||
      !is.numeric(o$obs_week) || any(!is.finite(o$obs_week)) ||
      anyNA(o$id) || anyNA(o$arm) || anyNA(o$visit_week) ||
      anyDuplicated(o[c("id", "visit_week")]))
    stop("Observed outcomes must be finite and unique per patient/visit.")
  ri <- match(o$id, p$id)
  ci <- match(o$visit_week, design$visits)
  if (anyNA(ri) || anyNA(ci) || any(o$arm != p$arm[ri]) ||
      any(o$obs_week > interim$interim_time + 1e-9) ||
      any(abs(o$obs_week - p$enroll_week[ri] - o$visit_week) > 1e-8))
    stop("Invalid observation timing, visit, patient ID or arm (possible leakage).")
  k <- length(design$visits)
  S <- design$Sigma
  if (!is.matrix(S) || !identical(dim(S), c(k, k)) ||
      any(!is.finite(S)) || !isSymmetric(unname(S)) ||
      !is.numeric(design$prior_sd) || length(design$prior_sd) != 1L ||
      !is.finite(design$prior_sd) || design$prior_sd <= 0 ||
      !is.numeric(design$prior_mean) || length(design$prior_mean) != 1L ||
      !is.finite(design$prior_mean)) stop("Invalid covariance or prior.")
  chol(S) # fail early if covariance is not positive definite
  Y <- matrix(NA_real_, nrow = nrow(p), ncol = k,
              dimnames = list(NULL, paste0("w", design$visits)))
  if (nrow(o)) Y[cbind(ri, ci)] <- o$outcome
  f <- match(design$endpoint, design$visits)
  if (is.na(f) || f != k) stop("Endpoint must be the last scheduled visit.")
  # The mature-only model ignores all earlier measurements, even when present.
  if (method == "mature") {
    Y <- Y[, f, drop = FALSE]
    S <- S[f, f, drop = FALSE]
    visits <- design$endpoint
  } else visits <- design$visits
  list(Y = Y, arms = as.character(p$arm), Sigma = S, visits = visits,
       method = method, n_per_arm = design$n_per_arm,
       prior_mean = design$prior_mean, prior_sd = design$prior_sd)
}

# Group rows by observed-visit pattern within arm. This aggregates the
# sufficient statistics and avoids thousands of separate matrix inversions.
# For three visits: pattern 0 = no observations, 1 = Week 8 only,
# 3 = Week 8+16, 7 = all three. Other patterns also work if observed.
ppos_pattern_groups <- function(Y) {
  if (!nrow(Y)) return(list())
  code <- as.vector((!is.na(Y)) %*% (2^(seq_len(ncol(Y)) - 1L)))
  split(seq_len(nrow(Y)), code)
}

# Conjugate Gaussian posterior:
# precision P = V0^-1 + sum_i X_i' Sigma_i^-1 X_i
# information h = V0^-1 m0 + sum_i X_i' Sigma_i^-1 y_i
# posterior mean m = P^-1 h, covariance V = P^-1.
# The rows are independent conditional on the common arm/visit means.
ppos_posterior <- function(data) {
  k <- ncol(data$Y)
  arms <- c("placebo", "treatment")
  nm <- unlist(lapply(arms, function(a) paste0(a, "_w", data$visits)),
               use.names = FALSE)
  q <- 2L * k
  P <- diag(1 / data$prior_sd^2, q)
  h <- rep(data$prior_mean / data$prior_sd^2, q)
  groups <- vector("list", 2L)
  names(groups) <- arms
  # Parameter order: [placebo visit means, treatment visit means].
  for (a in seq_along(arms)) {
    Y <- data$Y[data$arms == arms[a], , drop = FALSE]
    arm_idx <- (a - 1L) * k + seq_len(k)
    groups[[a]] <- ppos_pattern_groups(Y)
    for (g in groups[[a]]) {
      O <- which(!is.na(Y[g[1L], ]))
      if (!length(O)) next
      j <- arm_idx[O]
      S_O <- data$Sigma[O, O, drop = FALSE]
      W <- chol2inv(chol(S_O))
      P[j, j] <- P[j, j, drop = FALSE] + length(g) * W
      h[j] <- h[j] + as.vector(W %*% colSums(Y[g, O, drop = FALSE]))
    }
  }
  U <- chol(P)
  m <- as.vector(backsolve(U, forwardsolve(t(U), h)))
  V <- chol2inv(U)
  names(m) <- nm
  dimnames(V) <- list(nm, nm)
  list(mean = m, covariance = V, groups = groups)
}

# Conditional prediction for pending final outcome, given theta:
# E(Y_F | y_O,theta) = theta_F + beta' (y_O - theta_O)
# Var(Y_F | y_O,theta) = Sigma_FF - Sigma_FO Sigma_OO^-1 Sigma_OF
# Return beta and the conditional residual variance. O may be empty.
ppos_conditional <- function(S, O) {
  f <- ncol(S)
  if (f %in% O) stop("Final outcome already observed.")
  if (!length(O)) return(list(beta = numeric(0), variance = S[f, f]))
  beta <- as.vector(solve(S[O, O, drop = FALSE], S[O, f, drop = FALSE]))
  v <- as.numeric(S[f, f] - sum(S[f, O] * beta))
  if (v < -1e-10 * S[f, f]) stop("Conditional variance is negative.")
  list(beta = beta, variance = max(0, v))
}

# Work with the FINAL mean difference, not just the unknown true effect.
# Conditional on theta, that contrast is normal with E = constant + b'theta
# and residual variance s2. Each already observed final value is fixed.
# All pending and future values use the SAME arm/visit means theta.
# Consequently, marginal variance is s2 + b' V b (shared uncertainty).
predictive_probability <- function(interim, design = trial_design(),
                                    method = c("mature", "longitudinal")) {
  method <- match.arg(method)
  dat <- ppos_prepare(interim, design, method)
  fit <- ppos_posterior(dat)
  k <- ncol(dat$Y)
  n <- dat$n_per_arm
  a0 <- 0
  b <- numeric(2L * k)
  s2 <- 0
  arm_counts <- vector("list", 2L)
  arms <- c("placebo", "treatment")
  for (a in seq_along(arms)) {
    arm_idx <- (a - 1L) * k + seq_len(k)
    w <- if (a == 1L) -1 / n else 1 / n
    Y <- dat$Y[dat$arms == arms[a], , drop = FALSE]
    n_mature <- sum(!is.na(Y[, k]))
    n_future <- n - nrow(Y)
    # Patients who have not been enrolled have no outcome history.
    b[arm_idx[k]] <- b[arm_idx[k]] + w * n_future
    s2 <- s2 + w^2 * n_future * dat$Sigma[k, k]
    for (g in fit$groups[[a]]) {
      O <- which(!is.na(Y[g[1L], ]))
      ng <- length(g)
      if (k %in% O) {
        # Observed primary endpoint: no predictive uncertainty for this value.
        a0 <- a0 + w * sum(Y[g, k])
      } else {
        cnd <- ppos_conditional(dat$Sigma, O)
        # theta_F coefficient is +1 for each pending patient.
        b[arm_idx[k]] <- b[arm_idx[k]] + w * ng
        if (length(O)) {
          a0 <- a0 + w * sum(cnd$beta * colSums(Y[g, O, drop = FALSE]))
          b[arm_idx[O]] <- b[arm_idx[O]] - w * ng * cnd$beta
        }
        s2 <- s2 + w^2 * ng * cnd$variance
      }
    }
    arm_counts[[a]] <- data.frame(arm = arms[a], enrolled = nrow(Y),
      mature = n_mature, pending_enrolled = nrow(Y) - n_mature,
      future = n_future)
  }
  names(b) <- names(fit$mean)
  pred_mean <- a0 + sum(b * fit$mean)
  parameter_var <- as.numeric(crossprod(b, fit$covariance %*% b))
  pred_var <- s2 + parameter_var
  if (!is.finite(pred_var) || pred_var < -1e-12)
    stop("Invalid predictive variance.")
  pred_sd <- sqrt(max(0, pred_var))
  se_final <- sqrt(2 * design$Sigma[length(design$visits),
                                  length(design$visits)] / n)
  critical_z <- qnorm(1 - design$alpha)
  critical_diff <- critical_z * se_final
  # When all final values are known, reconstruct the identical test.
  # Handle exact deterministic success separately to avoid division by zero.
  if (pred_sd == 0) {
    aobs <- as.numeric(dat$Y[dat$arms == "treatment", k])
    pobs <- as.numeric(dat$Y[dat$arms == "placebo", k])
    pred_mean <- mean(aobs) - mean(pobs)
    prob <- as.numeric(pred_mean / se_final > critical_z)
  } else {
    prob <- pnorm(critical_diff, mean = pred_mean, sd = pred_sd,
                  lower.tail = FALSE)
  }
  list(method = method, ppos = prob, predictive_mean = pred_mean,
       predictive_sd = pred_sd, predictive_variance = max(0, pred_var),
       residual_variance = s2, parameter_variance = parameter_var,
       critical_difference = critical_diff,
       posterior_mean = fit$mean, posterior_covariance = fit$covariance,
       arm_counts = do.call(rbind, arm_counts),
       contrast_weights = b, observed_constant = a0)
}

# Direct posterior predictive simulation for validation; no analytical
# predictive variance/contrast formula is reused. Draw theta ONCE per
# replicate jointly, then sample every pending/future outcome independently
# conditional on that same theta and the individual's observed history.
# This is deliberately slower and should NOT be the primary pilot engine.
ppos_monte_carlo <- function(interim, design = trial_design(),
                             method = c("mature", "longitudinal"),
                             B = 10000L, seed = NULL) {
  method <- match.arg(method)
  if (!is_whole(B) || B < 2L) stop("B must be an integer >= 2.")
  if (!is.null(seed)) set.seed(seed)
  dat <- ppos_prepare(interim, design, method)
  fit <- ppos_posterior(dat)
  k <- ncol(dat$Y)
  n <- dat$n_per_arm
  theta <- sweep(matrix(rnorm(B * length(fit$mean)), nrow = B) %*%
                   chol(fit$covariance), 2L, fit$mean, "+")
  totals <- matrix(0, nrow = B, ncol = 2L)
  arms <- c("placebo", "treatment")
  for (a in seq_along(arms)) {
    j <- (a - 1L) * k + seq_len(k)
    Y <- dat$Y[dat$arms == arms[a], , drop = FALSE]
    for (i in seq_len(nrow(Y))) {
      O <- which(!is.na(Y[i, ]))
      if (k %in% O) {
        totals[, a] <- totals[, a] + Y[i, k]
      } else {
        cnd <- ppos_conditional(dat$Sigma, O)
        cm <- theta[, j[k]]
        if (length(O)) {
          cm <- cm + sum(cnd$beta * Y[i, O]) -
            as.vector(theta[, j[O], drop = FALSE] %*% cnd$beta)
        }
        totals[, a] <- totals[, a] + cm + rnorm(B, sd = sqrt(cnd$variance))
      }
    }
    for (i in seq_len(n - nrow(Y))) {
      totals[, a] <- totals[, a] + theta[, j[k]] +
        rnorm(B, sd = sqrt(dat$Sigma[k, k]))
    }
  }
  contrast <- (totals[, 2L] - totals[, 1L]) / n
  se <- sqrt(2 * dat$Sigma[k, k] / n)
  # For fully mature data, match final_analysis's mean calculation exactly,
  # including the boundary case at the critical value.
  if (nrow(dat$Y) == 2L * n && all(!is.na(dat$Y[, k]))) {
    contrast[] <- mean(dat$Y[dat$arms == "treatment", k]) -
      mean(dat$Y[dat$arms == "placebo", k])
  }
  success <- contrast / se > qnorm(1 - design$alpha)
  phat <- mean(success)
  list(method = method, B = B, ppos = phat, mcse = sqrt(phat * (1 - phat) / B),
       predictive_mean = mean(contrast), predictive_sd = sd(contrast),
       draws = contrast)
}

# -------------------------- Week 2 validation ----------------------------
# Exact mature-only posterior/marginal predictive result, independently
# derived from the univariate normal-normal model for each arm.
ppos_mature_reference <- function(interim, design) {
  obs <- interim$observations
  obs <- obs[obs$visit_week == design$endpoint, , drop = FALSE]
  n <- design$n_per_arm
  v <- design$Sigma[3L, 3L]
  stats <- lapply(c("placebo", "treatment"), function(a) {
    y <- obs$outcome[obs$arm == a]
    r <- n - length(y)
    post_v <- 1 / (1 / design$prior_sd^2 + length(y) / v)
    post_m <- post_v * (design$prior_mean / design$prior_sd^2 + sum(y) / v)
    c(mean = (sum(y) + r * post_m) / n,
      variance = (r * v + r^2 * post_v) / n^2,
      post_m = post_m, post_v = post_v)
  })
  pm <- stats[[2L]]["mean"] - stats[[1L]]["mean"]
  pv <- stats[[2L]]["variance"] + stats[[1L]]["variance"]
  threshold <- qnorm(1 - design$alpha) * sqrt(2 * v / n)
  prob <- if (pv > 0) pnorm(threshold, pm, sqrt(pv), lower.tail = FALSE) else
    as.numeric(pm > threshold)
  list(mean = unname(pm), variance = unname(pv), ppos = unname(prob),
       posterior_mean = c(stats[[1L]]["post_m"], stats[[2L]]["post_m"]),
       posterior_variance = c(stats[[1L]]["post_v"], stats[[2L]]["post_v"]))
}

# Independent patient-level precision calculation (no pattern aggregation).
ppos_posterior_reference <- function(interim, design) {
  dat <- ppos_prepare(interim, design, "longitudinal")
  k <- ncol(dat$Y)
  P <- diag(1 / design$prior_sd^2, 2L * k)
  h <- rep(design$prior_mean / design$prior_sd^2, 2L * k)
  for (i in seq_len(nrow(dat$Y))) {
    O <- which(!is.na(dat$Y[i, ]))
    if (!length(O)) next
    j <- O + k * (dat$arms[i] == "treatment")
    X <- diag(2L * k)[j, , drop = FALSE]
    W <- solve(dat$Sigma[O, O, drop = FALSE])
    P <- P + crossprod(X, W %*% X)
    h <- h + as.vector(crossprod(X, W %*% dat$Y[i, O]))
  }
  list(mean = as.vector(solve(P, h)), covariance = solve(P))
}

ppos_equal <- function(x, y, tolerance = 1e-9) {
  isTRUE(all.equal(unname(x), unname(y), tolerance = tolerance,
                   check.attributes = FALSE))
}

validate_ppos <- function(B = 10000L, seed = 20261228L) {
  if (!is_whole(B) || B < 5000L) stop("Use B >= 5000 for validation.")
  d <- trial_design()
  set.seed(seed)
  checks <- list()
  add <- function(name, condition) {
    checks[[length(checks) + 1L]] <<- data.frame(
      check = name, pass = isTRUE(condition), stringsAsFactors = FALSE)
  }
  example <- simulate_trial("gradual", d)
  m <- predictive_probability(example$interim, d, "mature")
  l <- predictive_probability(example$interim, d, "longitudinal")
  ref <- ppos_mature_reference(example$interim, d)
  add("Mature-only closed-form posterior and predictive distribution",
      ppos_equal(m$posterior_mean, ref$posterior_mean) &&
      ppos_equal(diag(m$posterior_covariance), ref$posterior_variance) &&
      ppos_equal(m$predictive_mean, ref$mean) &&
      ppos_equal(m$predictive_variance, ref$variance) &&
      ppos_equal(m$ppos, ref$ppos))
  ref_l <- ppos_posterior_reference(example$interim, d)
  add("Longitudinal posterior equals independent patient-level calculation",
      ppos_equal(l$posterior_mean, ref_l$mean) &&
      ppos_equal(l$posterior_covariance, ref_l$covariance))
  add("Predictive variance includes shared posterior uncertainty",
      l$parameter_variance > 0 && l$residual_variance > 0 &&
      ppos_equal(l$predictive_variance,
                 l$parameter_variance + l$residual_variance))
  add("Expected default arm counts",
      all(l$arm_counts$enrolled == 66L) &&
      all(l$arm_counts$mature == 30L) &&
      all(l$arm_counts$pending_enrolled == 36L) &&
      all(l$arm_counts$future == 34L))
  # Known AR(1) conditional relationships: given Week 16, residual
  # Week 24 also has conditional variance 1-rho^2. Including Week 8
  # adds no additional conditional information when Week 16 is observed.
  co1 <- ppos_conditional(d$Sigma, 1L)
  co2 <- ppos_conditional(d$Sigma, 2L)
  co12 <- ppos_conditional(d$Sigma, c(1L, 2L))
  add("Conditional normal moments agree with AR(1) identities",
      ppos_equal(co1$beta, .36) && ppos_equal(co1$variance, 1 - .36^2) &&
      ppos_equal(co2$beta, .6) && ppos_equal(co2$variance, 1 - .6^2) &&
      ppos_equal(co12$beta, c(0, .6)) &&
      ppos_equal(co12$variance, 1 - .6^2))
  # When rho=0, early outcomes provide no information on Week 24 because
  # the visit means have independent priors and residuals are independent.
  d0 <- trial_design(rho = 0)
  tr0 <- simulate_trial("delayed", d0)
  p0m <- predictive_probability(tr0$interim, d0, "mature")
  p0l <- predictive_probability(tr0$interim, d0, "longitudinal")
  add("rho=0: mature and longitudinal PPoS agree",
      ppos_equal(p0m$ppos, p0l$ppos) &&
      ppos_equal(p0m$predictive_mean, p0l$predictive_mean) &&
      ppos_equal(p0m$predictive_variance, p0l$predictive_variance))
  # At the first enrollment, no outcomes have been observed.
  de <- trial_design(interim_n = 2L)
  te <- simulate_trial("global_null", de)
  pe <- predictive_probability(te$interim, de, "longitudinal")
  pem <- predictive_probability(te$interim, de, "mature")
  prior_v <- 2 * (de$Sigma[3L, 3L] / de$n_per_arm + de$prior_sd^2)
  add("No data: both methods reduce to prior predictive distribution",
      ppos_equal(pe$predictive_mean, 0) &&
      ppos_equal(pe$predictive_variance, prior_v) &&
      ppos_equal(pe$ppos, pem$ppos) &&
      ppos_equal(pe$ppos, pnorm(pe$critical_difference, 0, sqrt(prior_v),
                                lower.tail = FALSE)))
  # Complete final follow-up: not a real interim; an explicit boundary test.
  df <- d
  df$interim_time <- d$fixed_duration
  x <- example$full_data
  for (delta in c(-0.4, 0.4)) {
    x$outcome <- ifelse(x$arm == "treatment", delta, 0)
    complete <- make_interim_data(x, example$patients, df)
    success <- final_analysis(x, d)$success
    a <- predictive_probability(complete, df, "mature")
    b <- predictive_probability(complete, df, "longitudinal")
    add(paste("All outcomes observed, true final decision", success),
        a$ppos == as.numeric(success) && b$ppos == as.numeric(success) &&
        a$predictive_variance == 0 && b$predictive_variance == 0)
  }
  # Changing early measurements must NOT change the mature-only prediction.
  modified <- example$interim
  early <- modified$observations$visit_week != d$endpoint &
    modified$observations$arm == "treatment"
  modified$observations$outcome[early] <- modified$observations$outcome[early] + 3
  mm <- predictive_probability(modified, d, "mature")
  ll <- predictive_probability(modified, d, "longitudinal")
  add("Mature-only ignores early measurements; longitudinal uses them",
      ppos_equal(mm$ppos, m$ppos) &&
      abs(ll$predictive_mean - l$predictive_mean) > 1e-8)
  # The same interim data in another order produce identical results.
  shuffled <- example$interim
  shuffled$patients <- shuffled$patients[rev(seq_len(nrow(shuffled$patients))), ]
  shuffled$observations <- shuffled$observations[
    rev(seq_len(nrow(shuffled$observations))), ]
  ls <- predictive_probability(shuffled, d, "longitudinal")
  add("Row order invariance", ppos_equal(ls$ppos, l$ppos) &&
        ppos_equal(ls$predictive_variance, l$predictive_variance))
  # Deliberately insert a future outcome for an enrolled patient; reject.
  future <- example$full_data[
    example$full_data$id %in% example$interim$patients$id &
      example$full_data$obs_week > example$interim$interim_time + 1e-9, ]
  leak <- example$interim
  leak$observations <- rbind(leak$observations, future[1L, ])
  add("Future observation leakage rejected",
      inherits(try(predictive_probability(leak, d, "longitudinal"),
                   silent = TRUE), "try-error"))
  # Order/variance checks at rho=0.3 and 0.9 are useful for later sensitivity.
  for (rho in c(0.3, 0.9)) {
    dr <- trial_design(rho = rho)
    tr <- simulate_trial("delayed", dr)
    a <- predictive_probability(tr$interim, dr, "longitudinal")
    add(paste("Finite valid PPoS at rho =", rho),
        is.finite(a$ppos) && a$ppos >= 0 && a$ppos <= 1 &&
        a$predictive_variance > 0)
  }
  # Compare exact PPoS to direct joint posterior-predictive draws on
  # one interim data set per prespecified treatment trajectory.
  rows <- list()
  posterior_rows <- list()
  scenario_names <- scenario_table()$scenario
  for (i in seq_along(scenario_names)) {
    sc <- scenario_names[i]
    # Separate deterministic streams for examples and MC, not calibration.
    tr <- simulate_trial(sc, d, seed = seed + 100L * i)
    for (j in seq_along(c("mature", "longitudinal"))) {
      method <- c("mature", "longitudinal")[j]
      exact <- predictive_probability(tr$interim, d, method)
      mc <- ppos_monte_carlo(tr$interim, d, method, B,
                            seed = seed + 100L * i + j)
      theoretical_mcse <- sqrt(exact$ppos * (1 - exact$ppos) / B)
      tol <- max(4 * theoretical_mcse, 2 / B)
      prob_pass <- abs(mc$ppos - exact$ppos) <= tol
      mean_pass <- abs(mc$predictive_mean - exact$predictive_mean) <=
        max(5 * exact$predictive_sd / sqrt(B), 1e-10)
      # Sample SD of normal draws has asymptotic SE = SD/sqrt(2*(B-1)).
      sd_pass <- abs(mc$predictive_sd - exact$predictive_sd) <=
        max(5 * exact$predictive_sd / sqrt(2 * (B - 1)), 1e-10)
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = sc, method = method, B = B,
        trial_seed = seed + 100L * i, mc_seed = seed + 100L * i + j,
        exact_ppos = exact$ppos, mc_ppos = mc$ppos,
        difference = mc$ppos - exact$ppos, mcse = mc$mcse,
        theoretical_mcse = theoretical_mcse, tolerance = tol,
        exact_mean = exact$predictive_mean, mc_mean = mc$predictive_mean,
        exact_sd = exact$predictive_sd, mc_sd = mc$predictive_sd,
        residual_var = exact$residual_variance,
        parameter_var = exact$parameter_variance,
        ppos_pass = prob_pass, mean_pass = mean_pass, sd_pass = sd_pass)
      posterior_rows[[length(posterior_rows) + 1L]] <- data.frame(
        scenario = sc, method = method, parameter = names(exact$posterior_mean),
        mean = as.numeric(exact$posterior_mean),
        sd = sqrt(diag(exact$posterior_covariance)), row.names = NULL)
    }
  }
  checks <- do.call(rbind, checks)
  comparison <- do.call(rbind, rows)
  posterior <- do.call(rbind, posterior_rows)
  passed <- all(checks$pass) &&
    all(comparison$ppos_pass & comparison$mean_pass & comparison$sd_pass)
  list(passed = passed, checks = checks, comparison = comparison,
       posterior = posterior, example = example)
}

# Run and SAVE Week 2 validation results before implementing pilot/calibration.
run_week2_validation <- function(B = 10000L, output_dir = "week2_results",
                                 seed = 20261228L) {
  out <- validate_ppos(B = B, seed = seed)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(out$checks, file.path(output_dir, "ppos_validation_checks.csv"),
            row.names = FALSE)
  write.csv(out$comparison, file.path(output_dir, "ppos_mc_validation.csv"),
            row.names = FALSE)
  write.csv(out$posterior, file.path(output_dir, "posterior_means.csv"),
            row.names = FALSE)
  d <- out$example$design
  fits <- lapply(c("mature", "longitudinal"), function(method)
    predictive_probability(out$example$interim, d, method))
  example_table <- do.call(rbind, lapply(fits, function(x) data.frame(
    method = x$method, ppos = x$ppos, predictive_mean = x$predictive_mean,
    predictive_sd = x$predictive_sd, critical_difference = x$critical_difference,
    residual_variance = x$residual_variance,
    parameter_variance = x$parameter_variance)))
  write.csv(example_table, file.path(output_dir, "example_ppos.csv"),
            row.names = FALSE)
  write.csv(fits[[1L]]$arm_counts, file.path(output_dir, "example_arm_counts.csv"),
            row.names = FALSE)
  log <- c("Phase II longitudinal trial protocol v1.0 | Week 2 validation",
           paste("Overall pass:", out$passed),
           paste("Validation seed:", seed),
           paste("Posterior predictive draws per method/scenario:", B),
           "", "Deterministic checks:", capture.output(print(out$checks, row.names = FALSE)),
           "", "Analytic versus direct posterior predictive simulation:",
           capture.output(print(out$comparison[, c("scenario", "method", "exact_ppos",
             "mc_ppos", "mcse", "ppos_pass", "mean_pass", "sd_pass")], row.names = FALSE)),
           "", "Example interim PPoS:", capture.output(print(example_table, row.names = FALSE)),
           "", capture.output(sessionInfo()))
  writeLines(log, file.path(output_dir, "week2_validation_log.txt"))
  print(out$checks, row.names = FALSE)
  print(out$comparison[, c("scenario", "method", "exact_ppos", "mc_ppos",
                           "mcse", "ppos_pass", "mean_pass", "sd_pass")],
        row.names = FALSE)
  message("Week 2 validation: ", if (out$passed) "PASS" else "CHECK FAILURE",
          " | Outputs: ", normalizePath(output_dir))
  if (!out$passed) warning("Review failed checks before pilot simulations.")
  invisible(out)
}
