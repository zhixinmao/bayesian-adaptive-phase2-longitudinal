# Adaptive Phase II longitudinal trial | protocol v1.0 
# Module 4: paired trial simulation, futility decisions, and operating
# characteristics. Source after simulate_trial.R, final_analysis.R,
# and predictive_probability.R. Base R only.
#
# One full hypothetical trial is generated per replicate. The two PPoS
# methods see the SAME observed interim data. The full trial is used
# subsequently to determine the counterfactual fixed-design success.
# Stopped trials NEVER declare efficacy; already randomized patients
# finish their 24-week visit. No efficacy stopping or sample size change.

oc_methods <- function() c("mature", "longitudinal")
oc_cutoff_grid <- function() round(seq(0, 0.30, by = 0.05), 2)

# One row per simulated trial, with both PPoS values and the common final test.
# No stopping threshold is applied yet. This reusable bank lets us search
# thresholds without regenerating trials (common random numbers).
evaluate_trial <- function(trial, design = trial$design) {
  fm <- predictive_probability(trial$interim, design, "mature")
  fl <- predictive_probability(trial$interim, design, "longitudinal")
  final <- final_analysis(trial$full_data, design)
  # Calendar follow-up ends 24 weeks after the last enrolled patient.
  n_interim <- nrow(trial$interim$patients)
  last_enrollment <- max(trial$interim$patients$enroll_week)
  stop_duration <- last_enrollment + design$endpoint
  stopifnot(n_interim == design$interim_n,
            abs(stop_duration - design$interim_time - design$endpoint) < 1e-8)
  data.frame(
    ppos_mature = fm$ppos, ppos_longitudinal = fl$ppos,
    predictive_mean_mature = fm$predictive_mean,
    predictive_mean_longitudinal = fl$predictive_mean,
    predictive_sd_mature = fm$predictive_sd,
    predictive_sd_longitudinal = fl$predictive_sd,
    final_estimate = final$estimate, final_p_value = final$p_value,
    fixed_success = final$success, n_total = design$n_total,
    n_interim = n_interim, fixed_duration = design$fixed_duration,
    stop_duration = stop_duration
  )
}

# Independent streams across scenarios and stages. Each stage's seed is
# assigned explicitly in its driver; scenario j uses seed + 1000*j.
# Within each scenario a single stream generates all complete trials.
simulate_design_bank <- function(B = 500L, design = trial_design(),
                                 scenarios = scenario_table()$scenario,
                                 seed = 20270001L, stage = "pilot",
                                 progress = TRUE) {
  if (!is_whole(B) || B < 2L) stop("B must be an integer >= 2.")
  if (!is_whole(seed) || seed < 1 || seed > .Machine$integer.max - 10000L)
    stop("Invalid seed.")
  if (!is.character(stage) || length(stage) != 1L || is.na(stage) ||
      !nzchar(stage)) stop("Invalid stage.")
  sc_table <- scenario_table()
  if (!length(scenarios) || anyNA(scenarios) || anyDuplicated(scenarios) ||
      !all(scenarios %in% sc_table$scenario)) stop("Invalid scenarios.")
  all_scenarios <- vector("list", length(scenarios))
  for (j in seq_along(scenarios)) {
    sc <- scenarios[j]
    # Use fixed index in canonical scenario table, not order of subset.
    sid <- match(sc, sc_table$scenario)
    scenario_seed <- as.integer(seed + 1000L * sid)
    set.seed(scenario_seed)
    rows <- vector("list", B)
    t0 <- proc.time()[["elapsed"]]
    for (b in seq_len(B)) {
      tr <- simulate_trial(scenario = sc, design = design)
      rows[[b]] <- evaluate_trial(tr, design)
      if (progress && (b %% max(1L, floor(B / 5L)) == 0L || b == B))
        message(stage, " | rho=", design$rho, " | ", sc, " | ", b, "/", B)
    }
    z <- do.call(rbind, rows)
    meta <- data.frame(stage = stage, scenario = sc,
      role = sc_table$role[sid], true_delta = sc_table$week24[sid],
      rho = design$rho, scenario_seed = scenario_seed,
      replicate = seq_len(B), stringsAsFactors = FALSE)
    all_scenarios[[j]] <- cbind(meta, z)
    if (progress) message("  elapsed seconds: ",
                          round(proc.time()[["elapsed"]] - t0, 1))
  }
  bank <- do.call(rbind, all_scenarios)
  rownames(bank) <- NULL
  validate_design_bank(bank)
  bank
}

validate_design_bank <- function(bank) {
  required <- c("stage", "scenario", "role", "true_delta", "rho",
                "scenario_seed", "replicate", "ppos_mature", "ppos_longitudinal",
                "predictive_mean_mature", "predictive_mean_longitudinal",
                "predictive_sd_mature", "predictive_sd_longitudinal",
                "final_estimate", "final_p_value", "fixed_success", "n_total",
                "n_interim", "fixed_duration", "stop_duration")
  if (!is.data.frame(bank) || nrow(bank) < 2 ||
      !all(required %in% names(bank)) || anyNA(bank[required]))
    stop("Invalid trial bank or missing values.")
  numeric_cols <- setdiff(required, c("stage","scenario","role","fixed_success"))
  if (any(!vapply(bank[numeric_cols], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(bank[numeric_cols]))))
    stop("Invalid numeric bank values.")
  prob <- c(bank$ppos_mature, bank$ppos_longitudinal, bank$final_p_value)
  if (any(prob < 0 | prob > 1) || !is.logical(bank$fixed_success) ||
      any(bank$predictive_sd_mature < 0 | bank$predictive_sd_longitudinal < 0) ||
      any(bank$n_interim <= 0 | bank$n_interim > bank$n_total) ||
      any(bank$stop_duration > bank$fixed_duration + 1e-9))
    stop("Invalid probability, success indicator, or trial size/duration.")
  sc <- scenario_table()
  idx <- match(bank$scenario, sc$scenario)
  if (anyNA(idx) || any(bank$role != sc$role[idx]) ||
      any(abs(bank$true_delta - sc$week24[idx]) > 1e-12))
    stop("Scenario metadata inconsistent with protocol.")
  if (anyDuplicated(bank[c("stage", "scenario", "rho",
                            "scenario_seed", "replicate")]))
    stop("Duplicate simulated trial IDs.")
  invisible(TRUE)
}

# Apply one method/cutoff to the bank, retaining paired outcomes.
# PPoS < cutoff (STRICT inequality); equality continues. cutoff=0 means
# no stopping. Under futility stop, final_success is always FALSE.
apply_futility_rule <- function(bank, method = c("fixed", "mature", "longitudinal"),
                                cutoff = 0) {
  method <- match.arg(method)
  validate_design_bank(bank)
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) ||
      cutoff < 0 || cutoff > 1) stop("cutoff must be between 0 and 1.")
  if (method == "fixed" && cutoff != 0) stop("Fixed design uses cutoff=0.")
  ppos <- if (method == "fixed") rep(NA_real_, nrow(bank)) else
    bank[[paste0("ppos_", method)]]
  stop_futility <- if (method == "fixed") rep(FALSE, nrow(bank)) else ppos < cutoff
  final_success <- bank$fixed_success & !stop_futility
  n_randomized <- ifelse(stop_futility, bank$n_interim, bank$n_total)
  duration <- ifelse(stop_futility, bank$stop_duration, bank$fixed_duration)
  data.frame(bank[c("stage", "scenario", "role", "true_delta", "rho",
                    "scenario_seed", "replicate", "fixed_success")],
    method = method, cutoff = cutoff, ppos = ppos,
    stop_futility = stop_futility, final_success = final_success,
    lost_success = bank$fixed_success & stop_futility,
    n_randomized = n_randomized, duration = duration,
    enrollment_saved = bank$n_total - n_randomized,
    weeks_saved = pmax(0, bank$fixed_duration - duration),
    stringsAsFactors = FALSE)
}

# Empirical MC standard error for a mean of independent replicates.
# For paired contrasts, pass the within-trial difference, NOT separate SEs.
oc_mean_se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
oc_binary_se <- function(x) {
  p <- mean(x)
  sqrt(p * (1-p) / length(x))
}

# Summarize a single set of decisions. Groups are scenario/stage/rho;
# never pool independent settings into one operating characteristic.
summarize_operating_characteristics <- function(decisions) {
  groups <- split(seq_len(nrow(decisions)),
                  interaction(decisions$stage, decisions$scenario,
                              decisions$rho, decisions$method, decisions$cutoff,
                              drop = TRUE))
  out <- lapply(groups, function(i) {
    z <- decisions[i, , drop = FALSE]
    B <- nrow(z)
    p <- mean(z$final_success)
    ref <- mean(z$fixed_success)
    loss <- as.integer(z$fixed_success) - as.integer(z$final_success)
    stopifnot(all(loss >= 0), all(loss == as.integer(z$lost_success)))
    data.frame(stage = z$stage[1], scenario = z$scenario[1],
      role = z$role[1], true_delta = z$true_delta[1], rho = z$rho[1],
      method = z$method[1], cutoff = z$cutoff[1], B = B,
      rejection = p, rejection_mcse = oc_binary_se(z$final_success),
      fixed_rejection = ref, fixed_rejection_mcse = oc_binary_se(z$fixed_success),
      # Under alternatives this is power loss; under final null this is
      # reduction in rejection probability, not loss of statistical power.
      rejection_loss = mean(loss), loss_mcse = oc_mean_se(loss),
      power_loss = if (z$role[1] == "alternative") mean(loss) else NA_real_,
      futility_rate = mean(z$stop_futility),
      futility_mcse = oc_binary_se(z$stop_futility),
      incorrect_futility = if (z$role[1] == "alternative")
        mean(z$stop_futility) else NA_real_,
      # Subset of early stops that would otherwise have formally succeeded.
      # Unconditional probability, clearly distinct from all incorrect stops.
      lost_final_success_rate = mean(z$lost_success),
      expected_n = mean(z$n_randomized), expected_n_mcse = oc_mean_se(z$n_randomized),
      mean_enrollment_saved = mean(z$enrollment_saved),
      enrollment_saved_mcse = oc_mean_se(z$enrollment_saved),
      expected_duration = mean(z$duration), duration_mcse = oc_mean_se(z$duration),
      mean_weeks_saved = mean(z$weeks_saved), weeks_saved_mcse = oc_mean_se(z$weeks_saved),
      stringsAsFactors = FALSE)
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans
}

# Include fixed reference and both methods over a predeclared cutoff grid.
# The trial bank and PPoS values are reused for every threshold.
evaluate_cutoff_grid <- function(bank, cutoffs = oc_cutoff_grid()) {
  validate_design_bank(bank)
  if (!is.numeric(cutoffs) || !length(cutoffs) || any(!is.finite(cutoffs)) ||
      any(cutoffs < 0 | cutoffs > 1) || anyDuplicated(cutoffs))
    stop("Invalid threshold grid.")
  tbl <- list(summarize_operating_characteristics(
    apply_futility_rule(bank, "fixed", 0)))
  for (method in oc_methods()) {
    for (c0 in sort(cutoffs)) {
      tbl[[length(tbl) + 1L]] <- summarize_operating_characteristics(
        apply_futility_rule(bank, method, c0))
    }
  }
  out <- do.call(rbind, tbl)
  rownames(out) <- NULL
  out
}

# Select thresholds according to protocol v1.0:
# for EACH method, among grid cutoffs with <=2 percentage points of power
# loss in BOTH effect scenarios, minimize mean enrollment under global null.
# Tie: smaller cutoff. c=0 is always feasible/no-stopping fallback.
# This helper is also usable for an EXPLORATORY pilot; only a separate
# calibration bank may yield frozen thresholds (see driver).
select_cutoffs <- function(grid, max_power_loss = 0.02) {
  if (!is.numeric(max_power_loss) || length(max_power_loss) != 1L ||
      !is.finite(max_power_loss) || max_power_loss < 0 || max_power_loss > 1)
    stop("Invalid maximum power loss.")
  if (length(unique(grid$stage)) != 1L || length(unique(grid$rho)) != 1L)
    stop("Calibration requires one stage and one correlation setting.")
  if (!all(scenario_table()$scenario %in% grid$scenario))
    stop("All four scenarios required for this calibration grid.")
  details <- list()
  selected <- list()
  for (method in oc_methods()) {
    x <- grid[grid$method == method, , drop = FALSE]
    for (c0 in sort(unique(x$cutoff))) {
      z <- x[x$cutoff == c0, , drop = FALSE]
      if (nrow(z) != 4L || anyDuplicated(z$scenario))
        stop("Exactly one row per scenario required at each cutoff.")
      null <- z[z$scenario == "global_null", ]
      grad <- z[z$scenario == "gradual", ]
      delay <- z[z$scenario == "delayed", ]
      trans <- z[z$scenario == "transient", ]
      eligible <- grad$power_loss <= max_power_loss + 1e-12 &
        delay$power_loss <= max_power_loss + 1e-12
      details[[length(details) + 1L]] <- data.frame(
        stage = unique(grid$stage), rho = unique(grid$rho),
        method = method, cutoff = c0, max_power_loss = max_power_loss,
        eligible = eligible, gradual_power_loss = grad$power_loss,
        delayed_power_loss = delay$power_loss,
        null_expected_n = null$expected_n, null_mean_saved = null$mean_enrollment_saved,
        null_futility = null$futility_rate, transient_futility = trans$futility_rate,
        stringsAsFactors = FALSE)
    }
    cand <- do.call(rbind, details)
    cand <- cand[cand$method == method & cand$eligible, , drop = FALSE]
    if (!any(cand$cutoff == 0)) stop("Zero cutoff must be feasible.")
    # Equal expected enrollment implies equal stop counts; tie on smaller cutoff.
    cand <- cand[order(cand$null_expected_n, cand$cutoff), , drop = FALSE]
    selected[[method]] <- cand[1L, , drop = FALSE]
  }
  result <- do.call(rbind, selected)
  rownames(result) <- NULL
  detail <- do.call(rbind, details)
  rownames(detail) <- NULL
  list(selected = result, candidates = detail)
}

# Evaluate both methods at their separately selected cutoffs AND the fixed
# reference on exactly the same bank. Cutoffs must be locked before final eval.
evaluate_selected <- function(bank, thresholds) {
  if (!is.data.frame(thresholds) ||
      !all(c("method", "cutoff") %in% names(thresholds)) ||
      nrow(thresholds) != 2L || !setequal(thresholds$method, oc_methods()) ||
      anyDuplicated(thresholds$method)) stop("Need one threshold per PPoS method.")
  all <- list(apply_futility_rule(bank, "fixed", 0))
  for (method in oc_methods())
    all[[length(all)+1L]] <- apply_futility_rule(bank, method,
      thresholds$cutoff[thresholds$method == method])
  decisions <- do.call(rbind, all)
  list(decisions = decisions,
       oc = summarize_operating_characteristics(decisions))
}

# Paired differences: longitudinal minus mature. Negative difference in N
# or calendar duration favors longitudinal; positive rejection difference
# means greater rejection/power; interpretation depends on scenario role.
compare_paired_methods <- function(bank, thresholds) {
  m <- apply_futility_rule(bank, "mature", thresholds$cutoff[
    thresholds$method == "mature"])
  l <- apply_futility_rule(bank, "longitudinal", thresholds$cutoff[
    thresholds$method == "longitudinal"])
  groups <- split(seq_len(nrow(bank)),
                  interaction(bank$stage, bank$scenario, bank$rho, drop = TRUE))
  out <- lapply(groups, function(i) {
    z <- bank[i, , drop = FALSE]
    dr <- as.integer(l$final_success[i]) - as.integer(m$final_success[i])
    ds <- as.integer(l$stop_futility[i]) - as.integer(m$stop_futility[i])
    dn <- l$n_randomized[i] - m$n_randomized[i]
    dt <- l$duration[i] - m$duration[i]
    data.frame(stage=z$stage[1], scenario=z$scenario[1], role=z$role[1],
      rho=z$rho[1], B=length(i), cutoff_mature=m$cutoff[1],
      cutoff_longitudinal=l$cutoff[1],
      rejection_diff=mean(dr), rejection_diff_mcse=oc_mean_se(dr),
      futility_diff=mean(ds), futility_diff_mcse=oc_mean_se(ds),
      enrollment_diff=mean(dn), enrollment_diff_mcse=oc_mean_se(dn),
      duration_diff=mean(dt), duration_diff_mcse=oc_mean_se(dt),
      stop_disagreement=mean(ds != 0),
      longitudinal_only_stops=mean(ds == 1), mature_only_stops=mean(ds == -1))
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL; ans
}

# Descriptive prediction diagnostics for the pilot, distinct from power.
# Brier score uses the full hypothetical trial success only to assess
# retrospective prediction quality under each simulated scenario.
summarize_ppos_bank <- function(bank) {
  groups <- split(seq_len(nrow(bank)),
                  interaction(bank$stage, bank$scenario, bank$rho, drop = TRUE))
  out <- lapply(groups, function(i) {
    z <- bank[i, , drop = FALSE]
    d <- z$ppos_longitudinal - z$ppos_mature
    s <- as.integer(z$fixed_success)
    data.frame(stage=z$stage[1], scenario=z$scenario[1], rho=z$rho[1],
      B=nrow(z), mean_ppos_mature=mean(z$ppos_mature),
      mean_ppos_longitudinal=mean(z$ppos_longitudinal),
      mean_ppos_difference=mean(d), mean_ppos_difference_mcse=oc_mean_se(d),
      mean_absolute_ppos_difference=mean(abs(d)),
      mean_predictive_sd_mature=mean(z$predictive_sd_mature),
      mean_predictive_sd_longitudinal=mean(z$predictive_sd_longitudinal),
      brier_mature=mean((z$ppos_mature-s)^2),
      brier_longitudinal=mean((z$ppos_longitudinal-s)^2))
  })
  ans <- do.call(rbind,out); rownames(ans)<-NULL; ans
}

# Grid invariants. With increasing futility cutoff, stop probability cannot
# decrease; rejection and enrollment cannot increase. At cutoff zero the
# adaptive designs must match the fixed reference exactly.
validate_oc_grid <- function(grid) {
  fixed <- grid[grid$method == "fixed", , drop = FALSE]
  stopifnot(nrow(fixed) > 0L, all(grid$rejection <= grid$fixed_rejection + 1e-12),
            all(grid$rejection_loss >= -1e-12),
            all(abs(grid$rejection + grid$rejection_loss -
                      grid$fixed_rejection) < 1e-12),
            all(abs(grid$lost_final_success_rate - grid$rejection_loss) < 1e-12))
  key <- interaction(grid$stage, grid$scenario, grid$rho, grid$method, drop=TRUE)
  for (i in split(seq_len(nrow(grid)), key)) {
    z <- grid[i, , drop = FALSE]
    z <- z[order(z$cutoff), , drop = FALSE]
    stopifnot(all(diff(z$futility_rate) >= -1e-12),
              all(diff(z$rejection) <= 1e-12),
              all(diff(z$expected_n) <= 1e-12),
              all(diff(z$expected_duration) <= 1e-12))
    zero <- z[z$cutoff == 0, , drop = FALSE]
    if (nrow(zero)) stopifnot(all(zero$futility_rate == 0),
      all(zero$rejection_loss == 0), all(zero$mean_enrollment_saved == 0),
      all(zero$mean_weeks_saved == 0))
  }
  TRUE
}

# Hand-built bank demonstrates the strict boundary, no-futility reference,
# stopping vs loss of success, and paired arithmetic.
validate_evaluation <- function() {
  x <- data.frame(stage="debug", scenario="gradual", role="alternative",
    true_delta=.4, rho=.6, scenario_seed=1L, replicate=1:4,
    ppos_mature=c(.10,.20,.19,.8), ppos_longitudinal=c(.25,.05,.19,.9),
    predictive_mean_mature=0, predictive_mean_longitudinal=0,
    predictive_sd_mature=.2, predictive_sd_longitudinal=.19,
    final_estimate=c(.4,.4,-.1,.5), final_p_value=c(.01,.01,.7,.001),
    fixed_success=c(TRUE,TRUE,FALSE,TRUE),
    n_total=200L, n_interim=132L, fixed_duration=90,
    stop_duration=67+1/3)
  a <- apply_futility_rule(x,"mature",.20)
  stopifnot(identical(a$stop_futility,c(TRUE,FALSE,TRUE,FALSE)),
            identical(a$final_success,c(FALSE,TRUE,FALSE,TRUE)),
            mean(a$stop_futility)==.5, mean(a$lost_success)==.25,
            mean(a$n_randomized)==166)
  oc <- summarize_operating_characteristics(a)
  stopifnot(oc$rejection==.5, oc$fixed_rejection==.75,
            oc$power_loss==.25, oc$incorrect_futility==.5,
            abs(oc$expected_duration-(90+67+1/3)/2)<1e-9)
  grid <- evaluate_cutoff_grid(x)
  stopifnot(validate_oc_grid(grid))
  # At a zero cutoff all 4 hypothetical trials continue.
  m0 <- apply_futility_rule(x,"mature",0)
  stopifnot(identical(m0$final_success,x$fixed_success),
            all(m0$n_randomized==200), all(!m0$stop_futility))
  # Four scenario bank to test cutoff selection: null can stop, alternative
  # would lose power at c=.2, so .15 is the last usable threshold here;
  # choose .15 even when larger infeasible alternatives save more enrollment.
  toy <- do.call(rbind, lapply(seq_len(nrow(scenario_table())), function(j) {
    s <- scenario_table()[j,]
    y <- x
    y$scenario <- s$scenario
    y$role <- s$role
    y$true_delta <- s$week24
    y$scenario_seed <- j
    y$fixed_success <- if (s$role=="alternative") rep(TRUE,4) else rep(FALSE,4)
    y$ppos_mature <- y$ppos_longitudinal <- if (s$role=="alternative")
      rep(.15,4) else c(.05,.10,.22,.8)
    y
  }))
  sel <- select_cutoffs(evaluate_cutoff_grid(toy))$selected
  stopifnot(all(abs(sel$cutoff-.15)<1e-12), all(sel$eligible))
  TRUE
}

# Useful diagnostic: compare the simulated fixed reference to normal theory.
# A tolerance based on 4 theoretical MCSE is a sanity check, not a hypothesis
# test that must be tuned until passing.
check_fixed_bank <- function(bank, design) {
  z <- summarize_operating_characteristics(apply_futility_rule(bank,"fixed",0))
  z$analytic <- fixed_rejection_probability(z$true_delta, design)
  z$reference_diff <- z$rejection-z$analytic
  z$tolerance <- pmax(4*sqrt(z$analytic*(1-z$analytic)/z$B),1/z$B)
  z$reference_pass <- abs(z$reference_diff)<=z$tolerance
  z[c("stage","scenario","rho","B","rejection","analytic",
      "reference_diff","tolerance","reference_pass")]
}

# Retain explicit seed provenance from the bank.
bank_seed_manifest <- function(bank) {
  z <- aggregate(replicate ~ stage + scenario + rho + scenario_seed,
                 data=bank, FUN=length)
  names(z)[names(z)=="replicate"] <- "B"
  z
}
