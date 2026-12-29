# Adaptive Phase II protocol v1.0
# Independent calibration, locked-threshold evaluation, and sensitivity.
# Source all four modules and 02_pilot.R, then this driver.
# Execute run_calibration() only after reviewing pilot output.
# Once calibration locks cutoffs, evaluation/sensitivity do not retune them.

# Check actual scenario seed values, not just stage's base seed.
assert_disjoint_seeds <- function(new_manifest, prior_manifest) {
  if (anyDuplicated(new_manifest$scenario_seed))
    stop("A random stream is reused within the new stage.")
  if (length(intersect(new_manifest$scenario_seed, prior_manifest$scenario_seed)))
    stop("A random stream is reused from another stage.")
  invisible(TRUE)
}

planned_manifest <- function(stage, design, scenarios, seed, B) {
  sid <- match(scenarios,scenario_table()$scenario)
  if (!is_whole(seed) || seed<1 || seed>.Machine$integer.max-10000L)
    stop("Invalid seed.")
  data.frame(stage=stage,scenario=scenarios,rho=design$rho,
             scenario_seed=as.integer(seed+1000L*sid),B=B)
}

# One writer used by final and sensitivity evaluation. Reports paired
# loss and method differences with Monte Carlo SEs for transparency.
save_locked_evaluation <- function(bank, thresholds, folder, prefix, ref_check) {
  res <- evaluate_selected(bank,thresholds)
  if (any(res$oc$rejection > res$oc$fixed_rejection+1e-12) ||
      any(res$oc$rejection_loss< -1e-12) ||
      any(abs(res$oc$rejection+res$oc$rejection_loss-
        res$oc$fixed_rejection)>1e-12))
    stop("Adaptive success is not a subset of fixed success.")
  oc <- res$oc
  # 2 pp calibration constraint is checked DESCRIPTIVELY on new trials.
  # Exceeding it is a result, not a coding failure or reason to retune.
  oc$within_2pp_loss <- ifelse(oc$role=="alternative",
                              oc$power_loss<=.02+1e-12,NA)
  # Exact binomial Monte Carlo interval for the paired lost-success rate.
  # This describes simulation uncertainty at a frozen threshold, not
  # uncertainty about the treatment effect in a real clinical trial.
  lower <- upper <- numeric(nrow(oc))
  for(i in seq_len(nrow(oc))) {
    if (oc$cutoff[i] == 0) {
      # No-stop design has structurally zero loss, not a sampled rare event.
      lower[i] <- 0; upper[i] <- 0
    } else {
      k <- as.integer(round(oc$rejection_loss[i]*oc$B[i]))
      ci <- binom.test(k,oc$B[i])$conf.int
      lower[i] <- ci[1]; upper[i] <- ci[2]
    }
  }
  oc$loss_mc95_lower <- lower
  oc$loss_mc95_upper <- upper
  paired <- compare_paired_methods(bank,thresholds)
  manifest <- bank_seed_manifest(bank)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  saveRDS(bank,file.path(folder,paste0(prefix,"_trial_bank.rds")))
  write.csv(oc,file.path(folder,paste0(prefix,"_operating_characteristics.csv")),
            row.names=FALSE)
  write.csv(paired,file.path(folder,paste0(prefix,"_paired_comparison.csv")),
            row.names=FALSE)
  write.csv(summarize_ppos_bank(bank),
            file.path(folder,paste0(prefix,"_ppos_summary.csv")),row.names=FALSE)
  write.csv(ref_check,file.path(folder,paste0(prefix,"_fixed_reference_check.csv")),
            row.names=FALSE)
  write.csv(manifest,file.path(folder,paste0(prefix,"_seed_manifest.csv")),
            row.names=FALSE)
  write.csv(thresholds,file.path(folder,paste0(prefix,"_locked_cutoffs.csv")),
            row.names=FALSE)
  # Save trial-level decisions explicitly (auditable; one row per trial/method).
  saveRDS(res$decisions,file.path(folder,paste0(prefix,"_decisions.rds")))
  list(oc=oc,paired=paired,reference=ref_check,manifest=manifest)
}

run_calibration <- function(B=3000L,pilot_dir="week3_pilot",
                            output_dir="week3_calibration",
                            seed=20280001L,progress=TRUE) {
  if(!is_whole(B)||B<2000L||B>3000L)
    stop("Protocol calibration uses 2000--3000 trials per scenario.")
  path <- file.path(pilot_dir,"pilot_status.rds")
  if(!file.exists(path)) stop("Complete and review the pilot first.")
  pilot <- readRDS(path)
  design <- trial_design()
  if(!identical(pilot$protocol,"v1.0")||!isTRUE(pilot$passed)||
     !identical(pilot$design,design)||!identical(pilot$stage,"pilot"))
    stop("Pilot status/design invalid; review before calibration.")
  lock <- file.path(output_dir,"frozen_calibration.rds")
  if(file.exists(lock)) stop("Cutoffs already frozen here; do not overwrite.")
  scenarios <- scenario_table()$scenario
  assert_disjoint_seeds(planned_manifest("calibration",design,scenarios,seed,B),
                        pilot$manifest)
  bank <- simulate_design_bank(B,design,scenarios,seed,"calibration",progress)
  grid <- evaluate_cutoff_grid(bank)
  stopifnot(validate_oc_grid(grid))
  ref <- check_fixed_bank(bank,design)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(ref,file.path(output_dir,"calibration_fixed_reference_check.csv"),
            row.names=FALSE)
  if(!all(ref$reference_pass))
    stop("Calibration fixed-reference check needs review; no cutoff frozen.")
  sel <- select_cutoffs(grid,.02)
  thresholds <- sel$selected[,c("method","cutoff"),drop=FALSE]
  manifest <- bank_seed_manifest(bank)
  stopifnot(all(sel$selected$eligible))
  assert_disjoint_seeds(manifest,pilot$manifest)
  # Store the complete calibration decisions for audit; only the two
  # selected cutoffs are passed forward to final evaluation.
  frozen <- list(protocol="v1.0",stage="calibration",design=design,
                 thresholds=thresholds,selection=sel$selected,
                 grid=oc_cutoff_grid(),max_power_loss=.02,
                 pilot_manifest=pilot$manifest,manifest=manifest,
                 B=B,seed=seed,frozen_at=format(Sys.time(),tz="UTC",usetz=TRUE))
  saveRDS(bank,file.path(output_dir,"calibration_trial_bank.rds"))
  write.csv(grid,file.path(output_dir,"calibration_cutoff_grid.csv"),row.names=FALSE)
  write.csv(sel$candidates,file.path(output_dir,"calibration_candidates.csv"),row.names=FALSE)
  write.csv(sel$selected,file.path(output_dir,"calibrated_thresholds.csv"),row.names=FALSE)
  write.csv(manifest,file.path(output_dir,"calibration_seed_manifest.csv"),row.names=FALSE)
  writeLines(c("Phase II protocol v1.0 | Independent calibration",
    paste("Frozen at:",frozen$frozen_at),paste("Trials per scenario:",B),
    "Rule: minimize null expected enrollment subject to <=0.02 loss under BOTH alternatives.",
    "Tie: smaller cutoff; fallback: zero.",
    "",capture.output(print(sel$selected,row.names=FALSE)),
    "",capture.output(sessionInfo())),
    file.path(output_dir,"calibration_log.txt"))
  # Last operation: freeze only after all calibration outputs were written.
  saveRDS(frozen,lock)
  message("Calibration complete; thresholds frozen: ",normalizePath(lock))
  print(thresholds,row.names=FALSE)
  invisible(frozen)
}

read_calibration_lock <- function(calibration_dir) {
  file <- file.path(calibration_dir,"frozen_calibration.rds")
  if(!file.exists(file)) stop("Frozen calibration file not found.")
  x <- readRDS(file)
  if(!identical(x$protocol,"v1.0")||!identical(x$stage,"calibration")||
     !identical(x$design,trial_design())||
     !identical(x$grid,oc_cutoff_grid())||!identical(x$max_power_loss,.02)||
     nrow(x$thresholds)!=2L||!setequal(x$thresholds$method,oc_methods())||
     anyDuplicated(x$thresholds$method)||
     any(!x$thresholds$cutoff %in% oc_cutoff_grid())||
     !identical(x$thresholds,x$selection[,c("method","cutoff"),drop=FALSE])||
     !all(x$selection$eligible) ||
     any(x$selection$gradual_power_loss>.02+1e-12) ||
     any(x$selection$delayed_power_loss>.02+1e-12))
    stop("Invalid or modified calibration lock.")
  x
}

run_final_evaluation <- function(B=5000L,calibration_dir="week3_calibration",
                                 output_dir="week3_final",
                                 seed=20290001L,progress=TRUE) {
  if(!is_whole(B)||B<5000L||B>10000L)
    stop("Protocol final evaluation uses 5000--10000 trials per scenario.")
  status <- file.path(output_dir,"final_evaluation_status.rds")
  if(file.exists(status)) stop("Final results already exist; do not overwrite.")
  frozen <- read_calibration_lock(calibration_dir)
  design <- frozen$design
  prior <- rbind(frozen$pilot_manifest,frozen$manifest)
  scenarios <- scenario_table()$scenario
  assert_disjoint_seeds(planned_manifest("final",design,scenarios,seed,B),prior)
  bank <- simulate_design_bank(B,design,scenarios,seed,"final",progress)
  ref <- check_fixed_bank(bank,design)
  res <- save_locked_evaluation(bank,frozen$thresholds,output_dir,"final",ref)
  assert_disjoint_seeds(res$manifest,prior)
  passed <- all(ref$reference_pass)
  writeLines(c("Phase II protocol v1.0 | Independent final evaluation",
    paste("Fixed reference checks:",passed),
    "Thresholds frozen before simulation; NO retuning.",
    "",capture.output(print(frozen$thresholds,row.names=FALSE)),
    "",capture.output(print(res$oc[,c("scenario","method","cutoff","rejection",
      "rejection_mcse","power_loss","futility_rate","expected_n",
      "expected_duration","within_2pp_loss")],row.names=FALSE)),
    "", "Paired longitudinal minus mature comparison:",
    capture.output(print(res$paired,row.names=FALSE)),
    "",capture.output(sessionInfo())),file.path(output_dir,"final_evaluation_log.txt"))
  saveRDS(list(protocol="v1.0",stage="final",passed=passed,
               thresholds=frozen$thresholds,design=design,manifest=res$manifest,
               calibration_manifest=frozen$manifest,seed=seed,B=B),status)
  if(!passed) warning("Review fixed-reference check; do not tune cutoffs using final results.")
  message("Final evaluation saved: ",normalizePath(output_dir))
  invisible(res)
}

# Sensitivity: rho=0.3 and rho=0.9, global null and delayed effect only.
# Both TRUE covariance and known working covariance are set to the new rho.
# This is not a covariance misspecification test. Use the locked BASE
# thresholds unchanged to assess transportability to altered correlations.
run_sensitivity_evaluation <- function(B=5000L,
      calibration_dir="week3_calibration",final_dir="week3_final",
      output_dir="week3_sensitivity",seed_low=20300001L,seed_high=20310001L,
      progress=TRUE) {
  if(!is_whole(B)||B<5000L||B>10000L)
    stop("Sensitivity uses 5000--10000 trials per scenario/correlation.")
  status <- file.path(output_dir,"sensitivity_status.rds")
  if(file.exists(status)) stop("Sensitivity results already exist.")
  frozen <- read_calibration_lock(calibration_dir)
  fpath <- file.path(final_dir,"final_evaluation_status.rds")
  if(!file.exists(fpath)) stop("Run and review the main final evaluation first.")
  final <- readRDS(fpath)
  if(!identical(final$thresholds,frozen$thresholds)||
     !identical(final$calibration_manifest,frozen$manifest)||
     !identical(final$design,frozen$design)||!isTRUE(final$passed))
    stop("Final status inconsistent with calibration or needs review.")
  prior <- rbind(frozen$pilot_manifest,frozen$manifest,final$manifest)
  ro <- c(.3,.9); seeds <- c(seed_low,seed_high)
  scenarios <- c("global_null","delayed")
  # Plan all seeds in advance to detect overlap before simulation.
  plan <- do.call(rbind,lapply(seq_along(ro),function(j)
    planned_manifest("sensitivity",trial_design(rho=ro[j]),scenarios,seeds[j],B)))
  assert_disjoint_seeds(plan,prior)
  banks <- refs <- vector("list",2)
  for(j in seq_along(ro)) {
    d <- trial_design(rho=ro[j])
    banks[[j]] <- simulate_design_bank(B,d,scenarios,seeds[j],"sensitivity",progress)
    refs[[j]] <- check_fixed_bank(banks[[j]],d)
  }
  bank <- do.call(rbind,banks); rownames(bank)<-NULL
  ref <- do.call(rbind,refs); rownames(ref)<-NULL
  res <- save_locked_evaluation(bank,frozen$thresholds,output_dir,"sensitivity",ref)
  assert_disjoint_seeds(res$manifest,prior)
  passed <- all(ref$reference_pass)
  writeLines(c("Phase II protocol v1.0 | Correlation sensitivity",
    paste("Fixed reference checks:",passed),
    "Known true and working covariance varied together; locked base cutoffs.",
    "",capture.output(print(frozen$thresholds,row.names=FALSE)),
    "",capture.output(print(res$oc[,c("rho","scenario","method","cutoff",
      "rejection","power_loss","futility_rate","expected_n",
      "expected_duration","within_2pp_loss")],row.names=FALSE)),
    "",capture.output(sessionInfo())),file.path(output_dir,"sensitivity_log.txt"))
  saveRDS(list(protocol="v1.0",stage="sensitivity",passed=passed,
       thresholds=frozen$thresholds,manifest=res$manifest,B=B), status)
  if(!passed) warning("Review sensitivity fixed-reference check.")
  message("Sensitivity saved: ",normalizePath(output_dir))
  invisible(res)
}
