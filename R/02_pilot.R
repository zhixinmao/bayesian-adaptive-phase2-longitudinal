# Adaptive Phase II protocol v1.0
# Pilot driver: source the four preceding modules, THEN this one.
# Run run_pilot() explicitly; no work occurs on source().
# Review pilot output before locking thresholds. Pilot is NOT calibration.

# Base R diagnostic figures (no extra packages).
plot_pilot_tradeoff <- function(candidates, file) {
  png(file, width=1100, height=760, res=140)
  on.exit(dev.off(), add=TRUE)
  cols <- c(mature="#65758B", longitudinal="#1665AB")
  loss <- pmax(candidates$gradual_power_loss, candidates$delayed_power_loss)
  xr <- range(c(0, .02, loss)); if (diff(xr)==0) xr <- c(0,.03)
  yr <- range(candidates$null_expected_n)
  if (diff(yr)==0) yr <- yr+c(-1,1)
  plot(100*xr, yr, type="n", xlab="Worst power loss across alternatives (percentage points)",
       ylab="Mean number randomized under global null",
       main="Pilot: power protection versus enrollment")
  abline(v=2, lty=2, col="#B45309")
  for (method in oc_methods()) {
    z <- candidates[candidates$method==method,]
    z <- z[order(z$cutoff),]
    x <- 100*pmax(z$gradual_power_loss,z$delayed_power_loss)
    lines(x,z$null_expected_n,type="o",pch=19,col=cols[method],lwd=2)
    # Threshold grid labels, offset slightly above or below by method.
    text(x,z$null_expected_n,labels=sprintf("%.2f",z$cutoff),
         pos=if(method=="mature") 3 else 1,cex=.7,col=cols[method])
  }
  legend("topright",legend=c("Mature-only","Longitudinal","2 pp constraint"),
         col=c(cols,"#B45309"),lty=c(1,1,2),pch=c(19,19,NA),bty="n")
}

plot_pilot_ppos <- function(bank, file) {
  png(file,width=1100,height=1000,res=140)
  on.exit(dev.off(),add=TRUE)
  old <- par(mfrow=c(2,2),mar=c(4,4,3,1))
  on.exit(par(old),add=TRUE,after=FALSE)
  for (sc in scenario_table()$scenario) {
    z <- bank[bank$scenario==sc,]
    plot(z$ppos_mature,z$ppos_longitudinal,xlim=c(0,1),ylim=c(0,1),
         xlab="Mature-only PPoS",ylab="Longitudinal PPoS",main=sc,
         pch=16,cex=.65,col=adjustcolor("#1665AB",alpha.f=.45))
    abline(a=0,b=1,lty=2,col="#64748B")
  }
}

run_pilot <- function(B=500L, output_dir="week3_pilot", seed=20270001L,
                      progress=TRUE) {
  if (!is_whole(B) || B<300L || B>500L) stop("Protocol pilot uses 300--500 trials per scenario.")
  if (file.exists(file.path(output_dir,"pilot_status.rds")))
    stop("Pilot result already exists; use a new output directory to retain provenance.")
  design <- trial_design()
  stopifnot(validate_evaluation())
  t0 <- proc.time()[["elapsed"]]
  bank <- simulate_design_bank(B=B,design=design,seed=seed,stage="pilot",
                               progress=progress)
  grid <- evaluate_cutoff_grid(bank)
  grid_ok <- validate_oc_grid(grid)
  ref <- check_fixed_bank(bank,design)
  pred <- summarize_ppos_bank(bank)
  candidates <- select_cutoffs(grid, max_power_loss=.02)
  # Illustrative same-cutoff comparison at 0.20, not a recommended threshold.
  common <- data.frame(method=oc_methods(),cutoff=.20)
  at20 <- evaluate_selected(bank,common)$oc
  paired20 <- compare_paired_methods(bank,common)
  manifest <- bank_seed_manifest(bank)
  passed <- isTRUE(grid_ok) && all(ref$reference_pass)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  saveRDS(bank,file.path(output_dir,"pilot_trial_bank.rds"))
  write.csv(grid,file.path(output_dir,"pilot_cutoff_grid.csv"),row.names=FALSE)
  write.csv(candidates$candidates,file.path(output_dir,"pilot_tradeoff_candidates.csv"),
            row.names=FALSE)
  write.csv(candidates$selected,file.path(output_dir,"pilot_exploratory_candidates.csv"),
            row.names=FALSE)
  write.csv(pred,file.path(output_dir,"pilot_ppos_summary.csv"),row.names=FALSE)
  write.csv(at20,file.path(output_dir,"pilot_oc_at_020.csv"),row.names=FALSE)
  write.csv(paired20,file.path(output_dir,"pilot_paired_at_020.csv"),row.names=FALSE)
  write.csv(ref,file.path(output_dir,"pilot_fixed_reference_check.csv"),row.names=FALSE)
  write.csv(manifest,file.path(output_dir,"pilot_seed_manifest.csv"),row.names=FALSE)
  plot_pilot_tradeoff(candidates$candidates,file.path(output_dir,"pilot_tradeoff.png"))
  plot_pilot_ppos(bank,file.path(output_dir,"pilot_ppos_scatter.png"))
  log <- c("Phase II protocol v1.0 | Exploratory pilot (NOT calibration)",
           paste("Overall pilot checks passed:",passed),
           paste("Deterministic decision checks:",TRUE),
           paste("Grid invariants:",grid_ok),
           paste("Trials per scenario:",B),
           paste("Elapsed seconds:",round(proc.time()[["elapsed"]]-t0,1)),
           "", "Fixed reference sanity checks:",capture.output(print(ref,row.names=FALSE)),
           "", "Descriptive prediction summaries:",capture.output(print(pred,row.names=FALSE)),
           "", "Operating characteristics at ILLUSTRATIVE cutoff 0.20:",
           capture.output(print(at20[,c("scenario","method","rejection","power_loss",
             "futility_rate","expected_n","expected_duration")],row.names=FALSE)),
           "", "Exploratory candidates; do not freeze from pilot:",
           capture.output(print(candidates$selected,row.names=FALSE)),
           "",capture.output(sessionInfo()))
  writeLines(log,file.path(output_dir,"pilot_validation_log.txt"))
  status <- list(protocol="v1.0",passed=passed,design=design,manifest=manifest,
                 B=B,seed=seed,stage="pilot",cutoffs=oc_cutoff_grid(),
                 max_power_loss=.02)
  saveRDS(status,file.path(output_dir,"pilot_status.rds"))
  message("Pilot checks: ",if(passed)"PASS" else "REVIEW",
          " | Outputs: ",normalizePath(output_dir))
  if(!passed) warning("Investigate the pilot checks before calibration.")
  invisible(list(passed=passed,grid=grid,prediction=pred,
                 exploratory=candidates$selected,at20=at20,paired20=paired20,
                 fixed_check=ref,manifest=manifest))
}
