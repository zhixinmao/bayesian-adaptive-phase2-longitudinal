# Run from the repository root: Rscript run_analysis.R
# Output is intentionally separate from the supplied, immutable summaries.
root <- "runs"
if (dir.exists(root)) stop("runs/ already exists. Rename or archive it before running again.")
for (f in c("simulate_trial.R", "final_analysis.R", "predictive_probability.R",
            "evaluate_design.R", "02_pilot.R", "03_calibrate_evaluate.R"))
  source(file.path("R", f))
out <- function(folder) file.path(root, folder)
stopifnot(isTRUE(run_week1_validation(B=5000L, output_dir=out("week1_results"))$passed))
stopifnot(isTRUE(run_week2_validation(B=10000L, output_dir=out("week2_results"))$passed))
run_pilot(B=500L, output_dir=out("week3_pilot"))
run_calibration(B=3000L, pilot_dir=out("week3_pilot"),
                output_dir=out("week3_calibration"))
run_final_evaluation(B=5000L, calibration_dir=out("week3_calibration"),
                     output_dir=out("week3_final"))
run_sensitivity_evaluation(B=5000L, calibration_dir=out("week3_calibration"),
                           final_dir=out("week3_final"),
                           output_dir=out("week3_sensitivity"))
