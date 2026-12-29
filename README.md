# Bayesian adaptive Phase II trial with longitudinal outcomes

**Zhixin Mao | Biostatistics portfolio project | December 2026**

This simulation study evaluates whether early longitudinal outcomes can improve a Phase II interim futility decision while preserving power at a Week 24 primary endpoint. It implements a conjugate Gaussian posterior predictive calculation, compares it with mature-only monitoring, calibrates stopping cutoffs, and evaluates both rules against a fixed-design reference.

[Read the technical report (PDF)](reports/Adaptive_Phase_II_Longitudinal_Trial_Report.pdf).

## Designs and key findings

A 1:1 randomized trial has 200 planned participants, visits at Weeks 8/16/24, and one futility look after 132 randomized. The final decision is a one-sided known-SD z-test at alpha = 0.025.

- **Fixed:** no interim stopping.
- **Mature-only:** predictive probability of success (PPoS) using available Week 24 outcomes.
- **Longitudinal:** PPoS using all available visits, unrestricted arm-by-visit means, and known AR(1) covariance. Analytic prediction incorporates both residual and posterior parameter uncertainty.

Both adaptive methods selected cutoff 0.05 on a separate calibration bank, minimizing expected enrollment under the global null subject to at most 2 percentage points of paired power loss in both gradual and delayed alternatives. Cutoffs were locked before final evaluation.

| Final evaluation, rho = 0.6 | Fixed | Mature-only | Longitudinal |
|---|---:|---:|---:|
| Global-null rejection | 2.96% | 2.84% | 2.82% |
| Global-null futility | 0% | 37.36% | 41.96% |
| Global-null expected enrollment | 200.0 | 174.6 | 171.5 |
| Global-null expected duration (weeks) | 90.0 | 81.5 | 80.5 |
| Gradual-effect power | 80.00% | 78.90% | 78.78% |
| Delayed-effect power | 81.22% | 80.32% | 80.38% |

Each scenario used 5,000 held-out simulated trials, paired across rules. Longitudinal monitoring saved 14.27% of expected enrollment versus fixed under the null, and 3.13 additional patients versus mature-only (approximate paired 95% simulation interval 2.47–3.79). Its paired power losses were 1.22 and 0.84 pp under gradual and delayed effects. The observed type I error estimates have Monte Carlo error; futility cannot increase the corresponding fixed-test rejection probability.

![Enrollment and power loss in the final evaluation](figures/03_final_operating_characteristics.png)

The incremental enrollment benefit depends on early-to-late correlation. At rho = 0.3, 0.6 and 0.9 the extra savings over mature-only were 0.26, 3.13 and 9.82 patients under the global null. Sensitivity changes the true and working covariance together, not covariance misspecification. Power losses in all tested alternative settings remained below 2 pp, with exact 95% Monte Carlo upper bounds below the limit.

![Correlation sensitivity](figures/05_correlation_sensitivity.png)

[Technical derivation of the analytic PPoS](docs/methodology.md)

## Project structure

| Path | Purpose |
|---|---|
| `R/simulate_trial.R` | Patient accrual, data generation, interim cut |
| `R/final_analysis.R` | Final test, power calculation, reference validation |
| `R/predictive_probability.R` | Mature-only and longitudinal analytic PPoS, Monte Carlo validation |
| `R/evaluate_design.R` | Trial bank, decisions, paired operating characteristics |
| `R/02_pilot.R` | Exploratory pilot |
| `R/03_calibrate_evaluate.R` | Calibration, frozen lock, evaluation, sensitivity |
| `run_analysis.R` | Full sequential runner |
| `results/` | Supplied, frozen summary CSVs and validation logs |
| `scripts/04_report.py` | Regenerates five figures from CSVs |
| `figures/` | Final PNG figures generated from supplied results |
| `reports/` | PDF and editable technical report |

## Reproduce the analysis

R 4.4.1 was used for the original simulation. Core simulation code requires base R only. Run from the repository root:

```bash
Rscript run_analysis.R
```

This runs fixed-reference and predictive validation, pilot (500 trials per scenario), independent calibration (3,000), final evaluation (5,000), and rho sensitivity (5,000 per scenario and correlation). It writes to a new `runs/` directory; it never overwrites the supplied `results/`. Review validation logs, calibration eligibility, and final fixed-reference checks. To work interactively, source the six R files in the order shown in the runner and execute one stage at a time; inspect pilot output before calibration, and the final output before sensitivity. Expect a substantial computation time for the full simulation.

## Reproduce the figures without simulation

Python 3, NumPy, pandas and matplotlib are required for plotting only:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-report.txt
python scripts/04_report.py
```

To plot regenerated simulation summaries separately:

```bash
python scripts/04_report.py --results runs --output figures-rerun
```

The reporting script is checked against the supplied frozen cutoff and loss constraints. If you deliberately change the protocol, update those assertions and the report appropriately. To rebuild the editable Word report from the supplied figures, install `python-docx` and run `python scripts/build_report.py`. The report narrative and tables describe the original supplied run; update its numerical text if changing assumptions or seeds.

## Validation and provenance

- Week 1: all fixed-design checks passed (5,000 trials per scenario).
- Week 2: 14/14 deterministic checks passed; all 8 comparisons with direct posterior predictive simulation passed (10,000 draws each).
- Pilot, independent calibration, final and sensitivity: 54,000 trial replicates combined, including 40,000 final/sensitivity trials. Do not count the pilot and calibration as held-out evaluation.
- The archived final/sensitivity seed manifests are distinct. The calibration upload did not include the serialized lock or its seed manifest; its selected cutoffs and calibration log are present. The full R workflow rebuilds these artifacts. The original R modules were preserved; the added integrated runner has not been executed here because R was unavailable in the packaging environment.
- Only exported summary CSVs and text logs are archived here. Per-trial RDS files are intentionally omitted; retain them and the original calibration lock locally for audit. All data are simulated; no real patient records are included.

## Scope and limitations

This is an applied statistics and clinical-trial-design portfolio project, not a manuscript or a claim of a novel method. The design uses normal outcomes, known covariance, balanced deterministic accrual, a single futility look, no dropout and a discrete cutoff grid. The simulations are not a substitute for trial-specific calibration, clinical judgment, regulatory review, or evaluation under covariance misspecification. Monte Carlo uncertainty describes simulation precision rather than uncertainty about an actual clinical study.

For prior methodological context see the references in the technical report, including Saville et al. (2014), Zhou et al. (2018; abstract reviewed), Bornkamp et al. (2025) and Ortega-Villa et al. (2025). The independent implementation is not presented as a reproduction of Zhou et al.

