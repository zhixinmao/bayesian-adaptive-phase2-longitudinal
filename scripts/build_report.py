"""Build the editable portfolio report using the frozen summary figures.
Narrative and tables describe the supplied evaluation; if re-running with changed
assumptions or seeds, revise numerical text and tables before rebuilding.
"""
from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

root=Path(__file__).resolve().parents[1]
d=Document()
sec=d.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=Inches(.72);sec.bottom_margin=Inches(.68)
sec.left_margin=sec.right_margin=Inches(.8)
sec.header_distance=Inches(.34);sec.footer_distance=Inches(.33)
blue="123B50"; gray="4E6271"; teal="007D86"
for name in ["Normal","Title","Heading 1","Heading 2","Caption"]:
    s=d.styles[name];s.font.name="Calibri";s.font.color.rgb=RGBColor.from_string("222222")
    s.paragraph_format.space_after=Pt(5)
d.styles["Normal"].font.size=Pt(11.5)
d.styles["Normal"].paragraph_format.line_spacing=1.08
d.styles["Title"].font.size=Pt(28);d.styles["Title"].font.bold=True;d.styles["Title"].font.color.rgb=RGBColor(0,0,0)
d.styles["Title"].paragraph_format.space_after=Pt(9)
for b in d.styles["Title"]._element.xpath(".//w:pBdr"):
    b.getparent().remove(b)
for n,sz in [("Heading 1",20),("Heading 2",13)]:
    s=d.styles[n];s.font.size=Pt(sz);s.font.bold=True;s.font.color.rgb=RGBColor.from_string(blue)
    s.paragraph_format.space_before=Pt(10 if n=="Heading 2" else 0)
    s.paragraph_format.space_after=Pt(5)
s=d.styles["Caption"];s.font.size=Pt(10);s.font.italic=False;s.font.color.rgb=RGBColor.from_string(gray)
s.paragraph_format.space_after=Pt(6)
header=sec.header.paragraphs[0];header.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=header.add_run("BIOSTATISTICS PORTFOLIO  |  PROTOCOL v1.0");r.font.size=Pt(9);r.font.color.rgb=RGBColor.from_string(gray)
footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=footer.add_run("Zhixin Mao  •  December 2026  |  ");r.font.size=Pt(9);r.font.color.rgb=RGBColor.from_string(gray)
fld=OxmlElement("w:fldSimple");fld.set(qn("w:instr"),"PAGE");footer._p.append(fld)
d.core_properties.title="Bayesian Adaptive Phase II Trial Design With Longitudinal Outcomes"
d.core_properties.author="Zhixin Mao"
d.core_properties.subject="Simulation-based biostatistics portfolio report"
def p(s,style=None): return d.add_paragraph(s,style)
def h(s): d.add_heading(s,2)
def page(s):
    q=d.add_heading(s,1);q.paragraph_format.page_break_before=True
def fig(name,caption,width=6.8):
    q=d.add_paragraph();q.alignment=WD_ALIGN_PARAGRAPH.CENTER
    q.paragraph_format.space_after=Pt(2)
    q.add_run().add_picture(str(root/"figures"/(name+".png")),width=Inches(width))
    p(caption,"Caption")
def table(headers,rows,widths=None):
    t=d.add_table(rows=1,cols=len(headers));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
    widths=widths or [6.9/len(headers)]*len(headers)
    for c,w in zip(t.columns,widths):c.width=Inches(w)
    for i,row in enumerate([headers]+rows):
        cells=t.rows[0].cells if i==0 else t.add_row().cells
        for j,(c,value) in enumerate(zip(cells,row)):
            c.width=Inches(widths[j]);c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            tcPr=c._tc.get_or_add_tcPr()
            sh=OxmlElement("w:shd");sh.set(qn("w:fill"),blue if i==0 else ("F3F7F8" if i%2==0 else "FFFFFF"));tcPr.append(sh)
            b=OxmlElement("w:tcBorders")
            for side in ["top","left","bottom","right"]:
                el=OxmlElement("w:"+side);el.set(qn("w:val"),"single");el.set(qn("w:sz"),"4");el.set(qn("w:color"),"D9D9D9");b.append(el)
            tcPr.append(b)
            mar=OxmlElement("w:tcMar")
            for side in ["top","bottom","left","right"]:
                e=OxmlElement("w:"+side);e.set(qn("w:w"),"75");e.set(qn("w:type"),"dxa");mar.append(e)
            tcPr.append(mar)
            q=c.paragraphs[0];q.paragraph_format.space_after=Pt(0);q.paragraph_format.line_spacing=1.03
            q.alignment=WD_ALIGN_PARAGRAPH.LEFT if j==0 else WD_ALIGN_PARAGRAPH.CENTER
            r=q.add_run(str(value));r.font.size=Pt(10);r.font.bold=i==0
            r.font.color.rgb=RGBColor.from_string("FFFFFF" if i==0 else "222222")
    q=d.add_paragraph();q.paragraph_format.space_after=Pt(1);q.paragraph_format.line_spacing=0.35;q.add_run(" ").font.size=Pt(4)

d.add_paragraph("Bayesian Adaptive Phase II Trial Design With Longitudinal Outcomes","Title")
p("Simulation study  |  Technical portfolio report  |  Zhixin Mao  |  December 2026")
p("This project evaluates whether incorporating partially observed longitudinal outcomes improves interim futility decisions in a randomized Phase II trial. I implemented two Bayesian predictive probability of success (PPoS) rules, calibrated them against a common power-loss constraint, and evaluated their operating characteristics on separate simulation banks.")
h("Key results")
table(["Main setting (ρ = 0.6)","Fixed design","Mature-only","Longitudinal"],[
["Global-null mean enrollment","200.0","174.6","171.5"],
["Global-null mean duration (weeks)","90.0","81.5","80.5"],
["Gradual-effect power","80.00%","78.90%","78.78%"],
["Delayed-effect power","81.22%","80.32%","80.38%"]],[2.7,1.4,1.4,1.4])
p("At the locked 5% PPoS cutoff, the longitudinal rule reduced expected enrollment under the global null by 14.3% versus the fixed design, and by 3.13 patients versus mature-only monitoring. Its paired power loss was 1.22 percentage points for a gradual effect and 0.84 points for a delayed effect. Both were below the prespecified 2-point limit.")
h("Design question")
p("The endpoint is standardized change from baseline at Week 24; higher values are better. At the interim look, many patients have early visits but no mature endpoint. The longitudinal rule uses those early measurements to predict the final test without imposing a fixed treatment-effect trajectory.")
fig("01_interim_information","Figure 1. Deterministic interim data availability per arm. An additional 34 patients per arm have not yet enrolled; 12 per arm have enrolled but have no scheduled outcome.",6.65)

page("Trial design and simulation scenarios")
h("Design specifications")
table(["Design component","Prespecified value"],[
["Randomization and sample size","1:1 active vs placebo; 200 total (100 per arm)"],
["Accrual and visits","3 patients/week in balanced pairs; Weeks 8, 16 and 24"],
["Interim look","132 randomized; calendar Week 43.33; 30 mature per arm"],
["Stopping and follow-up","Stop recruitment for futility; finish enrolled follow-up"],
["Final test","One-sided known-SD z-test, α = 0.025; Week 24 only"],
["Data-generating model","Multivariate normal, unit marginal SD, AR(1) ρ = 0.6"],
["Prior","Independent normal means, mean 0 and variance 100"],
["Duration","90 weeks if continued; 67.33 weeks if stopped"]],[2.3,4.6])
h("Hypotheses and fixed-design reference")
p("The estimand is the treatment minus placebo mean at Week 24 (Δ). Test H₀: Δ ≤ 0 against H₁: Δ > 0. With 100 patients per arm and known SD 1, the standard error is √(2/100) = 0.14142. Final success requires the observed contrast to exceed 1.96 × 0.14142 = 0.27718. The reference rejection probability is the normal upper-tail probability beyond that threshold for a contrast with mean Δ and SD 0.14142.")
p("The fixed design has theoretical type I error 2.5% at Δ = 0 and power 80.74% at Δ = 0.4. The standard planning formula requires 99 patients per arm for about 80% power; 100 was selected for the simulation.")
h("Treatment effect trajectories")
table(["Scenario","Week 8","Week 16","Week 24","Role"],[
["Global null","0","0","0","Final null"],["Gradual","0.15","0.30","0.40","Alternative"],["Delayed","0","0.05","0.40","Alternative"],["Transient","0.45","0.20","0","Final null"]],[1.7,1.1,1.1,1.1,1.9])
p("Placebo means are zero throughout. The repeated outcomes have covariance determined by visit separation: adjacent visits have correlation ρ, and Weeks 8 and 24 have correlation ρ². Patient outcomes are independent across patients. The transient scenario tests early improvement that disappears at the final endpoint; the delayed scenario tests late emerging efficacy.")
p("All data are simulated. No patient records, baseline covariates, dropout or treatment discontinuation are modeled.")

page("Bayesian prediction and implementation")
h("Three comparative strategies")
p("Fixed: recruit all 200 participants and apply the final test. Mature-only: condition on Week 24 observations available at the interim, estimate the two arm-specific endpoint means, and predict the remaining endpoints. Longitudinal: fit six unrestricted arm-by-visit mean parameters, use every observed Week 8, 16 and 24 outcome, and predict the missing final outcomes conditional on each patient's observed history.")
h("Analytic posterior predictive probability")
p("For each patient, select the observed elements of the known AR(1) covariance matrix and the corresponding rows of the arm-by-visit design matrix. With independent normal priors, the mean parameters have a multivariate normal posterior. Posterior precision equals prior precision plus the sum of observed design cross-products weighted by the inverse observed covariance; the posterior mean is the precision-weighted sum of prior and observed information.")
p("For an enrolled participant with partial observations, the conditional normal mean of Week 24 equals the arm endpoint mean plus the covariance-weighted residuals from observed earlier visits. The conditional variance is the usual Schur complement. For patients without observations, including future enrollees, use the marginal Week 24 distribution conditional on the mean parameters.")
p("The final contrast combines fixed observed Week 24 values with predictions for pending and future values. Conditional on the parameters, it is normal with a mean linear in the parameters and a residual variance. Integrating over the normal posterior preserves normality. The predictive variance is the residual variance plus the variance of that linear mean under the posterior, which accounts for shared parameter uncertainty.")
p("PPoS is the posterior predictive probability that the final treatment contrast exceeds 0.27718. Its calculation uses a normal tail, rather than nested Monte Carlo draws for every simulated trial. The rule stops for futility if PPoS is strictly below the locked cutoff. A stopped trial cannot declare final success.")
h("Implementation checks")
table(["Validation","Result"],[
["Week 1 fixed-design reference","20,000 replicates; all scenario checks passed"],
["Week 2 deterministic tests","14/14 passed (including no leakage and ρ = 0 equivalence)"],
["Direct posterior predictive simulation","8/8 scenario-method comparisons passed; 10,000 draws each"],
["Largest absolute PPoS discrepancy","0.00783 (0.783 percentage points; 1.62 MCSE)"],
["Final and sensitivity reference checks","All 8 scenario/correlation checks passed"]],[2.65,4.25])
p("The mature-only and longitudinal methods use identical underlying simulated trials for each comparison. This paired evaluation reduces Monte Carlo noise in method contrasts. The validation checks also cover all-observed and no-observation limits, conditional moments, row-order invariance and shared posterior uncertainty.")

page("Calibration and final operating characteristics")
p("I used 500 trials per scenario for the pilot (2,000 total) and 3,000 per scenario for calibration (12,000 total). The grid was 0, 0.05, 0.10, 0.15, 0.20, 0.25 and 0.30. For each rule, the eligible cutoff minimizing global-null expected enrollment was chosen subject to paired power loss ≤ 2 percentage points under both gradual and delayed alternatives. Ties favor the smaller cutoff.")
fig("02_calibration_tradeoff","Figure 2. Calibration trade-off. Circles outlined in the method color mark selected cutoffs of 0.05. The vertical red line is the allowed maximum loss; both 0.10 cutoffs were ineligible.",6.8)
table(["Rule at cutoff 0.05","Gradual loss (pp)","Delayed loss (pp)","Null mean N"],[
["Mature-only","1.03","1.40","174.25"],["Longitudinal","0.87","1.33","171.15"]],[2.5,1.5,1.5,1.4])
h("Independent final evaluation")
p("The two selected cutoffs were carried forward without retuning. Each scenario used 5,000 new trial replicates (20,000 total); each method used the same simulated trial within a replicate. Final rejection includes only trials that continued and met the Week 24 criterion.")
table(["Scenario","Fixed reject","Mature reject","Long. reject","Mature stop","Long. stop"],[
["Global null","2.96%","2.84%","2.82%","37.36%","41.96%"],
["Gradual","80.00%","78.90%","78.78%","3.46%","3.84%"],
["Delayed","81.22%","80.32%","80.38%","3.00%","2.80%"],
["Transient","2.50%","2.38%","2.42%","38.06%","43.44%"]],[1.48,1.08,1.08,1.08,1.09,1.09])
p("Rejection under the global and transient nulls is type I error; under gradual and delayed alternatives it is power. Because futility stopping can only remove rejections from the same fixed test, the unconditional type I error cannot exceed the fixed-test level under the simulated assumptions. The empirical 2.82% global-null rejection rate is subject to Monte Carlo variation (MCSE 0.23 pp), not evidence of inflation.")

page("Efficiency and predictive performance")
fig("03_final_operating_characteristics","Figure 3. Expected enrollment in final-null scenarios and paired power loss versus the fixed reference. Error bars are exact 95% Monte Carlo intervals for the probability of a fixed success being lost to futility; the dashed line is the 2 pp constraint.",6.8)
p("The longitudinal rule saved 28.53 participants (14.27%) and 9.51 weeks on average versus fixed enrollment under the global null. Relative to mature-only monitoring, it saved 3.13 additional participants (approximate paired 95% Monte Carlo interval 2.47 to 3.79) and 1.04 weeks. Under transient effects it saved 3.66 additional participants. Both designs had small but nonzero power losses.")
table(["Alternative","Mature-only loss (95% MC interval)","Longitudinal loss (95% MC interval)"],[
["Gradual","1.10 pp (0.83–1.43)","1.22 pp (0.93–1.56)"],
["Delayed","0.90 pp (0.66–1.20)","0.84 pp (0.61–1.13)"]],[1.5,2.7,2.7])
p("The power differences between the two adaptive rules were small: longitudinal minus mature-only was −0.12 pp for gradual effects and +0.06 pp for delayed effects. Their approximate paired Monte Carlo intervals include zero. The data support an efficiency comparison, not a conclusion that longitudinal monitoring is more powerful.")
h("Prediction accuracy")
table(["Scenario","Mature-only Brier","Longitudinal Brier","Relative reduction"],[
["Global null","0.0997","0.0872","12.6%"],
["Gradual","0.1836","0.1723","6.1%"],
["Delayed","0.1740","0.1651","5.1%"],
["Transient","0.0987","0.0890","9.8%"]],[1.8,1.7,1.7,1.7])
p("Brier scores use squared error between PPoS and the counterfactual fixed-design final rejection indicator; smaller is better. Mean predictive SD fell from 0.2160 to 0.1960 (9.2%) at ρ = 0.6. These descriptive improvements are consistent with early outcomes carrying useful information about pending Week 24 outcomes.")

page("Correlation sensitivity and conclusions")
p("At ρ = 0.3 and 0.9, I evaluated the global-null and delayed-effect scenarios using 5,000 independent trials per scenario and correlation (20,000 additional trials). Both the true and known working covariance changed together; the original 0.05 cutoffs were retained.")
fig("05_correlation_sensitivity","Figure 4. Incremental enrollment savings under the global null (mature-only minus longitudinal; approximate paired 95% Monte Carlo intervals) and predictive SD. The ρ = 0.6 points come from the main evaluation.",6.8)
table(["Correlation","Null N mature","Null N long.","Delayed loss mature","Delayed loss long."],[
["0.3","173.17","172.91","1.22 pp","1.16 pp"],
["0.6","174.60","171.47","0.90 pp","0.84 pp"],
["0.9","173.25","163.43","0.94 pp","0.88 pp"]],[1.1,1.45,1.45,1.45,1.45])
p("At low correlation, incremental savings were negligible (0.26 participants; approximate MC interval −0.16 to 0.68). At high correlation, they increased to 9.82 participants; predictive SD fell by 27.8% versus mature-only. All four sensitivity alternative-method comparisons had exact 95% Monte Carlo upper bounds below 2 pp, without recalibration.")
h("Recommendation and limitations")
p("For the simulated setting, longitudinal predictive monitoring is a defensible candidate if earlier and final outcomes are sufficiently correlated. Its value is conditional on the assumed covariance, schedule and treatment-effect patterns. This is an applied statistical methods project, not a claim of methodological novelty or regulatory validation.")
p("Limitations include known covariance, normal outcomes, deterministic recruitment and visit times, no missingness beyond administrative immaturity, one futility look, and a discrete cutoff grid. Sensitivity does not test covariance misspecification. The Monte Carlo intervals describe simulation precision conditional on the design and selected cutoffs, not uncertainty in real clinical effects.")

page("Reproducibility and methodological context")
h("Reproducible workflow")
table(["Stage","Replicates","Purpose"],[
["Fixed reference validation","20,000","Confirm analytic rejection probabilities"],
["Predictive validation","8 × 10,000 draws","Check analytic PPoS against simulation"],
["Pilot","2,000 trials","Explore grid and verify operating characteristics"],
["Independent calibration","12,000 trials","Select and freeze each cutoff"],
["Final evaluation","20,000 trials","Report primary operating characteristics"],
["Correlation sensitivity","20,000 trials","Assess conditional transport of frozen rules"]],[2.15,1.65,3.1])
p("The full simulation workflow uses base R functions for data generation, final analysis, predictive calculation, calibration and evaluation. The supplied validation logs were generated in R 4.4.1. Repository scripts preserve those modules and add a top-level runner, exported CSV summaries and a Python figure-rendering script. The report is based on the supplied results; the R simulation was not rerun in the report-building environment.")
p("The uploaded final and sensitivity CSVs confirm the same locked cutoffs and their seed manifests are distinct. The calibration upload contained the selected-cutoff and grid tables and log, but did not contain the serialized calibration lock or calibration seed manifest. These are regenerated by rerunning the R workflow; they must be kept with the original local run for a complete audit. The included summaries are sufficient to regenerate the figures without simulation.")
h("Selected methodological reading")
p("Saville BR et al. (2014). The utility of Bayesian predictive probabilities for interim monitoring of clinical trials. Clinical Trials. doi:10.1177/1740774514531352.")
p("Zhou et al. (2018). Predictive probability methods for interim monitoring in clinical trials with longitudinal outcomes. Statistics in Medicine. doi:10.1002/sim.7685. Abstract reviewed; full text was not available in the focused review. The implementation is independently specified, not an exact replication.")
p("Bornkamp et al. (2025). Futility analyses for the MCP-Mod methodology based on longitudinal models. Statistics in Medicine. doi:10.1002/sim.70274.")
p("Ortega-Villa et al. (2025). Futility Monitoring in Clinical Trials. Statistics in Medicine. doi:10.1002/sim.70157.")
h("Portfolio takeaway")
p("This project demonstrates applied clinical trial design, Bayesian longitudinal modeling, analytic posterior prediction, simulation-based threshold calibration, independent operating-characteristic evaluation, and reproducible R programming. A further extension is optional for career applications; the existing scope supports a focused technical interview discussion.")
path=root/"reports"/"Adaptive_Phase_II_Longitudinal_Trial_Report.docx"
path.parent.mkdir(exist_ok=True)
d.save(path)
print(path)
