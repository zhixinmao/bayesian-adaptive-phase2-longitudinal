"""Regenerate portfolio figures from exported simulation summaries."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--results", type=Path, default=ROOT/"results")
parser.add_argument("--output", type=Path, default=ROOT/"figures")
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
def read(path): return pd.read_csv(args.results/path)
oc = read("week3_final/final_operating_characteristics.csv")
pp = read("week3_final/final_ppos_summary.csv")
cal = read("week3_calibration/calibration_candidates.csv")
sens = read("week3_sensitivity/sensitivity_operating_characteristics.csv")
paired = pd.concat([read("week3_final/final_paired_comparison.csv"), read("week3_sensitivity/sensitivity_paired_comparison.csv")])
ppall = pd.concat([pp,read("week3_sensitivity/sensitivity_ppos_summary.csv")])
assert len(oc)==12 and len(sens)==12
assert all(oc.loc[oc.method.ne("fixed"), "cutoff"].eq(.05))
assert all(sens.loc[sens.method.ne("fixed"), "cutoff"].eq(.05))
assert all(pd.concat([oc,sens]).query('role=="alternative" and method!="fixed"').loss_mc95_upper <= .02)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#263646","xtick.color":"#263646","ytick.color":"#263646","text.color":"#263646","axes.edgecolor":"#98a4ae","axes.titleweight":"bold","axes.titlesize":12,"legend.frameon":False})
colors={"fixed":"#BCC7CE","mature":"#75869A","longitudinal":"#007D86"}
labels={"fixed":"Fixed","mature":"Mature-only","longitudinal":"Longitudinal"}
def save(fig, name):
    fig.savefig(args.output/(name+".png"),dpi=300,bbox_inches="tight",facecolor="white")
    plt.close(fig)
def grid(a,axis="y"): a.grid(axis=axis,alpha=.22); a.set_axisbelow(True)

# Trial data availability, excluding future participants from the interim dataset.
fig,a=plt.subplots(figsize=(8.7,2.65),layout="constrained")
names=["Randomized","Week 8 observed","Week 16 observed","Week 24 observed"]
counts=[66,54,42,30]
a.barh(names,counts,color=["#A7BAC5","#77B9BA","#33999D","#007D86"],height=.55)
a.invert_yaxis();a.set_xlim(0,100);a.axvline(100,color="#999",ls=":")
for i,v in enumerate(counts): a.text(v+1.5,i,str(v),va="center",fontweight="bold")
a.set_xlabel("Patients per arm (planned: 100)");grid(a,"x")
a.set_title("Information available at the interim look (calendar week 43.3)",loc="left")
save(fig,"01_interim_information")

# Calibration curve.
fig,a=plt.subplots(figsize=(8.7,3.4),layout="constrained")
for m in ["mature","longitudinal"]:
    x=cal[cal.method.eq(m)].sort_values("cutoff")
    xx=100*x[["gradual_power_loss","delayed_power_loss"]].max(axis=1)
    a.plot(xx,x.null_expected_n,"o-",color=colors[m],label=labels[m],lw=2)
    j=x.cutoff.eq(.05);a.scatter(xx[j],x.null_expected_n[j],s=120,facecolors="white",edgecolors=colors[m],lw=2,zorder=4)
    for k in [.05,.10,.20,.30]:
        j=x.cutoff.eq(k)
        a.annotate(f"{k:.2f}",(xx[j].iloc[0],x.null_expected_n[j].iloc[0]),xytext=(3,9 if m=="mature" else -13),textcoords="offset points",fontsize=9,color=colors[m])
a.axvline(2,color="#A44C39",ls="--",lw=1.5,label="2 pp loss limit")
a.set(xlabel="Larger paired power loss across gradual and delayed effects (pp)",ylabel="Expected enrollment under global null",ylim=(140,205),xlim=(-.3,11))
a.legend(loc="upper right",ncol=1);grid(a)
save(fig,"02_calibration_tradeoff")

# Final results: enrollment in final-null scenarios and paired power loss.
fig,(a,b)=plt.subplots(1,2,figsize=(9.5,3.65),layout="constrained",gridspec_kw={"width_ratios":[1.05,1]})
idx=np.arange(2); w=.24
for i,m in enumerate(["fixed","mature","longitudinal"]):
    x=oc[(oc.method==m)].set_index("scenario").loc[["global_null","transient"]]
    bars=a.bar(idx+(i-1)*w,x.expected_n,width=w,color=colors[m],label=labels[m])
    a.bar_label(bars,labels=[f"{v:.1f}" for v in x.expected_n],padding=2,fontsize=9)
a.set(xticks=idx,xticklabels=["Global null","Transient"],ylabel="Expected enrollment",ylim=(0,260),title="A  Enrollment in final-null trials")
a.legend(loc="upper center",ncol=3,fontsize=8,handlelength=1.1,columnspacing=.8);grid(a)
for i,m in enumerate(["mature","longitudinal"]):
    x=oc[oc.method.eq(m)].set_index("scenario").loc[["gradual","delayed"]]
    loss=100*x.power_loss.to_numpy()
    lo=100*x.loss_mc95_lower.to_numpy();hi=100*x.loss_mc95_upper.to_numpy()
    b.errorbar(loss,idx+(i-.5)*.22,xerr=[loss-lo,hi-loss],fmt="o",color=colors[m],capsize=4,label=labels[m],ms=7)
b.axvline(2,color="#A44C39",ls="--",lw=1.5)
b.set(yticks=idx,yticklabels=["Gradual","Delayed"],xlim=(0,2.25),ylim=(-.5,1.5),xlabel="Paired power loss (pp)",title="B  Power protection")
b.invert_yaxis();grid(b,"x")
save(fig,"03_final_operating_characteristics")

# Rejection and stopping rates by scenario (not all rejection rates are power).
fig,(a,b)=plt.subplots(1,2,figsize=(9.5,3.5),layout="constrained")
sc=["global_null","gradual","delayed","transient"]; xx=np.arange(4)
for i,m in enumerate(["fixed","mature","longitudinal"]):
    x=oc[oc.method.eq(m)].set_index("scenario").loc[sc]
    a.bar(xx+(i-1)*w,100*x.rejection,width=w,label=labels[m],color=colors[m])
    b.bar(xx+(i-1)*w,100*x.futility_rate,width=w,label=labels[m],color=colors[m])
for ax,title,ylabel in [(a,"A  Final rejection","Rejection (%)"),(b,"B  Futility stopping","Stop (%)")]:
    ax.set(xticks=xx,xticklabels=["Null","Gradual","Delayed","Transient"],ylabel=ylabel,title=title);grid(ax)
a.legend(loc="upper left",fontsize=9); b.set_ylim(0,50)
save(fig,"04_rejection_and_futility")

# Sensitivity: paired incremental enrollment savings and predictive SD.
fig,(a,b)=plt.subplots(1,2,figsize=(9.5,3.4),layout="constrained")
x=paired.query('scenario=="global_null"').sort_values("rho")
a.errorbar(x.rho,-x.enrollment_diff,yerr=1.96*x.enrollment_diff_mcse,fmt="o-",color=colors["longitudinal"],capsize=4,lw=2)
a.axhline(0,color="#777",ls="--")
for row in x.itertuples(): a.annotate(f"{-row.enrollment_diff:.2f}",(row.rho,-row.enrollment_diff),xytext=(5,10),textcoords="offset points",fontsize=9)
a.set(xlabel="Within-patient AR(1) correlation",ylabel="Additional patients saved",title="A  Longitudinal vs mature-only",xticks=[.3,.6,.9],ylim=(-1,12),xlim=(.22,1.02));grid(a)
x=ppall.query('scenario=="global_null"').sort_values("rho")
for m in ["mature","longitudinal"]:
    b.plot(x.rho,x[f"mean_predictive_sd_{m}"],"o-",color=colors[m],label=labels[m],lw=2)
b.set(xlabel="Within-patient AR(1) correlation",ylabel="Predictive SD of final contrast",title="B  Predictive uncertainty",xticks=[.3,.6,.9],ylim=(.14,.23));b.legend(fontsize=9);grid(b)
save(fig,"05_correlation_sensitivity")
print(f"Generated 5 figure files in {args.output}")
