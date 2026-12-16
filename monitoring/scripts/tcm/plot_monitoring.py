"""Generate manuscript exhibits using aggregate analysis tables only."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import csv
root=Path("results/monitoring")
out=Path("plots/monitoring")
def rows(n):
    with (root/(n+".tsv")).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(fig,n):
    for fmt in ["pdf","png"]:
        fig.savefig(out/(n+"."+fmt),dpi=320,facecolor="white")
    plt.close(fig)
blue="#005E8C"; orange="#A43C00"; dark="#182D38"; grid="#DCE2E5"
mpl.rcParams.update({"font.size":8,"text.color":dark,"axes.labelcolor":dark,
 "xtick.color":dark,"ytick.color":dark,"axes.edgecolor":grid,"axes.spines.top":False,
 "axes.spines.right":False,"axes.spines.left":False,"xtick.major.size":0,"ytick.major.size":0,"pdf.fonttype":42})
def forest(ax,vals,labels,limits,ticks):
    ax.axvline(0,color="#75838B",lw=.8)
    ax.set_xlim(limits); ax.set_xticks(ticks); ax.set_yticks(range(len(vals)),labels)
    ax.set_ylim(len(vals)-.45,-.65)
    ax.grid(axis="x",color=grid,lw=.5); ax.set_axisbelow(True)
    for i,((v,l,h),c) in enumerate(vals):
        ax.plot([l,h],[i,i],color=c,lw=1.3,solid_capstyle="round")
        ax.plot(v,i,marker="o" if c==blue else "s",color=c,ms=4.4)
        ax.text(1.05,i,f"{v:.2f}  ({l:.2f}, {h:.2f})".replace("-","−"),transform=ax.get_yaxis_transform(),va="center",fontsize=7.6)
    ax.text(1.05,1.035,"Estimate (95% CI)",transform=ax.transAxes,weight="bold",fontsize=7.6)
mon=rows("monitoring")
fig=plt.figure(figsize=(7.2,5.25))
ax=fig.add_axes([.09,.575,.62,.34])
fig.text(.03,.951,"A   Chinese medicine use across four survey waves",fontsize=10,weight="bold")
x=[int(r["year"]) for r in mon]
for k,c,lab,m,dy in [("any",blue,"At least one condition","o",1.25),("share",orange,"Mean share of\nconditions treated","s",-2.2)]:
    y=[100*float(r[k]) for r in mon]
    ax.plot(x,y,marker=m,color=c,lw=1.55,ms=4.6,ls="-" if m=="o" else "--")
    for a,b in zip(x,y):
        ax.text(a,b+dy,f"{b:.1f}",ha="center",va="center",color=c,fontsize=7.8)
    ax.text(2018.42,y[-1],lab,va="center",fontsize=8.1,color=c,weight="bold")
ax.set_xticks(x,[f"{r['year']}\n(n = {int(r['n']):,})" for r in mon])
ax.set_ylim(10,32);ax.set_yticks([10,15,20,25,30]);ax.set_ylabel("Use (%)")
ax.set_xlim(2010.65,2018.27);ax.grid(axis="y",color=grid,lw=.65)
fig.text(.03,.432,"B   Changes between 2011 and 2018",weight="bold",fontsize=10)
ax=fig.add_axes([.325,.115,.407,.267])
dec={r["term"]:tuple(float(r[k]) for k in ["estimate","lower","upper"]) for r in rows("decomposition")}
forest(ax,[(dec[k],c) for k,c in [("any.total",blue),("share.total",orange),("gap.total",dark),("any.mix",blue),("any.within",blue)]],
    ["At least one condition","Mean share treated","Difference in changes","Any use · composition","Any use · within groups"],(-2.6,5.7),[-2,0,2,4])
ax.set_xlabel("Change (percentage points)",labelpad=6)
save(fig,"figure1")
fig=plt.figure(figsize=(7.2,4.25))
ax=fig.add_axes([.33,.142,.394,.72])
fig.text(.03,.934,"Associations with the share of conditions treated using Chinese medicine",weight="bold",fontsize=10)
terms=[("joint","tcm_bed_SD"),("joint","general_bed_SD"),("joint","physician_SD"),("joint","tcm_vs_physician_SD"),
       ("joint","bed_diff_SD"),("all_answered","bed_diff_SD"),("plus_age65","bed_diff_SD"),("extended12","bed_diff_SD"),("trend","bed_diff_SD")]
lookup={(r["id"],r["term"]):tuple(float(r[k]) for k in ["pp","lower","upper"]) for r in rows("models") if r["outcome"]=="tc" and r["lower"]!="NA"}
forest(ax,[(lookup[t],blue if i<4 else orange) for i,t in enumerate(terms)],
 ["TCM hospital beds","Comprehensive hospital beds","TCM physicians","TCM beds minus physicians","Bed contrast · eight conditions","Complete answers","Provincial age adjustment","Twelve conditions","Province-specific trends"],(-23,19),[-20,-10,0,10])
ax.axhline(3.5,color=grid,lw=.9)
ax.set_xlabel("Percentage points per SD",labelpad=6)
save(fig,"figure2")
(out/"figure_sources.txt").write_text(f"Matplotlib {mpl.__version__}, PDF with embedded TrueType fonts and 320 dpi PNG.\nFigure 1, 7.2 × 5.25 in, monitoring.tsv and decomposition.tsv.\nFigure 2, 7.2 × 4.25 in, models.tsv.\n")
