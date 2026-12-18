"""Draw the distributions of observed, witness and upper errors in both ratio analyses."""
import csv
import datetime
import hashlib
import json
import os
from fractions import Fraction as F
from pathlib import Path

os.environ["SOURCE_DATE_EPOCH"] = "1797465600"
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = [HERE / "ratios.csv", HERE / "review.json", HERE / "plot.py"]
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with INPUTS[0].open(encoding="utf-8", newline="") as file:
    rows = list(csv.DictReader(file))
check = json.loads(INPUTS[1].read_bytes())
assert check["software"] == "0.1.0rc1"

ink = "#17354b"
teal = "#00726f"
brown = "#b44421"
grid = "#dae4e9"
mpl.rcParams.update({"pdf.fonttype":42, "font.family":"DejaVu Sans", "font.size":8.2,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "text.color":ink, "axes.labelcolor":ink, "axes.edgecolor":ink,
                     "xtick.color":ink, "ytick.color":ink, "xtick.major.size":2.3,
                     "ytick.major.size":2.3, "axes.linewidth":.65})
fig, axes = plt.subplots(1,2,figsize=(6.52,2.46),sharey=True)
fig.subplots_adjust(left=.083, right=.987, top=.727, bottom=.204, wspace=.145)
stats = {}
for i, kind in enumerate(("ordered", "matched")):
    ax = axes[i]
    selected = [r for r in rows if kind=="ordered" or r["stable"]=="True"]
    prefix = "" if kind=="ordered" else "matched_"
    n = len(selected)
    assert n == (51723 if i==0 else check["included_representatives"])
    actual = [float(r[prefix+"actual_ppm"]) for r in selected]
    trial = [int(F(r[kind+"_lower"])*10**12)/1e6 for r in selected]
    upper = [float(r[prefix+"upper_ppm"]) for r in selected]
    assert all(0<max(a,t)<=u for a,t,u in zip(actual,trial,upper,strict=True))
    ax.set_xscale("log")
    ax.set_ylim(-2,102)
    ax.set_yticks([0,25,50,75,100])
    ax.set_xlim(.0005,2000)
    ax.set_xticks([.001,.01,.1,1,10,100,1000],["0.001","0.01","0.1","1","10","100","1000"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_axisbelow(True)
    ax.grid(axis="y",color=grid,lw=.5)
    ax.set_title(("By rank" if i==0 else "By direction")+f"   ·   {n:,}",loc="left",
                 fontsize=9.3,weight="bold",pad=5)
    for k in (1,10):
        ax.axvline(k,lw=.75,color="#8b9cad",ls=(0,(1.3,2.5)),zorder=0)
    stats[kind] = {}
    for key, data, title, color, style, width in (
        ("observed",actual,"Observed",teal,"-",1.55),
        ("upper",upper,"Upper bound, U",ink,"-",1.65),
        ("lower",trial,"Trial lower bound, T",brown,(0,(2.1,1.3)),1.35)):
        x=np.sort(data)
        stats[kind][key]={str(k):float(np.percentile(x,k)) for k in (0,5,25,50,75,95,99,100)}
        y=100*np.arange(n+1)/n
        ax.step(np.r_[.0005,x,2000],np.r_[0,y[1:],100],where="post",color=color,
                lw=width,ls=style,label=title)
axes[0].set_ylabel("Cumulative share (%)")
fig.text(.54,.027,"Maximum relative ratio error (ppm)",ha="center",fontsize=8.6)
fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False,
           bbox_to_anchor=(.54,1.02),fontsize=8.45,columnspacing=1.75,handlelength=2.25)
target=HERE/"ratios.pdf"
fig.savefig(target,metadata={"Creator":"Matplotlib","CreationDate":None})
plt.close(fig)
record=dict(executed=datetime.datetime.now().astimezone().isoformat(),software=check["software"],
            numpy=np.__version__,matplotlib=mpl.__version__,seed=None,input_sha256={p.name:digest(p) for p in INPUTS},
            output_sha256={target.name:digest(target)},percentiles_ppm=stats)
(HERE/"plot.json").write_text(json.dumps(record,indent=2)+"\n","utf8")
