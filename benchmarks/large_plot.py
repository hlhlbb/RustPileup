"""Render all measured runs alongside median bars, with no extrapolation."""
import json
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

results=json.loads(Path("benchmarks/large_results.json").read_text())["HFF-raw"]
fig,axes=plt.subplots(1,2,figsize=(11.8,4.5))
fig.subplots_adjust(left=.145,right=.965,top=.66,bottom=.225,wspace=.28)
navy="#162d40"
fig.text(.032,.9,"1 kb Micro-C   /   55,886 CTCF site pairs",color=navy,weight="bold",size=19)
fig.text(.032,.815,"HFF  ·  chr2 + chr17     |     76,464,322 stored pixels     |     raw 21 × 21 mean     |     single thread",color="#486075",size=11)
for ax,key,title in zip(axes,["seconds","rss_mib"],["Elapsed time (s)","Peak process RSS (MiB)"]):
    top=max(row[key] for rows in results.values() for row in rows)
    for i,(name,label) in enumerate(zip(["chromosome","cooltools","coolpuppy"],["RustPileup","Cooltools","Coolpuppy"])):
        vals=[row[key] for row in results[name]]
        assert len(vals)==3
        val=median(vals)
        ax.barh(2-i,val,height=.46,color="#168579" if not i else "#adc3d5")
        ax.scatter(vals,[2-i+d for d in [-.09,0,.09]],s=22,c=navy,edgecolors="white",linewidths=.6,zorder=3)
        ax.text(max(vals)+top*.045,2-i,format(val,".2f" if key=="seconds" else ",.0f"),color=navy,va="center",weight="bold")
        if ax is axes[0]:
            ax.text(-.03,2-i,label,transform=ax.get_yaxis_transform(),ha="right",va="center",color=navy,weight="bold")
    ax.set_title(title,loc="left",color=navy,weight="bold",pad=12)
    ax.set_xlim(0,top*1.29)
    ax.set_yticks([])
    ax.tick_params(axis="x",colors="#607485",length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#edf1f4")
    for spine in ax.spines.values():
        spine.set_visible(False)
fig.text(.032,.055,"Bars show medians. Dots show three fresh processes per tool, with rotating order. File system caches were not cleared.",color="#486075",size=10)
fig.savefig("benchmarks/HFF.png",dpi=180)
