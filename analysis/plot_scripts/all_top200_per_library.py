import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _paths import S, OUT as O, DATA, scores_in
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
box=("z-min = lowest per-receptor z-score over the\n5 conformers; each receptor's Glide SP scores\nare z-scored across all ligands in that library.\nLower = better.")
for p,tag,nm,c,dk in [("2d_stage_core","2d_stage","2d_stage_core (library)","#a9c0e3","#123f82"),("denovo_top5pct_core","denovo","De novo (denovo_top5pct_core, 10k)","#aedcbc","#0f5a2a")]:
    d=pd.read_csv(S(p)); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1)
    t=d.nsmallest(200,"zmin")
    fig,ax=plt.subplots(1,2,figsize=(12,4.6))
    for a,col,xl,ti in [(ax[0],"zmin","z-min (lower = better)","z-min, all compounds"),(ax[1],"best_score","raw best Glide SP score (lower = better)","Raw best score, all compounds")]:
        _,b,_=a.hist(d[col],bins=80,color=c,label=f"all (n={len(d):,})")
        a.hist(t[col],bins=b,color=dk,label="top 200 by z-min")
        a.set(title=f"{nm}: {ti}",xlabel=xl,ylabel="compounds"); a.legend(fontsize=8.5,loc="upper left")
    ax[0].set_ylim(0,ax[0].get_ylim()[1]*1.3); ax[1].set_ylim(0,ax[1].get_ylim()[1]*1.15)
    ax[0].text(.98,.97,box,transform=ax[0].transAxes,fontsize=8,va="top",ha="right",bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
    plt.tight_layout(); plt.savefig(f"{O}all_top200_{tag}.png",dpi=200); plt.close()
