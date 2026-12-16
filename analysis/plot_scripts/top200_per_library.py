import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _paths import S, OUT as O, DATA, scores_in
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
box=("z-min = lowest per-receptor z-score over the\n5 conformers; each receptor's Glide SP scores\nare z-scored across all ligands in that library.\nLower = better.")
for p,tag,nm,c in [("2d_stage_core","2d_stage","2d_stage_core (library)","#2f6db5"),("denovo_top5pct_core","denovo","De novo (denovo_top5pct_core, 10k)","#2e9e4f")]:
    d=pd.read_csv(S(p)); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1)
    t=d.nsmallest(200,"zmin")
    fig,ax=plt.subplots(1,2,figsize=(12,4.6))
    for a,col,xl,ti in [(ax[0],"zmin","z-min (lower = better)","Top 200 by z-min"),(ax[1],"best_score","raw best Glide SP score (lower = better)","Same top 200, raw best score")]:
        a.hist(t[col],bins=30,color=c,alpha=.75,label=f"{nm} top 200 (median {t[col].median():.2f})")
        a.set(title=ti,xlabel=xl,ylabel="compounds"); a.legend(fontsize=8.5,loc="upper left")
    ax[0].text(.02,.7,box,transform=ax[0].transAxes,fontsize=8,va="top",bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
    plt.tight_layout(); plt.savefig(f"{O}top200_{tag}.png",dpi=200); plt.close()
