import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _paths import S, OUT as O, DATA, scores_in
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
box=("z-min = lowest per-receptor z-score over the\n5 conformers; each receptor's Glide SP scores\nare z-scored across all ligands in that library.\nLower = better. Raw score = best Glide SP\nscore of the 5 receptors.")
for p,tag,nm,c,lc in [("2d_stage_core","2d_stage","2d_stage_core (library)","#9db7dc","#2f6db5"),("denovo_top5pct_core","denovo","De novo (denovo_top5pct_core, 10k)","#a9d8b8","#2e9e4f")]:
    d=pd.read_csv(S(p)); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1)
    t=d.nsmallest(200,"zmin")
    for col,xl,fn in [("zmin","z-min (lower = better)","zmin"),("best_score","raw best Glide SP score (lower = better)","raw")]:
        fig,a=plt.subplots(figsize=(8,5)); _,b,_=a.hist(d[col],bins=80,color=c,label=f"all (n={len(d):,})")
        a.hist(t[col],bins=b,color=lc,label=f"top 200 by z-min")
        a.set(title=f"{nm}: {fn}",xlabel=xl,ylabel="compounds"); a.legend(loc="upper left")
        a.text(.98,.97,box,transform=a.transAxes,ha="right",va="top",fontsize=8.5,bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
        plt.tight_layout(); plt.savefig(f"{O}hist_{tag}_{fn}.png",dpi=200); plt.close()
