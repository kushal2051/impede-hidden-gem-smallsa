import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _paths import S, OUT as O, DATA, scores_in
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
def ld(p):
    d=pd.read_csv(p); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1); return d
box=("z-min = lowest per-receptor z-score over the\n5 conformers; each receptor's Glide SP scores\nare z-scored across all ligands in that library.\nLower = better. Raw score = best Glide SP\nscore of the 5 receptors.")
fig,ax=plt.subplots(1,2,figsize=(13,5.2),sharey=False)
for a,p,nm,c,lc in [(ax[0],"2d_stage_core","2d_stage_core (library)","#2f6db5","#0b2f66"),(ax[1],"denovo_top5pct_core","De novo (denovo_top5pct_core, 10k)","#2e9e4f","#0d4a22")]:
    d=ld(S(p)); t=d.nsmallest(200,"zmin"); r=np.corrcoef(d.zmin,d.best_score)[0,1]
    a.scatter(d.zmin,d.best_score,s=3,alpha=.25,color=c,lw=0,rasterized=True,label=f"all (n={len(d):,})")
    a.scatter(t.zmin,t.best_score,s=8,color=lc,label="top 200 by z-min")
    a.set(title=f"{nm}  (Pearson r = {r:.2f})",xlabel="z-min (lower = better)",ylabel="raw best Glide SP score (lower = better)")
    a.legend(loc="lower right",fontsize=8.5)
    a.text(.02,.98,box,transform=a.transAxes,ha="left",va="top",fontsize=8,bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
    print(nm,r)
plt.tight_layout(); plt.savefig(O+"zmin_vs_raw_score.png",dpi=200)
