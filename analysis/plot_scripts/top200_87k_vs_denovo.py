import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
O=__import__("os").environ.get("MPRO_ROOT",".")+"/runs/"
RANK=sys.argv[1] if len(sys.argv)>1 else "best_score"   # how the top 200 are chosen: "best_score" (raw, default; matches generate.py / top-1% rule) or "zmin"
assert RANK in ("best_score","zmin")
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
def ld(p):
    d=pd.read_csv(p); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1); return d.nsmallest(200,RANK)
st=ld(O+"2d_stage_sp/results/scores.csv"); dn=ld(O+"mpro_sp/results/scores.csv")
fig,ax=plt.subplots(1,2,figsize=(12,4.6))
for a,col,xl in [(ax[0],"zmin","z-min (z-scored within each set; lower = better)"),(ax[1],"best_score","raw Glide SP score, best of 5 receptors (kcal/mol-like; lower = better)")]:
    bins=np.linspace(min(st[col].min(),dn[col].min()),max(st[col].max(),dn[col].max()),35)
    a.hist(st[col],bins=bins,color="#2f6db5",alpha=.65,label=f"2d_stage_sp top 200 (median {st[col].median():.2f})")
    a.hist(dn[col],bins=bins,color="#2e9e4f",alpha=.65,label=f"De novo top 200 (median {dn[col].median():.2f})")
    a.set(xlabel=xl,ylabel="compounds"); a.legend(fontsize=8.5)
nm={"best_score":"raw best score","zmin":"z-min"}[RANK]
ax[0].set_title(f"Top 200 by {nm}: z-min axis" if RANK=="best_score" else "Top 200 by z-min"); ax[1].set_title(f"Top 200 by {nm}: raw score axis" if RANK=="best_score" else "Same top-200 sets, raw best score")
ax[0].text(.02,.62,"z-min = lowest per-receptor z-score\nover the 5 conformers, z-scored\nwithin its own library (87k / 10k),\nso the z axis is not comparable\nacross libraries",transform=ax[0].transAxes,fontsize=8,bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
plt.tight_layout(); plt.savefig(O+("top200_87k_vs_denovo.png" if RANK=="best_score" else "top200_87k_vs_denovo_zmin_ranked.png"),dpi=200)
print(st.zmin.describe()[["min","50%","max"]].tolist(),dn.zmin.describe()[["min","50%","max"]].tolist())
print(st.best_score.describe()[["min","50%","max"]].tolist(),dn.best_score.describe()[["min","50%","max"]].tolist())
