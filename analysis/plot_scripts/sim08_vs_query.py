"""43 similarity hits with Tanimoto-like similarity >= 0.8 vs their own de novo query (core-constrained Glide SP, best_score).
Usage: python sim08_vs_query.py OUT_PNG"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
M=__import__("os").environ.get("MPRO_ROOT",".")+"/"; out=sys.argv[1]
if os.path.exists(out): sys.exit(f"refusing to overwrite {out}")
f=pd.read_csv(M+"similarity-search/final_collected.csv",usecols=["query_id","identifier","similarity"])
s=pd.read_csv(M+"runs/simhits_core/results/scores.csv",usecols=["title","best_score"]).rename(columns={"title":"identifier","best_score":"hit"})
d=pd.read_csv(M+"runs/denovo_top5pct_core/results/scores.csv",usecols=["title","best_score"])
dall=d.best_score; d=d.rename(columns={"title":"query_id","best_score":"query"})
m=f.merge(s,on="identifier").merge(d,on="query_id"); m=m[m.similarity>=.8].copy(); m["delta"]=m.hit-m["query"]
print(m.sort_values("delta")[["query_id","identifier","similarity","query","hit","delta"]].to_string(index=False))
print(f"n={len(m)} queries={m.query_id.nunique()} | hit better: {(m.delta<0).sum()} | median query {m['query'].median():.2f} hit {m.hit.median():.2f} | median delta {m.delta.median():.2f} | corr {m.hit.corr(m['query']):.2f}")
INK,INK2,GRID="#191919","#666666","#d8d8d8"; C={"q":"#008a17","h":"#d9630b","a":"#999999"}
fig,(a1,a2)=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={"width_ratios":[1.1,1]})
bins=np.linspace(min(m.hit.min(),m["query"].min(),dall.min()),max(m.hit.max(),m["query"].max()),22)
a1.hist(dall,bins=bins,density=True,color=C["a"],alpha=.25,label=f"All de novo (n={len(dall):,}, median {dall.median():.2f})")
a1.hist(m["query"],bins=bins,density=True,color=C["q"],alpha=.5,label=f"Their {m.query_id.nunique()} queries (median {m['query'].median():.2f})")
a1.hist(m.hit,bins=bins,density=True,color=C["h"],alpha=.5,label=f"43 hits, sim ≥ 0.8 (median {m.hit.median():.2f})")
for v,c in((dall.median(),C["a"]),(m["query"].median(),C["q"]),(m.hit.median(),C["h"])): a1.axvline(v,color=c,ls="--",lw=1.5)
a1.set_xlabel("Core-constrained Glide SP score (lower = better)",fontsize=9); a1.set_ylabel("density",fontsize=9); a1.legend(fontsize=7.8,loc="upper left",frameon=False)
lo=min(m.hit.min(),m["query"].min())-.2; hi=max(m.hit.max(),m["query"].max())+.2
a2.plot([lo,hi],[lo,hi],color=INK2,lw=1); a2.scatter(m["query"],m.hit,c=m.similarity,cmap="viridis",s=34,edgecolor="white",lw=.5,zorder=3)
a2.set_xlim(lo,hi); a2.set_ylim(lo,hi); a2.set_xlabel("query score",fontsize=9); a2.set_ylabel("hit score",fontsize=9)
a2.text(.03,.95,"hit worse than query ↑",transform=a2.transAxes,fontsize=8,color=INK2,va="top"); a2.text(.97,.04,"hit better ↓",transform=a2.transAxes,fontsize=8,color=INK2,ha="right")
cb=fig.colorbar(a2.collections[0],ax=a2,fraction=.046); cb.set_label("similarity",fontsize=8)
for ax in (a1,a2):
    for sp in("top","right"): ax.spines[sp].set_visible(False)
    for sp in("left","bottom"): ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=INK2,labelsize=8.5)
fig.suptitle("Similarity hits with sim ≥ 0.8 vs their own de novo query",fontsize=11.5,color=INK)
plt.tight_layout(); plt.savefig(out,dpi=200); print("wrote",out)
