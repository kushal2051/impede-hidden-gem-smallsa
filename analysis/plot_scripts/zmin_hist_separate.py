import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R=__import__("os").environ.get("MPRO_ROOT",".")+"/"; O=R+"runs/"
rec=["Mpro-x0387","Mpro-x0397","Mpro-x0426","Mpro-x0678_best","Mpro-x1093"]
def zmin(p):
    d=pd.read_csv(p); z=(d[rec]-d[rec].mean())/d[rec].std(); d["zmin"]=z.min(axis=1); return d
box=("z-min = for each receptor (5 XChem conformers),\nz-score the Glide SP score across all\nligands in this set: z = (score - mean)/sd;\nthen take the lowest z over the 5 receptors.\nLower = better predicted binding.")
def plot(d,name,out,extra=""):
    top=d.nsmallest(200,"zmin"); cut=top.zmin.max()
    fig,a=plt.subplots(figsize=(8,5))
    n,b,p=a.hist(d.zmin,bins=80,color="#9db7dc")
    a.hist(top.zmin,bins=b,color="#c0392b",label=f"top 200 (z-min ≤ {cut:.2f})")
    a.axvline(cut,color="#c0392b",ls="--",lw=1)
    a.set(title=f"{name}, n={len(d):,}",xlabel="z-min docking score (lower = better)",ylabel="compounds")
    a.legend(loc="upper left")
    a.text(.98,.97,box+extra,transform=a.transAxes,ha="right",va="top",fontsize=8.5,bbox=dict(boxstyle="round",fc="#f6f6f6",ec="#888"))
    plt.tight_layout(); plt.savefig(O+out,dpi=200); plt.close()
    return top
dn=zmin(O+"mpro_sp/results/scores.csv"); plot(dn,"De novo compounds (mpro_sp)","zmin_denovo.png")
st=zmin(O+"2d_stage_sp/results/scores.csv")
plot(st,"2d_stage_sp (87k compounds)","zmin_2d_stage.png")
