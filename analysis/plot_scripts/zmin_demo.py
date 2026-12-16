import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from _paths import OUT as O
rec=["x0387","x0397","x0426","x0678_best","x1093"]
mean=np.array([-6.0,-5.5,-6.4,-5.8,-6.1]); sd=np.array([1.2,1.0,1.3,1.1,1.2])  # illustrative set stats
raw={"Compound A":[-8.1,-6.0,-6.9,-6.2,-7.0],"Compound B":[-6.3,-7.9,-6.5,-5.9,-6.0],"Compound C":[-5.0,-5.2,-5.9,-5.4,-5.5]}
fig=plt.figure(figsize=(11,6.2)); ax=fig.add_axes([0,0,1,1]); ax.axis("off")
ax.text(.5,.94,"How z-min is calculated",ha="center",fontsize=17,weight="bold")
ax.text(.5,.83,r"$z_{i,r}=\dfrac{s_{i,r}-\mu_r}{\sigma_r}$        $\mathrm{z\text{-}min}_i=\min_{r\in\{1..5\}}\, z_{i,r}$",ha="center",fontsize=19,
        bbox=dict(boxstyle="round,pad=.6",fc="#eef3fa",ec="#3b6fb6"))
ax.text(.5,.70,r"$s_{i,r}$ = Glide SP score of ligand $i$ in receptor $r$ (5 XChem Mpro conformers);  $\mu_r,\sigma_r$ = mean and SD of receptor $r$'s scores over all ligands in the set."
        "\nLower (more negative) z-min = better predicted binding.",ha="center",va="center",fontsize=10)
cols=["Step 1: raw score $s_{i,r}$"]+[""]*4
hdr=["Ligand"]+rec+["z-min"]
rows=[["mean $\\mu_r$ (set)"]+[f"{m:.1f}" for m in mean]+[""],["SD $\\sigma_r$ (set)"]+[f"{s:.1f}" for s in sd]+[""]]
for n,v in raw.items():
    v=np.array(v); z=(v-mean)/sd
    rows.append([n+" raw"]+[f"{x:.1f}" for x in v]+[""])
    rows.append([n+" z"]+[f"{x:.2f}" for x in z]+[f"{z.min():.2f}\n(best: {rec[z.argmin()]})"])
t=ax.table(cellText=rows,colLabels=hdr,bbox=[.04,.03,.92,.58],cellLoc="center")
t.auto_set_font_size(False); t.set_fontsize(9.5)
for (r,c),cell in t.get_celld().items():
    if r==0: cell.set_facecolor("#3b6fb6"); cell.set_text_props(color="w",weight="bold")
    elif r<=2: cell.set_facecolor("#f2f2f2")
    elif rows[r-1][0].endswith(" z"):
        cell.set_facecolor("#fdf1e3")
        if c==6: cell.set_text_props(weight="bold",color="#c0392b")
ax.text(.5,.005,"Illustrative numbers only. In the plots, $\\mu_r$ and $\\sigma_r$ are computed separately for each set (de novo / 2d_stage 87k).",ha="center",fontsize=8.5,style="italic")
plt.savefig(O+"zmin_definition_demo.png",dpi=200)
