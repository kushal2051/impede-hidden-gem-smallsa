"""Figure: query ligands next to their nearest library hits (structures).
Usage: python3 make_hits_structures_figure.py [--queries 6] [--hits 3] [--ids lig1,lig2]
Needs RDKit (use the admet-list env). Queries are picked evenly across the range of
closest-hit similarity unless --ids is given.
"""
import argparse, textwrap
import pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Draw

ap = argparse.ArgumentParser()
ap.add_argument("--hits-file", default="hits.csv")
ap.add_argument("--queries-file", default="", help="CSV with id,smiles of the queries (needed if the hits file has no `query` column)")
ap.add_argument("--out", default="figures/f7_query_vs_hits")
ap.add_argument("--queries", type=int, default=3)
ap.add_argument("--hits", type=int, default=3)
ap.add_argument("--ids", default="")
ap.add_argument("--max-sim", type=float, default=0.99, help="skip queries whose closest hit is more similar than this")
ap.add_argument("--title-size", type=float, default=16)
a = ap.parse_args()

d = pd.read_csv(a.hits_file)
if "status" in d.columns:
    d = d[d["status"] == "ok"]
if "source" in d.columns:                      # only hits found with the original queries
    d = d[d["source"] == "direct"]
if "query" not in d.columns:
    q = pd.read_csv(a.queries_file).set_index("id")["smiles"]
    d["query"] = d["query_id"].map(q)
    d = d[d["query"].notna()]
d = d.sort_values(["query_id", "similarity"], ascending=[True, False])
d["rank"] = d.groupby("query_id").cumcount() + 1   # rank among the collected hits of each query
best = d[d["rank"] == 1].sort_values("similarity", ascending=False).reset_index(drop=True)
if a.ids:
    ids = a.ids.split(",")
else:
    # evenly spaced through the similarity-sorted list (skip near-copies above --max-sim)
    pool = best[best["similarity"] < a.max_sim].reset_index(drop=True)
    idx = [round(i * (len(pool) - 1) / (a.queries - 1)) for i in range(a.queries)]
    ids = list(pool.loc[idx, "query_id"])

ncol = a.hits + 1
fig, axes = plt.subplots(len(ids), ncol, figsize=(4.6 * ncol, 4.4 * len(ids)), squeeze=False)
for r, qid in enumerate(ids):
    g = d[d["query_id"] == qid].sort_values("rank").head(a.hits)
    items = [(g.iloc[0]["query"], f"Query: {qid}")] + [
        (h["smiles"], f"Hit {int(h['rank'])}  sim {h['similarity']:.2f}\n" + "\n".join(textwrap.wrap(h['identifier'].replace('____', ' | '), 30)))
        for _, h in g.iterrows()]
    for c in range(ncol):
        ax = axes[r][c]
        ax.axis("off")
        if c < len(items):
            smi, label = items[c]
            m = Chem.MolFromSmiles(smi)
            if m is not None:
                ax.imshow(Draw.MolToImage(m, size=(900, 700)))
            ax.set_title(label, fontsize=a.title_size, fontweight="bold", color="#c0392b" if c == 0 else "k")
fig.tight_layout(h_pad=2.0)
fig.savefig(a.out + ".png", dpi=300)
fig.savefig(a.out + ".pdf")
print("saved", a.out, "queries:", ids)
