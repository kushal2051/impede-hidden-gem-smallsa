"""Figure: similarity between each query ligand and its library hits.
Usage: python3 make_similarity_figure.py [hits.csv] [out_prefix] [--n-queries N] [--direct-only]
  --n-queries N    number of queries submitted (shown in panel A even if some returned no hit)
  --direct-only    keep only rows with source == "direct" (hits found with the original queries; drops expansion hits)
"""
import sys
import pandas as pd
import matplotlib.pyplot as plt

args = [x for x in sys.argv[1:] if not x.startswith("--")]
n_queries = int(sys.argv[sys.argv.index("--n-queries") + 1]) if "--n-queries" in sys.argv else None
if n_queries is not None:
    args.remove(str(n_queries))
direct_only = "--direct-only" in sys.argv
hits = args[0] if len(args) > 0 else "hits.csv"
out = args[1] if len(args) > 1 else "figures/f6_hit_similarity"

d = pd.read_csv(hits)
if "status" in d.columns:
    d = d[d["status"] == "ok"]
if direct_only and "source" in d.columns:
    d = d[d["source"] == "direct"]
elif "root_query" in d.columns:
    d["query_id"] = d["root_query"]   # attribute expansion hits to the original query they descend from
top1 = d.groupby("query_id", as_index=False)["similarity"].max()   # closest collected hit for each query
n_hit_q = d["query_id"].nunique()
n_q = n_queries or n_hit_q
k = min(int(d["rank"].max()), 20)  # panel C shows at most the first 20 ranks

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

# A: all hits
ax[0].hist(d["similarity"], bins=40, color="#4c78a8", edgecolor="white")
ax[0].axvline(d["similarity"].median(), color="k", ls="--", lw=1,
              label=f"median {d['similarity'].median():.2f}")
ax[0].set(xlabel="Similarity (query vs hit)", ylabel="Number of hits",
          title=f"A. All hits ({len(d)} from {n_q} queries)")
ax[0].legend(frameon=False)

# B: best hit per query
ax[1].hist(top1["similarity"], bins=25, color="#f58518", edgecolor="white")
ax[1].axvline(top1["similarity"].median(), color="k", ls="--", lw=1,
              label=f"median {top1['similarity'].median():.2f}")
ax[1].set(xlabel="Similarity of the closest hit", ylabel="Number of queries",
          title="B. Closest hit per query")
ax[1].legend(frameon=False)

# C: similarity by hit rank
ranks = list(range(1, k + 1))
ax[2].boxplot([d.loc[d["rank"] == r, "similarity"] for r in ranks], positions=ranks,
              widths=0.6, patch_artist=True, boxprops=dict(facecolor="#54a24b", alpha=.7),
              medianprops=dict(color="k"), showfliers=False)
ax[2].set(xlabel="Hit rank", ylabel="Similarity", title="C. Similarity by hit rank")

for a in ax:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(out + ".png", dpi=300)
fig.savefig(out + ".pdf")

# per-query summary table behind the figure
s = d.groupby("query_id")["similarity"].agg(best="max", mean="mean", worst="min").reset_index()
s.to_csv(out + ".csv", index=False)
print(f"saved {out}.png/.pdf/.csv")
