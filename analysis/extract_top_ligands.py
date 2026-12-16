"""Extract the top-N ligands of a gdock run with their SMILES and per-receptor scores.

usage: python extract_top_ligands.py RUN_DIR [N]
  RUN_DIR  a gdock run directory (needs results/scores.csv and run_config.json)
  N        how many to take, ranked on best_score (default 200)

Writes into RUN_DIR/results/:
  top<N>_ligands.csv   rank, title, SMILES, best_score, best_conformer,
                       n_conformers_scored, spread, and one column per receptor
  top<N>.smi           "SMILES title", ready for LigPrep or a similarity search
The SMILES come from the library named in run_config.json, so IDs are joined,
never re-derived from the poses.
"""
import json, os, sys
import pandas as pd

run = os.path.abspath(sys.argv[1])
N = int(sys.argv[2]) if len(sys.argv) > 2 else 200
# RUN_DIR is a gdock run (RUN/results/scores.csv) or a shipped results/<run> folder (scores.csv directly inside)
res = run if os.path.exists(os.path.join(run, "scores.csv")) else os.path.join(run, "results")
cfg = json.load(open(os.path.join(run, "run_config.json")))

sc = pd.read_csv(os.path.join(res, "scores.csv"))
# scores.csv ships its own rank over the whole run; recompute it for the subset
top = (sc.nsmallest(N, "best_score")
         .drop(columns=["rank"], errors="ignore")
         .reset_index(drop=True))
top.insert(0, "rank", range(1, len(top) + 1))

lib = cfg["ligands"]
if not os.path.exists(lib):   # run_config.json records the original machine's path: find the same file in data/
    repo = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    hits = [os.path.join(d, os.path.basename(lib)) for d, _, fs in os.walk(os.path.join(repo, "data"))
            if os.path.basename(lib) in fs]
    if not hits:
        sys.exit(f"ligand library {lib} not found, and no {os.path.basename(lib)} under data/")
    lib = hits[0]
smi = pd.read_csv(lib, sep=r"\s+", header=None, names=["SMILES", "title"],
                  engine="python")
n_before = len(top)
top = top.merge(smi, on="title", how="left")
missing = int(top.SMILES.isna().sum())
assert len(top) == n_before, "merge changed the row count - duplicate titles?"

cols = ["rank", "title", "SMILES", "best_score", "best_conformer",
        "n_conformers_scored", "spread"] + [c for c in sc.columns
                                            if c.startswith("Mpro-")]
top = top[[c for c in cols if c in top.columns]]
out_csv = f"{res}/top{N}_ligands.csv"
out_smi = f"{res}/top{N}.smi"
top.to_csv(out_csv, index=False)
top.dropna(subset=["SMILES"])[["SMILES", "title"]].to_csv(
    out_smi, sep=" ", header=False, index=False)

print(f"wrote {out_csv}")
print(f"wrote {out_smi}")
print(f"\n{len(top)} ligands, SMILES missing for {missing}")
print(f"best_score  {top.best_score.min():.3f} .. {top.best_score.max():.3f}"
      f"   median {top.best_score.median():.3f}")
print("\nbest conformer counts:")
print(top.best_conformer.value_counts().to_string())
print(f"\nfirst 5:\n{top.head()[['rank','title','SMILES','best_score']].to_string(index=False)}")
