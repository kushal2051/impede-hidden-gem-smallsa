"""Docking figures f1-f5 for the top-N docked ligands.

Usage:
  python make_docking_figures.py [--poses poses] [--collected ../data/similarity_search/run3000_collected.csv]
                                 [--out ../figures_out/smallsa] [--prefix run3000] [--heatmap-n 50]

Inputs
  poses/top_poses_<conformer>_pv.maegz   Maestro pose-viewer files: entry 1 = receptor, the rest = ligand poses
                                         (the same top ligands re-docked into each conformer).
  --collected                            CSV with identifier,smiles for the library the ligands came from (for f5).
Needs: Schrodinger structconvert (to unpack .maegz), and an env with rdkit, prolif, MDAnalysis, pandas, matplotlib.
  (run with the venv python, e.g. a python from an env with those packages)

Outputs (<out>/<prefix>_f1..f5 .png/.pdf/.csv)
  f1 score distribution of the top ligands      f2 per-conformer scores + which conformer wins
  f3 contacts per residue by interaction type   f4 interaction fingerprint heatmap (top ligands)
  f5 property drift: top ligands vs the whole library
Interactions are detected with ProLIF on each ligand's best pose in its best conformer.
"""
import argparse, collections, re, subprocess, sys, tempfile, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors

warnings.filterwarnings("ignore")
RDLogger.DisableLog("rdApp.*")
import os
SCH = os.path.join(os.environ.get("SCHRODINGER", ""), "utilities", "structconvert")   # module load schrodinger first
if not os.environ.get("SCHRODINGER"):
    sys.exit("SCHRODINGER is not set: module load schrodinger/2026-2")
CONFS = ["Mpro-x0387", "Mpro-x0397", "Mpro-x0426", "Mpro-x0678_best", "Mpro-x1093"]
BLUE, ORANGE, GREEN, PINK, YELLOW, GREY = "#2a7de1", "#f37330", "#00b894", "#ef7fb0", "#f4a700", "#666666"
CAT = {"hbond": ["HBDonor", "HBAcceptor"], "hydrophobic": ["Hydrophobic"],
       "aromatic": ["FaceToFace", "EdgeToFace", "PiStacking", "CationPi", "PiCation"],
       "ionic": ["Cationic", "Anionic"], "halogen": ["XBDonor", "XBAcceptor"]}
CAT_COLOR = {"hbond": BLUE, "hydrophobic": ORANGE, "aromatic": GREEN, "ionic": YELLOW, "halogen": PINK}
INT2CAT = {i: c for c, l in CAT.items() for i in l}

ap = argparse.ArgumentParser()
ap.add_argument("--poses", default="poses")
ap.add_argument("--collected", default="../data/similarity_search/run3000_collected.csv")
ap.add_argument("--out", default="../figures_out/smallsa")
ap.add_argument("--prefix", default="run3000")
ap.add_argument("--heatmap-n", type=int, default=50)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
P = lambda n: str(out / f"{a.prefix}_{n}")

plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#cccccc", "axes.labelcolor": GREY, "xtick.color": GREY,
                     "ytick.color": GREY, "axes.spines.top": False, "axes.spines.right": False})


def heading(ax_or_fig, title, sub=None, x=0.0, fig=None):
    f = fig or ax_or_fig.figure
    ax_or_fig.set_title(title, loc="left", fontsize=15, pad=34 if sub else 12, color="#1a1a1a")
    if sub:
        ax_or_fig.text(0, 1.015, sub, transform=ax_or_fig.transAxes, fontsize=10, color=GREY, va="bottom")


def save(fig, name):
    fig.savefig(P(name) + ".png", dpi=250, bbox_inches="tight")
    fig.savefig(P(name) + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print("saved", P(name) + ".png", file=sys.stderr)


# ---------- 1. unpack the Maestro files ----------
tmp = Path(tempfile.mkdtemp(prefix="dockfig_"))
for c in CONFS:
    src = Path(a.poses) / f"top_poses_{c}_pv.maegz"
    (tmp / c).mkdir()
    subprocess.run([SCH, str(src), str(tmp / c / "all.sdf")], check=True, capture_output=True)
    subprocess.run([SCH, "-n", "1", str(src), str(tmp / c / "receptor.pdb")], check=True, capture_output=True)

# ---------- 2. scores ----------
rows, mols = [], {}
method = ""
for c in CONFS:
    sup = Chem.SDMolSupplier(str(tmp / c / "all.sdf"), removeHs=False)
    for i, m in enumerate(sup):
        if i == 0 or m is None or not m.HasProp("r_i_docking_score"):
            continue
        method = method or (m.GetProp("s_glide_docking_method") if m.HasProp("s_glide_docking_method") else "")
        rows.append({"conformer": c, "ligand": m.GetProp("_Name"), "score": float(m.GetProp("r_i_docking_score")), "pose": i})
        mols[(c, i)] = m
poses = pd.DataFrame(rows)
best_conf = poses.loc[poses.groupby(["conformer", "ligand"]).score.idxmin()]          # best pose per ligand per conformer
best = poses.loc[poses.groupby("ligand").score.idxmin()].sort_values("score").reset_index(drop=True)  # ensemble best
N = len(best)
method_label = "Glide"   # docking method property is "confgen"
print(f"{N} ligands, {len(poses)} poses; docking method: {method!r}", file=sys.stderr)

# ---------- f1 ----------
s = best.score
fig, ax = plt.subplots(figsize=(8, 4.8))
ax.hist(s, bins=30, color=BLUE, edgecolor="white")
ax.axvline(s.max(), color=GREY, ls="--", lw=1.8)
ax.text(s.max(), ax.get_ylim()[1] * 0.93, f" worst of the top {N}\n {s.max():.2f} kcal/mol", color="#111111", va="top", fontsize=10)
ax.set_xlabel("GlideScore (kcal/mol), best over conformers"); ax.set_ylabel("ligands")
ax.yaxis.grid(True, color="#e6e6e6"); ax.set_axisbelow(True)
heading(ax, f"GlideScore distribution, top {N} ligands",
        f"{N} ligands  ·  median {s.median():.2f}  ·  best {s.min():.2f} kcal/mol  ·  only the top {N} poses were provided, so no full-library histogram")
save(fig, "f1_score_distribution")
pd.DataFrame({"statistic": ["n", "best", "p25", "median", "p75", "worst"],
              "value": [N, s.min(), s.quantile(.25), s.median(), s.quantile(.75), s.max()]}).to_csv(P("f1_score_distribution.csv"), index=False)

# ---------- f2 ----------
groups = [(c, best_conf[best_conf.conformer == c].score.values) for c in CONFS] + [("ensemble best", best.score.values)]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.4), gridspec_kw={"width_ratios": [1.15, 1]})
stats = []
for k, (name, v) in enumerate(groups):
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    col = ORANGE if name == "ensemble best" else BLUE
    ax1.bxp([{"med": med, "q1": q1, "q3": q3, "whislo": v.min(), "whishi": v.max(), "fliers": []}], positions=[k], widths=0.5,
            patch_artist=True, showfliers=False, boxprops=dict(facecolor=col, edgecolor="white"),
            medianprops=dict(color="white", lw=2), whiskerprops=dict(color="#bbbbbb"), capprops=dict(color="#bbbbbb"))
    ax1.text(k + 0.3, med, f"{med:.2f}", ha="left", va="center", fontsize=9, color="#111111")
    stats.append({"conformer": name, "n_scored": len(v), "median": med, "best": v.min(), "worst": v.max()})
ax1.set_xticks(range(len(groups))); ax1.set_xticklabels([g[0] for g in groups], rotation=30, ha="right")
ax1.set_ylabel("GlideScore (kcal/mol)"); ax1.yaxis.grid(True, color="#e6e6e6"); ax1.set_axisbelow(True)
heading(ax1, "Score distribution per conformer", "box = middle 50%, whiskers = full range; the ensemble column is a minimum, so it is optimistically shifted")
wins = best.conformer.value_counts().reindex(CONFS).fillna(0).astype(int)
ax2.barh(range(len(CONFS)), wins.values, color=BLUE, height=0.55)
for k, v in enumerate(wins.values):
    ax2.text(v + N * 0.01, k, f"{v}  ({100 * v / N:.0f}%)", va="center", fontsize=10)
ax2.set_yticks(range(len(CONFS))); ax2.set_yticklabels(CONFS); ax2.invert_yaxis()
ax2.set_xlim(0, max(wins.max() * 1.25, 1)); ax2.set_xlabel("ligands where this conformer gave the best score")
ax2.xaxis.grid(True, color="#e6e6e6"); ax2.set_axisbelow(True)
heading(ax2, f"Which conformer wins, top {N}", "a single dominant conformer means the others cost compute without adding information")
fig.tight_layout(); save(fig, "f2_conformers")
t = pd.DataFrame(stats)
t["n_best_in_topN"] = [wins.get(c, 0) for c in CONFS] + [N]
t.to_csv(P("f2_conformers.csv"), index=False)

# ---------- interactions (ProLIF) ----------
import MDAnalysis as mda
import prolif as plf
inter = {}   # ligand -> {residue label -> set(categories)}
fp = plf.Fingerprint()
for c in CONFS:
    sub = best[best.conformer == c]
    if sub.empty:
        continue
    u = mda.Universe(str(tmp / c / "receptor.pdb"))
    prot = u.select_atoms("protein"); prot.guess_bonds()
    pmol = plf.Molecule.from_mda(prot)
    ligs, names = [], []
    for _, r in sub.iterrows():
        m = mols[(c, int(r.pose))]
        try:
            Chem.SanitizeMol(m)
            ligs.append(plf.Molecule.from_rdkit(m)); names.append(r.ligand)
        except Exception:
            inter[r.ligand] = {}
    fp.run_from_iterable(ligs, pmol, progress=False)
    df = fp.to_dataframe()
    for fi, name in enumerate(names):
        d = collections.defaultdict(set)
        row = df.iloc[fi]
        for (lg, pres, itype), val in row.items():
            if val and itype in INT2CAT:
                m = re.match(r"([A-Z]{3})(\d+)\.(\w+)", str(pres))
                label = f"{m.group(1).title()}{m.group(2)}:{m.group(3)}" if m else str(pres)
                d[label].add(INT2CAT[itype])
        inter[name] = d
print(f"interactions for {len(inter)} ligands", file=sys.stderr)

cnt = collections.defaultdict(lambda: collections.Counter())
for lig, d in inter.items():
    for res, cats in d.items():
        for cat in cats:
            cnt[res][cat] += 1
tab = pd.DataFrame(cnt).T.fillna(0).astype(int).reindex(columns=list(CAT), fill_value=0)
tab["total"] = tab.sum(axis=1)
tab = tab.sort_values("total", ascending=False)
top = tab.head(20)
top.index.name = "residue"
top.to_csv(P("f3_interaction_frequency.csv"))

# ---------- f3 ----------
fig, ax = plt.subplots(figsize=(9, 9))
left = np.zeros(len(top))
for cat in CAT:
    v = top[cat].values * 100 / N
    ax.barh(range(len(top)), v, left=left, color=CAT_COLOR[cat], height=0.6, edgecolor="white", label=cat)
    left += v
for k, tot in enumerate(left):
    ax.text(tot + 1.5, k, f"{tot:.0f}", va="center", fontsize=10)
ax.axvline(100, color=GREY, ls="--", lw=1.4)
ax.text(101, -0.9, "one contact per pose", color=GREY, fontsize=9)
ax.set_yticks(range(len(top))); ax.set_yticklabels(top.index); ax.invert_yaxis()
ax.set_xlabel(f"contacts per 100 top poses"); ax.xaxis.grid(True, color="#e6e6e6"); ax.set_axisbelow(True)
ax.set_xlim(0, max(130, left.max() * 1.15))
ax.legend(frameon=False, ncol=2, loc="lower right")
heading(ax, f"Binding-site contacts across the top {N} ligands",
        "contacts per 100 poses; one pose can make several interaction types with the same residue, so a row can exceed 100")
save(fig, "f3_interaction_frequency")

# ---------- f4 ----------
order = list(best.ligand[:a.heatmap_n])
res = list(top.index)
M = np.array([[len(inter.get(l, {}).get(r, ())) for r in res] for l in order], float)
pd.DataFrame(M, index=order, columns=res).rename_axis("ligand").to_csv(P("f4_plif_heatmap.csv"))
Mm = np.ma.masked_where(M == 0, M)
cmap = LinearSegmentedColormap.from_list("b", ["#cfe3fb", "#2a7de1", "#123f7a"]); cmap.set_bad("white")
fig, ax = plt.subplots(figsize=(11, 0.28 * len(order) + 3))
mesh = ax.pcolormesh(Mm, cmap=cmap, vmin=0.5, vmax=max(3, M.max()), edgecolors="#e6e6e6", linewidth=0.6)
ax.set_xticks(np.arange(len(res)) + 0.5); ax.set_xticklabels(res, rotation=90)
ax.set_yticks(np.arange(len(order)) + 0.5); ax.set_yticklabels([o.replace("____", "|") for o in order], fontsize=7)
ax.invert_yaxis(); ax.spines[:].set_visible(False)
cb = fig.colorbar(mesh, ax=ax, fraction=0.025, pad=0.02); cb.set_label("interaction types at this residue", color=GREY)
cb.set_ticks([1, 2, 3][:int(max(3, M.max()))])
heading(ax, f"Interaction fingerprint, top {len(order)} ligands", "rows ordered by score, best at the top; blank = no contact")
save(fig, "f4_plif_heatmap")

# ---------- f5 ----------
lib = pd.read_csv(a.collected)
sm = lib.set_index("identifier").smiles
top_smiles = [sm[l] for l in best.ligand if l in sm.index]
PROPS = [("MolWt", "Molecular weight (Da)", Descriptors.MolWt), ("MolLogP", "cLogP", Crippen.MolLogP),
         ("TPSA", "TPSA (A^2)", rdMolDescriptors.CalcTPSA), ("RotB", "Rotatable bonds", rdMolDescriptors.CalcNumRotatableBonds)]
prop = lambda smis: pd.DataFrame([{k: f(m) for k, _, f in PROPS} for m in (Chem.MolFromSmiles(s) for s in smis) if m is not None])
pl, pt = prop(lib.smiles), prop(top_smiles)
fig, axs = plt.subplots(1, 4, figsize=(16, 4))
rows5 = []
for ax, (k, title, _) in zip(axs, PROPS):
    lo, hi = min(pl[k].min(), pt[k].min()), max(pl[k].max(), pt[k].max())
    bins = np.arange(lo - .5, hi + 1.5, 1) if k == "RotB" else np.linspace(lo, hi, 30)
    ax.hist(pl[k], bins=bins, density=True, color="#4a90e2", edgecolor="white", label="full library")
    ax.hist(pt[k], bins=bins, density=True, histtype="step", color=ORANGE, lw=2.4, label=f"top {len(pt)}")
    ax.axvline(pl[k].median(), color="#4a90e2", ls=":"); ax.axvline(pt[k].median(), color=ORANGE, ls=":")
    ax.set_title(f"{title}\nmedian {pl[k].median():.3g} -> {pt[k].median():.3g}", loc="left", fontsize=11)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    rows5.append({"property": k, "library_median": pl[k].median(), "topN_median": pt[k].median(), "delta": pt[k].median() - pl[k].median()})
axs[0].set_ylabel("density"); axs[0].legend(frameon=False, fontsize=9)
fig.suptitle(f"Property drift: is the top-{len(pt)} just the biggest molecules in the library?  (library = {len(pl)} collected compounds)",
             x=0.01, ha="left", fontsize=13)
fig.tight_layout(); save(fig, "f5_property_drift")
pd.DataFrame(rows5).to_csv(P("f5_property_drift.csv"), index=False)
print(pd.DataFrame(rows5).round(2).to_string(index=False), file=sys.stderr)
print("conformer wins:", wins.to_dict(), file=sys.stderr)
