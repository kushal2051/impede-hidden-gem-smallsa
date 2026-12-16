#!/usr/bin/env python
"""report.py - interactions and figures for a gdock run.

Runs in a plain conda env (no Schrodinger license needed):
    $ENV/bin/python report.py -o <run_dir>

Reads <run_dir>/results/{manifest.json, scores.csv, poses/, receptors_pdb/}
as written by `gdock.py collect`, and writes figures + the CSV behind each one
to <run_dir>/results/figures/.
"""
import argparse
import json
import os
import sys
import textwrap
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plif

# ----------------------------------------------------------------- tokens ----
# Categorical slots in fixed order; validated with the dataviz palette
# validator (light surface, adjacent pairs: all checks pass, contrast WARN ->
# every figure carries direct value labels and a CSV table beside it).
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
SURFACE = "#ffffff"
TEXT_1 = "#191919"
TEXT_2 = "#666666"
GRID = "#e8e8e8"
MUTED = "#c4c4c4"
# Sequential blue ramp, light -> dark, one hue (never a rainbow).
SEQ = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced",
       "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96",
       "#0e3d7e"]
BLUES = LinearSegmentedColormap.from_list("seq_blue", SEQ)
TYPE_COLOR = dict(zip(plif.TYPES, SERIES))


def style():
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.size": 9, "font.family": "DejaVu Sans",
        "text.color": TEXT_1, "axes.labelcolor": TEXT_2,
        "xtick.color": TEXT_2, "ytick.color": TEXT_2,
        "axes.edgecolor": GRID, "axes.linewidth": 0.8,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.grid": False, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False,
        "figure.dpi": 150, "savefig.bbox": "tight", "savefig.dpi": 200,
    })


def finish(ax, title, subtitle=None, xlabel=None, ylabel=None, xgrid=False,
           wrap=78):
    """Recessive chrome: hairline grid on the measure axis only.

    The subtitle sits between the title and the axes, so the title pad has to
    grow with the number of wrapped subtitle lines or they collide."""
    if xgrid:
        ax.xaxis.grid(True)
    else:
        ax.yaxis.grid(True)
    ax.set_axisbelow(True)
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    lines = textwrap.wrap(subtitle, wrap) if subtitle else []
    pad = 8 + 11 * len(lines)
    ax.set_title(title, loc="left", fontsize=11, color=TEXT_1, pad=pad)
    if lines:
        ax.annotate("\n".join(lines), xy=(0, 1.0), xytext=(0, 5),
                    xycoords="axes fraction", textcoords="offset points",
                    ha="left", va="bottom", fontsize=8.5, color=TEXT_2,
                    linespacing=1.35)


def save(fig, fdir, name, table=None):
    png = os.path.join(fdir, name + ".png")
    fig.savefig(png)
    plt.close(fig)
    msg = f"  {name}.png"
    if table is not None:
        csvp = os.path.join(fdir, name + ".csv")
        table.to_csv(csvp, index=False)
        msg += f"  + {name}.csv"
    print(msg, flush=True)


# ------------------------------------------------------------- figure 1 ----
def fig_score_distribution(df, man, fdir):
    s = df["best_score"].dropna().values
    top_n = min(man["top_n"], len(s))
    cutoff = np.sort(s)[top_n - 1]
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    ax.hist(s, bins=60, color=SERIES[0], edgecolor=SURFACE, linewidth=0.6)
    ax.axvline(cutoff, color=TEXT_2, linestyle="--", linewidth=1.2)
    ax.annotate(f"top {top_n} cutoff\n{cutoff:.2f} kcal/mol",
                xy=(cutoff, ax.get_ylim()[1] * 0.92), xytext=(6, 0),
                textcoords="offset points", ha="left", va="top",
                fontsize=8.5, color=TEXT_1)
    med, best = float(np.median(s)), float(s.min())
    finish(ax, f"{man['precision']} GlideScore distribution",
           f"{len(s):,} ligands  ·  median {med:.2f}  ·  best {best:.2f} kcal/mol",
           "GlideScore (kcal/mol), best over conformers" if len(man["conformers"]) > 1
           else "GlideScore (kcal/mol)", "ligands")
    tbl = pd.DataFrame({"statistic": ["n", "best", "p1", "p5", "median",
                                      "mean", "worst", f"top{top_n}_cutoff"],
                        "value": [len(s), best, np.percentile(s, 1),
                                  np.percentile(s, 5), med, s.mean(),
                                  s.max(), cutoff]})
    save(fig, fdir, "f1_score_distribution", tbl)
    return cutoff


# ------------------------------------------------------------- figure 2 ----
def fig_conformers(df, man, fdir):
    """Per-conformer score distributions + who wins. Conformer identity is
    carried by POSITION, so every box is slot 1; the ensemble-best series is
    the only one that needs its own hue."""
    confs = man["conformers"]
    if len(confs) < 2:
        return
    data = [df[c].dropna().values for c in confs]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.2),
                             gridspec_kw={"width_ratios": [1.45, 1],
                                          "wspace": 0.30})

    ax = axes[0]
    series = data + [df["best_score"].dropna().values]
    labels = confs + ["ensemble best"]
    bp = ax.boxplot(series, vert=True, widths=0.55, showfliers=False,
                    patch_artist=True, medianprops=dict(color=SURFACE, linewidth=1.4),
                    whiskerprops=dict(color=MUTED, linewidth=1.0),
                    capprops=dict(color=MUTED, linewidth=1.0))
    for i, box in enumerate(bp["boxes"]):
        box.set(facecolor=SERIES[1] if i == len(confs) else SERIES[0],
                edgecolor=SURFACE, linewidth=1.2)
    for i, v in enumerate(series):
        ax.annotate(f"{np.median(v):.2f}", xy=(i + 1, np.median(v)),
                    xytext=(0, -11), textcoords="offset points", ha="center",
                    fontsize=8, color=TEXT_1)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=SERIES[0], ec=SURFACE),
               plt.Rectangle((0, 0), 1, 1, fc=SERIES[1], ec=SURFACE)]
    ax.legend(handles, ["single conformer", "best over ensemble"],
              loc="lower right", fontsize=8)
    finish(ax, "Score distribution per conformer",
           "medians labelled; the ensemble column is a minimum, so it is "
           "optimistically shifted", None, "GlideScore (kcal/mol)")

    ax = axes[1]
    top = df.nsmallest(min(man["top_n"], len(df)), "best_score")
    cnt = Counter(top["best_conformer"])
    # Keep every conformer, including those that never win - "this one is
    # dead weight" is exactly what the panel is for.
    ordered = list(confs)
    vals = [cnt.get(c, 0) for c in ordered]
    y = np.arange(len(ordered))
    ax.barh(y, vals, height=0.6, color=SERIES[0], edgecolor=SURFACE,
            linewidth=1.2)
    for i, v in enumerate(vals):
        ax.annotate(f"{v}  ({100*v/max(1,sum(vals)):.0f}%)", xy=(v, i),
                    xytext=(5, 0), textcoords="offset points", va="center",
                    fontsize=8.5, color=TEXT_1)
    ax.set_yticks(y)
    ax.set_yticklabels(ordered, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, max(max(vals), 1) * 1.34)
    finish(ax, f"Which conformer wins, top {len(top)}",
           "a single dominant conformer means the others cost compute "
           "without adding information",
           "ligands where this conformer gave the best score", None, xgrid=True)

    rows = [{"conformer": c, "n_scored": int(df[c].notna().sum()),
             "median": float(df[c].median()), "best": float(df[c].min()),
             "n_best_in_topN": int(cnt.get(c, 0))} for c in confs]
    save(fig, fdir, "f2_conformers", pd.DataFrame(rows))


# ------------------------------------------------------------- figure 3 ----
def fig_interaction_frequency(plif_df, man, fdir, n_poses, max_res=20):
    if plif_df.empty:
        print("  (no interactions detected - skipping f3/f4)")
        return
    piv = (plif_df.pivot_table(index="residue", columns="type", values="ligand",
                               aggfunc="nunique", fill_value=0)
           .reindex(columns=plif.TYPES, fill_value=0))
    piv["total"] = piv.sum(axis=1)
    piv = piv.sort_values("total", ascending=False).head(max_res)
    frac = piv[plif.TYPES] / n_poses * 100.0

    fig, ax = plt.subplots(figsize=(8.4, max(3.6, 0.32 * len(piv) + 1.6)))
    y = np.arange(len(piv))
    left = np.zeros(len(piv))
    for t in plif.TYPES:
        v = frac[t].values
        if v.sum() == 0:
            continue
        ax.barh(y, v, left=left, height=0.62, color=TYPE_COLOR[t],
                edgecolor=SURFACE, linewidth=2.0, label=t)
        left += v
    for i, v in enumerate(left):
        ax.annotate(f"{v:.0f}", xy=(v, i), xytext=(5, 0),
                    textcoords="offset points", va="center", fontsize=8.5,
                    color=TEXT_1)
    # One pose can make several interaction types with the same residue, so a
    # stacked total may exceed 100. Count per 100 poses rather than claim a
    # percentage of poses, and mark where "one contact per pose" falls.
    if left.max() > 100:
        ax.axvline(100, color=TEXT_2, linestyle="--", linewidth=1.0)
        # top of the axis (y is inverted) so it cannot collide with the legend
        ax.annotate("one contact per pose", xy=(100, -0.52), xytext=(4, 0),
                    textcoords="offset points", va="center", fontsize=7.5,
                    color=TEXT_2)
    ax.set_yticks(y)
    ax.set_yticklabels(piv.index, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, left.max() * 1.20)
    ax.legend(loc="lower right", fontsize=8, ncol=2)
    finish(ax, f"Binding-site contacts across the top {man['top_n']} ligands",
           f"contacts per 100 of the {n_poses} top poses; one pose can make "
           f"several interaction types with the same residue, so a row can "
           f"exceed 100",
           "contacts per 100 top poses", None, xgrid=True)
    out = piv.reset_index()
    out.columns.name = None
    save(fig, fdir, "f3_interaction_frequency", out)
    return piv.index.tolist()


# ------------------------------------------------------------- figure 4 ----
def fig_plif_heatmap(plif_df, residues, man, fdir, scores, max_lig=50):
    """Ligand x residue contact-count map. Sequential single-hue ramp."""
    if plif_df.empty or not residues:
        return
    ligs = [l for l in scores["title"].tolist()
            if l in set(plif_df["ligand"])][:max_lig]
    if not ligs:
        return
    m = (plif_df[plif_df["ligand"].isin(ligs) &
                 plif_df["residue"].isin(residues)]
         .pivot_table(index="ligand", columns="residue", values="type",
                      aggfunc="nunique", fill_value=0)
         .reindex(index=ligs, columns=residues, fill_value=0))

    fig, ax = plt.subplots(figsize=(0.42 * len(residues) + 3.2,
                                   0.19 * len(ligs) + 2.4))
    vmax = max(1, int(m.values.max()))
    # 0 = no contact. Mask it so it reads as blank surface rather than as the
    # lightest step of the ramp, which looks like "a little bit of contact".
    masked = np.ma.masked_where(m.values == 0, m.values)
    cmap = BLUES.copy()
    cmap.set_bad(SURFACE)
    im = ax.imshow(masked, cmap=cmap, aspect="auto", vmin=0.5, vmax=vmax + 0.5,
                   interpolation="nearest")
    ax.set_xticks(range(len(residues)))
    ax.set_xticklabels(residues, rotation=90, fontsize=7.5)
    ax.set_yticks(range(len(ligs)))
    ax.set_yticklabels(ligs, fontsize=6)
    ax.set_xticks(np.arange(-.5, len(residues), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ligs), 1), minor=True)
    ax.grid(which="minor", color=GRID, linewidth=0.7)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02,
                      ticks=range(1, vmax + 1))
    cb.set_label("interaction types at this residue", fontsize=8, color=TEXT_2)
    cb.outline.set_visible(False)
    finish(ax, f"Interaction fingerprint, top {len(ligs)} ligands",
           "rows ordered by score, best at the top; blank = no contact")
    ax.yaxis.grid(False)
    save(fig, fdir, "f4_plif_heatmap", m.reset_index())


# ------------------------------------------------------------- figure 5 ----
# (column, axis label, median format, integer-valued?)
PROPS = [("MolWt", "Molecular weight (Da)", "{:.0f}", False),
         ("MolLogP", "cLogP", "{:.2f}", False),
         ("TPSA", "TPSA (A^2)", "{:.0f}", False),
         ("NumRotatableBonds", "Rotatable bonds", "{:.0f}", True)]


def compute_props(smiles_iter):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    rows = []
    for smi, name in smiles_iter:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        rows.append({"title": name, "MolWt": Descriptors.MolWt(m),
                     "MolLogP": Crippen.MolLogP(m),
                     "TPSA": rdMolDescriptors.CalcTPSA(m),
                     "NumRotatableBonds": rdMolDescriptors.CalcNumRotatableBonds(m),
                     "HeavyAtoms": m.GetNumHeavyAtoms()})
    return pd.DataFrame(rows)


def fig_property_drift(lib_props, top_titles, man, fdir):
    """Docking scores correlate with size. If the top-N is simply the biggest
    molecules in the library, the ranking is an artefact, not a signal."""
    if lib_props.empty:
        print("  (no library SMILES available - skipping f5)")
        return
    top = lib_props[lib_props["title"].isin(top_titles)]
    if top.empty:
        print("  (top-N titles do not match the library SMILES - skipping f5)")
        return
    fig, axes = plt.subplots(1, 4, figsize=(14.5, 3.6))
    for ax, (col, lab, fmt, is_int) in zip(axes, PROPS):
        a, b = lib_props[col].dropna(), top[col].dropna()
        lo, hi = float(min(a.min(), b.min())), float(max(a.max(), b.max()))
        if is_int:
            bins = np.arange(np.floor(lo) - 0.5, np.ceil(hi) + 1.5, 1.0)
        else:
            bins = np.linspace(lo, hi, 30)
        ax.hist(a, bins=bins, density=True, color=SERIES[0], alpha=0.85,
                edgecolor=SURFACE, linewidth=0.4, label="full library")
        ax.hist(b, bins=bins, density=True, histtype="step", color=SERIES[1],
                linewidth=1.8, label=f"top {len(b)}")
        ax.axvline(a.median(), color=SERIES[0], linewidth=1.0, linestyle=":")
        ax.axvline(b.median(), color=SERIES[1], linewidth=1.0, linestyle=":")
        ax.set_yticks([])
        finish(ax, lab,
               "median " + fmt.format(a.median()) + " -> " + fmt.format(b.median()),
               None, None, wrap=30)
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_ylabel("density")
    fig.suptitle("Property drift: is the top-N just the biggest molecules in "
                 "the library?", x=0.0, ha="left", fontsize=11, color=TEXT_1,
                 y=1.13)
    rows = []
    for col, lab, fmt, is_int in PROPS:
        rows.append({"property": col,
                     "library_median": float(lib_props[col].median()),
                     "topN_median": float(top[col].median()),
                     "delta": float(top[col].median() - lib_props[col].median())})
    save(fig, fdir, "f5_property_drift", pd.DataFrame(rows))


# ------------------------------------------------------------- figure 6 ----
def fig_efficiency(df, lib_props, man, fdir, cutoff):
    """Score vs size, with ligand efficiency. Emphasis encoding: the top-N is
    the only coloured series."""
    if lib_props.empty or "HeavyAtoms" not in lib_props:
        return
    m = df.merge(lib_props[["title", "HeavyAtoms"]], on="title", how="inner")
    if m.empty:
        return
    m = m[m["HeavyAtoms"] > 0]
    is_top = m["best_score"] <= cutoff
    bg = m[~is_top]
    MAXPTS = 40000
    if len(bg) > MAXPTS:
        bg = bg.sample(MAXPTS, random_state=0)
        bg_label = f"library (random {MAXPTS:,} of {int((~is_top).sum()):,})"
    else:
        bg_label = "rest of library"
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))

    ax = axes[0]
    ax.scatter(bg["HeavyAtoms"], bg["best_score"],
               s=7, c=MUTED, linewidths=0, alpha=0.5, label=bg_label)
    ax.scatter(m.loc[is_top, "HeavyAtoms"], m.loc[is_top, "best_score"],
               s=16, c=SERIES[0], linewidths=0.5, edgecolors=SURFACE,
               label=f"top {int(is_top.sum())}")
    ax.legend(loc="upper right", fontsize=8, markerscale=1.4)
    finish(ax, "Score vs molecular size",
           "an upward-sloping cloud means the score is partly counting atoms",
           "heavy atoms", "GlideScore (kcal/mol)")

    ax = axes[1]
    le = -m["best_score"] / m["HeavyAtoms"]
    bins = np.linspace(float(le.min()), float(le.max()), 45)
    ax.hist(le[~is_top], bins=bins, color=MUTED, edgecolor=SURFACE,
            linewidth=0.4, label="rest of library")
    ax.hist(le[is_top], bins=bins, color=SERIES[0], edgecolor=SURFACE,
            linewidth=0.4, label=f"top {int(is_top.sum())}")
    ax.legend(loc="upper right", fontsize=8)
    finish(ax, "Ligand efficiency",
           f"-GlideScore / heavy atom  ·  top-N median "
           f"{le[is_top].median():.3f} vs library {le.median():.3f}",
           "ligand efficiency (kcal/mol per heavy atom)", "ligands")

    out = m[["title", "best_score", "HeavyAtoms"]].copy()
    out["ligand_efficiency"] = le.values
    out["in_top_n"] = is_top.values
    save(fig, fdir, "f6_efficiency", out.sort_values("best_score"))


# ---------------------------------------------------------- interactions ----
def run_plif(rdir, man, top_titles, best_conf):
    """Detect contacts for every exported top pose, in its own conformer."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    sdf = os.path.join(rdir, man["poses_sdf"])
    if not os.path.exists(sdf):
        print(f"  no pose file at {sdf} - skipping interaction analysis")
        return pd.DataFrame(columns=["ligand", "residue", "type", "conformer"]), 0
    recs = {}
    for t in man["conformers"]:
        p = os.path.join(rdir, man["receptor_pdb_dir"], f"{t}_apo.pdb")
        if os.path.exists(p):
            recs[t] = plif.Receptor(p)
            print(f"  receptor {t}: {len(recs[t].atoms)} atoms, "
                  f"{recs[t].n_h} H")
        else:
            print(f"  WARNING: missing {p}")
    if not recs:
        return pd.DataFrame(columns=["ligand", "residue", "type", "conformer"]), 0

    want = set(top_titles)
    rows, n_poses, skipped, seen = [], 0, 0, set()
    for mol in Chem.SDMolSupplier(sdf, removeHs=False, sanitize=True):
        if mol is None:
            skipped += 1
            continue
        name = (mol.GetProp("_Name") if mol.HasProp("_Name") else "").strip()
        if name not in want:
            continue
        # Which conformer this pose belongs to comes from the SD tag, but
        # which conformer *won* comes from scores.csv - never from a boolean
        # SD property, whose round-trip through SDF is not worth trusting.
        conf = (mol.GetProp("s_user_conformer")
                if mol.HasProp("s_user_conformer") else None)
        if conf is None:
            conf = best_conf.get(name)
        if name in seen:
            continue
        seen.add(name)
        rec = recs.get(conf) or next(iter(recs.values()))
        lig = plif.from_rdkit(mol, title=name)
        n_poses += 1
        for res, t in plif.detect(lig, rec):
            rows.append({"ligand": name, "residue": res, "type": t,
                         "conformer": conf or ""})
    if skipped:
        print(f"  {skipped} pose(s) failed RDKit sanitisation and were skipped")
    print(f"  fingerprinted {n_poses} poses -> {len(rows)} contacts")
    return pd.DataFrame(rows), n_poses


def read_library_smiles(path):
    """(smiles, title) pairs from .smi/.csv, or an SDF read with RDKit.

    A .mae/.maegz library cannot be read here (no Schrodinger), so the
    property figures are skipped rather than silently computed on garbage."""
    if not path or not os.path.exists(path):
        return []
    ext = os.path.splitext(path)[1].lower()
    if ext in (".sdf", ".sd"):
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        out = []
        for i, m in enumerate(Chem.SDMolSupplier(path), 1):
            if m is None:
                continue
            name = (m.GetProp("_Name") if m.HasProp("_Name") else "").strip()
            out.append((Chem.MolToSmiles(m), name or f"lig{i:07d}"))
        return out
    if ext in (".mae", ".maegz", ".mol2"):
        print(f"  ({os.path.basename(path)} needs Schrodinger to read - "
              f"property figures skipped; pass --library-smiles to enable)")
        return []
    out = []
    with open(path) as fh:
        head = fh.readline()
        fh.seek(0)
        if "," in head and "smi" in head.lower():
            df = pd.read_csv(path)
            sc = next((c for c in df.columns if "smi" in c.lower()), None)
            tc = next((c for c in df.columns
                       if c.lower() in ("title", "name", "id")), None)
            if sc is None:
                return []
            for i, r in df.iterrows():
                out.append((str(r[sc]), str(r[tc]) if tc else f"lig{i+1:07d}"))
            return out
        for i, line in enumerate(fh, 1):
            p = line.split()
            if not p or line.startswith("#"):
                continue
            out.append((p[0], p[1] if len(p) > 1 else f"lig{i:07d}"))
    return out


# ------------------------------------------------------------------ main ----
def main():
    ap = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--outdir", required=True, help="gdock run directory")
    ap.add_argument("--library-smiles",
                    help="library SMILES for the property/efficiency figures "
                         "(default: <outdir>/ligands/input.smi)")
    ap.add_argument("--max-heatmap-ligands", type=int, default=50)
    ap.add_argument("--max-residues", type=int, default=20)
    a = ap.parse_args()

    rdir = os.path.join(os.path.abspath(a.outdir), "results")
    manp = os.path.join(rdir, "manifest.json")
    if not os.path.exists(manp):
        sys.exit(f"no {manp} - run '$SCHRODINGER/run gdock.py collect' first")
    man = json.load(open(manp))
    fdir = os.path.join(rdir, "figures")
    os.makedirs(fdir, exist_ok=True)
    style()

    scores = pd.read_csv(os.path.join(rdir, man["scores_csv"]))
    for c in ["best_score"] + man["conformers"]:
        if c in scores:
            scores[c] = pd.to_numeric(scores[c], errors="coerce")
    print(f"[report] {len(scores):,} ligands, {man['precision']}, "
          f"{len(man['conformers'])} conformer(s), top {man['top_n']}")

    top_titles = scores.nsmallest(min(man["top_n"], len(scores)),
                                  "best_score")["title"].astype(str).tolist()

    print("[report] figures:")
    cutoff = fig_score_distribution(scores, man, fdir)
    fig_conformers(scores, man, fdir)

    print("[report] interaction fingerprint:")
    best_conf = dict(zip(scores["title"].astype(str),
                         scores["best_conformer"].astype(str)))
    pdf, n_poses = run_plif(rdir, man, top_titles, best_conf)
    if not pdf.empty:
        pdf.to_csv(os.path.join(rdir, "interactions.csv"), index=False)
    print("[report] figures:")
    residues = fig_interaction_frequency(pdf, man, fdir, max(1, n_poses),
                                         a.max_residues)
    fig_plif_heatmap(pdf, residues, man, fdir, scores, a.max_heatmap_ligands)

    # staged input.smi only exists for SMILES input; fall back to whatever the
    # user actually supplied, so f5/f6 are not silently dropped for SDF/CSV.
    cands = [a.library_smiles, man.get("staged_smiles"),
             os.path.join(a.outdir, "ligands", "input.smi"),
             man.get("ligand_source")]
    smi = next((c for c in cands if c and os.path.exists(c)), None)
    pairs = read_library_smiles(smi) if smi else []
    lib = compute_props(pairs) if pairs else pd.DataFrame()
    if pairs:
        print(f"[report] properties from {len(pairs):,} library SMILES")
    fig_property_drift(lib, set(top_titles), man, fdir)
    fig_efficiency(scores, lib, man, fdir, cutoff)

    print(f"[report] done -> {fdir}")


if __name__ == "__main__":
    main()
