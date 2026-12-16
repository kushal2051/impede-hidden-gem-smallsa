"""Three-way overlay on ONE core-constrained protocol: top 200 of the similarity-search
hits vs de novo top 200 vs initial library top 200 (all by raw best_score).
Usage: python simhits_vs_denovo_vs_initial.py OUT_PNG [--kde] [--no-denovo]"""
import sys, textwrap, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = __import__("os").environ.get("MPRO_ROOT",".")+"/runs/"
args=[a for a in sys.argv[1:] if not a.startswith("--")]; KDE="--kde" in sys.argv; NODN="--no-denovo" in sys.argv
out = args[0]
if __import__("os").path.exists(out): sys.exit(f"refusing to overwrite {out}")
lib = pd.read_csv(R + "2d_stage_sp_core/results/scores.csv").nsmallest(200, "best_score")
dn  = pd.read_csv(R + "denovo_top5pct_core/results/scores.csv").nsmallest(200, "best_score")
sim_all = pd.read_csv(R + "simhits_core/results/scores.csv"); sim = sim_all.nsmallest(200, "best_score")
INK, INK2, GRID = "#191919", "#666666", "#d8d8d8"
sets = [(lib, "#257de0", None,  "Initial library top 200"),
        (dn,  "#008a17", "///", "De novo top 200 (search queries)"),
        (sim, "#d9630b", "\\\\\\", "Similarity-search top 200")]
if NODN: sets = [s for s in sets if s[0] is not dn]
lo = min(d.best_score.min() for d, *_ in sets); hi = max(d.best_score.max() for d, *_ in sets)
bins = np.linspace(lo, hi, 30)
fig, ax = plt.subplots(figsize=(8.2, 5.0))
peak = 0
for d, c, h, name in sets:
    v = d.best_score
    ys, _ = np.histogram(v, bins=bins, density=True); peak = max(peak, ys.max())
    lab = f"{name} (n={len(d)}, median {v.median():.2f})"
    if KDE:   # clipped to the observed range: the hard right edge is the top-200 cut, not a property of the compounds
        from scipy.stats import gaussian_kde
        xs = np.linspace(v.min(), v.max(), 512); ys = gaussian_kde(v)(xs); peak = max(peak, ys.max())
        ax.fill_between(xs, ys, color=c, alpha=.30, hatch=h, edgecolor=c, linewidth=0, label=lab, zorder=2)
        ax.plot(xs, ys, color=c, lw=2, zorder=3)
    else:
        ax.hist(v, bins=bins, density=True, color=c, alpha=.45, hatch=h, edgecolor=c, linewidth=0, label=lab, zorder=2)
    ax.axvline(v.median(), color=c, lw=1.6, ls="--", zorder=3)
ax.set_ylim(0, peak * 1.5); ax.set_xlim(lo, hi)
ax.set_xlabel("Raw Glide SP score, best of 5 receptors (kcal/mol-like)", fontsize=9, color=INK)
ax.set_ylabel("density of compounds", fontsize=9, color=INK)
ax.legend(fontsize=8.3, loc="upper right", frameon=True, facecolor="white", framealpha=1, edgecolor=GRID)
ax.grid(axis="y", color=GRID, lw=.6, alpha=.7); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
ax.tick_params(colors=INK2, labelsize=8.5)
ax.text(.99, .02, "lower = better", transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=INK2, style="italic")
fig.suptitle("Core-constraint Glide SP score: top 200 of initial library vs similarity search" if NODN else "Core-constraint Glide SP score: top 200 of initial library vs de novo vs similarity search", fontsize=11.5, color=INK)
fn = (("Same anchor SMARTS, grids and box for both. " if NODN else "Same anchor SMARTS, grids and box for all three. ") + "Each set is its best 200 by raw score, so each stops at its own cut. "
      f"The similarity top 200 is drawn from {len(sim_all):,} docked hits (of 3,000 collected)" + ("" if NODN else ", the de novo 200 from 9,458") + ", the initial 200 from 75,999. "
      f"Densities are area-normalised (shape, not counts). Dashed = median.")
fig.text(.01, .005, textwrap.fill(fn, 105), fontsize=7.4, color=INK2, va="bottom")
plt.tight_layout(rect=[0, .095, 1, .95]); plt.savefig(out, dpi=200); print("wrote", out)
for d, c, h, name in sets: print(f"{name:36s} n={len(d):3d} min {d.best_score.min():.2f} median {d.best_score.median():.2f} max {d.best_score.max():.2f}")
