"""Overlay de novo constrained-docking scores on the library they came from.

Both inputs must come from the SAME core-constrained protocol (same grids, box,
anchor SMARTS), otherwise the overlay is meaningless.

Usage:
  python denovo_vs_library_core.py LIB_RUN_DIR DENOVO_RUN_DIR OUT_PNG [TOP_N] [--kde]

  TOP_N   also write "<OUT_PNG stem>_top<N>.png", the best N of each set
          (selected on raw best_score, the rule the generator's bias set used).
  --with-zmin  add the second panel (per-receptor z-scored, then min). Default
          is the raw best-score panel alone.
  --kde   draw filled KDE curves instead of histograms. Histogram is the
          default: it keeps single compounds in the extreme tail visible, which
          smoothing hides.
"""
import sys, textwrap, numpy as np, pandas as pd, matplotlib
from _paths import scores_in
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde

REC = ["Mpro-x0387", "Mpro-x0397", "Mpro-x0426", "Mpro-x0678_best", "Mpro-x1093"]
C_LIB, C_DN = "#257de0", "#008a17"          # blue = 87k library, green = de novo
INK, INK2, GRID = "#191919", "#666666", "#d8d8d8"

argv = [a for a in sys.argv[1:] if not a.startswith("--")]
USE_KDE = "--kde" in sys.argv
WITH_ZMIN = "--with-zmin" in sys.argv
lib_dir, dn_dir, out_png = argv[0], argv[1], argv[2]
top_n = int(argv[3]) if len(argv) > 3 else None

lib = pd.read_csv(scores_in(lib_dir))
dn  = pd.read_csv(scores_in(dn_dir))

# Per-receptor offsets differ by ~1 kcal/mol, so `min` favours the softest grid.
# z-score BOTH sets using the LIBRARY's per-receptor mean/sd: a shared reference
# frame. z-scoring each set against itself would centre both on 0 by
# construction and erase the very difference we are plotting.
mu, sd = lib[REC].mean(), lib[REC].std()
for d in (lib, dn):
    d["zmin"] = ((d[REC] - mu) / sd).min(axis=1)

cut5 = lib["best_score"].quantile(0.05)   # the generator's bias-set threshold

PANELS = [
    ("best_score", "Raw Glide SP score, best of 5 receptors (kcal/mol-like)"),
] + ([("zmin", "z-min, library reference frame (SD units)")] if WITH_ZMIN else [])


def style(ax, xlabel, title):
    ax.set_xlabel(xlabel, fontsize=9, color=INK)
    ax.set_ylabel("density of compounds", fontsize=9, color=INK)
    ax.set_title(title, fontsize=10.5, color=INK, loc="left")
    ax.legend(fontsize=8.3, loc="upper right", frameon=False, labelcolor=INK)
    ax.grid(axis="y", color=GRID, lw=.6, alpha=.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8.5)
    ax.text(.99, .02, "lower = better", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=8, color=INK2, style="italic")


def draw(ax, vals, color, label, hatch, bins):
    """Draw one series; return (x, y) of its mode for the direct label."""
    if USE_KDE:
        # Clip to the data's own range: an unclipped Gaussian KDE puts density
        # beyond min/max, which on a top-N figure would draw compounds past the
        # selection cut that do not exist.
        v = vals.to_numpy()
        xs = np.linspace(v.min(), v.max(), 512)
        ys = gaussian_kde(v)(xs)
        ax.fill_between(xs, ys, color=color, alpha=.30, hatch=hatch,
                        edgecolor=color, linewidth=0, label=label, zorder=2)
        ax.plot(xs, ys, color=color, lw=2, zorder=3)
    else:
        ys, edges = np.histogram(vals, bins=bins, density=True)
        xs = (edges[:-1] + edges[1:]) / 2
        ax.hist(vals, bins=bins, density=True, color=color, alpha=.55,
                hatch=hatch, edgecolor=color, linewidth=0, label=label,
                zorder=2)
    i = int(np.argmax(ys))
    return xs[i], ys[i], ys.max()


def overlay(a, b, titles, suptitle, footnote, path, mark_cut=False,
            xlim_q=.999, nbins=70):
    fig, axes = plt.subplots(1, len(PANELS),
                             figsize=(12.4 if WITH_ZMIN else 7.8, 4.9),
                             squeeze=False)
    axes = axes[0]
    for ax, (col, xlabel), title in zip(axes, PANELS, titles):
        lo = min(a[col].min(), b[col].min())
        hi = max(a[col].quantile(xlim_q), b[col].quantile(xlim_q))
        bins = np.linspace(lo, hi, nbins)
        peak = 0.0
        for d, c, name, hatch in ((a, C_LIB, "Library (87k)", None),
                                  (b, C_DN, "De novo", "///")):
            mx, my, pk = draw(
                ax, d[col], c,
                f"{name} (n={len(d):,}, median {d[col].median():.2f})",
                hatch, bins)
            peak = max(peak, pk)
            # Direct label at the mode: identity never rests on colour alone.
            ax.annotate(name, xy=(mx, my), xytext=(0, 7),
                        textcoords="offset points", ha="center", va="bottom",
                        fontsize=8.5, color=INK, zorder=4)
            ax.axvline(d[col].median(), color=c, lw=1.6, ls="--", alpha=.9,
                       zorder=1)
        # headroom so the legend and the peak labels never sit on a bar
        ax.set_ylim(0, peak * 1.48)
        ax.set_xlim(lo, hi)
        if mark_cut and col == "best_score":
            ax.axvline(cut5, color=INK2, lw=1.5, ls=":", zorder=1)
            ax.annotate(f"library top 5% cut ({cut5:.2f})\n= generator bias set",
                        xy=(cut5, ax.get_ylim()[1] * .55),
                        xytext=(16, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=7.8, color=INK2,
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=.9))
        style(ax, xlabel, title)
    fig.suptitle(textwrap.fill(suptitle, 78 if not WITH_ZMIN else 130),
                 fontsize=12.5, color=INK, x=.5, ha="center")
    bottom = .035
    if footnote:
        wrapped = "\n".join(textwrap.fill(ln, 112 if WITH_ZMIN else 92)
                            for ln in footnote.split("\n"))
        fig.text(.005, .005, wrapped, fontsize=7.6, color=INK2, ha="left",
                 va="bottom")
        bottom += .022 * (wrapped.count("\n") + 1)
    plt.tight_layout(rect=[0, bottom, 1, .935])
    plt.savefig(path, dpi=200)
    plt.close()
    print(f"wrote {path}")


shape_word = "curve heights" if USE_KDE else "bar heights"
overlay(lib, dn,
        (["A. Raw ensemble-min score", "B. Per-receptor z-scored, then min"]
         if WITH_ZMIN else [""]),
        "Core-constraint GLIDE SP score distribution of initial hits VS "
        "denovo compounds",
        "Same anchor SMARTS, grids and box for both runs. Densities are "
        f"area-normalised, so {shape_word} compare shapes, not counts.\n"
        f"{len(dn):,}/10,000 de novo compounds were scored; the other "
        f"{10000 - len(dn):,} lacked the anchor core and were rejected rather "
        "than docked.",
        out_png, mark_cut=True)

for col in ("best_score", "zmin"):
    print(f"\n--- {col} (all) ---")
    for d, name in ((lib, "library"), (dn, "de novo")):
        q = d[col].describe()[["min", "25%", "50%"]]
        print(f"  {name:9s} n={len(d):6,d}  min {q['min']:7.3f}  "
              f"q25 {q['25%']:7.3f}  median {q['50%']:7.3f}")
print(f"\nlibrary top-5% raw cut = {cut5:.3f}")
print(f"  fraction of library beating it : {(lib.best_score <= cut5).mean():.3%}")
print(f"  fraction of de novo beating it : {(dn.best_score <= cut5).mean():.3%}")

if top_n:
    tl, td = lib.nsmallest(top_n, "best_score"), dn.nsmallest(top_n, "best_score")
    # Equal N from unequal pools: the library's top 200 is drawn from 76k and is
    # a far deeper cut than the de novo top 200 out of 9.5k. Say so on the figure.
    pl, pd_ = 100 * top_n / len(lib), 100 * top_n / len(dn)
    stem = out_png[:-4] if out_png.endswith(".png") else out_png
    edge = ("KDE curves are clipped to each set's observed range, so the hard "
            f"right edge of each curve is\nthe top-{top_n} selection cut, not a "
            "property of the compounds." if USE_KDE else
            f"Each set's bars stop at its own top-{top_n} cut.")
    overlay(tl, td,
            ([f"A. Top {top_n} each, raw score",
              f"B. Same {top_n} compounds, z-min"] if WITH_ZMIN else [""]),
            f"Comparison of Top {top_n} compounds from each set.",
            "",
            f"{stem}_top{top_n}.png", xlim_q=1.0, nbins=34)
    print(f"\n--- top {top_n} each (selected on raw best_score) ---")
    for col in ("best_score", "zmin"):
        print(f"  {col}:")
        for d, name in ((tl, "library"), (td, "de novo")):
            print(f"    {name:9s} min {d[col].min():7.3f}  "
                  f"median {d[col].median():7.3f}  max {d[col].max():7.3f}")
    print(f"  library top {top_n} = top {pl:.3f}% of its set; "
          f"de novo top {top_n} = top {pd_:.3f}% of its set")
