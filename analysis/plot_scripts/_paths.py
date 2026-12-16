"""Shared paths for the analysis scripts. Everything is resolved from the repo root, so nothing needs configuring.

S(name)  -> results/<name>/scores.csv   (name in: 2d_stage_core, denovo_top5pct_core, simhits_core)
OUT      -> directory (trailing slash) the figures are written to: $FIG_OUT, default <repo>/figures_out/
Override the repo root with $REPO if you copy the scripts elsewhere.
"""
import os
REPO = os.environ.get("REPO") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
RESULTS = os.path.join(REPO, "results")
DATA = os.path.join(REPO, "data")
OUT = os.environ.get("FIG_OUT") or os.path.join(REPO, "figures_out")
os.makedirs(OUT, exist_ok=True)
OUT += "/"

def S(name):
    return os.path.join(RESULTS, name, "scores.csv")

def scores_in(d):
    """A run folder given on the command line: either results/<run> or a gdock RUNDIR with results/ inside."""
    a, b = os.path.join(d, "scores.csv"), os.path.join(d, "results", "scores.csv")
    return a if os.path.exists(a) else b
