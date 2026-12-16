Plot scripts and `extract_top_ligands.py`. They read the shipped `results/<run>/scores.csv` (runs: `2d_stage_core`,
`denovo_top5pct_core`, `simhits_core`) and `data/similarity_search/`; paths come from `plot_scripts/_paths.py`
(repo root, no setup). Figures go to `$FIG_OUT`, default `figures_out/` (git-ignored). Run from anywhere, with plain
`python3 plot_scripts/<name>.py` (needs pandas, numpy, matplotlib, scipy; `denovo_vs_library_core.py` also scipy):

    python3 plot_scripts/denovo_vs_library_core.py results/2d_stage_core results/denovo_top5pct_core out.png 200
    python3 plot_scripts/simhits_vs_denovo_vs_initial.py out.png      # also sim08_vs_query.py out.png
    python3 plot_scripts/{all_top200_per_library,hist_individual,top200_per_library,zmin_vs_raw_scatter,zmin_hist_separate,top200_87k_vs_denovo,zmin_demo}.py
    python3 extract_top_ligands.py results/denovo_top5pct_core 200

Every script was run once from this repo and produced its figure. In the original project the library and the
first de novo set were also docked without the core constraint; those free-docking runs are not shipped, so the
"library"/"de novo" panels here use the core-constrained runs, and the library has 75,999 rows, not 87,738.
