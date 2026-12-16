#!/usr/bin/env python3
"""Switch a gdock run to core-constrained docking by adding the constraint keys to RUNDIR/run_config.json.

    python3 add_core_constraint.py RUNDIR --smarts '<core SMARTS>' --ref ref/my_LIG.mae [--core-rmsd 0.5] [--lig-vscale 0.8]

Do this AFTER the prep job finished (the reference ligand comes from the prepared receptor, see
make_ref_ligand.py) and BEFORE the dock job starts. Nothing else is needed: the dock stage reads
these keys and writes the matching Glide keywords (USE_REF_LIGAND, CORE_DEFINITION smarts, CORE_SMARTS,
CORE_RESTRAIN YES, CORE_POS_MAX_RMSD, CORE_FILTER YES) into every dock.in.

CORE_FILTER YES means a ligand that does not contain the core is SKIPPED, not docked freely. Expect
fewer rows in scores.csv than ligands in.
"""
import argparse
import json
import os
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rundir")
    ap.add_argument("--smarts", required=True, help="core SMARTS in SCHRODINGER syntax (D counts explicit H)")
    ap.add_argument("--ref", required=True, help="reference ligand .mae in the grid's coordinate frame")
    ap.add_argument("--core-rmsd", type=float, default=0.5, help="max RMSD of the core atoms to the reference, A")
    ap.add_argument("--lig-vscale", type=float, default=None, help="optional ligand vdW scaling (Glide default 0.8)")
    a = ap.parse_args()

    cfg_path = os.path.join(a.rundir, "run_config.json")
    if not os.path.exists(cfg_path):
        sys.exit(f"{cfg_path} not found: run submit.sh first")
    ref = os.path.abspath(a.ref)
    if not os.path.exists(ref):
        sys.exit(f"reference ligand {ref} not found (make it with make_ref_ligand.py)")
    cfg = json.load(open(cfg_path))
    cfg.update(core_smarts=a.smarts, ref_ligand=ref, core_rmsd=a.core_rmsd)
    if a.lig_vscale is not None:
        cfg["lig_vscale"] = a.lig_vscale
    tmp = cfg_path + ".tmp"
    json.dump(cfg, open(tmp, "w"), indent=2)
    os.replace(tmp, cfg_path)
    print(f"core constraint set in {cfg_path}: rmsd<={a.core_rmsd}, ref={ref}")


if __name__ == "__main__":
    main()
