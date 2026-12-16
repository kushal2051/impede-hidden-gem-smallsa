#!/usr/bin/env python3
"""Cut the bound ligand out of a PREPARED receptor (<run>/receptors/<tag>_prep.maegz) and write it as
a .mae reference ligand for core-constrained docking.

Why the prepared file and not the raw PDB: PrepWizard has assigned bond orders and aromaticity to the
ligand, and Glide's core SMARTS needs them. The coordinates are the ones the grid was built on.

Run with Schrodinger's python (needs no license seat for this):
    module load schrodinger/2026-2
    $SCHRODINGER/run make_ref_ligand.py RUNDIR/receptors/Mpro-x0678_best_prep.maegz ref/x0678_LIG.mae --resname LIG
    $SCHRODINGER/run make_ref_ligand.py ... --list        # just print the non-protein residues
    $SCHRODINGER/run make_ref_ligand.py ... --smarts '<core SMARTS>'   # also verify the SMARTS matches it
"""
import argparse
import sys

from schrodinger import structure

WATER = {"HOH", "WAT", "H2O", "SOL", "TIP", "T3P"}


def residues(st):
    """{(chain, resnum, resname): [atom indices]} for every non-protein, non-water residue."""
    out = {}
    for res in st.residue:
        name = res.pdbres.strip()
        if name in WATER or res.isStandardResidue():
            continue
        out[(res.chain.strip(), res.resnum, name)] = [a.index for a in res.atom]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prep_maegz")
    ap.add_argument("out_mae", nargs="?")
    ap.add_argument("--resname", help="PDB residue name of the ligand to extract (e.g. LIG)")
    ap.add_argument("--chain", help="restrict to this chain when the ligand occurs in several")
    ap.add_argument("--list", action="store_true", help="list the candidate ligands and exit")
    ap.add_argument("--smarts", help="also check that the extracted ligand matches this (Schrodinger-syntax) "
                                     "core SMARTS; exit non-zero if it does not")
    a = ap.parse_args()

    st = next(structure.StructureReader(a.prep_maegz))
    cand = residues(st)
    if a.list or not a.resname:
        for (ch, num, name), idx in sorted(cand.items(), key=lambda kv: -len(kv[1])):
            print(f"{name:<5} chain {ch or '-':<2} resnum {num:<5} {len(idx):>3} atoms")
        sys.exit(0 if a.list else "give --resname (candidates listed above)")
    if not a.out_mae:
        sys.exit("give an output .mae path")
    hits = [(k, v) for k, v in cand.items() if k[2] == a.resname and (not a.chain or k[0] == a.chain)]
    if not hits:
        sys.exit(f"no residue named {a.resname!r}; use --list to see what is there")
    if len(hits) > 1:
        sys.exit(f"{len(hits)} residues named {a.resname!r} ({[k[:2] for k, _ in hits]}); pass --chain")
    (ch, num, name), idx = hits[0]
    lig = st.extract(idx)
    lig.title = f"{name}_{ch}{num}"
    lig.write(a.out_mae)
    heavy = sum(1 for at in lig.atom if at.element != "H")
    print(f"wrote {a.out_mae}: {name} chain {ch or '-'} {num}, {len(idx)} atoms ({heavy} heavy)")
    if a.smarts:
        from schrodinger.adapter import evaluate_smarts
        m = evaluate_smarts(lig, a.smarts)
        if not m:
            sys.exit("the reference ligand does NOT match the core SMARTS: Glide would find no core. "
                     "Fix the SMARTS (remember Schrodinger's D counts explicit H) or pick another ligand.")
        print(f"core SMARTS matches the reference ligand: {len(m)} match(es), {len(m[0])} atoms each")


if __name__ == "__main__":
    main()
