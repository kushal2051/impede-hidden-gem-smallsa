#!/usr/bin/env python
"""gdock - automated Glide docking pipeline (HTVS or SP).

Runs under Schrodinger's python:  $SCHRODINGER/run gdock.py <stage> [options]

Stages, in order. Each is resumable and skips work already on disk unless
--force is given:

  init     resolve inputs and write run_config.json (cheap, login-node safe)
  prep     clean PDBs -> PrepWizard -> apo receptors   (+ ensemble frame check)
  grid     one Glide grid per receptor, all on a shared box
  ligprep  ligand library -> 3D, ionisation + stereoisomer states
  split    cut the prepared library into fixed-size chunks
  dock     Glide HTVS or SP, one run per (receptor, chunk)
  collect  ensemble best-of-N scores, top-N poses, manifest
  all      every stage above, in sequence

Only init and prep write run_config.json; every other stage reads it, so
concurrent job-array tasks cannot race on it.

Configuration is written to <outdir>/run_config.json on the first call and
reused by later stages, so you pass the long argument list only once.
"""
import argparse
import csv
import glob
import json
import os
import shutil
import subprocess
import sys

SCHRO = os.environ.get("SCHRODINGER", "")
WATERS = {"HOH", "DOD", "WAT", "H2O"}
# Crystallisation additives: present in the file, not part of the target.
ADDITIVES = {
    "DMS", "EDO", "GOL", "PEG", "PG4", "PGE", "MPD", "SO4", "PO4", "ACT",
    "ACY", "CIT", "TRS", "MES", "EPE", "IMD", "FMT", "NO3", "CL", "BR",
    "IOD", "NA", "K", "MG", "CA", "ACE", "NH2", "BME", "DTT", "TLA", "MLI",
}
# Ions/cofactors that are usually part of the site and are kept by default.
COFACTORS = {"ZN", "MN", "FE", "FE2", "CU", "NI", "CO", "HEM", "NAD", "NAP",
             "FAD", "SAM", "SAH", "ATP", "ADP", "GTP", "GDP", "PLP"}
AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL", "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN",
}


def log(msg):
    print(f"[gdock] {msg}", flush=True)


def die(msg):
    sys.exit(f"[gdock] ERROR: {msg}")


def sh(cmd, cwd=None):
    log("$ " + " ".join(str(c) for c in cmd))
    r = subprocess.run([str(c) for c in cmd], cwd=cwd)
    if r.returncode != 0:
        die(f"command failed (exit {r.returncode}): {' '.join(str(c) for c in cmd)}")


def tag_of(path):
    b = os.path.basename(path)
    for ext in (".pdb.gz", ".pdb", ".maegz", ".mae", ".cif"):
        if b.endswith(ext):
            return b[: -len(ext)]
    return os.path.splitext(b)[0]


# --------------------------------------------------------------- config ----
def config_path(outdir):
    return os.path.join(outdir, "run_config.json")


def save_config(cfg):
    """Atomic: concurrent array tasks must never read a half-written file."""
    os.makedirs(cfg["outdir"], exist_ok=True)
    final = config_path(cfg["outdir"])
    tmp = f"{final}.tmp.{os.getpid()}"
    with open(tmp, "w") as fh:
        json.dump(cfg, fh, indent=2, sort_keys=True)
    os.replace(tmp, final)


def load_config(outdir):
    p = config_path(outdir)
    if not os.path.exists(p):
        die(f"no run_config.json in {outdir} - run the 'prep' stage first")
    with open(p) as fh:
        return json.load(fh)


def resolve_receptors(items):
    out = []
    for it in items:
        if os.path.isdir(it):
            found = sorted(glob.glob(os.path.join(it, "*.pdb"))) + \
                    sorted(glob.glob(os.path.join(it, "*.pdb.gz")))
            if not found:
                die(f"no .pdb files in directory {it}")
            out += found
        else:
            if not os.path.exists(it):
                die(f"receptor not found: {it}")
            out.append(it)
    seen, uniq = set(), []
    for p in out:
        a = os.path.abspath(p)
        if a not in seen:
            seen.add(a)
            uniq.append(a)
    if not uniq:
        die("no receptors given")
    tags = [tag_of(p) for p in uniq]
    if len(set(tags)) != len(tags):
        die(f"receptor basenames are not unique: {tags}")
    return uniq


# ------------------------------------------------- PDB inspection / box ----
def read_pdb_lines(path):
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        return fh.readlines()


def het_molecules(path):
    """Group HETATM records into candidate bound ligands, largest first.

    Returns [(resname, chain, resnum, [(x,y,z), ...]), ...] excluding waters,
    crystallisation additives and lone ions.
    """
    groups = {}
    for l in read_pdb_lines(path):
        if not l.startswith("HETATM"):
            continue
        res = l[17:20].strip().upper()
        if res in WATERS or res in ADDITIVES:
            continue
        elem = l[76:78].strip().upper()
        if elem == "H":
            continue
        key = (res, l[21], l[22:27].strip())
        try:
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        except ValueError:
            continue
        groups.setdefault(key, []).append(xyz)
    mols = [(k[0], k[1], k[2], v) for k, v in groups.items() if len(v) >= 6]
    mols.sort(key=lambda m: -len(m[3]))
    return mols


def centroid(pts):
    n = len(pts)
    return [sum(p[i] for p in pts) / n for i in range(3)]


def ca_coords(path):
    """{(chain, resnum): (x,y,z)} for CA atoms, altloc blank or A."""
    out = {}
    for l in read_pdb_lines(path):
        if not l.startswith("ATOM"):
            continue
        if l[12:16].strip() != "CA" or l[17:20].strip().upper() not in AA:
            continue
        if l[16] not in (" ", "A"):
            continue
        try:
            out[(l[21], l[22:27].strip())] = (
                float(l[30:38]), float(l[38:46]), float(l[46:54]))
        except ValueError:
            pass
    return out


def frame_rmsd(ref, other):
    """CA RMSD over shared residues WITHOUT superposition.

    This measures whether two files already sit in a common coordinate frame.
    """
    a, b = ca_coords(ref), ca_coords(other)
    shared = sorted(set(a) & set(b))
    if len(shared) < 20:
        return None, len(shared)
    s = sum(sum((a[k][i] - b[k][i]) ** 2 for i in range(3)) for k in shared)
    return (s / len(shared)) ** 0.5, len(shared)


# ------------------------------------------------------------ stage prep ----
def clean_pdb(src, dst, keep_waters, altloc="A"):
    """Keep altloc blank/A; drop waters (optionally), additives and the
    crystallographic ligand is KEPT so PrepWizard optimises the holo H-bond
    network. Cofactors/metals are kept."""
    kept = {"protein": 0, "ligand": 0, "water": 0, "cofactor": 0}
    with open(dst, "w") as out:
        for l in read_pdb_lines(src):
            rec = l[:6]
            if rec.startswith(("ATOM", "HETATM", "ANISOU")):
                if l[16] not in (" ", altloc):
                    continue
                res = l[17:20].strip().upper()
                if res in WATERS:
                    if not keep_waters:
                        continue
                    kept["water"] += 1
                elif res in ADDITIVES:
                    continue
                elif res in AA:
                    kept["protein"] += 1
                elif res in COFACTORS:
                    kept["cofactor"] += 1
                else:
                    kept["ligand"] += 1
                out.write(l[:16] + " " + l[17:])
            elif rec.startswith(("TER", "END", "SSBOND", "LINK", "CRYST1",
                                 "SEQRES", "HEADER", "TITLE", "MODRES")):
                out.write(l)
    if kept["protein"] == 0:
        die(f"{src}: no standard amino-acid atoms found - is it a protein PDB?")
    return kept


def stage_prep(cfg, force=False):
    rdir = os.path.join(cfg["outdir"], "receptors")
    os.makedirs(rdir, exist_ok=True)
    recs = cfg["receptors"]

    # 1. clean
    cleaned = []
    for src in recs:
        t = tag_of(src)
        dst = os.path.join(rdir, f"{t}_clean.pdb")
        if force or not os.path.exists(dst):
            k = clean_pdb(src, dst, cfg["keep_waters"])
            log(f"clean {t}: protein {k['protein']}, ligand {k['ligand']}, "
                f"water {k['water']}, cofactor {k['cofactor']}")
        cleaned.append(dst)

    # 2. ensemble frame check - a shared grid box is only meaningful if all
    #    receptors sit in one coordinate frame.
    if len(cleaned) > 1:
        need_align = False
        log("ensemble frame check (CA RMSD vs first receptor, no superposition):")
        for other in cleaned[1:]:
            r, n = frame_rmsd(cleaned[0], other)
            if r is None:
                log(f"  {tag_of(other):<28} only {n} shared residues - cannot check")
                need_align = True
            else:
                log(f"  {tag_of(other):<28} {r:6.2f} A over {n} residues")
                if r > cfg["align_tol"]:
                    need_align = True
        if need_align and not cfg["no_align"]:
            log(f"receptors are not in a common frame (> {cfg['align_tol']} A) "
                f"- running structalign onto {tag_of(cleaned[0])}")
            sh([f"{SCHRO}/utilities/structalign"] + cleaned, cwd=rdir)
            for i, c in enumerate(cleaned[1:], 1):
                rot = os.path.join(rdir, "rot-" + os.path.basename(c))
                if not os.path.exists(rot):
                    die(f"structalign produced no output for {c}; align the "
                        f"structures yourself, or pass --no-align and an "
                        f"explicit --center if they really are aligned")
                shutil.copy(rot, c)
            log("structalign done; cleaned PDBs replaced with aligned copies")
        elif need_align:
            log("WARNING: --no-align given but receptors look misaligned. "
                "A shared grid box will not mean the same thing in each.")

    # 3. grid box centre
    if cfg["center"] is None:
        cents, missing = [], []
        for c in cleaned:
            mols = het_molecules(c)
            if mols:
                res, ch, num, pts = mols[0]
                ct = centroid(pts)
                cents.append(ct)
                log(f"  {tag_of(c):<28} bound {res} {ch}{num} "
                    f"({len(pts)} atoms) centroid "
                    f"{ct[0]:7.2f} {ct[1]:7.2f} {ct[2]:7.2f}")
            else:
                missing.append(tag_of(c))
        if not cents:
            die("no bound ligand found in any receptor, so the site cannot be "
                "located automatically. Pass --center X,Y,Z (e.g. from a "
                "SiteMap run or a known catalytic residue).")
        if missing:
            log(f"  note: no bound ligand in {missing} - using the centre from "
                f"the others")
        ctr = centroid(cents)
        spread = max(
            sum((a[i] - b[i]) ** 2 for i in range(3)) ** 0.5
            for a in cents for b in cents) if len(cents) > 1 else 0.0
        log(f"shared box centre {ctr[0]:.2f}, {ctr[1]:.2f}, {ctr[2]:.2f} "
            f"(ligand centroid spread {spread:.1f} A)")
        if spread > cfg["inner"] / 2.0:
            log(f"WARNING: bound ligands are {spread:.1f} A apart, more than "
                f"half the {cfg['inner']} A inner box. They may occupy "
                f"different sites. Check the centre, or raise --box-inner.")
        cfg["center"] = [round(v, 2) for v in ctr]
        cfg["center_spread"] = round(spread, 2)
        save_config(cfg)

    # 4. PrepWizard + strip to apo
    for c in cleaned:
        t = tag_of(c).replace("_clean", "")
        prep = os.path.join(rdir, f"{t}_prep.maegz")
        apo = os.path.join(rdir, f"{t}_apo.maegz")
        if force or not os.path.exists(prep):
            cmd = [f"{SCHRO}/utilities/prepwizard",
                   "-fillsidechains", "-fillloops", "-disulfides", "-captermini",
                   "-epik_pH", cfg["ph"], "-epik_pHt", "2.0",
                   "-propka_pH", cfg["ph"], "-minimize_adj_h",
                   "-f", "S-OPLS", "-rehtreat", "-NOJOBID"]
            if cfg["keep_waters"]:
                cmd += ["-keepfarwat"]
            cmd += [os.path.basename(c), f"{t}_prep.maegz"]
            sh(cmd, cwd=rdir)
        if force or not os.path.exists(apo):
            strip_to_apo(prep, apo, cfg["keep_waters"])
    log("prep complete")


def strip_to_apo(inp, out, keep_waters):
    """Remove the crystallographic ligand so the grid is not pre-occupied."""
    from schrodinger import structure
    from schrodinger.structutils import analyze
    st = structure.StructureReader.read(inp)
    asl = "protein or metals"
    if keep_waters:
        asl += " or water"
    idx = analyze.evaluate_asl(st, asl)
    if not idx:
        die(f"{inp}: ASL '{asl}' matched nothing")
    sub = st.extract(idx)
    sub.title = tag_of(out)
    with structure.StructureWriter(out) as w:
        w.append(sub)
    log(f"apo {os.path.basename(out)}: {len(st.atom)} -> {len(sub.atom)} atoms")


# ------------------------------------------------------ stage grid / dock ----
def stage_grid(cfg, force=False):
    gdir = os.path.join(cfg["outdir"], "grids")
    os.makedirs(gdir, exist_ok=True)
    cx, cy, cz = cfg["center"]
    ob = float(cfg["outer"])
    for src in cfg["receptors"]:
        t = tag_of(src)
        zipf = os.path.join(gdir, f"grid_{t}.zip")
        if not force and os.path.exists(zipf):
            log(f"grid exists, skipping: {t}")
            continue
        apo = os.path.abspath(os.path.join(cfg["outdir"], "receptors", f"{t}_apo.maegz"))
        if not os.path.exists(apo):
            die(f"missing {apo} - run the prep stage first")
        inf = os.path.join(gdir, f"grid_{t}.in")
        with open(inf, "w") as fh:
            fh.write(
                f"GRIDFILE   grid_{t}.zip\n"
                f"RECEP_FILE {apo}\n"
                f"GRID_CENTER {cx}, {cy}, {cz}\n"
                f"INNERBOX   {int(cfg['inner'])}, {int(cfg['inner'])}, {int(cfg['inner'])}\n"
                f"OUTERBOX   {ob}, {ob}, {ob}\n"
                f"FORCEFIELD OPLS_2005\n")
        sh([f"{SCHRO}/glide", f"grid_{t}.in", "-OVERWRITE", "-NOJOBID", "-WAIT"], cwd=gdir)
        if not os.path.exists(zipf):
            die(f"grid generation produced no {zipf}; see {gdir}/grid_{t}.log")
    log("grids complete")


LIGPREP_FLAG = {".smi": "-ismi", ".ismi": "-ismi", ".csv": "-icsv",
                ".sdf": "-isd", ".sd": "-isd", ".mae": "-imae",
                ".maegz": "-imae", ".mol2": "-imae"}


def stage_ligprep(cfg, force=False):
    ldir = os.path.join(cfg["outdir"], "ligands")
    os.makedirs(ldir, exist_ok=True)
    out = os.path.join(ldir, "library.maegz")
    if not force and os.path.exists(out):
        log("library.maegz exists, skipping ligprep")
        return
    src = cfg["ligands"]
    ext = os.path.splitext(src)[1].lower()
    if ext == ".gz":
        ext = os.path.splitext(src[:-3])[1].lower()
    if ext not in LIGPREP_FLAG:
        die(f"unsupported ligand format '{ext}'. Supported: "
            f"{sorted(set(LIGPREP_FLAG))}")
    flag = LIGPREP_FLAG[ext]

    # A bare .smi with no title column gives every ligand an empty title, which
    # makes the results unjoinable. Number the rows if needed.
    if flag == "-ismi":
        staged = os.path.join(ldir, "input.smi")
        n, untitled = 0, 0
        with open(src) as fh, open(staged, "w") as out_fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                n += 1
                if len(parts) < 2:
                    untitled += 1
                    out_fh.write(f"{parts[0]} lig{n:07d}\n")
                else:
                    out_fh.write(f"{parts[0]} {parts[1]}\n")
        log(f"staged {n} SMILES ({untitled} had no title and were numbered)")
        src = staged

    n = int(cfg["cores"])
    cmd = [f"{SCHRO}/ligprep", flag, src, "-omae", out,
           "-epik", "-ph", cfg["ph"], "-pht", "2.0",
           "-i", "0", "-s", str(cfg["stereo"]), "-g", "-bff", "16",
           "-HOST", f"localhost:{n}", "-NJOBS", str(n), "-WAIT", "-LOCAL"]
    sh(cmd, cwd=ldir)
    if not os.path.exists(out):
        die(f"ligprep produced no {out}; see {ldir}/*.log")
    log("ligprep complete")


def chunks_json(cfg):
    return os.path.join(cfg["outdir"], "ligands", "chunks.json")


def stage_split(cfg, force=False):
    """Split the prepared library into fixed-size chunks.

    One Glide job per (receptor, chunk) keeps each job inside a sane wall
    clock and means a single failure costs one chunk, not the whole screen.
    Chunk bookkeeping lives in its own small file, never in run_config.json,
    so concurrent dock tasks only ever read it."""
    from schrodinger import structure
    ldir = os.path.join(cfg["outdir"], "ligands")
    lib = os.path.join(ldir, "library.maegz")
    if not os.path.exists(lib):
        die(f"missing {lib} - run the ligprep stage first")
    cdir = os.path.join(ldir, "chunks")
    meta = chunks_json(cfg)
    if not force and os.path.exists(meta):
        info = json.load(open(meta))
        log(f"chunks exist: {info['n_chunks']} x <= {info['chunk_size']} "
            f"({info['n_structures']} structures)")
        return info
    os.makedirs(cdir, exist_ok=True)
    size = int(cfg["chunk_size"])
    files, n, w, idx = [], 0, None, 0
    try:
        for st in structure.StructureReader(lib):
            if w is None:
                path = os.path.join(cdir, f"chunk_{idx:04d}.maegz")
                w = structure.StructureWriter(path)
                files.append(path)
            w.append(st)
            n += 1
            if n % size == 0:
                w.close()
                w = None
                idx += 1
    finally:
        if w is not None:
            w.close()
    if not files:
        die(f"{lib} contains no structures")
    info = {"n_chunks": len(files), "chunk_size": size, "n_structures": n,
            "files": [os.path.basename(f) for f in files]}
    tmp = meta + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(info, fh, indent=2)
    os.replace(tmp, meta)
    log(f"split {n} prepared structures into {len(files)} chunk(s) of "
        f"<= {size}")
    return info


def load_chunks(cfg):
    meta = chunks_json(cfg)
    if not os.path.exists(meta):
        die(f"missing {meta} - run the 'split' stage after ligprep")
    return json.load(open(meta))


def stage_dock(cfg, force=False, only_tag=None, only_chunk=None):
    info = load_chunks(cfg)
    cdir = os.path.join(cfg["outdir"], "ligands", "chunks")
    prec = cfg["precision"]
    n = int(cfg["cores"])
    for src in cfg["receptors"]:
        t = tag_of(src)
        if only_tag and t != only_tag:
            continue
        grid = os.path.abspath(os.path.join(cfg["outdir"], "grids",
                                            f"grid_{t}.zip"))
        if not os.path.exists(grid):
            die(f"missing {grid} - run the grid stage first")
        for ci, cname in enumerate(info["files"]):
            if only_chunk is not None and ci != only_chunk:
                continue
            ddir = os.path.join(cfg["outdir"], "docking", prec, t,
                                f"chunk_{ci:04d}")
            os.makedirs(ddir, exist_ok=True)
            done = os.path.join(ddir, ".gdock_done")
            if not force and os.path.exists(done):
                log(f"{prec}/{t}/chunk_{ci:04d} already docked, skipping")
                continue
            lib = os.path.abspath(os.path.join(cdir, cname))
            # structures in THIS chunk (the last one is usually short)
            nstruct = (info["n_structures"] - ci * info["chunk_size"]
                       if ci == info["n_chunks"] - 1 else info["chunk_size"])
            njobs = max(1, min(n, nstruct))
            with open(os.path.join(ddir, "dock.in"), "w") as fh:
                fh.write(
                    f"GRIDFILE      {grid}\n"
                    f"LIGANDFILE    {lib}\n"
                    f"PRECISION     {prec}\n"
                    f"POSES_PER_LIG {cfg['poses_per_lig']}\n"
                    f"POSE_OUTTYPE  ligandlib_sd\n"
                    f"COMPRESS_POSES True\n"
                    f"AMIDE_MODE    penal\n")
                if cfg.get("lig_vscale"):
                    # Ligand vdW radius scaling (Glide default 0.8). 1.0 makes
                    # close contacts with the receptor cost more in docking.
                    fh.write(f"LIG_VSCALE     {cfg['lig_vscale']}\n")
                if cfg.get("core_smarts"):
                    # Core-constrained docking: pin the SMARTS-matched atoms to
                    # their positions in a reference ligand. CORE_FILTER skips
                    # ligands lacking the core instead of docking them free.
                    fh.write(
                        f"USE_REF_LIGAND  YES\n"
                        f"REF_LIGAND_FILE {os.path.abspath(cfg['ref_ligand'])}\n"
                        f"CORE_DEFINITION smarts\n"
                        f"CORE_SMARTS     {cfg['core_smarts']}\n"
                        f"CORE_RESTRAIN   YES\n"
                        f"CORE_POS_MAX_RMSD {cfg.get('core_rmsd', 0.5)}\n"
                        f"CORE_FILTER     YES\n")
            # MAXKEEP/MAXREF deliberately unset: Glide picks them per
            # precision (HTVS 20/20, SP 5000/400). Hardcoding SP's 400 would
            # make HTVS do 20x the refinement it exists to skip.
            log(f"=== {prec} {t} chunk {ci + 1}/{info['n_chunks']} ===")
            if njobs < n:
                log(f"chunk has {nstruct} structures; using {njobs} subjobs "
                    f"instead of {n}")
            sh([f"{SCHRO}/glide", "dock.in", "-OVERWRITE",
                "-HOST", f"localhost:{njobs}", "-NJOBS", str(njobs), "-WAIT",
                "-LOCAL"], cwd=ddir)
            csvp = os.path.join(ddir, "dock.csv")
            if not os.path.exists(csvp):
                die(f"docking produced no {csvp}; see {ddir}/dock.log")
            with open(done, "w") as fh:
                fh.write(f"{prec} {t} chunk {ci} ok\n")
    log("docking complete")


# --------------------------------------------------------- stage collect ----
SCORE_KEYS = ("r_i_docking_score", "docking score", "r_i_glide_gscore",
              "glide gscore")
TITLE_KEYS = ("title", "s_m_title", "name")


def _col(header, wanted, what, path):
    low = [h.strip().lower() for h in header]
    for w in wanted:
        if w in low:
            return low.index(w)
    die(f"{path}: no {what} column among {header[:12]}")


def read_dock_csv(path):
    """{title: best score} for one conformer (best over multiple poses)."""
    out = {}
    with open(path, newline="") as fh:
        rows = csv.reader(fh)
        hdr = next(rows)
        ti = _col(hdr, TITLE_KEYS, "title", path)
        si = _col(hdr, SCORE_KEYS, "score", path)
        for r in rows:
            if len(r) <= max(ti, si) or not r[si].strip():
                continue
            try:
                s = float(r[si])
            except ValueError:
                continue
            t = r[ti].strip()
            if t and (t not in out or s < out[t]):
                out[t] = s
    return out


def stage_collect(cfg, force=False):
    prec = cfg["precision"]
    ddir = os.path.join(cfg["outdir"], "docking", prec)
    rdir = os.path.join(cfg["outdir"], "results")
    os.makedirs(rdir, exist_ok=True)

    info = load_chunks(cfg)
    tags, per_conf = [], {}
    for src in cfg["receptors"]:
        t = tag_of(src)
        found, missing = {}, []
        for ci in range(info["n_chunks"]):
            cd = os.path.join(ddir, t, f"chunk_{ci:04d}")
            p = os.path.join(cd, "dock.csv")
            if not os.path.exists(p) or not os.path.exists(
                    os.path.join(cd, ".gdock_done")):
                missing.append(ci)
                continue
            for lig, sc in read_dock_csv(p).items():
                if lig not in found or sc < found[lig]:
                    found[lig] = sc
        if not found:
            log(f"WARNING: no results for {t}, excluding it from the ensemble")
            continue
        if missing:
            # Silently averaging over a partial ensemble is how a half-finished
            # screen gets reported as a finished one.
            log(f"WARNING: {t} is missing chunk(s) {missing} - its scores are "
                f"incomplete. Re-run the dock stage for them before trusting "
                f"this ranking.")
        per_conf[t] = found
        tags.append(t)
        log(f"{t:<28} {len(found):8d} scored ligands"
            f"{'  (INCOMPLETE)' if missing else ''}")
    if not tags:
        die(f"no dock.csv found under {ddir}")

    # Ensemble rule: best (most negative) score over the conformers.
    best, where = {}, {}
    for t in tags:
        for lig, s in per_conf[t].items():
            if lig not in best or s < best[lig]:
                best[lig], where[lig] = s, t
    order = sorted(best, key=best.get)
    log(f"ensemble: {len(order)} unique ligands over {len(tags)} conformer(s)")

    scores_csv = os.path.join(rdir, "scores.csv")
    with open(scores_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "title", "best_score", "best_conformer",
                    "n_conformers_scored", "spread"] + tags)
        for i, lig in enumerate(order, 1):
            vals = [per_conf[t].get(lig) for t in tags]
            got = [v for v in vals if v is not None]
            w.writerow([i, lig, f"{best[lig]:.4f}", where[lig], len(got),
                        f"{max(got) - min(got):.4f}" if len(got) > 1 else ""] +
                       ["" if v is None else f"{v:.4f}" for v in vals])
    log(f"wrote {scores_csv}")

    top_n = min(int(cfg["top_n"]), len(order))
    top = order[:top_n]
    with open(os.path.join(rdir, "top_ligands.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "title", "best_score", "best_conformer"])
        for i, lig in enumerate(top, 1):
            w.writerow([i, lig, f"{best[lig]:.4f}", where[lig]])

    export_top_poses(cfg, tags, top, where, rdir)
    export_receptor_pdbs(cfg, tags, rdir)
    write_manifest(cfg, tags, rdir, len(order), top_n)
    log("collect complete - now run report.py for interactions and figures")


def pose_files(cfg, tag):
    """Every chunk's pose file for one receptor, in chunk order."""
    d = os.path.join(cfg["outdir"], "docking", cfg["precision"], tag)
    out = []
    for cd in sorted(glob.glob(os.path.join(d, "chunk_*"))):
        hit = None
        for pat in ("dock_lib.sdfgz", "dock_lib.sdf", "dock_lib.maegz",
                    "dock_pv.maegz"):
            if os.path.exists(os.path.join(cd, pat)):
                hit = os.path.join(cd, pat)
                break
        if hit is None:
            g = glob.glob(os.path.join(cd, "*_lib.sdf*")) + \
                glob.glob(os.path.join(cd, "*_pv.mae*"))
            hit = g[0] if g else None
        if hit:
            out.append(hit)
    return out


def export_top_poses(cfg, tags, top, where, rdir):
    """Write, per conformer, a Maestro pose-viewer file holding the apo
    receptor followed by that conformer's poses for the top-N ligands, plus a
    single combined SDF of every top pose."""
    from schrodinger import structure
    want = set(top)
    pdir = os.path.join(rdir, "poses")
    os.makedirs(pdir, exist_ok=True)
    combined = os.path.join(pdir, "top_poses_all.sdf")
    n_comb = 0
    with structure.StructureWriter(combined) as comb:
        for t in tags:
            srcs = pose_files(cfg, t)
            if not srcs:
                log(f"WARNING: no pose file for {t}; poses not exported")
                continue
            apo = os.path.join(cfg["outdir"], "receptors", f"{t}_apo.maegz")
            pv = os.path.join(pdir, f"top_poses_{t}_pv.maegz")
            kept = 0
            with structure.StructureWriter(pv) as w:
                rec = structure.StructureReader.read(apo)
                rec.property["s_m_title"] = f"{t}_receptor"
                w.append(rec)
                for src in srcs:
                    for st in structure.StructureReader(src):
                        name = st.title.strip()
                        if name not in want:
                            continue
                        st.property["s_user_conformer"] = t
                        w.append(st)
                        if where.get(name) == t:
                            # one pose per ligand in the combined SDF: the one
                            # from the conformer that gave it its best score
                            comb.append(st)
                            n_comb += 1
                        kept += 1
            log(f"poses {t}: {kept} top-N poses from {len(srcs)} chunk(s) "
                f"-> {os.path.basename(pv)}")
    log(f"wrote {combined} ({n_comb} poses, all conformers)")


def export_receptor_pdbs(cfg, tags, rdir):
    """Write each prepared apo receptor as PDB (with hydrogens) so the
    downstream interaction analysis needs no Schrodinger license."""
    from schrodinger import structure
    pdir = os.path.join(rdir, "receptors_pdb")
    os.makedirs(pdir, exist_ok=True)
    for t in tags:
        apo = os.path.join(cfg["outdir"], "receptors", f"{t}_apo.maegz")
        out = os.path.join(pdir, f"{t}_apo.pdb")
        st = structure.StructureReader.read(apo)
        st.write(out)
        nh = sum(1 for a in st.atom if a.element == "H")
        log(f"receptor PDB {t}: {len(st.atom)} atoms ({nh} H) -> "
            f"{os.path.basename(out)}")
        if nh == 0:
            log(f"WARNING: {t} has no hydrogens; H-bond angles will be "
                f"skipped and only the distance criterion applied")


def write_manifest(cfg, tags, rdir, n_total, top_n):
    """Everything report.py needs, so the two halves share no code path."""
    info = load_chunks(cfg)
    man = {
        "precision": cfg["precision"],
        # report.py needs the original library to compute properties; the
        # staged input.smi only exists when the input WAS SMILES.
        "ligand_source": cfg.get("ligands"),
        "staged_smiles": os.path.join(cfg["outdir"], "ligands", "input.smi"),
        "n_chunks": info["n_chunks"],
        "n_prepared_structures": info["n_structures"],
        "conformers": tags,
        "n_ligands_scored": n_total,
        "top_n": top_n,
        "center": cfg["center"],
        "inner_box": cfg["inner"],
        "outer_box": cfg["outer"],
        "scores_csv": "scores.csv",
        "top_csv": "top_ligands.csv",
        "poses_sdf": os.path.join("poses", "top_poses_all.sdf"),
        "receptor_pdb_dir": "receptors_pdb",
    }
    with open(os.path.join(rdir, "manifest.json"), "w") as fh:
        json.dump(man, fh, indent=2)
    log("wrote manifest.json")


# ------------------------------------------------------------------ main ----
def default_outdir(ligands, precision):
    """Put the run beside the library it came from, in its own folder.

    Writing straight into the ligand's directory would scatter logs/, jobs/,
    receptors/, grids/, docking/ and results/ through the user's data, so the
    run always gets a named folder of its own."""
    lig = os.path.abspath(ligands)
    stem = os.path.basename(lig)
    for ext in (".smi", ".csv", ".sdf", ".sd", ".mae", ".maegz", ".mol2",
                ".ismi", ".gz"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return os.path.join(os.path.dirname(lig), f"{stem}_{precision}")


def resolve_outdir(a):
    if a.outdir:
        return os.path.abspath(a.outdir)
    if not a.ligands:
        die("give either -o/--outdir or -l/--ligands (the default run "
            "directory is derived from the ligand file's location)")
    out = default_outdir(a.ligands, a.precision)
    log(f"no -o given; using {out}")
    return out


STAGES = ["init", "prep", "grid", "ligprep", "split", "dock", "collect"]
# Stages allowed to write run_config.json. Everything else is
# read-only, so concurrent array tasks cannot race on it.
CONFIG_WRITERS = {"init", "prep", "all"}


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=STAGES + ["all", "list-tags"])
    ap.add_argument("-o", "--outdir",
                    help="run directory (holds config, intermediates, "
                         "results). Default: a folder named "
                         "<ligand stem>_<precision> beside the ligand file.")
    ap.add_argument("-r", "--receptor", action="append", default=[],
                    metavar="PDB|DIR",
                    help="receptor .pdb, or a directory of them. Repeat for an "
                         "ensemble. More than one => ensemble docking.")
    ap.add_argument("-l", "--ligands", metavar="FILE",
                    help=".smi / .csv / .sdf / .mae ligand library")
    ap.add_argument("-p", "--precision", choices=["HTVS", "SP"], default="SP",
                    help="Glide precision (default SP)")
    ap.add_argument("-n", "--top-n", type=int, default=200,
                    help="how many top ligands to export poses for (default 200)")
    ap.add_argument("-c", "--cores", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)),
                    help="cores for ligprep/glide (default $SLURM_CPUS_PER_TASK)")
    ap.add_argument("--center", metavar="X,Y,Z",
                    help="grid box centre. Default: centroid of the bound "
                         "ligand(s) found in the receptor PDB(s).")
    ap.add_argument("--box-inner", type=float, default=14.0,
                    help="inner (ligand-centroid) box edge, A (default 14)")
    ap.add_argument("--box-outer", type=float, default=32.0,
                    help="outer (enclosing) box edge, A (default 32)")
    ap.add_argument("--ph", default="7.4", help="pH for Epik/PropKa (default 7.4)")
    ap.add_argument("--stereo", type=int, default=4,
                    help="max stereoisomers per input ligand (default 4)")
    ap.add_argument("--poses-per-lig", type=int, default=1,
                    help="poses written per ligand (default 1)")
    ap.add_argument("--keep-waters", action="store_true",
                    help="keep crystallographic waters in the receptor and grid")
    ap.add_argument("--no-align", action="store_true",
                    help="skip structalign even if receptors look misaligned")
    ap.add_argument("--align-tol", type=float, default=1.0,
                    help="CA RMSD (A) above which receptors are realigned")
    ap.add_argument("--only", metavar="TAG",
                    help="dock stage: restrict to one receptor tag (job arrays)")
    ap.add_argument("--chunk", type=int, metavar="I",
                    help="dock stage: restrict to one chunk index (job arrays)")
    ap.add_argument("--chunk-size", type=int, default=25000,
                    help="prepared structures per dock job (default 25000)")
    ap.add_argument("--force", action="store_true",
                    help="redo stages even if their output exists")
    a = ap.parse_args()

    if not SCHRO:
        die("$SCHRODINGER is not set - run 'module load schrodinger/2026-2' "
            "and invoke this as '$SCHRODINGER/run gdock.py ...'")

    outdir = resolve_outdir(a)
    if a.stage == "list-tags":
        # used by the job array to map SLURM_ARRAY_TASK_ID -> (receptor, chunk)
        cfg = load_config(outdir)
        meta = chunks_json(cfg)
        n_chunks = json.load(open(meta))["n_chunks"] \
            if os.path.exists(meta) else 1
        for r in cfg["receptors"]:
            for ci in range(n_chunks):
                print(f"{tag_of(r)} {ci}")
        return
    if not os.path.exists(config_path(outdir)) and a.stage not in CONFIG_WRITERS:
        die(f"no run_config.json in {outdir}. Stage '{a.stage}' is read-only; "
            f"run \"gdock.py init -o {outdir} -r <pdb> -l <library>\" first.")
    if os.path.exists(config_path(outdir)):
        cfg = load_config(outdir)
        # Let explicitly-passed arguments override the stored config.
        given = {k for k in vars(a) if getattr(a, k) not in (None, [], False)}
        if a.receptor:
            cfg["receptors"] = resolve_receptors(a.receptor)
        if a.ligands:
            cfg["ligands"] = os.path.abspath(a.ligands)
        cfg.setdefault("chunk_size", 25000)
        for src, dst in (("precision", "precision"), ("top_n", "top_n"),
                         ("cores", "cores"), ("ph", "ph"), ("stereo", "stereo"),
                         ("poses_per_lig", "poses_per_lig"),
                         ("chunk_size", "chunk_size")):
            if src in given:
                cfg[dst] = getattr(a, src)
        if a.center:
            cfg["center"] = [float(v) for v in a.center.split(",")]
    else:
        if not a.receptor:
            die("--receptor is required on the first call")
        if a.stage in ("all", "init", "ligprep", "dock", "collect") \
                and not a.ligands:
            die("--ligands is required for the ligprep/dock/collect stages")
        cfg = {
            "outdir": outdir,
            "receptors": resolve_receptors(a.receptor),
            "ligands": os.path.abspath(a.ligands) if a.ligands else None,
            "precision": a.precision,
            "top_n": a.top_n,
            "cores": a.cores,
            "center": [float(v) for v in a.center.split(",")] if a.center else None,
            "inner": a.box_inner,
            "outer": a.box_outer,
            "ph": a.ph,
            "stereo": a.stereo,
            "poses_per_lig": a.poses_per_lig,
            "keep_waters": a.keep_waters,
            "no_align": a.no_align,
            "align_tol": a.align_tol,
            "chunk_size": a.chunk_size,
        }
    cfg["outdir"] = outdir
    if a.stage in CONFIG_WRITERS:
        save_config(cfg)
    elif not os.path.exists(config_path(outdir)):
        die(f"no run_config.json in {outdir} - run the 'init' stage first")

    log(f"outdir     {outdir}")
    log(f"receptors  {len(cfg['receptors'])} "
        f"({'ensemble' if len(cfg['receptors']) > 1 else 'single'}): "
        f"{[tag_of(r) for r in cfg['receptors']]}")
    log(f"precision  {cfg['precision']}   cores {cfg['cores']}   "
        f"top-N {cfg['top_n']}")

    if a.stage == "init":
        log(f"initialised {config_path(outdir)}")
        return
    todo = [x for x in STAGES if x != "init"] if a.stage == "all" else [a.stage]
    for s in todo:
        log(f"===== stage: {s} =====")
        if s == "prep":
            stage_prep(cfg, a.force)
        elif s == "grid":
            stage_grid(cfg, a.force)
        elif s == "ligprep":
            stage_ligprep(cfg, a.force)
        elif s == "split":
            stage_split(cfg, a.force)
        elif s == "dock":
            stage_dock(cfg, a.force, a.only, a.chunk)
        elif s == "collect":
            stage_collect(cfg, a.force)
    log("all requested stages finished")


if __name__ == "__main__":
    main()
