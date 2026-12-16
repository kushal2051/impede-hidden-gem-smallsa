"""Search SmallSA, filter by pharmacophore, de-duplicate, and repeat until enough compounds are collected.

Usage (RDKit env, e.g. mypycaret):
  python3 collect_hits.py queries.csv out_prefix --target 1600 [--pharm pharmacophore.json]
         [--library real1600m] [--n0 8] [--growth 2] [--max-n 256] [--batch 100]
         [--seed hits.csv] [--max-sim 0.95] [--offline]

How the loop works
  The server returns the top-n most similar library compounds per query, so asking again with the
  same n gives the same answer. Each round therefore asks for a larger n (n0, n0*growth, ...) and
  keeps only compounds not seen before. Per round: search -> drop already-seen -> drop duplicates
  and near-copies of the queries -> pharmacophore filter -> add to the collection. It stops when
  --target unique compounds pass, when n reaches --max-n, or when a round adds nothing.
  --seed reuses an existing hits.csv as round 0 (saves the first server call).
  --offline applies the filters to --seed only (no server calls): use it to test a pharmacophore.

Outputs
  <prefix>_collected.csv   passing unique compounds (query_id, rank, similarity, identifier, smiles, ...)
  <prefix>_rejected.csv    everything removed, with a `reason` column
  <prefix>_summary.json    per-round counts and the reason tallies
  The files are rewritten after every round, so an interrupted run keeps what it found.
"""
import argparse, collections, csv, io, json, os, sys, time
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")
URL = os.environ.get("SMALLSA_URL", "https://<smallsa-host>:8000/api/search/batch")   # set SMALLSA_URL to your server

ap = argparse.ArgumentParser()
ap.add_argument("infile")
ap.add_argument("prefix")
ap.add_argument("--target", type=int, default=1600)
ap.add_argument("--pharm", default="pharmacophore.json")
ap.add_argument("--library", default="real1600m")
ap.add_argument("--n0", type=int, default=8)
ap.add_argument("--growth", type=float, default=2.0)
ap.add_argument("--max-n", type=int, default=96, help="server limit on hits per query (96)")
ap.add_argument("--resume", action="store_true", help="continue from <prefix>_collected/_rejected.csv")
ap.add_argument("--start-n", type=int, default=0, help="first n to ask for when resuming")
ap.add_argument("--batch", type=int, default=100)
ap.add_argument("--seed", default="")
ap.add_argument("--max-sim", type=float, default=0.95, help="drop hits more similar than this to their query")
ap.add_argument("--offline", action="store_true")
ap.add_argument("--prefer-prefix", default="",
                help="when several IDs share one structure, keep the ID starting with this (e.g. Z for Enamine)")
ap.add_argument("--expand", action="store_true",
                help="if deeper search runs out (server caps n at 96), use collected compounds as new queries")
ap.add_argument("--expand-queries", type=int, default=100, help="collected compounds used as queries per expansion round")
ap.add_argument("--max-expand-rounds", type=int, default=40)
a = ap.parse_args()

# ---------- filters ----------
cfg = json.load(open(a.pharm)) if os.path.exists(a.pharm) else {}
comp = lambda lst: [(p["name"], Chem.MolFromSmarts(p["smarts"])) for p in lst]
req_all, req_any, excl = comp(cfg.get("require_all", [])), comp(cfg.get("require_any", [])), comp(cfg.get("exclude", []))
for grp in (req_all, req_any, excl):
    for name, patt in grp:
        if patt is None:
            sys.exit(f"bad SMARTS in {a.pharm}: {name}")
props = cfg.get("props", {})
cat = None
if cfg.get("catalogs"):
    params = FilterCatalogParams()
    for c in cfg["catalogs"]:
        params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, c))
    cat = FilterCatalog(params)
PROP = {"mw": Descriptors.MolWt, "logp": Crippen.MolLogP, "hbd": rdMolDescriptors.CalcNumHBD,
        "hba": rdMolDescriptors.CalcNumHBA, "rotb": rdMolDescriptors.CalcNumRotatableBonds,
        "tpsa": rdMolDescriptors.CalcTPSA}


def reject_reason(m):
    """None if the molecule passes, else a short reason string."""
    for name, p in req_all:
        if not m.HasSubstructMatch(p):
            return f"missing:{name}"
    if req_any and not any(m.HasSubstructMatch(p) for _, p in req_any):
        return "missing_any:" + "|".join(n for n, _ in req_any)
    for name, p in excl:
        if m.HasSubstructMatch(p):
            return f"excluded:{name}"
    if cat is not None:
        e = cat.GetFirstMatch(m)
        if e is not None:
            return f"alert:{e.GetDescription()}"
    for k, (lo, hi) in props.items():
        v = PROP[k](m)
        if (lo is not None and v < lo) or (hi is not None and v > hi):
            return f"prop:{k}={v:.1f}"
    return None


def key(m):
    """Identity for de-duplication: canonical SMILES without stereo or charge-neutral salts."""
    return Chem.MolToSmiles(m, isomericSmiles=False)


# ---------- server ----------
def search(rows, fields, n):
    out, hdr = [], False
    for i in range(0, len(rows), a.batch):
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=fields)
        w.writeheader()
        w.writerows(rows[i:i + a.batch])
        for attempt in range(3):
            r = requests.post(URL, params={"library": a.library, "format": "csv", "n": n},
                              data=buf.getvalue().encode(), headers={"Content-Type": "text/csv"}, timeout=1800)
            if r.ok:
                break
            time.sleep(5)
        r.raise_for_status()
        out += list(csv.DictReader(io.StringIO(r.text)))
        print(f"  n={n} batch {i // a.batch + 1}: {len(rows[i:i + a.batch])} queries", file=sys.stderr)
    return out


# ---------- state ----------
queries = list(csv.DictReader(open(a.infile, newline="")))
qfields = list(queries[0].keys())
qkeys = {}
for q in queries:
    m = Chem.MolFromSmiles(q["smiles"])
    if m is not None:
        qkeys[key(m)] = q.get("id") or q.get("query_id")
seen_ident, seen_key = set(), {}
kept_row = {}   # structure key -> its row in `collected` (for --prefer-prefix)
collected, rejected = [], []
rounds = []
OUTCOLS = ["query_id", "rank", "similarity", "identifier", "smiles", "round", "reason", "root_query", "source"]
root = {}  # expansion query id -> original query it descends from


def ingest(rows, rnd, source="direct"):
    stats = collections.Counter()
    for r in rows:
        if r.get("status", "ok") != "ok" or not r.get("smiles"):
            continue
        ident = r["identifier"]
        if ident in seen_ident:
            stats["already_seen"] += 1
            continue
        seen_ident.add(ident)
        base = {"query_id": r["query_id"], "rank": r["rank"], "similarity": r["similarity"],
                "identifier": ident, "smiles": r["smiles"], "round": rnd,
                "root_query": root.get(r["query_id"], r["query_id"]), "source": source}
        m = Chem.MolFromSmiles(r["smiles"])
        reason = None
        if m is None:
            reason = "unparsable"
        else:
            k = key(m)
            if k in qkeys:
                reason = "is_query"
            elif k in seen_key:
                reason = "duplicate"
                kept = kept_row.get(k)
                if a.prefer_prefix and kept is not None and not kept["identifier"].startswith(a.prefer_prefix) \
                        and ident.startswith(a.prefer_prefix):
                    kept["identifier"], kept["smiles"] = ident, r["smiles"]   # same structure: use the preferred ID
            elif float(r["similarity"]) > a.max_sim:
                reason = "near_copy_of_query"
            else:
                reason = reject_reason(m)
            seen_key.setdefault(k, ident)
        if reason:
            rejected.append({**base, "reason": reason})
            stats[reason.split(":")[0]] += 1
        else:
            collected.append({**base, "reason": ""})
            kept_row[key(m)] = collected[-1]
            stats["collected"] += 1
    return stats


def write():
    for name, data in (("collected", collected), ("rejected", rejected)):
        tmp = f"{a.prefix}_{name}.csv.tmp"
        with open(tmp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=OUTCOLS)
            w.writeheader()
            w.writerows(data)
        os.replace(tmp, f"{a.prefix}_{name}.csv")
    json.dump({"target": a.target, "collected": len(collected), "rejected": len(rejected),
               "reject_reasons": dict(collections.Counter(r["reason"].split(":")[0] for r in rejected)),
               "rounds": rounds, "pharmacophore": cfg, "library": a.library},
              open(f"{a.prefix}_summary.json", "w"), indent=2)


def trim():
    """If we overshoot, keep the target number round-robin across queries (best rank first) for diversity."""
    global collected
    if len(collected) <= a.target:
        return
    byq = collections.defaultdict(list)
    for r in collected:
        byq[r.get("root_query") or r["query_id"]].append(r)
    for v in byq.values():
        # direct hits (similar to an original docked ligand) first, then expansion hits; best similarity first
        v.sort(key=lambda r: ((r.get("source") or "direct") != "direct", -float(r["similarity"])))
    keep, i = [], 0
    while len(keep) < a.target:
        added = False
        for v in byq.values():
            if i < len(v) and len(keep) < a.target:
                keep.append(v[i]); added = True
        if not added:
            break
        i += 1
    dropped = {id(r) for r in keep}
    for r in collected:
        if id(r) not in dropped:
            rejected.append({**r, "reason": "over_target"})
    collected = keep


# ---------- loop ----------
rnd, n = 0, a.n0
if a.resume:
    for name, dst in (("collected", collected), ("rejected", rejected)):
        for r in csv.DictReader(open(f"{a.prefix}_{name}.csv")):
            dst.append(r)
            seen_ident.add(r["identifier"])
            m = Chem.MolFromSmiles(r["smiles"])
            if m is not None:
                seen_key.setdefault(key(m), r["identifier"])
    prev = json.load(open(f"{a.prefix}_summary.json"))
    rounds.extend(prev["rounds"])
    rnd = max(x["round"] for x in rounds)
    n = a.start_n or min(int(max(x["n"] for x in rounds) * a.growth), a.max_n)
    print(f"resumed: {len(collected)} collected, {len(rejected)} rejected, next n={n}", file=sys.stderr)
if a.seed and not a.resume:
    seed = list(csv.DictReader(open(a.seed)))
    s = ingest(seed, 0)
    rounds.append({"round": 0, "n": a.n0, "source": a.seed, **s})
    print(f"seed {a.seed}: {dict(s)}  -> {len(collected)} collected", file=sys.stderr)
    write()
    n = int(a.n0 * a.growth)
if not a.offline:
    while len(collected) < a.target:
        rnd += 1
        n = min(n, a.max_n)
        before = len(collected)
        s = ingest(search(queries, qfields, n), rnd)
        rounds.append({"round": rnd, "n": n, **s})
        print(f"round {rnd} (n={n}): {dict(s)}  -> {len(collected)}/{a.target}", file=sys.stderr)
        write()
        if len(collected) == before and s.get("already_seen", 0) and not sum(v for k, v in s.items() if k != "already_seen"):
            print("no new compounds returned; the library is exhausted for these queries", file=sys.stderr)
            break
        if n >= a.max_n:
            print(f"reached --max-n {a.max_n}; stopping with {len(collected)}", file=sys.stderr)
            break
        n = int(n * a.growth)


def expand():
    """Use collected compounds as new queries (most similar to their original first) until the target is met."""
    global rnd
    used = set()
    for x in range(1, a.max_expand_rounds + 1):
        cand = sorted((c for c in collected if c["identifier"] not in used), key=lambda c: -float(c["similarity"]))
        chunk = cand[:a.expand_queries]
        if not chunk or len(collected) >= a.target:
            break
        rows = []
        for c in chunk:
            used.add(c["identifier"])
            root[c["identifier"]] = c.get("root_query") or c["query_id"]
            m = Chem.MolFromSmiles(c["smiles"])
            rows.append({"id": c["identifier"], "smiles": Chem.MolToSmiles(m) if m else c["smiles"]})
        rnd += 1
        before = len(collected)
        s = ingest(search(rows, ["id", "smiles"], a.max_n), rnd, source="expand")
        rounds.append({"round": rnd, "n": a.max_n, "stage": "expand", "queries": len(rows), **s})
        print(f"expand {x} ({len(rows)} queries): {dict(s)}  -> {len(collected)}/{a.target}", file=sys.stderr)
        write()


if a.expand and not a.offline and len(collected) < a.target:
    print(f"{len(collected)}/{a.target} after deep search; expanding from collected compounds", file=sys.stderr)
    expand()
trim()
write()
print(f"collected {len(collected)} unique compounds (target {a.target}); "
      f"rejected {len(rejected)}; see {a.prefix}_summary.json", file=sys.stderr)
