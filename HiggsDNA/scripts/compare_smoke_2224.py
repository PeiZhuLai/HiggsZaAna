#!/usr/bin/env python3
"""Compare two smoke tests of submit_resolved_2224.sh job by job: every number of the event cutflows (condor .out files), the selected
events with all their columns and the job summaries. Used to show that HZA_SKIM_RESOLVED=1 reproduces the complete read.
Integers must be identical. Floating-point columns may differ in the last digits between CPU types (seen in the signal too, which is always
read completely), so the largest relative difference is printed and one above 1e-5 of the column scale is a failure.
Usage: compare_smoke_2224.py <smokeA> <smokeB> <first-last cluster id of smokeA> <first-last cluster id of smokeB>    Exit code 1 if anything differs."""
import glob, json, os, re, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
A, B = sys.argv[1:3]; RA, RB = ([int(i) for i in x.split("-")] for x in sys.argv[3:5])
P = "/eos/cms/store/group/phys_susy/pelai/HZa/parquet_DNA_resolved_2224_"
LOGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../eos_logs")
K = ["run", "luminosityBlock", "event"]
def cutflows(out):
    t = re.sub(r"\s*tagger\.py:\d+", "", open(out, errors="replace").read()); t = re.sub(r"\s*\n\s+", "", t)
    return {c: re.sub(r"\s", "", v) for c, v in re.findall(r'"cut_type":"((?:zgammas|trig)[^"]*)","cuts":\{([^}]*)\}', t)}
def one(d):
    r = d.split(P + A + "/")[1]; other = P + B + "/" + r; unit, sample, job = r.split("/")
    bad = []; worst = (0., ""); J = [glob.glob(x + "/*summary*.json") for x in (d, other)]
    if not all(J): return "%-45s no summary in %s" % (r, [m for m, j in zip((A, B), J) if not j]), True
    a, b = (json.load(open(j[0])) for j in J)
    bad += [k for k in ("n_events", "sum_weights", "sum_weights_mod25", "n_events_selected") if a.get(k) != b.get(k)]
    outs = [o for o in glob.glob("%s/*/%s/%s/*.out" % (LOGS, sample, job))]; n = lambda o: int(os.path.basename(o).split(".")[0])
    old, new = ([o for o in outs if q[0] <= n(o) <= q[1]] for q in (RA, RB))
    if not old or not new: bad.append("no .out file"); nc = 0
    else:
        x, y = cutflows(max(old, key=n)), cutflows(max(new, key=n)); nc = len(x)
        diff = [c for c in set(x) | set(y) if x.get(c) != y.get(c)]
        if not x or diff: bad.append("cutflows %d of %d, e.g. %s: %s | %s" % (len(diff), len(x), diff[:1], str(x.get(diff[0]))[:90] if diff else "", str(y.get(diff[0]))[:90] if diff else ""))
    f = [glob.glob(x + "/*_nominal.parquet") for x in (d, other)]
    if bool(f[0]) != bool(f[1]): bad.append("parquet missing in one")
    elif f[0]:
        x, y = (pd.read_parquet(p[0]).sort_values(K).reset_index(drop=True) for p in f)
        if len(x) != len(y) or list(x) != list(y): bad.append("events %d %d" % (len(x), len(y)))
        else:
            for c in x:
                u, v = x[c].to_numpy(), y[c].to_numpy()
                if x[c].dtype.kind != "f":
                    if not (np.array_equal(u, v) if x[c].dtype.kind in "iu" else x[c].astype(str).equals(y[c].astype(str))): bad.append("column " + c)
                    continue
                if not np.array_equal(np.isfinite(u), np.isfinite(v)): bad.append("column " + c + " (nan)"); continue
                g = np.isfinite(u); u, v = u[g].astype(float), v[g].astype(float)
                if not len(u): continue
                d = float(np.max(np.abs(u - v)) / max(np.max(np.abs(u)), 1e-12)); worst = max(worst, (d, c))
                if d > 1e-5: bad.append("column %s rel. diff %.1e" % (c, d))
    return "%-4s %-45s cutflows %2d selected %4d time %5.0f -> %5.0f s max rel. diff %.0e %s %s" % ("DIFF" if bad else "same", r, nc, a["n_events_selected"]["nominal"], a["time"], b["time"], worst[0], worst[1], "; ".join(bad)), bool(bad)
D = sorted(glob.glob(P + A + "/*/*/job_1"))
D = [d for d in D if "MLL4to50" not in d]  # in the first smoke test only, not produced
with ThreadPoolExecutor(6) as p: R = list(p.map(one, D))
for l, _ in R: print(l)
n = sum(x for _, x in R); print("RESULT: %d jobs, %d different" % (len(R), n)); sys.exit(bool(n) or not R)
