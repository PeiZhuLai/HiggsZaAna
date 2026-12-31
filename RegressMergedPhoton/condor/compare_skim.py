#!/usr/bin/env python3
"""Checks of the skimmed MLNanoAOD test production.
    python3 compare_skim.py files <sample> <stage name>     processed events and clusters against the unskimmed files
    python3 compare_skim.py hdna <unskimmed dir> <skimmed dir>    HiggsDNA parquet with and without the skim, events of the merged selection
Prints FILES or HIGGSDNA PASS/FAIL. A missing file is a failure.
Events and numbers of clusters must agree exactly. Values may differ by TOL + 1e-5 * |value|: jobs on CPUs with and
without AVX-512 differ in the last bits (up to 1.2e-5 GeV in massPF), and MLPhoton_mass is stored rounded, which turns
that into one step of 0.0005 GeV. On the same CPU generation the files are identical (12 of 12 at 0.5 GeV)."""
import glob, os, sys
from concurrent.futures import ThreadPoolExecutor as T
import numpy as np
E = "/eos/cms/store/group/phys_susy/pelai/HZa_merged/"
F = ["MLPhoton_" + x for x in ("pt", "eta", "phi", "mass", "ptPF", "etaPF", "phiPF", "massPF", "pfAddN", "diphotonScore")]
TOL = 5e-4
K = ["run", "luminosityBlock", "event"]


def one(a):
    import awkward as ak, uproot
    s, f = a; u = f"{E}MLNanoAOD_v8b/{s}/{os.path.basename(f)}"
    if not os.path.exists(u):
        return f, 0, 0, "no unskimmed file"
    with uproot.open(f) as h:
        t = h["Events"]; n = t.num_entries; p, st = (int(h["Skim"][x].array(library="np")[0]) for x in ("nProcessed", "nStored"))
        S = t.arrays(K + F) if n else None
    with uproot.open(u) as h:
        N = h["Events"].num_entries; U = h["Events"].arrays(K + F)
    bad = [] if N == p else [f"processed {p}, unskimmed {N}"]
    if n != st: bad.append(f"entries {n}, stored {st}")
    if n:
        d = {k: i for i, k in enumerate(zip(*(U[k].tolist() for k in K)))}
        i = [d.get(k, -1) for k in zip(*(S[k].tolist() for k in K))]
        if min(i) < 0: return f, p, n, "events not in the unskimmed file"
        V = U[i]
        for x in F:
            if not ak.all(ak.num(S[x]) == ak.num(V[x])): bad.append(x + ": number"); continue
            m = np.abs(ak.to_numpy(ak.flatten(S[x])).astype(float) - ak.to_numpy(ak.flatten(V[x])))
            m = m - 1e-5 * np.abs(ak.to_numpy(ak.flatten(V[x])).astype(float))
            if len(m) and m.max() > TOL: bad.append(f"{x}: {m.max():.2g}")
    return f, p, n, "; ".join(bad)


if sys.argv[1] == "files":
    s, w = sys.argv[2:4]; want = len(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"stage/{w}/files/{s}.txt")).read().split())
    fs = sorted(glob.glob(f"{E}MLNanoAOD_v8b_skimtest/{s}/*.root")); r = list(T(4).map(one, [(s, f) for f in fs])); b = [x for x in r if x[3]]
    print(s, "files", len(fs), "of", want, "processed", sum(x[1] for x in r), "stored", sum(x[2] for x in r), "size MB %.1f" % (sum(map(os.path.getsize, fs)) / 1e6),
          "unskimmed MB %.1f" % (sum(os.path.getsize(f"{E}MLNanoAOD_v8b/{s}/{os.path.basename(f)}") for f in fs if os.path.exists(f"{E}MLNanoAOD_v8b/{s}/{os.path.basename(f)}")) / 1e6), "problems", len(b))
    for x in b[:5]: print("  ", os.path.basename(x[0]), x[1:])
    print("FILES", "PASS" if len(fs) == want and not b else "FAIL")
else:
    import pyarrow.parquet as q
    a, b = ({os.path.basename(f): q.read_table(f).to_pandas() for f in glob.glob(d + "/*.parquet")} for d in sys.argv[2:4])
    # Only the merged selection uses the MLNanoAOD. Resolved events with endcap photons are not in the skim and lose their (unused) merged columns.
    a, b = ({n: t[t.pass_allcuts_merged_ML.astype(bool)] for n, t in x.items()} for x in (a, b))
    ok = set(a) == set(b) and len(a) > 0
    for n in sorted(set(a) & set(b)):
        k = [c for c in ("run", "event") if c in a[n]]; ex = set(map(tuple, a[n][k].values)) ^ set(map(tuple, b[n][k].values)); ok &= len(ex) <= max(3, .002 * len(a[n]))
        j = a[n].merge(b[n], on=k, suffixes=("", "_s")); m, dc = 0, []
        for c in a[n].columns:
            if c in k or c + "_s" not in j or j[c].dtype.kind not in "fiub": continue
            u, v = j[c].to_numpy(float), j[c + "_s"].to_numpy(float); e = ~((np.abs(u - v) <= TOL + 1e-5 * np.abs(v)) | (u == v) | (np.isnan(u) & np.isnan(v))); m += 1
            if e.any(): dc.append((c, int(e.sum()), float(np.nanmax(np.abs(u - v)))))
        ok &= not dc and m > 0; print(n, "events", len(a[n]), len(b[n]), "in only one", len(ex), "columns compared", m, "different", dc[:12])
    print("HIGGSDNA", "PASS" if ok else "FAIL")
