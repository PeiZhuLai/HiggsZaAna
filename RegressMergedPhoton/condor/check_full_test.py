"""Test jobs of submit_v8b_full.sh: every file present, all events processed, fraction kept, columns filled; packtest files equal to the test files"""
import glob, os, sys, numpy as np, uproot, awkward as ak
E = "/eos/cms/store/group/phys_susy/pelai/HZa_merged/"; F = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stage/v8b_full/"); bad = 0
V = ["MLPhoton_" + x for x in ("pt", "eta", "mass", "massPF", "ptPF", "diphotonScore")]
def load(f):
    with uproot.open(f) as h:
        t = h["Events"]; k = h["Skim"]; return int(k["nProcessed"].array()[0]), int(k["nStored"].array()[0]), t.arrays(["run", "event"] + V) if t.num_entries else None
REF = E + "test_v8b_presel/afs_ref/"; neq = 0          # the same files, processed with the CMSSW area on AFS
for s in sorted(glob.glob(F + "20*_test/files/*.txt")):
    n = os.path.basename(s)[:-4]; p = q = 0; msg = []
    for x in open(s).read().split():
        f = f"{E}MLNanoAOD_v8b/{n}/{n}_{os.path.basename(x)}"; g = REF + os.path.basename(f)
        if not os.path.exists(f): msg.append("missing " + os.path.basename(f)[-20:]); continue
        a, b, t = load(f); p += a; q += b
        if t is None or len(t) != b: msg.append("entries"); continue
        if not np.all(np.isfinite(ak.to_numpy(ak.flatten(t["MLPhoton_massPF"])))): msg.append("not finite")
        if os.path.exists(g):
            a2, b2, u = load(g); fl = lambda y, v: ak.to_numpy(ak.flatten(y[v])).astype(float)
            d = max(float(np.max(np.abs(fl(t, v) - fl(u, v)) - 1e-5 * np.abs(fl(u, v)), initial=0)) if ak.all(ak.num(t[v]) == ak.num(u[v])) else 99 for v in V) if (a, b) == (a2, b2) and ak.all(t["event"] == u["event"]) else 999
            if d > 5e-4: msg.append("differs from the AFS version %g" % d)
            else: neq += 1
    bad += bool(msg); print("%-34s processed %7d stored %6d %.3f %s" % (n, p, q, q / max(p, 1), "; ".join(msg) or "ok"))
print("not ok:", bad, "| files equal to the AFS version:", neq)
