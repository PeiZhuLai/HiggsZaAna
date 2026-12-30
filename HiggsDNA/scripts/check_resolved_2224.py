#!/usr/bin/env python3
"""Checks of the resolved 2022-2024 production (submit_resolved_2224.sh), before p2root.

For every expected sample x era: the output directory exists; every job has a chunk or reports 0 selected events (a whole sample with 0 is accepted
in the smoke test only); the rows of
the job chunks add up to merged_nominal.parquet; no chunk is newer than the merged file; no duplicated (run, lumi, event);
the mass window is 90-200 GeV; and for simulation the 25 split weight sums add up to sum_weights. Missing = failure.
Usage: check_resolved_2224.py <smoke|full> [unit ...]     Exit code 1 if anything fails.
"""
import glob, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pyarrow.parquet as pq
MODE, UNITS = sys.argv[1], sys.argv[2:] or ["sig", "bkg", "dyg", "bkg24x", "data"]
B = "/eos/cms/store/group/phys_susy/pelai/HZa/parquet_DNA_resolved_2224" + ("" if MODE == "full" else "_" + MODE)
E4 = ["2022preEE", "2022postEE", "2023preBPix", "2023postBPix"]; ALL = E4 + ["2024"]
M = (1, 30) if MODE != "full" else (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30)
EXP = {"sig": ("Sig_MC", [("mA_M%d" % m, e) for m in M for e in ALL]),
       "bkg": ("Bkg_MC", [("DYJetsToLL", e) for e in E4] + [("DYJetsTo2" + l, "2024") for l in ("E", "Mu", "Tau")]),
       "dyg": ("Bkg_MC_DYG", [("DYGto2LG_MLL50", e) for e in ALL]),
       "bkg24x": ("Bkg_MC_extra2024", [(s, "2024") for s in ("TTG", "TTGG_Run3", "TTto2L2Nu", "ZGG")]),
       "data": ("Data", [("Data", e) for e in ALL])}
bad = 0
for u in UNITS:
    sub, exp = EXP[u]
    for s, e in exp:
        d = "%s/%s/%s_%s" % (B, sub, s, e); err = []
        jobs = sorted(glob.glob(d + "/job_*")); m = d + "/merged_nominal.parquet"
        def empty(j):  # finished, 0 selected events and no chunk
            js = glob.glob(j + "/*summary*.json")
            if not js or glob.glob(j + "/*_nominal.parquet"): return False
            i = json.load(open(js[0])); return i.get("successful") is True and i["n_events_selected"].get("nominal") == 0
        if MODE != "full" and jobs and not os.path.exists(m) and all(map(empty, jobs)):
            print("ok   %-28s %-13s jobs %5d finished, 0 selected events, nothing to merge" % (s, e, len(jobs))); continue
        if not jobs or not os.path.exists(m):
            print("FAIL %-28s %-13s no jobs or no merged_nominal.parquet (%d jobs)" % (s, e, len(jobs))); bad += 1; continue
        def one(j):
            js = glob.glob(j + "/*summary*.json"); c = glob.glob(j + "/*_nominal.parquet")
            if not js: return None
            i = json.load(open(js[0])); f = c[0] if c else None
            return (pq.ParquetFile(f).metadata.num_rows if f else 0, i["n_events_selected"].get("nominal", 0), os.path.getmtime(f) if f else 0,
                    i.get("sum_weights", 0.), i.get("sum_weights_mod25"), i["n_events"])
        with ThreadPoolExecutor(8) as p: r = list(p.map(one, jobs))
        lost = sum(x is None for x in r); r = [x for x in r if x]
        if lost: err.append("%d jobs without summary" % lost)
        rows, sel = sum(x[0] for x in r), sum(x[1] for x in r); pf = pq.ParquetFile(m); n = pf.metadata.num_rows
        if not rows == sel == n: err.append("chunks %d selected %d merged %d" % (rows, sel, n))
        if r and max(x[2] for x in r) > os.path.getmtime(m): err.append("chunk newer than merged")
        t = pf.read(columns=["run", "luminosityBlock", "event", "H_mass"]).to_pandas(); dup = int(t.duplicated(["run", "luminosityBlock", "event"]).sum())
        if dup: err.append("%d duplicated events" % dup)
        if n and not (t.H_mass.min() > 90 and t.H_mass.max() < 200): err.append("mass outside 90-200")
        if u != "data" and any(x[4] is None or not np.isclose(sum(x[4]), x[3], rtol=1e-6) for x in r): err.append("split weight sums")
        bad += bool(err)
        print("%-4s %-28s %-13s jobs %5d input %11d selected %8d outside 95-180 %.2f%% %s" % ("FAIL" if err else "ok", s, e, len(jobs), sum(x[5] for x in r), n,
              100 * np.mean((t.H_mass <= 95) | (t.H_mass >= 180)) if n else 0, "; ".join(err)))
print("RESULT:", "%d FAILED" % bad if bad else "all passed"); sys.exit(bool(bad))
