#!/usr/bin/env python3
"""NanoAOD file -> MLNanoAOD files map, from the (run, luminosityBlock) pairs in the files.

For samples whose MLNanoAOD was made from another MiniAOD version than the parent of the central
NanoAOD (2024 signal: 140X MiniAOD, because MiniAODv6 is on tape only). Their events are the same but
the file UUIDs are not, so build_parent_map.py cannot link them. Same output format; the events
themselves are matched by mlphoton_loader.

    python3 scripts/build_event_map.py --nano <DAS dataset or txt list> --ml-dir <dir> --tag mA_M0p5 --out <json>
"""
import argparse
import glob
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import uproot

HOSTS = ("root://cms-xrd-global.cern.ch/", "root://xrootd-cms.infn.it/", "root://cmsxrootd.fnal.gov/")
UUID = re.compile(r"([0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12})", re.I)   # upper case in Run 2


def lumis(path):
    urls = [h + path for h in HOSTS] if path.startswith("/store/") else [path]
    for i, url in enumerate(urls * 2):
        try:
            with uproot.open(url, timeout=120) as f:
                # not from Events: a skimmed MLNanoAOD has luminosity blocks without events
                a = f["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
                n = int(f["Skim"]["nProcessed"].array(library="np")[0]) if "Skim" in f else f["Events"].num_entries
            return set(map(tuple, np.unique(np.stack([a["run"].astype("i8"), a["luminosityBlock"].astype("i8")], 1), axis=0))), n
        except Exception as e:  # noqa: BLE001  (try the next redirector)
            err = e
    raise RuntimeError(f"cannot read {path}: {err}")


ap = argparse.ArgumentParser()
for x in ("nano", "ml-dir", "tag", "out"):
    ap.add_argument("--" + x, required=True)
ap.add_argument("--workers", type=int, default=4)
a = ap.parse_args()
if os.path.isfile(a.nano):
    nano = open(a.nano).read().split()
else:
    nano = subprocess.run(["/cvmfs/cms.cern.ch/common/dasgoclient", "-query", f"file dataset={a.nano}"], check=True, capture_output=True, text=True).stdout.split()
ml = sorted(glob.glob(f"{a.ml_dir}/{a.tag}_*.root"))
if not nano or not ml:
    raise SystemExit(f"nothing to map: {len(nano)} NanoAOD, {len(ml)} MLNanoAOD files")
with ThreadPoolExecutor(a.workers) as p:
    N, M = list(p.map(lumis, nano)), list(p.map(lumis, ml))
have = set().union(*(m[0] for m in M))
out, short = {}, []
for f, (s, _) in zip(nano, N):
    out[f] = [UUID.search(os.path.basename(m)).group(1) for m, (t, _) in zip(ml, M) if s & t]
    if s - have:
        short.append((f, len(s - have), len(s)))
print(f"{a.tag}: {len(nano)} NanoAOD files with {sum(n for _, n in N)} events, {len(ml)} MLNanoAOD files with {sum(n for _, n in M)} events; "
      f"NanoAOD files with luminosity blocks missing in MLNanoAOD: {len(short)}")
for x in short[:5]:
    print("  missing", x)
json.dump(out, open(a.out, "w"), indent=1)
raise SystemExit(bool(short))
