"""Fraction of the files of every dataset in stage/v8b_full/datasets.tsv with a complete block on disk (union over sites, OpenData ignored)"""
import json, os, subprocess, collections
from concurrent.futures import ThreadPoolExecutor as T
F = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stage/v8b_full/"); L = [l.rstrip("\n").split("\t") for l in open(F + "datasets.tsv")]
def q(s):
    for _ in range(3):
        r = subprocess.run(["/cvmfs/cms.cern.ch/common/dasgoclient", "-json", "-query", s], capture_output=True, text=True)
        try: return json.loads(r.stdout)
        except ValueError: pass
def pc(x): return float(str(x or 0).strip().rstrip("%"))
def one(l):
    r = q("site dataset=" + l[3])
    if r is None: return l, None, None
    s = {x["name"]: min(pc(x.get("replica_fraction")), pc(x.get("block_fraction")), pc(x.get("block_completion"))) for a in r for x in a["site"] if x.get("kind") == "DISK" and "OpenData" not in x["name"]}
    m = max(s.items(), key=lambda z: z[1], default=("none", 0))
    return l, m, len(s)
R = list(T(8).map(one, L)); full = [r for r in R if r[1] and r[1][1] > 99.9]; print("datasets", len(R), "with a complete disk copy at one site", len(full), "files", sum(int(r[0][4]) for r in full), "of", sum(int(r[0][4]) for r in R))
for l, m, n in R:
    if not m or m[1] <= 99.9: print(l[1], l[3], "files", l[4], "best", m, "disk sites", n)
