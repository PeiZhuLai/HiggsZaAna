#!/usr/bin/env python3
"""MiniAOD datasets and file lists for the full skimmed v8b MLNanoAOD production (data and DY/ZG background).
    python3 build_full_list.py        -> stage/v8b_full/{datasets.tsv,files/<name>.txt}; existing file lists are reused
datasets.tsv: name  year  mode  dataset  files  events  best disk copy [%] (site with the largest fraction, OpenData sites ignored)
The MiniAOD is the DAS parent of the NanoAOD in hza_fullrun2run3.json; where DAS gives RAW as the parent, the MiniAOD of the
same processing. 2016preVFP: official HIPM MiniAODv2, because the sample list has private NanoAOD."""
import json, os, re, subprocess
from concurrent.futures import ThreadPoolExecutor as T
S = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stage/v8b_full")
J = json.load(open("/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna_merged_v8b/HiggsDNA/metadata/samples/hza_fullrun2run3.json"))
B = {"DYJetsToLL": "Bkg_DYJetsToLL", "ZGToLLG": "Bkg_ZGToLLG", "DYGto2LG_MLL50": "Bkg_DYGto2LG"}
RUN2 = ("2016preVFP", "2016postVFP", "2017", "2018")


def das(q, js=False):
    for _ in range(3):
        r = subprocess.run(["/cvmfs/cms.cern.ch/common/dasgoclient", "-query", q] + (["-json"] if js else []), capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip(): break
    return json.loads(r.stdout or "[]") if js else r.stdout.split()


def mini(nano):
    p = [x for x in das(f"parent dataset={nano}") if "/MINIAOD" in x]
    if not p: p = [x for x in [re.sub("/NANOAOD", "/MINIAOD", nano)] if das(f"file dataset={x}")]
    assert len(p) == 1, (nano, p)
    return p[0]


def one(a):
    y, k, n = a
    try:
        d = n if "/MINIAOD" in n else mini(n)
        f = sorted(das(f"file dataset={d}")); assert f, d
        s = [x for r in das(f"summary dataset={d}", True) for x in r["summary"]]
        ev = max(int(x.get("nevents") or 0) for x in s); assert max(int(x.get("nfiles") or 0) for x in s) == len(f), (d, "files")
        fr = {}
        for r in das(f"site dataset={d}", True):
            for x in r["site"]:
                if x.get("kind") == "DISK" and "OpenData" not in x["name"]: fr[x["name"]] = float(str(x.get("replica_fraction") or "0").rstrip("%"))
        return y, k, d, f, ev, max(fr.items(), key=lambda z: z[1], default=("none", 0))
    except Exception as e:
        return y, k, n, None, repr(e), None


HIGGS = "higgs" in __import__("sys").argv   # H -> Zgamma and H -> mumu instead of data and DY/ZG -> datasets_higgs.tsv
w = [(y, k, x) for k in J if k.endswith(("_M125", "_mu")) for y, l in J[k]["files"].items() if y not in ("2025", "2026") for x in l] if HIGGS else []
for y, l in ({} if HIGGS else J["Data"]["files"]).items():
    if y == "2016preVFP": l = sorted(x for p in ("DoubleEG", "DoubleMuon", "SingleElectron", "SingleMuon") for x in das(f"dataset dataset=/{p}/Run2016*HIPM_UL2016_MiniAODv2-v*/MINIAOD"))
    w += [(y, "Data", x) for x in l]
w += [(y, k, x) for k in ([] if HIGGS else B) for y, l in J[k]["files"].items() if y not in ("2024", "2025", "2026") for x in l]
R = list(T(8).map(one, w)); files, tab = {}, []
for y, k, d, f, ev, st in R:
    if f is None: print("FAILED", y, d, ev); continue
    if k == "Data":
        p, r = d.split("/")[1], re.match(r"Run20\d\d([A-Z])", d.split("/")[2])[1]; n = f"Data_{p}_Run{r}_{y}"
    else: n = f"{B.get(k, 'Higgs_' + k)}_{y}"
    files.setdefault(n, []).extend(f); tab.append((n, y, "data" if k == "Data" else "higgs" if HIGGS else "mc", d, len(f), ev, "%s %.0f" % st))
for n, f in files.items():
    assert len(set(map(os.path.basename, f))) == len(f), n
    open(f"{S}/files/{n}.txt", "w").write("\n".join(f) + "\n")
open(f"{S}/datasets{'_higgs' * HIGGS}.tsv", "w").writelines("\t".join(map(str, x)) + "\n" for x in sorted(tab, key=lambda x: (x[1], x[2], x[0])))
print("datasets", len(tab), "of", len(w))
for y in sorted({x[1] for x in tab}):
    for m in ("data", "mc", "higgs"):
        t = [x for x in tab if x[1] == y and x[2] == m]
        if t: print(y, m, "datasets", len(t), "files", sum(x[4] for x in t), "events %.2fe9" % (sum(x[5] for x in t) / 1e9), "no full disk copy:", [(x[3], x[6]) for x in t if float(x[6].split()[-1]) < 99.9])
