#!/usr/bin/env python3
"""Add the inclusive Z+gamma samples DYGto2LG-1Jets_MLL-50 and MLL-4to50 to the HZa sample list.

Why: the 2022/23 PTG-binned DYGto2LG samples are replaced centrally by inclusive ones without a
PTG binning (MLL-50) plus a low-mass sample (MLL-4to50); for 2024 the same two exist with the
Bin- prefix. They get new keys so that nothing produced under the old key is mixed with them.
The old keys (DYGto2LG_10to100, _10to50, _50to100 and their _MINI versions) stay unchanged:
the AN results and the frozen BDT were made with them.

Changes in HiggsDNA/metadata/samples/zgamma_tutorial.json (new keys only):
  DYGto2LG_MLL50          xs 127.0  NanoAOD  2022/23 MLL-50; 2024-26 Bin-MLL-50 of 2024 (v2 + ext1)
  DYGto2LG_MLL4to50       xs 88.21  NanoAOD  2022/23 MLL-4to50; 2024-26 Bin-MLL-4to50 of 2024
  DYGto2LG_MLL50_MINI     xs 127.0  MiniAOD  same datasets
  DYGto2LG_MLL4to50_MINI  xs 88.21  MiniAOD  same datasets
Cross sections from XSDB: MLL-50 127.0 pb, MLL-4to50 88.21 pb (McM carries the 1 pb placeholder).
Cross-check with GenXSecAnalyzer on 2 MiniAOD files each (logs in this directory): MLL-50 2022preEE
126.9 +- 0.5, 2024 127.0 +- 0.4; MLL-4to50 2022preEE 88.1 +- 0.3, 2024 87.9 +- 0.3.

Usage: update_dyg_samples.py [--apply]   (default: dry run, prints the new entries and checks DAS)
"""
import json
import shutil
import subprocess
import sys
import time

SL = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/HiggsDNA/metadata/samples/zgamma_tutorial.json"
P = "TuneCP5_13p6TeV_amcatnloFXFX-pythia8"
C22, C22EE = "Run3Summer22{t}-130X_mcRun3_2022_realistic_v5-v2", "Run3Summer22EE{t}-130X_mcRun3_2022_realistic_postEE_v6-v2"
C23, C23B = "Run3Summer23{t}-130X_mcRun3_2023_realistic_v15-v2", "Run3Summer23BPix{t}-130X_mcRun3_2023_realistic_postBPix_v6-v2"
C24, C24X = "RunIII2024Summer24{t}-150X_mcRun3_2024_realistic_v2-v2", "RunIII2024Summer24{t}-150X_mcRun3_2024_realistic_v2_ext1-v2"
TIER = {"NANO": ("NanoAODv12", "NanoAODv15", "NANOAODSIM"), "MINI": ("MiniAODv4", "MiniAODv6", "MINIAODSIM")}


def files(mll, tier):
    t3, t4, tt = TIER[tier]
    run3 = {"2022preEE": C22, "2022postEE": C22EE, "2023preBPix": C23, "2023postBPix": C23B}
    out = {e: [f"/DYGto2LG-1Jets_{mll}_{P}/{c.format(t=t3)}/{tt}"] for e, c in run3.items()}
    camp24 = [C24, C24X] if mll == "MLL-50" else [C24]
    for e in ("2024", "2025", "2026"):
        out[e] = [f"/DYGto2LG-1Jets_Bin-{mll}_{P}/{c.format(t=t4)}/{tt}" for c in camp24]
    return out


NEW = {
    "DYGto2LG_MLL50": {"xs": 127.0, "files": files("MLL-50", "NANO")},
    "DYGto2LG_MLL4to50": {"xs": 88.21, "files": files("MLL-4to50", "NANO")},
    "DYGto2LG_MLL50_MINI": {"xs": 127.0, "files": files("MLL-50", "MINI")},
    "DYGto2LG_MLL4to50_MINI": {"xs": 88.21, "files": files("MLL-4to50", "MINI")},
}


def das_valid(ds):
    out = subprocess.run(["dasgoclient", f"--query=dataset dataset={ds} status=*", "-json"],
                         capture_output=True, text=True, timeout=120).stdout
    return '"status":"VALID"' in out.replace(" ", "")


def main():
    apply = "--apply" in sys.argv
    text = open(SL).read()
    d = json.loads(text)
    if json.dumps(d, indent=4) != text:
        sys.exit("STOP: zgamma_tutorial.json does not round-trip with indent=4")
    clash = [k for k in NEW if k in d]
    if clash:
        sys.exit(f"STOP: keys already present: {clash}")
    out = {}
    for key, val in d.items():
        out[key] = val
        if key == "DYGto2LG_10to100_MINI":
            out["DYGto2LG_MLL50_MINI"] = NEW["DYGto2LG_MLL50_MINI"]
            out["DYGto2LG_MLL4to50_MINI"] = NEW["DYGto2LG_MLL4to50_MINI"]
        if key == "DYGto2LG_10to100":
            out["DYGto2LG_MLL50"] = NEW["DYGto2LG_MLL50"]
            out["DYGto2LG_MLL4to50"] = NEW["DYGto2LG_MLL4to50"]
    assert all(k in out for k in NEW), "anchor key missing"
    new_text = json.dumps(out, indent=4)
    assert json.loads(new_text) == {**d, **NEW}, "content check failed"
    for k, v in NEW.items():
        print(f"===== new key {k} (xs {v['xs']})")
        for e, fl in v["files"].items():
            for f in fl:
                print(f"  {e:13s} {f}")
    print(f"===== {len(d)} keys -> {len(out)} keys; old keys untouched: {all(out[k] == d[k] for k in d)}")
    print("===== DAS status")
    bad = []
    for ds in sorted({f for v in NEW.values() for fl in v["files"].values() for f in fl}):
        ok = das_valid(ds)
        bad += [] if ok else [ds]
        print(f"  {'VALID' if ok else 'NOT VALID / NOT FOUND':8s} {ds}")
    if bad:
        sys.exit(f"STOP: {len(bad)} dataset(s) not VALID")
    if not apply:
        print("DRY RUN: nothing written. Rerun with --apply.")
        return
    ts = time.strftime("%Y%m%d_%H%M%S")
    shutil.copy2(SL, f"{SL}.bak_dyg_inclusive_{ts}")
    with open(SL, "w") as f:
        f.write(new_text)
    print(f"written {SL} (backup .bak_dyg_inclusive_{ts})")


if __name__ == "__main__":
    main()
