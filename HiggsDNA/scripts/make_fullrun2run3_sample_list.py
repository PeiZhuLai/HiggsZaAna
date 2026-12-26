#!/usr/bin/env python3
"""Build the HZa full Run 2 + Run 3 sample catalog by copying the background / data entries
from the HZgamma sample list and the HZa signal entries from zgamma_tutorial.json.

Why a separate file: zgamma_tutorial.json already has keys with the same names (ggH_M125,
DYJetsToLL, Data, ...) but older cross sections and fewer eras; overwriting them would change
the inputs of the current Run 3 resolved chain. The new catalog is used only when a config
points "catalog" at it.

Copied from HZgamma (same per-era choice as the HZgamma v5 production):
  DY+jets  Run 2      DYJetsToLL (inclusive) + 0/1/2J FxFx + LHEFilterPtZ bins (stitch inputs)
           2022-23    DYJetsToLL (inclusive) + DYto2L-2Jets_MLL-50_0/1/2J_FxFx
                      + DYto2L-2Jets_MLL-10to50_FxFx (low m_ll)
           2024       DYJetsTo2{E,Mu,Tau} (+_0J/_1J/_2J) + DYto2L-2Jets_MLL-10to50_{E,Mu,Tau}
  Z+gamma  Run 2      ZGToLLG
           Run 3      DYGto2LG_MLL50 + DYGto2LG_MLL4to50 (inclusive; the PTG-binned 2022-23
                      samples were retired by the HZgamma group)
  H->Zgamma           {ggH,VBF,ZH,WplusH,WminusH,ttH}_M125
  H->mumu             {ggH,VBF,ZH,WplusH,WminusH,ttH}_mu
  Data                Data
Signal: every mA_* entry of zgamma_tutorial.json; 2025/2026 get the 2024 MC file list (the
2022-23 entries already point at the 2024 MC).
Cross sections: 2025/2026 values missing in HZgamma are filled with the HZgamma fallback
(2025 <- 2024, 2026 <- 2025 <- 2024), because HZa's SampleManager skips a year without xs.

Usage (dry run by default; --apply writes the file):
  python3 scripts/make_fullrun2run3_sample_list.py [--eras 2016preVFP,...,2026] [--apply]
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HDNA = os.path.dirname(HERE)
HZG_REPO = "/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3"
HZG_LIST = os.path.join(HZG_REPO, "higgs_dna/metaconditions/samples/sample_list.json")
HZA_LIST = os.path.join(HDNA, "metadata/samples/zgamma_tutorial.json")
OUT = os.path.join(HDNA, "metadata/samples/hza_fullrun2run3.json")

DEFAULT_ERAS = ["2016preVFP", "2016postVFP", "2017", "2018",
                "2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024", "2025", "2026"]

PROD = ["ggH", "VBF", "ZH", "WplusH", "WminusH", "ttH"]
COPY = {
    "DYJet": (["DYJetsToLL", "DYJetsToLL_0J_FxFx", "DYJetsToLL_1J_FxFx", "DYJetsToLL_2J_FxFx"]
              + ["DYJetsToLL_LHEFilterPtZ-%s_FxFx" % b for b in
                 ("0To50", "50To100", "100To250", "250To400", "400To650", "650ToInf")]
              + ["DYto2L-2Jets_MLL-50_%dJ_FxFx" % j for j in (0, 1, 2)]
              + ["DYto2L-2Jets_MLL-10to50_FxFx"]
              + ["DYJetsTo2%s%s" % (l, j) for l in ("E", "Mu", "Tau") for j in ("", "_0J", "_1J", "_2J")]
              + ["DYto2L-2Jets_MLL-10to50_%s" % l for l in ("E", "Mu", "Tau")]),
    "DYG": ["ZGToLLG", "DYGto2LG_MLL50", "DYGto2LG_MLL4to50"],
    "HZg": ["%s_M125" % p for p in PROD],
    "Hmumu": ["%s_mu" % p for p in PROD],
    "Data": ["Data"],
}


def as_list(v):
    return [v] if isinstance(v, str) else list(v)


# HZgamma resolves a missing per-era xs/bf at p2root time (make_cutflow_table.py
# YEAR_VALUE_FALLBACKS); HZa's SampleManager has no fallback and silently SKIPS a sample/year
# with no xs, so the fallback is written out explicitly here.
YEAR_VALUE_FALLBACKS = {"2025": ("2024",), "2026": ("2025", "2024")}


def fill_era_fallbacks(value, eras):
    """Return (value with explicit entries for eras resolved by fallback, list of filled eras)."""
    if not isinstance(value, dict):
        return value, []
    value, filled = dict(value), []
    for era in eras:
        if era in value:
            continue
        for fb in YEAR_VALUE_FALLBACKS.get(era, ()):
            if fb in value:
                value[era] = value[fb]
                filled.append("%s<-%s" % (era, fb))
                break
    return value, filled


def xs_ok(entry, era):
    xs = entry.get("xs")
    if isinstance(xs, dict):
        return era in xs
    return xs is not None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eras", default=",".join(DEFAULT_ERAS))
    ap.add_argument("--apply", action="store_true")
    args = ap.parse_args()
    eras = [e for e in args.eras.split(",") if e]

    hzg = json.load(open(HZG_LIST))
    hza = json.load(open(HZA_LIST))
    commit = subprocess.run(["git", "-C", HZG_REPO, "log", "-1", "--format=%h",
                             "--", HZG_LIST], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", HZG_REPO, "status", "--short", "--", HZG_LIST],
                           capture_output=True, text=True).stdout.strip()
    src = "HZgamma sample_list.json @ %s%s" % (commit, " (+uncommitted edits)" if dirty else "")

    sys.path.insert(0, os.path.join(HDNA, "higgs_dna/taggers"))
    from mc_overlap_roles import classify_overlap_role

    out, errors, rows = {}, [], []
    for group, keys in COPY.items():
        for k in keys:
            if k not in hzg:
                errors.append("missing in HZgamma list: %s" % k)
                continue
            e = hzg[k]
            files = {era: as_list(e["files"][era]) for era in eras if e["files"].get(era)}
            if not files:
                errors.append("%s has none of the requested eras" % k)
                continue
            new = {kk: vv for kk, vv in e.items() if kk not in ("files", "_comment")}
            note = ""
            for fld in ("xs", "bf"):
                if fld in new:
                    new[fld], filled = fill_era_fallbacks(new[fld], list(files))
                    if filled:
                        note += "; %s %s (HZgamma YEAR_VALUE_FALLBACKS)" % (fld, ",".join(filled))
            new["_comment"] = "%s; copied from %s%s" % (group, src, note)
            new["files"] = files
            for era, fl in files.items():
                if group != "Data" and not xs_ok(new, era):
                    errors.append("%s %s: no cross section for this era" % (k, era))
                for f in fl:
                    if f.startswith("root://"):
                        print("[note] %s %s uses a private (non-DAS) input: %s" % (k, era, f))
                    if group != "Data":
                        classify_overlap_role(f)   # raises if HZa's overlap table misses it
            if k in hza:
                print("[note] %s also exists in zgamma_tutorial.json (kept there unchanged)" % k)
            out[k] = new
            rows.append((group, k, sorted(files, key=eras.index), sum(len(v) for v in files.values())))

    # HZa Run 3 signal exists only as 2024 MC (2022-23 entries already point at it); 2025/2026
    # follow the same convention, like the HZgamma 2025/26 background (2024 MC per era).
    sig_alias = []
    for k, v in hza.items():
        if k.startswith("mA_"):
            if k in out:
                errors.append("signal key clashes with a copied key: %s" % k)
            v = json.loads(json.dumps(v))
            f = v.get("files", {})
            if f.get("2024"):
                for era in ("2025", "2026"):
                    if era in eras and not f.get(era):
                        f[era] = list(f["2024"])
                        sig_alias.append("%s:%s" % (k, era))
            out[k] = v
    if sig_alias:
        print("[note] signal %d key-era pairs set to the 2024 MC (2025/2026)" % len(sig_alias))

    print("\nsource : %s\noutput : %s\neras   : %s\n" % (src, OUT, ",".join(eras)))
    for g, k, es, n in rows:
        print("  %-6s %-38s %3d paths  %s" % (g, k, n, ",".join(es)))
    nsig = sum(1 for k in out if k.startswith("mA_"))
    print("\n  copied %d background/data keys + %d HZa signal keys" % (len(rows), nsig))
    if errors:
        print("\nERRORS:\n  " + "\n  ".join(errors))
        sys.exit(1)
    if not args.apply:
        print("\n[dry run] nothing written; rerun with --apply")
        return
    tmp = OUT + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(out, fh, indent=4)
        fh.write("\n")
    os.replace(tmp, OUT)
    print("\nwrote %s" % OUT)


if __name__ == "__main__":
    main()
