#!/usr/bin/env python3
"""Summarize the fixed-sigma scan (sigma_scan.sh) next to the sigma-free chain fit (abs20_mA0floor).
Per sigma x m_a: Exp1 smearing/turn-on/width from the multipdf, Exp1 2xNLL+c, gof and fit-status
warnings from ftest.log, the envelope gofs, the best-fit pdf, and the blind median expected r.
Needs ROOT (CMSSW env).
  python3 sigma_scan_summary.py [--sigmas 2 4 6] [--masses 0p1 0p3 0p5 0p8] [--tag _sigscan]
"""
import argparse, os, re
import ROOT

F = "/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit"
BKG = F + "/Background/ALP_BkgModel_merged_phosel"
LIM = F + "/Combine/merged_limits_phosel"
# Scans run since the move to EOS (dev_paths.sh): results under EOS_DEV, logs under LOG_DEV.
EOS_DEV = "/eos/home-p/pelai/HZa_merged/envelope_dev"
LOG_DEV = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/logs/envelope_dev"


def scan_dirs(kind, rel):
    """(result dir, log dir) of a scan output; older scans sit on AFS with logs next to results."""
    if os.path.isdir("%s/%s/%s" % (EOS_DEV, kind, rel)):
        return "%s/%s/%s" % (EOS_DEV, kind, rel), "%s/%s/%s" % (LOG_DEV, kind, rel)
    old = "%s/%s" % (BKG if kind == "bkg_model" else LIM, rel)
    return old, old


def parse_ftest(log):
    out = {"nll": {}, "gof": {}, "warn": 0, "best": "-"}
    if not os.path.exists(log):
        return out
    for line in open(log, errors="replace"):
        m = re.search(r"Adding to Envelope (\S+) (\S+) 2xNLL \+ c is (\S+)", line)
        if m:
            out["gof"][m.group(1)] = float(m.group(2))
            out["nll"][m.group(1)] = float(m.group(3))
        if "Fit status for Exp1" in line:
            out["warn"] += 1
        m = re.search(r"Best Fit Pdf = \d+, (\S+)", line)
        if m:
            out["best"] = m.group(1)
    return out


def exp_pars(root):
    if not os.path.exists(root):
        return None
    f = ROOT.TFile.Open(root)
    w = f.Get("multipdf") if f else None
    if not w or not isinstance(w, ROOT.RooWorkspace):
        return None
    vals = tuple((w.var(n).getVal(), w.var(n).isConstant()) for n in
                 ("Exp_sigma_p1", "Exp_turnon_p1", "Exp_width_p1"))
    f.Close()
    return vals


def median(log):
    if not os.path.exists(log):
        return "-"
    for line in open(log, errors="replace"):
        if "Expected 50" in line:
            return line.split("<")[-1].strip()
    return "none"


def row(tag, bkgdir, limlog, bkglog=None):
    ft = parse_ftest((bkglog or bkgdir) + "/ftest.log")
    p = exp_pars(bkgdir + "/CMS-HGG_mva_13p6TeV_multipdf.root")
    ps = "-" if p is None else "sig=%.2f%s ton=%.2f w=%.2f" % (p[0][0], "(c)" if p[0][1] else "", p[1][0], p[2][0])
    env = " ".join("%s=%.2f" % (k, v) for k, v in ft["gof"].items())
    nll = ft["nll"].get("Exp1")
    print("  %-8s %-34s Exp1 2xNLL=%-9s warn=%d best=%-5s | %-32s | r=%s"
          % (tag, ps, "-" if nll is None else "%.0f" % nll, ft["warn"], ft["best"], env, median(limlog)))
    return nll


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigmas", nargs="+", default=["2", "4", "6"])
    ap.add_argument("--masses", nargs="+", default=["0p1", "0p3", "0p5", "0p8"])
    ap.add_argument("--tag", default="_sigscan", help="TAG used with sigma_scan.sh")
    a = ap.parse_args()
    for m in a.masses:
        print("M%s" % m)
        ref = row("floor", "%s/abs20_mA0floor/%s" % (BKG, m), "%s/abs20_mA0floor/combine_%s.log" % (LIM, m))
        for s in a.sigmas:
            bkgdir, bkglog = scan_dirs("bkg_model", "%s_s%s/%s" % (a.tag, s, m))
            _, limlog = scan_dirs("limits", "%s/s%s/%s" % (a.tag, s, m))
            nll = row("s=%s" % s, bkgdir, limlog + "/combine_default.log", bkglog)
            if nll is not None and ref is not None:
                print("  %-8s Exp1 2xNLL - floor = %+.1f" % ("", nll - ref))


if __name__ == "__main__":
    main()
