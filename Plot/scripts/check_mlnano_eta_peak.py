#!/usr/bin/env python3
"""Quick check: is the eta -> gamma gamma peak visible in the merged-photon mass when all
MLPhoton candidates of every event are used (MLNanoAOD), instead of only the leading
candidate of Z-selected events (friend parquet)?

Reads the first N files of a data and an MC MLNanoAOD directory, fills MLPhoton_mass per
selection (diphotonScore and pT cuts), fits Gaussian + pol3 in [0.30, 1.00] GeV with
the same fit as plot_mlphoton_eta_control.py and prints mu, sigma, N_sig, local
significance. MC is unweighted (shape and peak position only).

PyROOT, LCG_104.
Input : root://eoscms.cern.ch/<mlnano>/<dir>/*.root
Output: <out>/mlnano_eta_<sel>.pdf/.png (data vs MC, area-normalized) ; stdout table
"""
import argparse
import os
import subprocess
import sys

import ROOT

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot_mlphoton_eta_control as eta  # noqa: E402  (fit, styling, constants)

MLNANO = "/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD"


def files(d, n):
    out = subprocess.run(["eos", "ls", f"{MLNANO}/{d}"], capture_output=True, text=True,
                         env={**os.environ, "EOS_MGM_URL": "root://eoscms.cern.ch"}).stdout
    names = sorted(x for x in out.split() if x.endswith(".root"))[:n]
    if not names:
        sys.exit(f"no files in {MLNANO}/{d}")
    return [f"root://eoscms.cern.ch/{MLNANO}/{d}/{x}" for x in names]


def book(d, n, sels):
    df = ROOT.RDataFrame("Events", files(d, n))
    hs = {}
    for s, pt in sels:
        cut = f"MLPhoton_diphotonScore > {s} && MLPhoton_pt > {pt}"
        hs[(s, pt)] = (df.Define("m", f"MLPhoton_mass[{cut}]")
                         .Histo1D((f"h_{d}_{s}_{pt}", "", eta.NBIN, eta.XLO, eta.XHI), "m"))
    return df.Count(), hs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="Data_2024_Muon0_RunD_v1")
    ap.add_argument("--mc", default="Bkg_DYJetsTo2Mu_2024")
    ap.add_argument("--nfiles", type=int, default=30)
    ap.add_argument("--out", default=f"{eta.OUT}/mlnano_check")
    args = ap.parse_args()
    ROOT.EnableImplicitMT(4)
    os.makedirs(args.out, exist_ok=True)

    nd, hd = book(args.data, args.nfiles, eta.SELECTIONS)
    nm, hm = book(args.mc, args.nfiles, eta.SELECTIONS)
    print(f"events: data {nd.GetValue()} ({args.data}), MC {nm.GetValue()} ({args.mc})")
    print(f"{'sel':>12} {'sample':>6} {'entries':>9} {'mu':>7} {'sigma':>7} {'N_sig':>8} {'Z_loc':>6}")
    for sel in eta.SELECTIONS:
        tag = f"s{sel[0]:g}_pt{sel[1]:g}".replace(".", "p")
        h_d, h_m = hd[sel].GetPtr(), hm[sel].GetPtr()
        for name, h in (("data", h_d), ("MC", h_m)):
            h.Sumw2()
            r = eta.fit(h, weighted=False)[2]
            print(f"{tag:>12} {name:>6} {h.GetEntries():9.0f} {r['mu']:7.3f} {r['sigma']:7.3f} "
                  f"{r['nsig']:8.0f} {r['z']:6.1f}")
        notes = [f"{args.nfiles} files each, all candidates",
                 f"score > {sel[0]:g}, p_{{T}} > {sel[1]:g} GeV"]
        # a subset of files has no meaningful luminosity
        eta.draw_shape(f"mlnano_eta_{tag}", h_d, h_m, notes, None, args.out)


if __name__ == "__main__":
    main()
