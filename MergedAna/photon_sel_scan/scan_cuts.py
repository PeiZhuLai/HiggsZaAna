"""Scan offline MLPhoton isolation / pT cuts for the merged low-mA selection.

For every (pfIsolation, pT) cut and every m_a ROI this reports
  * signal yield in [120, 130] relative to no extra cut,
  * data in the fit sidebands [100, 115] U [135, 180] (the chain's blind region
    115-135 is never read),
  * S / sqrt(B_sideband) relative to no extra cut,
  * where the background m_llG turn-on peaks, from the DY MC (covered files)
    and, as a data cross-check, N_data[100,115] / N_data[135,180].
The point of the last two columns: a photon pT cut moves the m_llG turn-on up,
and once the peak sits inside the signal region the background fit has to model
a peak under the signal.

MLPhoton_lead_pfIsolation is the MLPhoton energy over the PF energy in a 0.3
cone (Prod_NanoAOD.py), so larger means more isolated.

    python scan_cuts.py [--out <dir>]
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

B = "/eos/cms/store/group/phys_susy/pelai/HZa_merged"
SIG = f"{B}/parquet_merged_DNA_lepclean_old/Sig_MC_MLNANO_all/mA_MLNANO_{{m}}_2024/merged_nominal.parquet"
DATA = f"{B}/parquet_friend_lepclean/Data_202*_*/*/merged_nominal.parquet"
BKG = f"{B}/parquet_friend_ML_lepclean_covered/Bkg_*_2024/*_2024/merged_nominal.parquet"
# same windows as merged_p2root.py (old model)
ROI = {"M0p1": (0.154, 0.947), "M0p2": (0.176, 0.887), "M0p3": (0.226, 0.917),
       "M0p4": (0.326, 0.796), "M0p5": (0.413, 0.821), "M0p6": (0.489, 0.878),
       "M0p7": (0.583, 0.925), "M0p8": (0.666, 0.996), "M0p9": (0.747, 1.079)}
# (kind, threshold, pT): "rel" = pfIsolation > x; "abs" = the PF energy in the
# cone other than the photon, E*(1/pfIsolation - 1) < x GeV. The relative cut
# is also an implicit photon-energy cut (same surrounding activity gives a
# larger ratio for a harder photon), which is what moves the turn-on.
CUTS = ([("rel", 0.0, pt) for pt in (0.0, 10.0, 15.0)]
        + [("rel", x, 0.0) for x in (0.3, 0.4, 0.5, 0.6, 0.7)]
        + [("rel", x, 15.0) for x in (0.5, 0.6)]
        + [("abs", x, 0.0) for x in (40.0, 30.0, 25.0, 20.0, 15.0, 10.0, 6.0)])
COLS = ["pass_allcuts_merged_ML", "Z_pt", "Z_eta", "Z_phi", "Z_mass",
        "MLPhoton_lead_pt", "MLPhoton_lead_eta", "MLPhoton_lead_phi", "MLPhoton_lead_mass",
        "MLPhoton_lead_pfIsolation"]


def mass(d):
    def p4(pt, eta, phi, m):
        px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
        return np.sqrt(px ** 2 + py ** 2 + pz ** 2 + m ** 2), px, py, pz
    a = p4(d.Z_pt, d.Z_eta, d.Z_phi, d.Z_mass)
    b = p4(d.MLPhoton_lead_pt, d.MLPhoton_lead_eta, d.MLPhoton_lead_phi, d.MLPhoton_lead_mass)
    return np.sqrt(np.clip((a[0] + b[0]) ** 2 - sum((a[i] + b[i]) ** 2 for i in (1, 2, 3)), 0, None))


def load(files, weight, blind):
    out = []
    for f in files:
        cols = COLS + (["weight_central"] if weight else [])
        d = pq.read_table(f, columns=cols).to_pandas()
        d = d[d.pass_allcuts_merged_ML].copy()
        d["mH"] = mass(d)
        d = d[(d.mH > 95) & (d.mH < 180)]
        if blind:
            d = d[(d.mH < 115) | (d.mH > 135)]
        d["w"] = d.weight_central if weight else 1.0
        r = d.MLPhoton_lead_pfIsolation.clip(lower=1e-6)
        d["absiso"] = d.MLPhoton_lead_pt * np.cosh(d.MLPhoton_lead_eta) * (1.0 / r - 1.0)
        out.append(d[["mH", "w", "MLPhoton_lead_pt", "MLPhoton_lead_pfIsolation", "absiso",
                      "MLPhoton_lead_mass"]])
    return pd.concat(out, ignore_index=True)


def peak(d):
    """Mode of the weighted m_llG spectrum, 2 GeV bins, 3-bin running mean."""
    h, e = np.histogram(d.mH, bins=np.arange(95, 181, 2), weights=d.w)
    h = np.convolve(h, np.ones(3) / 3, mode="same")
    return 0.5 * (e[:-1] + e[1:])[np.argmax(h)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    dfiles = sorted(glob.glob(DATA))
    if len(dfiles) != 68:
        raise SystemExit(f"expected 68 data files, found {len(dfiles)}")
    data = load(dfiles, False, True)
    bkg = load(sorted(glob.glob(BKG)), True, False)
    sig = {m: load([SIG.format(m=m)], True, False) for m in ROI}
    print(f"data (blind) {len(data)}  bkg MC {len(bkg)}  " +
          " ".join(f"{m}:{len(s)}" for m, s in sig.items()), flush=True)

    def cut(d, kind, x, pt):
        iso = d.MLPhoton_lead_pfIsolation > x if kind == "rel" else d.absiso < x
        return d[iso & (d.MLPhoton_lead_pt > pt)]

    def roi(d, m):
        lo, hi = ROI[m]
        return d[(d.MLPhoton_lead_mass > lo) & (d.MLPhoton_lead_mass < hi)]

    rows = []
    for kind, iso, pt in CUTS:
            for m in ROI:
                s = roi(cut(sig[m], kind, iso, pt), m)
                dd = roi(cut(data, kind, iso, pt), m)
                bb = roi(cut(bkg, kind, iso, pt), m)
                lo = int(((dd.mH > 100) & (dd.mH < 115)).sum())
                hi = int(((dd.mH > 135) & (dd.mH < 180)).sum())
                rows.append(dict(kind=kind, iso=iso, pt=pt, mA=m,
                                 S=s.w[(s.mH > 120) & (s.mH < 130)].sum(),
                                 B_sb=lo + hi, lo_over_hi=lo / hi if hi else np.nan,
                                 mc_peak=peak(bb), mc_frac_lt115=bb.w[bb.mH < 115].sum() / bb.w.sum()))
    t = pd.DataFrame(rows)
    base = t[(t.kind == "rel") & (t.iso == 0) & (t.pt == 0)].set_index("mA")
    t["effS"] = t.S / t.mA.map(base.S)
    t["effB"] = t.B_sb / t.mA.map(base.B_sb)
    t["gain"] = t.effS / np.sqrt(t.effB)
    t.to_csv(f"{a.out}/scan_cuts.csv", index=False)

    with open(f"{a.out}/scan_cuts.txt", "w") as f:
        for m in ROI:
            f.write(f"\n== {m}  ROI {ROI[m]}  (baseline S={base.S[m]:.3f} B_sb={base.B_sb[m]})\n")
            f.write(f"{'cut':>4s} {'iso':>5s} {'pt':>4s} {'effS':>6s} {'effB':>6s} {'gain':>5s} "
                    f"{'B_sb':>7s} {'lo/hi':>6s} {'MCpeak':>6s} {'MC<115':>6s}\n")
            for r in t[t.mA == m].itertuples():
                f.write(f"{r.kind:>4s} {r.iso:5.1f} {r.pt:4.0f} {r.effS:6.3f} {r.effB:6.3f} {r.gain:5.2f} "
                        f"{r.B_sb:7d} {r.lo_over_hi:6.3f} {r.mc_peak:6.1f} {r.mc_frac_lt115:6.3f}\n")
    print(open(f"{a.out}/scan_cuts.txt").read())


if __name__ == "__main__":
    main()
