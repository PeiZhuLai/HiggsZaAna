#!/usr/bin/env python3
"""Classes of the lost second photon at 0.9 GeV: python3 classify_lost_photon.py <dir with o?.npz of lost_photon_check.py>
Sample: 0 < massPF < 0.3 GeV, photon separation < 0.15, second photon pT > 2 GeV, cluster + PF pT < 90% of the a."""
import glob, sys
import numpy as np
Z = [np.load(f) for f in sorted(glob.glob(sys.argv[1] + "/o?.npz"))]
D = type("D", (), dict(zip(Z[0]["names"], np.concatenate([z["data"] for z in Z]).T)))
C = (D.dr < .15) & (D.s_pt > 2); low = (D.massPF > 0) & (D.massPF < .3); S = low & C & (D.cl_ptPF < .9 * D.pt); P = (abs(D.massPF / .9 - 1) < .2) & C
print("clusters", len(low), "low", low.mean().round(3), "sample", S.sum(), "peak", P.sum())
own = (D.s_pf_pt > .3 * D.s_pt) & (D.s_pf_pt != D.l_pf_pt); gone = D.s_ehit < .3 * D.s_e
conv = lambda k: getattr(D, f"s_{k}_chg") + getattr(D, f"s_{k}_pho") > .3 * D.s_pt
left = S.copy()
for l, q in (("PF photon, crystals not in MiniAOD, dR(cluster) >= 0.15 or pT <= 2", own & (D.s_pf_ehit < .3 * D.s_pf_e)), ("crystals in MiniAOD but not in the cluster", ~gone),
             ("charged, electron, lost track or neutral PF within 0.07", (D.s_chg + D.s_ele + D.s_lost + D.s_neu) > .3 * D.s_pt), ("PF activity spread in phi (conversion-like)", conv("strip")), ("nothing", low | True)):
    k = left & q; left &= ~q; print(f"  {l:70s} {k.sum() / S.sum():.3f}")
for l, q in (("sample, no PF photon, crystals gone", S & ~own & gone), ("peak", P)):
    print(l, q.sum(), *[f"{n}: {(getattr(D, 's_strip_' + k) > .3 * D.s_pt)[q].mean():.2f} (side {(getattr(D, 's_ctl_' + k) > .3 * D.s_pt)[q].mean():.2f})" for n, k in (("charged", "chg"), ("photon", "pho"))], f"either: {conv('strip')[q].mean():.2f} (side {conv('ctl')[q].mean():.2f})")
