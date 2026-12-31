#!/usr/bin/env python3
"""Photon ID efficiency of the MC of one year / MC of another year, for samples that stand in for a year without its own.

The photon ID scale factor is data / MC of the same year. For MC of another year it has to be multiplied by
efficiency(MC of the year) / efficiency(MC used); photon_systematics.photon_zaid_sf does so with the file written here.
Barrel photons of H -> Z gamma (WH, ZH), both at the pileup of the target year (output of phid_eff_merged.py run HZg).

    python3 scripts/make_phid_mc_ratio.py <dir with HZg_<year>.npz>
"""
import json
import sys

import awkward as ak
import numpy as np
from higgs_dna.systematics.pileup_systematics import MC_PROFILE, PROFILE_NAMES, pu_reweight_sf

OUT = "higgs_dna/systematics/data/mc_photon_id_ratio.json"
PT = [10, 15, 20, 25, 30, 40, 60, 500]
ETA = [0, 0.8, 1.4442]
YEARS = ["2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024"]
Z = {y: dict(np.load(f"{sys.argv[1]}/HZg_{y}.npz")) for y in YEARS}


def eff(source, target):
    z = Z[source]
    ev = ak.zip({"Pileup_nTrueInt": z["npu"].astype(float), "mcPileupProfile": np.full(len(z["npu"]), PROFILE_NAMES.index(MC_PROFILE.get(source, source)))})
    w, p = ak.to_numpy(pu_reweight_sf(ev, target, True)["central"]), z["custom"]
    h = lambda v: np.histogram2d(z["pt"], z["eta"], bins=(PT, ETA), weights=v)[0]
    n = h(w)
    e = h(w * p) / n
    return e, np.sqrt(h(w**2 * p) * (1 - e) ** 2 + h(w**2 * ~p) * e**2) / n


o = {"_doc": __doc__.split("\n")[0], "pt": PT, "abseta": ETA, "ratio": {}, "error": {}}
for t in YEARS:
    a, da = eff(t, t)
    for s in YEARS:
        ps = MC_PROFILE.get(s, s)
        if ps == MC_PROFILE.get(t, t):   # the same simulated conditions in the barrel
            continue
        if s == "2022postEE" or ps != "2022":
            b, db = eff(s, t)
            r = a / b
            o["ratio"].setdefault(t, {})[ps] = r.round(4).tolist()
            o["error"].setdefault(t, {})[ps] = (r * np.hypot(da / a, db / b)).round(4).tolist()
            print(f"{t:12s} MC used {ps:12s}", " ".join(f"{x:.3f}({1000 * e:.0f})" for x, e in zip(r.ravel(), np.array(o["error"][t][ps]).ravel())))
a, da = eff("2022postEE", "2022postEE"); b, db = eff("2022preEE", "2022postEE")
print("2022postEE / 2022preEE, not corrected:", " ".join(f"{x:.3f}({1000 * e:.0f})" for x, e in zip((a / b).ravel(), (a / b * np.hypot(da / a, db / b)).ravel())))
json.dump(o, open(OUT, "w"), indent=1)
