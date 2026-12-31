"""Pileup weight for MC of another year: mean weight and pileup after weighting must agree with the MC of the year itself.
    python3 scripts/check_pileup_other_year.py"""
import json, awkward as ak, numpy as np
from higgs_dna.systematics.pileup_systematics import pu_reweight_sf, PROFILE_NAMES, MC_PROFILE, mc_profile_index
P = {k: np.array(v) for k, v in json.load(open("higgs_dna/systematics/data/mc_pileup_profiles.json"))["profiles"].items()}
def w(year, src, var="central", field=True):
    n = np.arange(120) + 0.5; e = {"Pileup_nTrueInt": n}
    if field: e["mcPileupProfile"] = np.full(120, PROFILE_NAMES.index(src))
    return ak.to_numpy(pu_reweight_sf(ak.zip(e), year, False)[var])
J = json.load(open("metadata/samples/hza_merged_fullrun2run3.json")); done = set(); bad = 0
for k in J:
    for y, z in J[k].get("mc_from", {}).items() if k != "_doc" else []:
        t, s = MC_PROFILE.get(y, y), MC_PROFILE.get(z, z); assert all(PROFILE_NAMES[mc_profile_index(x)] == s for x in J[k]["files"][y])
        if (y, s) in done: continue
        done.add((y, s)); n = np.arange(120) + .5; o = []
        for v in ("central", "up", "down"):
            a, b = w(y, t, v) * P[t], w(y, s, v) * P[s]; o.append((a.sum(), b.sum(), (a * n).sum() / a.sum(), (b * n).sum() / b.sum()))
        x = w(y, s) ; neff = (x * P[s]).sum() ** 2 / (x ** 2 * P[s]).sum()
        ok = abs(o[0][0] - o[0][1]) < .01 and abs(o[0][2] - o[0][3]) < .3; bad += not ok
        print("%-12s from %-12s mean weight %.4f / %.4f  mean PU %.2f / %.2f  up %.4f / %.4f  down %.4f / %.4f  n_eff/n %.2f %s" % (y, s, *o[0], *o[1][:2], *o[2][:2], neff, "ok" if ok else "BAD"))
same = all(np.array_equal(w(y, MC_PROFILE.get(y, y)), w(y, "2016", field=False)) for y in ("2016preVFP", "2017", "2018", "2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024", "2025", "2026"))
print("MC of the same year unchanged:", same, "| not ok:", bad)
