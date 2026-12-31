#!/usr/bin/env python3
"""Origin of the low-mass peak of the merged-photon mass (2024 signal, no classifier).

"One photon": the leading MLPhoton is within dR < 0.02 of a generated photon of the a decay
and its pT agrees better with that photon than with the a. Low: m_reco < 0.5 m_a;
peak: |m_reco/m_a - 1| < 0.2. Selection as "pre" in extract_mlphoton_mass_preselection.py.
Output: <out>/lowmass_origin.json. Runs in hza_ana.
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyarrow.parquet as pq

BASE = "/eos/cms/store/group/phys_susy/pelai/HZa_merged"
OUT = sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_preselection"
GEN = [f"Gen{x}_{v}" for x in ("ALPLeadPho", "ALPSubleadPho", "HzaALP") for v in ("pt", "eta", "phi")]
COLS = ["Z_pt", "Z_eta", "Z_phi", "Z_mass", "MLPhoton_lead_pt", "MLPhoton_lead_eta", "MLPhoton_lead_phi",
        "MLPhoton_lead_mass", "n_photons_sel", "pass_simu_or_dimu", "pass_siel_or_diel", "z_ee", "z_mumu",
        "Z_lead_lepton_pt", "Z_sublead_lepton_pt"] + GEN


def p4(pt, eta, phi, m):
    return np.stack([np.sqrt((pt * np.cosh(eta))**2 + m * m), pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)])


def dr(t, g):
    dphi = (t.MLPhoton_lead_phi - t[f"Gen{g}_phi"] + np.pi) % (2 * np.pi) - np.pi
    return np.hypot(t.MLPhoton_lead_eta - t[f"Gen{g}_eta"], dphi)


def one(arg):
    ver, i = arg
    t = pq.read_table(f"{BASE}/parquet_merged_DNA_lepclean_{ver}/Sig_MC_MLNANO_all/mA_MLNANO_M0p{i}_2024/"
                      "merged_nominal.parquet", columns=COLS).to_pandas()
    t = t[(t.MLPhoton_lead_pt > 0) & (t.Z_mass > 50) & (t.GenHzaALP_pt > 0)]
    v = p4(t.Z_pt, t.Z_eta, t.Z_phi, t.Z_mass) + p4(t.MLPhoton_lead_pt, t.MLPhoton_lead_eta, t.MLPhoton_lead_phi,
                                                 t.MLPhoton_lead_mass)
    mh = np.sqrt(np.maximum(v[0]**2 - v[1]**2 - v[2]**2 - v[3]**2, 0))
    ee = t.z_ee.astype(bool) & t.pass_siel_or_diel.astype(bool) & (t.Z_lead_lepton_pt > 25) & (t.Z_sublead_lepton_pt > 15)
    mm = t.z_mumu.astype(bool) & t.pass_simu_or_dimu.astype(bool) & (t.Z_lead_lepton_pt > 20) & (t.Z_sublead_lepton_pt > 10)
    t = t[(ee | mm) & (t.n_photons_sel >= 1) & (mh > 100) & (mh < 180)]
    pt, r = t.MLPhoton_lead_pt, t.MLPhoton_lead_mass / (i / 10)
    off_a = abs(np.log(pt / t.GenHzaALP_pt))
    single = np.zeros(len(t), bool)
    for g in ("ALPLeadPho", "ALPSubleadPho"):
        single |= ((dr(t, g) < 0.02) & (abs(np.log(pt / t[f"Gen{g}_pt"])) < off_a)).to_numpy()
    far = (dr(t, "HzaALP") > 0.3).to_numpy()
    out = {"n": len(t)}
    for k, s in (("all", r > 0), ("low", r < 0.5), ("peak", abs(r - 1) < 0.2)):
        s = s.to_numpy()
        out[k] = {"n": int(s.sum()), "one_photon": float(single[s].mean()) if s.any() else None,
                  "unmatched": float(far[s].mean()) if s.any() else None}
    return f"{ver}_0.{i}", out


with ThreadPoolExecutor(4) as ex:
    res = dict(ex.map(one, [(v, i) for v in ("old", "v4cur") for i in range(1, 10)]))
json.dump(res, open(f"{OUT}/lowmass_origin.json", "w"), indent=1)
for k, d in res.items():
    print(k, d["n"], *(f"{s}: one={d[s]['one_photon'] or 0:.2f} unm={d[s]['unmatched'] or 0:.2f} n={d[s]['n']}" for s in ("all", "low", "peak")))
