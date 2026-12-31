#!/usr/bin/env python3
"""Reconstructed merged-photon mass of the 2024 signal with and without the MLPhoton classifier.

Selections, both on the leading MLPhoton (highest diphotonScore):
  clf  pass_allcuts_merged_ML (diphotonScore > 0.5), the current merged selection
  pre  Z -> ll with trigger and lepton pT cuts, >= 1 photon passing the resolved photon ID,
       100 < m_llgamma < 180 GeV; no classifier (same cuts as MergedAna/photon_sel_scan)

Input : /eos/cms/store/group/phys_susy/pelai/HZa_merged/parquet_merged_DNA_lepclean_{old,v4cur}/
Output: <out>/mass_preselection.npz, keys <version>_<mA*10>_<sel>_{m,drgg,efrac}
        (drgg = gen dR of the two photons, efrac = pT(MLPhoton) / pT(gen a))
Runs in hza_ana (pyarrow); plot with plot_mlphoton_mass_preselection.py in LCG_104.
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyarrow.parquet as pq

BASE = "/eos/cms/store/group/phys_susy/pelai/HZa_merged"
OUT = sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_preselection"
COLS = ["Z_pt", "Z_eta", "Z_phi", "Z_mass", "MLPhoton_lead_pt", "MLPhoton_lead_eta", "MLPhoton_lead_phi",
        "MLPhoton_lead_mass", "pass_allcuts_merged_ML", "n_photons_sel", "pass_simu_or_dimu", "pass_siel_or_diel",
        "z_ee", "z_mumu", "Z_lead_lepton_pt", "Z_sublead_lepton_pt", "GenHzaALP_pt", "GenALP_dR_gg"]


def p4(pt, eta, phi, m):
    return np.stack([np.sqrt((pt * np.cosh(eta))**2 + m * m), pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)])


def one(arg):
    ver, i = arg
    t = pq.read_table(f"{BASE}/parquet_merged_DNA_lepclean_{ver}/Sig_MC_MLNANO_all/mA_MLNANO_M0p{i}_2024/"
                      "merged_nominal.parquet", columns=COLS).to_pandas()
    t = t[(t.MLPhoton_lead_pt > 0) & (t.Z_mass > 50) & (t.GenHzaALP_pt > 0)]
    v = p4(t.Z_pt, t.Z_eta, t.Z_phi, t.Z_mass)
    v = v + p4(t.MLPhoton_lead_pt, t.MLPhoton_lead_eta, t.MLPhoton_lead_phi, t.MLPhoton_lead_mass)
    mh = np.sqrt(np.maximum(v[0]**2 - v[1]**2 - v[2]**2 - v[3]**2, 0))
    ee = t.z_ee.astype(bool) & t.pass_siel_or_diel.astype(bool) & (t.Z_lead_lepton_pt > 25) & (t.Z_sublead_lepton_pt > 15)
    mm = t.z_mumu.astype(bool) & t.pass_simu_or_dimu.astype(bool) & (t.Z_lead_lepton_pt > 20) & (t.Z_sublead_lepton_pt > 10)
    sels = {"clf": t.pass_allcuts_merged_ML.astype(bool),
            "pre": (ee | mm) & (t.n_photons_sel >= 1) & (mh > 100) & (mh < 180)}
    out = {}
    for name, s in sels.items():
        d = t[s]
        out[f"{ver}_{i}_{name}_m"] = d.MLPhoton_lead_mass.to_numpy("f4")
        out[f"{ver}_{i}_{name}_drgg"] = d.GenALP_dR_gg.to_numpy("f4")
        out[f"{ver}_{i}_{name}_efrac"] = (d.MLPhoton_lead_pt / d.GenHzaALP_pt).to_numpy("f4")
    return out


os.makedirs(OUT, exist_ok=True)
arrays = {}
with ThreadPoolExecutor(4) as ex:
    for r in ex.map(one, [(v, i) for v in ("old", "v4cur") for i in range(1, 10)]):
        arrays.update(r)
np.savez(f"{OUT}/mass_preselection.npz", **arrays)
print(f"{OUT}/mass_preselection.npz", len(arrays), "arrays")
