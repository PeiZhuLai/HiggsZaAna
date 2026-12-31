#!/usr/bin/env python3
"""One row per preselected DY event: image of its leading MLPhoton plus the PF photons to add back.

    python3 make_bkg_eval.py <closure ntuple> <dump_pf_photons npz> <analysis npz> <out.npz>
Cluster = the one matching MLPhoton_lead of the analysis (dR < 0.01 to the producer's direction).
The producer that made the analysis files added |z_PV| to |z| whatever their signs, so its eta is
wrong when both have the same sign; c_eta_pv is the correct direction and is the one used for the PF photons and m_llgamma.
PF photons: pT > k, dR < 0.15 from the cluster, E5x5 < 0.3 E, as in make_gun_eval.py;
drl<k> = smallest dR between an added PF photon and the two leptons of the Z (9 if none).
gen: 1 = prompt photon (pT > 5) within 0.1 of the cluster, 2 = electron or muon, 0 = neither.
"""
import os
import sys

import numpy as np
import uproot

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../training"))
from cluster_py import build_clusters, calculate_lorentz_vector  # noqa: E402

ntup, pff, ana, out = sys.argv[1:5]
A = np.load(ana)
B = ["lumi", "event", "pv_z", "rh_ieta", "rh_iphi", "rh_eta", "rh_phi", "rh_energy", "gp_pdgId", "gp_pt",
     "gp_eta", "gp_phi", "gp_isPromptFinalState"]
t = uproot.open(ntup)["dumper/rechits"].arrays(B, library="np")
row = {(int(l), int(e)): i for i, (l, e) in enumerate(zip(t["lumi"], t["event"]))}
P0 = np.load(pff)["data"]
P0 = P0[P0[:, 5] < 0.3 * P0[:, 4]]
dphi = lambda a, b: (a - b + np.pi) % (2 * np.pi) - np.pi
rows, miss, nomatch = {}, 0, 0
for n in range(len(A["event"])):
    i = row.get((int(A["luminosityBlock"][n]), int(A["event"][n])))
    if i is None:
        miss += 1
        continue
    zv = float(t["pv_z"][i])
    e1, f1 = float(A["MLPhoton_lead_eta"][n]), float(A["MLPhoton_lead_phi"][n])
    cl = [c for c in build_clusters(t["rh_ieta"][i], t["rh_iphi"][i], t["rh_eta"][i], t["rh_phi"][i], t["rh_energy"][i])
          if c.total_energy() > .3]
    ev = np.array([np.arcsinh(np.sinh(c.eta()) - zv / 129.0) for c in cl])
    ph = np.array([c.phi() for c in cl])
    on = np.array([calculate_lorentz_vector(0, 1, c.eta(), c.phi(), zv, legacy_eta=True)["eta"] for c in cl])
    d = np.hypot(on - e1, dphi(ph, f1)) if len(cl) else np.array([9.])
    j = int(d.argmin())
    if d[j] > 0.01:
        nomatch += 1
        continue
    c = cl[j]
    g = np.hypot(t["gp_eta"][i] - ev[j], dphi(t["gp_phi"][i], ph[j])) < 0.1
    g &= (t["gp_pt"][i] > 5) & (t["gp_isPromptFinalState"][i] > 0)
    ids = abs(t["gp_pdgId"][i][g])
    r = {k: A[k][n] for k in A.files}
    r.update(image=np.asarray(c.make_image(), np.float32), c_eta=c.eta(), c_eta_pv=ev[j], c_phi=ph[j],
             energy=c.total_energy(), pv_z=zv, gen=1 if (ids == 22).any() else 2 if np.isin(ids, (11, 13)).any() else 0)
    P = P0[P0[:, 0] == t["event"][i]]
    q = np.hypot(P[:, 2] - ev[j], dphi(P[:, 3], ph[j]))
    for k in (1, 2, 5):
        s = P[(q < 0.15) & (P[:, 1] > k)]
        dl = [np.hypot(s[:, 2] - A[f"Z_{x}_lepton_eta"][n], dphi(s[:, 3], A[f"Z_{x}_lepton_phi"][n])) for x in ("lead", "sublead")]
        r.update({f"pf{k}_px": (s[:, 1] * np.cos(s[:, 3])).sum(), f"pf{k}_py": (s[:, 1] * np.sin(s[:, 3])).sum(),
                  f"pf{k}_pz": (s[:, 1] * np.sinh(s[:, 2])).sum(), f"pf{k}_e": (s[:, 1] * np.cosh(s[:, 2])).sum(),
                  f"pf{k}_n": len(s), f"drl{k}": min(np.concatenate(dl).tolist() + [9.])})
    for k, v in r.items():
        rows.setdefault(k, []).append(v)
np.savez_compressed(out, **{k: np.array(v) for k, v in rows.items()})
print(f"analysis events {len(A['event'])}, not in the ntuple {miss}, cluster not matched {nomatch}, written {len(rows.get('event', []))}")
