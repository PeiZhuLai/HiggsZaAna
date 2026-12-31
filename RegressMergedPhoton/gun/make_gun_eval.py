#!/usr/bin/env python3
"""One row per generated gun object: its cluster image plus the PF photons to add back.

    python3 make_gun_eval.py <closure ntuple> <dump_pf_photons npz> <out.npz>
Cluster = the most energetic one within dR < 0.1 (detector coordinates) of the object;
no requirement on the energy, so clusters holding one photon of the pair are kept.
pf<k>_{px,py,pz,e,n} = summed PF photons with pT > k GeV, dR < 0.15 from the cluster and
E5x5 < 0.3 E (their crystals are not in MiniAOD). rnd<k> = same count in a cone at
phi + 90 deg with no generated object within 0.4 (-1 if there is one).
"""
import os
import sys

import numpy as np
import uproot

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../training"))
from cluster_py import build_clusters  # noqa: E402

ntup, pff, out = sys.argv[1:4]
B = ["event", "pv_z", "rh_ieta", "rh_iphi", "rh_eta", "rh_phi", "rh_energy", "gp_pdgId",
     "gp_pt", "gp_eta", "gp_phi", "gp_mass", "gp_motherPdgId"]
t = uproot.open(ntup)["dumper/rechits"].arrays(B, library="np")
pfall = np.load(pff)["data"]
pfall = pfall[pfall[:, 5] < 0.3 * pfall[:, 4]]
dphi = lambda a, b: (a - b + np.pi) % (2 * np.pi) - np.pi
rows = {}


def put(**k):
    for a, b in k.items():
        rows.setdefault(a, []).append(b)


for i in range(len(t["event"])):
    pid, mo = t["gp_pdgId"][i], t["gp_motherPdgId"][i]
    pt, eta, phi, m = (np.asarray(t["gp_" + k][i], float) for k in ("pt", "eta", "phi", "mass"))
    ia = np.where(pid == 9000005)[0]
    ig = np.where((pid == 22) & (mo == 9000005))[0]
    ip = np.where((pid == 22) & (mo != 9000005) & (pt > 9))[0]
    obj = [(k, True) for k in ia] + [(k, False) for k in ip]
    if not obj:
        continue
    zv = float(t["pv_z"][i])
    det = lambda e: np.arcsinh(np.sinh(e) + zv / 129.0)
    cl = [c for c in build_clusters(t["rh_ieta"][i], t["rh_iphi"][i], t["rh_eta"][i],
                                    t["rh_phi"][i], t["rh_energy"][i]) if c.total_energy() > 1]
    for c in cl:
        c.make_image()
    ce, cp = np.array([c.eta() for c in cl]), np.array([c.phi() for c in cl])
    en = np.array([c.total_energy() for c in cl])
    P = pfall[pfall[:, 0] == t["event"][i]]
    for k, isa in obj:
        if abs(det(eta[k])) > 1.44:
            continue
        soft = dr = -1.0
        if isa:   # the two daughters = the pair whose summed momentum is closest to the a
            px, py, pz = (f(pt[ig], eta[ig], phi[ig]) for f in (
                lambda p, e, f_: p * np.cos(f_), lambda p, e, f_: p * np.sin(f_), lambda p, e, f_: p * np.sinh(e)))
            A = (pt[k] * np.cos(phi[k]), pt[k] * np.sin(phi[k]), pt[k] * np.sinh(eta[k]))
            best = 1e9
            for x in range(len(ig)):
                for y in range(x):
                    q = abs(px[x] + px[y] - A[0]) + abs(py[x] + py[y] - A[1]) + abs(pz[x] + pz[y] - A[2])
                    if q < best:
                        best, pair = q, (x, y)
            if best < 0.05 * pt[k]:
                x, y = pair
                soft = min(pt[ig[x]], pt[ig[y]])
                dr = float(np.hypot(eta[ig[x]] - eta[ig[y]], dphi(phi[ig[x]], phi[ig[y]])))
        d = np.hypot(ce - det(eta[k]), dphi(cp, phi[k])) if len(cl) else np.array([])
        ok = np.where(d < 0.1)[0]
        egen = float(np.sqrt((pt[k] * np.cosh(eta[k])) ** 2 + (m[k] if isa else 0) ** 2))
        put(isa=isa, m_gen=m[k] if isa else 0.0, pt_gen=pt[k], e_gen=egen, soft_pt=soft, dr=dr,
            job=int(os.path.basename(out).split("_")[1].split(".")[0]), found=len(ok) > 0)
        if len(ok):
            j = ok[np.argmax(en[ok])]
            e0, f0, img, E = ce[j], cp[j], np.asarray(cl[j].make_image(), np.float32), en[j]
        else:
            e0, f0, img, E = det(eta[k]), phi[k], np.zeros((30, 30), np.float32), 0.0
        ev = float(np.arcsinh(np.sinh(e0) - zv / 129.0))   # cluster direction from the PV
        put(image=img, c_eta=e0, c_eta_pv=ev, c_phi=f0, energy=E)
        fr = f0 + np.pi / 2
        clean = min([9] + [np.hypot(eta[q] - ev, dphi(phi[q], fr)) for q, _ in obj]) > 0.4
        r = np.hypot(P[:, 2] - ev, dphi(P[:, 3], f0))
        rr = np.hypot(P[:, 2] - ev, dphi(P[:, 3], fr))
        for c in (1, 2, 5):
            s = P[(r < 0.15) & (P[:, 1] > c)]
            put(**{f"pf{c}_px": (s[:, 1] * np.cos(s[:, 3])).sum(), f"pf{c}_py": (s[:, 1] * np.sin(s[:, 3])).sum(),
                   f"pf{c}_pz": (s[:, 1] * np.sinh(s[:, 2])).sum(), f"pf{c}_n": len(s),
                   f"pf{c}_e": (s[:, 1] * np.cosh(s[:, 2])).sum(),
                   f"rnd{c}": int(((rr < 0.15) & (P[:, 1] > c)).sum()) if clean else -1})
np.savez_compressed(out, **{k: np.array(v) for k, v in rows.items()})
print(out, len(rows["isa"]))
