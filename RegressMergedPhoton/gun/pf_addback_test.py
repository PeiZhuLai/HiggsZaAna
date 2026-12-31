#!/usr/bin/env python3
"""Mass before/after adding PF photons whose crystals are missing from MiniAOD.

    python3 pf_addback_test.py <ml ntuple from closure_cfg.py> <pf npz> <m_a>
For each generated a -> gamma gamma (pT > 10, barrel) takes the closest ML photon
(dR < 0.1). A PF photon with E5x5 < 0.3 E inside dR < 0.15 of the cluster is one that
the image cannot contain; its four-momentum is added to the cluster's.
Random cones (same eta, phi + 90/180/270 deg) give the pileup/UE contamination.
"""
import sys

import awkward as ak
import numpy as np
import uproot

CONE, LOST = 0.15, 0.3
f, pf, ma = sys.argv[1], np.load(sys.argv[2])["data"], float(sys.argv[3])
t = uproot.open(f)["dumper/rechits"].arrays(filter_name=["event", "gp_*", "ml_*"])
ev = {}
for r in pf:
    ev.setdefault(int(r[0]), []).append(r[1:])
dphi = lambda a, b: (a - b + np.pi) % (2 * np.pi) - np.pi


def p4(pt, eta, phi, m):
    p = np.array([pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)])
    return np.append(p, np.sqrt((p ** 2).sum() + m * m))


mass = lambda v: np.sqrt(max(v[3] ** 2 - (v[:3] ** 2).sum(), 0))
rows, rand = [], {1: [], 2: [], 5: []}
for e in t:
    pid, mo = ak.to_numpy(e["gp_pdgId"]), ak.to_numpy(e["gp_motherPdgId"])
    g = np.where((pid == 22) & (mo == 9000005))[0]
    if len(g) != 2:
        continue
    G = [p4(e["gp_pt"][i], e["gp_eta"][i], e["gp_phi"][i], 0) for i in g]
    A = G[0] + G[1]
    pta = np.hypot(A[0], A[1]); eta, phi = np.arcsinh(A[2] / pta), np.arctan2(A[1], A[0])
    if pta < 10 or abs(eta) > 1.4 or len(e["ml_pt"]) == 0:
        continue
    d = np.hypot(ak.to_numpy(e["ml_eta"]) - eta, dphi(ak.to_numpy(e["ml_phi"]), phi))
    ok = np.where((d < 0.1) & (ak.to_numpy(e["ml_pt"]) > 10))[0]
    if not len(ok):
        continue
    j = ok[np.argmax(ak.to_numpy(e["ml_pt"])[ok])]
    c = [float(e["ml_" + k][j]) for k in ("pt", "eta", "phi", "mass")]
    P = np.array(ev.get(int(e["event"]), np.zeros((0, 6))))
    lost = P[P[:, 4] < LOST * P[:, 3]]
    r = np.hypot(lost[:, 1] - c[1], dphi(lost[:, 2], c[2]))
    for k in rand:
        for s in (1, 2, 3):
            q = np.hypot(lost[:, 1] - c[1], dphi(lost[:, 2], c[2] + s * np.pi / 2))
            rand[k].append(((q < CONE) & (lost[:, 0] > k)).any())
    out = [mass(A), pta, min(np.hypot(x[0], x[1]) for x in G), mass(p4(*c)), p4(*c)[3] / A[3]]
    for k in (1, 2, 5):
        add = lost[(r < CONE) & (lost[:, 0] > k)]
        v0, v1 = p4(*c), p4(*c[:3], 0.0)
        for a in add:
            v0, v1 = v0 + p4(*a[:3], 0), v1 + p4(*a[:3], 0)
        out += [len(add), mass(v0), mass(v1) if len(add) else mass(p4(*c)), v0[3] / A[3]]
    rows.append(out)
R = np.array(rows)


def show(n, m, s=slice(None)):
    x = m[s] / ma
    h, b = np.histogram(x, 60, (0, 2)); h = np.convolve(h, np.ones(5), "same")
    print(f"  {n:34s} n={len(x):5d} median {np.median(x):.2f} peak {b[h.argmax()] + .0167:.2f} "
          f"+-20% {np.mean(abs(x - 1) < .2):.2f}  <0.5 {np.mean(x < .5):.2f}  E/Egen med {'' }")


print(f"m_a={ma}: {len(R)} matched a")
low, both = R[:, 4] < .9, R[:, 4] > .9
show("v4 as is", R[:, 3])
for i, k in enumerate((1, 2, 5)):
    a = R[:, 5 + 4 * i] > 0
    print(f" PF pT>{k}: photon added in {a.mean():.2f} (E>0.9: {a[both].mean():.2f}, E<0.9: {a[low].mean():.2f});"
          f" random cone {np.mean(rand[k]):.3f}")
    show("  + PF, cluster m = v4", R[:, 6 + 4 * i])
    show("  + PF, cluster m = 0 when added", R[:, 7 + 4 * i])
    show("  only clusters with PF: before", R[:, 3], a)
    show("  only clusters with PF: after m=v4", R[:, 6 + 4 * i], a)
    show("  only clusters with PF: after m=0", R[:, 7 + 4 * i], a)
