#!/usr/bin/env python3
"""Where is the photon that neither the cluster nor the PF add-back holds?

    python3 lost_photon_check.py <out.npz> <max events> <MiniAOD url> <MLNanoAOD file of the same MiniAOD>
One row per a -> gamma gamma (pT(a) > 10 GeV, |eta| < 1.4) with an MLPhoton within 0.1. For the harder (l) and the
softer (s) generated photon: 5x5 rechit energy at the impact crystal, the hardest PF photon within 0.05 with its
own 5x5 energy and distance to the cluster, charged / electron / neutral-hadron PF within 0.07, slimmedPhoton.
"""
import math
import sys

import numpy as np
import ROOT
import uproot
from DataFormats.FWLite import Events, Handle

out, nmax, url, mlf = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
R = 129.0
t = uproot.open(mlf)["Events"].arrays(["event"] + ["MLPhoton_" + k for k in ("eta", "phi", "pt", "mass", "massPF", "ptPF", "pfAddN")], library="np")
index = {int(e): i for i, e in enumerate(t["event"])}
hr, hc, hv = Handle("edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >"), Handle("std::vector<pat::PackedCandidate>"), Handle("std::vector<reco::Vertex>")
hg, hp, hl = Handle("std::vector<reco::GenParticle>"), Handle("std::vector<pat::Photon>"), Handle("std::vector<pat::PackedCandidate>")
wrap = lambda x: (x + math.pi) % (2 * math.pi) - math.pi
dR = lambda a, b: math.hypot(a[0] - b[0], wrap(a[1] - b[1]))


def cell(eta, phi, z):
    e = math.asinh(math.sinh(eta) + z / R)
    if abs(e) > 1.479:
        return None
    ie = int(abs(e) / 0.0174)
    return (85 + ie if e > 0 else 84 - ie), int(math.floor(math.degrees(phi))) % 360 + 10


rows = []
for iev, ev in enumerate(Events([url])):
    if iev >= nmax:
        break
    i = index.get(ev.eventAuxiliary().event())
    if i is None or len(t["MLPhoton_pt"][i]) == 0:
        continue
    ev.getByLabel("prunedGenParticles", hg)
    a = [g for g in hg.product() if g.pdgId() == 9000005 and g.numberOfDaughters() == 2 and g.daughter(0).pdgId() == 22]
    if not a or a[0].pt() < 10 or abs(a[0].eta()) > 1.4:
        continue
    a = a[0]; ph = sorted((a.daughter(0), a.daughter(1)), key=lambda x: -x.pt())
    c = [(t["MLPhoton_eta"][i][j], t["MLPhoton_phi"][i][j]) for j in range(len(t["MLPhoton_pt"][i]))]
    near = [j for j in range(len(c)) if dR(c[j], (a.eta(), a.phi())) < .1]
    if not near:
        continue
    j = max(near, key=lambda k: t["MLPhoton_pt"][i][k]); cl = c[j]
    ev.getByLabel("reducedEgamma", "reducedEBRecHits", hr); ev.getByLabel("packedPFCandidates", hc); ev.getByLabel("lostTracks", hl)
    ev.getByLabel("offlineSlimmedPrimaryVertices", hv); ev.getByLabel("slimmedPhotons", hp)
    zv = hv.product()[0].z()
    grid = np.zeros((172, 382), np.float32)
    for x in hr.product():
        d = ROOT.EBDetId(x.id()); grid[d.ieta() + 85 - (d.ieta() > 0), (d.iphi() - 1) % 360 + 10] += x.energy()
    # crystal column = floor(phi in degrees) + 10 (iphi - 1), padded by 10 on both sides
    grid[:, :10], grid[:, 370:380] = grid[:, 360:370], grid[:, 10:20]

    def e55(eta, phi, z):
        k = cell(eta, phi, z)
        return -1. if k is None else float(grid[max(k[0] - 2, 0):k[0] + 3, (k[1] % 360) + 8:(k[1] % 360) + 13].sum())

    pf = [(x.eta(), x.phi(), x.pt(), abs(x.pdgId()), x.energy(), x.fromPV()) for x in hc.product() if dR((x.eta(), x.phi()), cl) < 1.6]
    lt = [(x.eta(), x.phi(), x.pt()) for x in hl.product() if dR((x.eta(), x.phi()), cl) < 1.6]
    row = [a.pt(), a.energy(), dR((ph[0].eta(), ph[0].phi()), (ph[1].eta(), ph[1].phi()))] + [float(t["MLPhoton_" + k][i][j]) for k in ("pt", "ptPF", "mass", "massPF", "pfAddN")]
    for g, o in (ph, ph[::-1]):
        x, other = (g.eta(), g.phi()), (o.eta(), o.phi())
        q = [p for p in pf if p[3] == 22 and dR(p, x) < .05]
        b = max(q, key=lambda p: p[2]) if q else None
        s = lambda ids, r=.07: sum(p[2] for p in pf if p[3] in ids and dR(p, x) < r)
        row += [g.pt(), g.energy(), dR(x, cl), e55(g.eta(), g.phi(), g.vz())]
        row += [b[2], b[4], dR(b, cl), e55(b[0], b[1], zv)] if b else [0., 0., 9., 0.]
        row += [s((11,)), s((211, 13)), s((130, 1, 2)), max([y.pt() for y in hp.product() if dR((y.eta(), y.phi()), x) < .05] or [0.]),
                max([y[2] for y in lt if dR(y, x) < .07] or [0.])]
        # conversion electrons keep eta and move in phi: strip |deta| < 0.03, |dphi| < 0.4, against 0.6 < |dphi| < 1.0
        for lo, hi in ((0., .4), (.6, 1.)):
            z = lambda y: abs(y[0] - x[0]) < .03 and lo <= abs(wrap(y[1] - x[1])) < hi
            row += [sum(p[2] for p in pf if p[3] in (11, 211, 13) and dR(p, other) > .05 and z(p)) + sum(y[2] for y in lt if z(y)), sum(p[2] for p in pf if p[3] == 22 and p[2] > 1 and lo <= abs(wrap(p[1] - x[1])) and dR(p, x) > .05 and dR(p, other) > .05 and z(p))]
    rows.append(row)
N = ["pt", "e", "dr", "cl_pt", "cl_ptPF", "mass", "massPF", "addn"] + [f"{k}_{x}" for k in "ls" for x in
     ("pt", "e", "dcl", "ehit", "pf_pt", "pf_e", "pf_dcl", "pf_ehit", "ele", "chg", "neu", "slim", "lost", "strip_chg", "strip_pho", "ctl_chg", "ctl_pho")]
np.savez(out, data=np.array(rows), names=np.array(N))
print("rows", len(rows), "events", iev)
