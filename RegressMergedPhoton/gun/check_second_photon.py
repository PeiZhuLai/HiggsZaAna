#!/usr/bin/env python3
"""Is the softer photon of a -> gamma gamma still present in the ECAL rechits?

For every a -> gamma gamma with both photons in the barrel, sums the rechits in a
5x5 crystal window around each generated photon, separately for each rechit
collection given, and records the nearest slimmedPhoton and PF photon.
Windows overlap when the two photons are close, so read the soft-photon numbers
for a separation above ~0.05.

    python3 check_second_photon.py out.npz N coll1[,coll2] file.root [...]
"""
import math
import sys

import numpy as np
import ROOT
from DataFormats.FWLite import Events, Handle

R_EB = 129.0


def crystal(p):
    """Impact crystal (ieta, iphi) of a neutral particle, from its own vertex."""
    z = p.vz() + R_EB * math.sinh(p.eta())
    eta = math.asinh(z / R_EB)
    if abs(eta) > 1.45:
        return None
    ie = int(abs(eta) / 0.0174) + 1
    ip = int(math.floor(math.degrees(p.phi()))) + 11
    return (ie if eta > 0 else -ie), (ip - 1) % 360 + 1


def window(hits, c):
    e, n = 0.0, 0
    for (ie, ip), en in hits.items():
        a = ie - (ie > 0)
        b = c[0] - (c[0] > 0)
        if abs(a - b) <= 2 and abs((ip - c[1] + 180) % 360 - 180) <= 2:
            e += en
            n += 1
    return e, n


def nearest(cands, p, rmax=0.05):
    best = (rmax, 0.0)
    for eta, phi, pt in cands:
        d = math.hypot(eta - p.eta(), (phi - p.phi() + math.pi) % (2 * math.pi) - math.pi)
        if d < best[0]:
            best = (d, pt)
    return best[1]


out, nmax, colls, files = sys.argv[1], int(sys.argv[2]), sys.argv[3].split(","), sys.argv[4:]
hg = Handle("std::vector<reco::GenParticle>")
hr = [Handle("edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >") for _ in colls]
hp, hc = Handle("std::vector<pat::Photon>"), Handle("std::vector<pat::PackedCandidate>")
rows = []
for iev, ev in enumerate(Events(files)):
    if iev >= nmax:
        break
    ev.getByLabel("prunedGenParticles", hg)
    pairs = []
    for g in hg.product():
        if g.pdgId() != 9000005 or g.numberOfDaughters() != 2:
            continue
        d = sorted((g.daughter(0), g.daughter(1)), key=lambda x: -x.pt())
        if d[0].pdgId() == 22 and d[1].pdgId() == 22:
            c = [crystal(x) for x in d]
            if None not in c:
                pairs.append((g, d, c))
    if not pairs:
        continue
    hits = []
    for lab, h in zip(colls, hr):
        ev.getByLabel(*lab.split(":"), h)
        m = {}
        for x in h.product():
            if x.energy() > 0.05:
                i = ROOT.EBDetId(x.id())
                m[(i.ieta(), i.iphi())] = x.energy()
        hits.append(m)
    ev.getByLabel("slimmedPhotons", hp)
    ev.getByLabel("packedPFCandidates", hc)
    sp = [(x.eta(), x.phi(), x.pt()) for x in hp.product()]
    pf = [(x.eta(), x.phi(), x.pt()) for x in hc.product() if x.pdgId() == 22 and x.pt() > 0.5]
    for g, d, c in pairs:
        dr = math.hypot(d[0].eta() - d[1].eta(),
                        (d[0].phi() - d[1].phi() + math.pi) % (2 * math.pi) - math.pi)
        row = [g.mass(), g.pt(), dr]
        for x, cc in zip(d, c):
            row += [x.pt(), x.energy(), nearest(sp, x), nearest(pf, x)]
            for m in hits:
                row += window(m, cc)
        rows.append(row)
names = ["m", "pt", "dr"]
for k in ("lead", "soft"):
    names += [f"{k}_{v}" for v in ("pt", "e", "slimmed_pt", "pf_pt")]
    for i in range(len(colls)):
        names += [f"{k}_ehit{i}", f"{k}_nhit{i}"]
np.savez(out, data=np.array(rows), names=np.array(names), colls=np.array(colls))
print("pairs", len(rows))
