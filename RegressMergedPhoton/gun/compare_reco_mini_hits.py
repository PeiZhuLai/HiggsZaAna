#!/usr/bin/env python3
"""Barrel rechit energy around each generated photon: full RECO vs MiniAOD.

    python3 compare_reco_mini_hits.py reco_1.root,mini_1.root [reco_2.root,mini_2.root ...]
Same events, two collections: ecalRecHit:EcalRecHitsEB (everything) and
reducedEgamma:reducedEBRecHits (what MiniAOD keeps). Prints E5x5/E(gen) of the softer
photon of each a -> gamma gamma, in bins of its pT, for pairs separated by > 0.05.
"""
import math
import sys

import numpy as np
import ROOT
from DataFormats.FWLite import Events, Handle

T = "edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >"
hr, hm, hg = Handle(T), Handle(T), Handle("std::vector<reco::GenParticle>")


def grid(h):
    g = np.zeros((172, 364), np.float32)
    for x in h.product():
        i = ROOT.EBDetId(x.id())
        g[i.ieta() + 85 - (i.ieta() > 0), i.iphi() + 1] += x.energy()
    g[:, :2], g[:, 362:] = g[:, 360:362], g[:, 2:4]
    return g


def e5x5(g, p):
    ed = math.asinh((p.vz() + 129.0 * math.sinh(p.eta())) / 129.0)
    if abs(ed) > 1.44:
        return None
    ie = int(abs(ed) / 0.0174)
    ie = 85 + ie if ed > 0 else 84 - ie
    ip = (int(math.floor(math.degrees(p.phi()))) + 10) % 360 + 2
    return float(g[max(ie - 2, 0):ie + 3, ip - 2:ip + 3].sum())


rows = []
for pair in sys.argv[1:]:
    fr, fm = pair.split(",")
    for a, b in zip(Events(fr), Events(fm)):
        assert a.eventAuxiliary().event() == b.eventAuxiliary().event(), "event order differs"
        a.getByLabel("ecalRecHit", "EcalRecHitsEB", hr)
        b.getByLabel("reducedEgamma", "reducedEBRecHits", hm)
        b.getByLabel("prunedGenParticles", hg)
        gr, gm = grid(hr), grid(hm)
        for g in hg.product():
            if g.pdgId() != 9000005 or g.numberOfDaughters() != 2:
                continue
            d = sorted((g.daughter(0), g.daughter(1)), key=lambda x: -x.pt())
            dr = math.hypot(d[0].eta() - d[1].eta(),
                            (d[0].phi() - d[1].phi() + math.pi) % (2 * math.pi) - math.pi)
            r, m = e5x5(gr, d[1]), e5x5(gm, d[1])
            if dr > 0.05 and r is not None:
                rows.append((d[1].pt(), r / d[1].energy(), m / d[1].energy()))
R = np.array(rows)
print("pairs", len(R))
for lo, hi in ((1, 5), (5, 10), (10, 20), (20, 100)):
    s = (R[:, 0] > lo) & (R[:, 0] < hi)
    if s.any():
        print(f"soft pT {lo}-{hi}: n={s.sum()} E5x5/Egen median RECO {np.median(R[s, 1]):.2f} MiniAOD "
              f"{np.median(R[s, 2]):.2f} | below 0.5: RECO {np.mean(R[s, 1] < .5):.2f} MiniAOD {np.mean(R[s, 2] < .5):.2f}")
