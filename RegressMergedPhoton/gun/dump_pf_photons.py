#!/usr/bin/env python3
"""Dump PF photons (pT > 1, barrel) with the rechit energy found around each one.

    python3 dump_pf_photons.py out.npz N file.root [...]
Rows: event, pt, eta, phi, energy, e5x5 (reducedEBRecHits), fromPV.
A PF photon with e5x5 << energy has had its crystals dropped from MiniAOD.
"""
import math
import sys

import numpy as np
import ROOT
from DataFormats.FWLite import Events, Handle

out, nmax, files = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
hr = Handle("edm::SortedCollection<EcalRecHit,edm::StrictWeakOrdering<EcalRecHit> >")
hc, hv = Handle("std::vector<pat::PackedCandidate>"), Handle("std::vector<reco::Vertex>")
rows = []
for iev, ev in enumerate(Events(files)):
    if iev >= nmax:
        break
    ev.getByLabel("reducedEgamma", "reducedEBRecHits", hr)
    ev.getByLabel("packedPFCandidates", hc)
    ev.getByLabel("offlineSlimmedPrimaryVertices", hv)
    zv = hv.product()[0].z()
    grid = np.zeros((172, 364), np.float32)          # ieta 1..171 (no zero), iphi padded by 2
    for x in hr.product():
        i = ROOT.EBDetId(x.id())
        ie = i.ieta() + 85 - (i.ieta() > 0)
        grid[ie, i.iphi() + 1] += x.energy()
    grid[:, :2], grid[:, 362:] = grid[:, 360:362], grid[:, 2:4]
    eid = ev.eventAuxiliary().event()
    for c in hc.product():
        if c.pdgId() != 22 or c.pt() < 1.0 or abs(c.eta()) > 1.6:
            continue
        ed = math.asinh((zv + 129.0 * math.sinh(c.eta())) / 129.0)
        if abs(ed) > 1.479:
            continue
        ie = int(abs(ed) / 0.0174)
        ie = 85 + ie if ed > 0 else 84 - ie
        ip = int(math.floor(math.degrees(c.phi()))) % 360 + 10
        ip = (ip % 360) + 2
        e = float(grid[max(ie - 2, 0):ie + 3, ip - 2:ip + 3].sum())
        rows.append((eid, c.pt(), c.eta(), c.phi(), c.energy(), e, c.fromPV()))
np.savez(out, data=np.array(rows, dtype=np.float64))
print("rows", len(rows))
