#!/usr/bin/env python3
"""Pick MiniAOD files and events to measure the PF add-back on the DY background.

    python3 make_bkg_lists.py <outdir> <sample>:<nfiles>:<files per job>:<DAS file list> [...]
Events: merged preselection without the classifier (Z -> ll with trigger and lepton pT cuts,
>= 1 photon passing the resolved ID, a lepton-cleaned MLPhoton), as in
Plot/scripts/extract_mlphoton_mass_preselection.py. The MLNanoAOD file name carries the
MiniAOD uuid, which gives the events of each MiniAOD file.
Per job: <outdir>/<sample>_<job>.{files,events,npz}  (npz = analysis variables per event).
"""
import os
import sys

import numpy as np
import pyarrow.parquet as pq
import uproot

BASE = "/eos/cms/store/group/phys_susy/pelai/HZa_merged"
KEEP = ["run", "luminosityBlock", "event", "weight_central", "z_ee", "Z_pt", "Z_eta", "Z_phi", "Z_mass",
        "Z_lead_lepton_eta", "Z_lead_lepton_phi", "Z_sublead_lepton_eta", "Z_sublead_lepton_phi",
        "MLPhoton_lead_pt", "MLPhoton_lead_eta", "MLPhoton_lead_phi", "MLPhoton_lead_mass",
        "MLPhoton_lead_diphotonScore"]
SEL = ["n_photons_sel", "pass_simu_or_dimu", "pass_siel_or_diel", "z_mumu", "Z_lead_lepton_pt", "Z_sublead_lepton_pt"]
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
jobs = []
for spec in sys.argv[2:]:
    s, nf, per, das = spec.split(":")
    t = pq.read_table(f"{BASE}/parquet_friend_ML_lepclean_covered/Bkg_{s}_2024/{s}_2024/merged_nominal.parquet",
                      columns=KEEP + SEL).to_pandas()
    ee = t.z_ee.astype(bool) & t.pass_siel_or_diel.astype(bool) & (t.Z_lead_lepton_pt > 25) & (t.Z_sublead_lepton_pt > 15)
    mm = t.z_mumu.astype(bool) & t.pass_simu_or_dimu.astype(bool) & (t.Z_lead_lepton_pt > 20) & (t.Z_sublead_lepton_pt > 10)
    t = t[(ee | mm) & (t.n_photons_sel >= 1) & (t.MLPhoton_lead_pt > 0) & (t.Z_mass > 50)]
    idx = t.set_index(["luminosityBlock", "event"]).index
    print(s, "preselected", len(t), "duplicated ids", int(idx.duplicated().sum()), flush=True)
    lfn = {x.strip().rsplit("/", 1)[1][:-5]: x.strip() for x in open(das) if x.strip()}
    uu = sorted(lfn)
    np.random.default_rng(1230).shuffle(uu)
    got = []
    for u in uu:
        if len(got) == int(nf):
            break
        p = f"{BASE}/MLNanoAOD/Bkg_{s}_2024/Bkg_{s}_2024_{u}.root"
        if not os.path.exists(p):
            continue
        with uproot.open(p) as f:
            a = f["Events"].arrays(["luminosityBlock", "event"], library="np")
        import pandas as pd
        d = t[idx.isin(pd.MultiIndex.from_arrays([a["luminosityBlock"].astype("i8"), a["event"].astype("i8")]))]
        if len(d):
            got.append((lfn[u], d))
    for j in range(0, len(got), int(per)):
        n = f"{s}_{j // int(per)}"
        g = got[j:j + int(per)]
        d = pd.concat([x[1] for x in g])
        open(f"{out}/{n}.files", "w").write("\n".join(x[0] for x in g) + "\n")
        open(f"{out}/{n}.events", "w").write("".join(f"{r}:{l}:{e}\n" for r, l, e in zip(d.run, d.luminosityBlock, d.event)))
        np.savez(f"{out}/{n}.npz", **{k: d[k].to_numpy() for k in KEEP})
        jobs.append(n)
    print(s, "files", len(got), "events", sum(len(x[1]) for x in got), flush=True)
open(f"{out}/jobs.txt", "w").write("\n".join(jobs) + "\n")
