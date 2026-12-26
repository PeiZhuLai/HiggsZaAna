"""HZgamma Z line-shape refit of the HZa Z -> ll, run at the p2root step from the parquet columns.

Same call as HZgamma higgs_dna/tools/parquet_zrefit.py: Pythia Z line shape, per-lepton DSCB pT constraint
(table v8, no third electron axis; 2016preVFP-2026), three extra refinement passes. Only the two bare lepton pT
float; the FSR photons stay fixed and are added back. The analysis mass is not switched: this only adds branches.

add_refit_branches(frame, era) adds
  Z_{lead,sublead}_lepton_pt_refit, Z_{pt,eta,phi,mass}_refit, Z_mass_refit_err  (GeV; -999 where not refitted)
  H_{pt,eta,phi,mass}_refit = refit Z + a candidate, for each (prefix, a candidate) of ``candidates``
"""
import os
import re
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "HiggsDNA"))
from higgs_dna.tools.lepton_pt_dscb import load_calibration  # noqa: E402
from higgs_dna.tools.zmass_constraint_refit_hzg import (  # noqa: E402
    LEPTON_CONSTRAINT_DSCB, PYTHIA_LINESHAPE, refit_lepton_pts)

TABLE = os.path.join(_HERE, "zrefit", "lepton_pt_dscb_parameters_v8_noaux.json")
ERAS = ("2016preVFP", "2016postVFP", "2017", "2018", "2022preEE", "2022postEE", "2023preBPix", "2023postBPix",
        "2024", "2025", "2026")
LEGS = ("Z_lead_lepton", "Z_sublead_lepton")
COLUMNS = [f"{leg}_{f}" for leg in LEGS
           for f in ("bare_pt", "bare_eta", "bare_phi", "bare_mass", "ptE_error", "id", "fsr_pt", "fsr_eta", "fsr_phi")]
DUMMY = -999.0


def era_from_path(path):
    """Era named in the path (e.g. mA_M1_2024/, Data_2022preEE_EGamma_RunC_v1/); raises unless exactly one matches."""
    hits = {e for e in ERAS if re.search(rf"(?<![A-Za-z0-9]){e}(?![A-Za-z0-9])", str(path))}
    if len(hits) != 1:
        raise ValueError(f"cannot tell the era of {path}: {sorted(hits)}")
    return hits.pop()


def _p4(pt, eta, phi, mass):
    px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
    m2 = np.copysign(np.square(mass), mass)  # NanoAOD has some electron masses slightly below 0
    return np.stack([np.sqrt(np.maximum(px * px + py * py + pz * pz + m2, 0.0)), px, py, pz])


def _coords(p):
    pt = np.hypot(p[1], p[2])
    m2 = p[0] ** 2 - p[1] ** 2 - p[2] ** 2 - p[3] ** 2
    return {"pt": pt, "eta": np.arcsinh(p[3] / np.where(pt > 0, pt, 1.0)), "phi": np.arctan2(p[2], p[1]),
            "mass": np.sign(m2) * np.sqrt(np.abs(m2))}


def add_refit_branches(frame, era, candidates=(("H", "ALP"),)):
    """Add the refit branches to the DataFrame in place."""
    if era not in ERAS:
        raise ValueError(f"unknown era {era!r}")
    need = COLUMNS + [f"{a}_{f}" for _, a in candidates for f in ("pt", "eta", "phi", "mass")]
    missing = [c for c in need if c not in frame.columns]
    if missing:
        raise KeyError(f"Z refit needs {missing}: the parquet predates the refit inputs, reproduce it with HiggsDNA")
    c = {k: frame[k].to_numpy(dtype=np.float64) for k in need}
    pdg = [np.abs(c[f"{leg}_id"]) for leg in LEGS]
    ok = np.isin(pdg[0], (11, 13)) & (pdg[0] == pdg[1])
    for leg in LEGS:
        ok &= c[f"{leg}_bare_pt"] > 0
    cal = load_calibration(TABLE)
    s = {k: v[ok] for k, v in c.items()}
    out = {}
    if ok.any():
        par = [cal.lookup_by_pdgid(era, s[f"{leg}_id"].astype(int), s[f"{leg}_bare_pt"], s[f"{leg}_bare_eta"]) for leg in LEGS]
        args = [s[f"{leg}_{f}"] for leg in LEGS for f in ("bare_pt", "bare_eta", "bare_phi", "bare_mass", "ptE_error")]
        fsr = [s[f"{leg}_fsr_{f}"] for leg in LEGS for f in ("pt", "eta", "phi")]
        pt1, pt2, err = refit_lepton_pts(*args, *fsr, lineshape=PYTHIA_LINESHAPE, n_extra_refine=3, return_errors=True,
                                         lepton_constraint=LEPTON_CONSTRAINT_DSCB, dscb_params1=par[0], dscb_params2=par[1])
        z = 0.0
        for leg, pt in zip(LEGS, (pt1, pt2)):
            z = z + _p4(pt, s[f"{leg}_bare_eta"], s[f"{leg}_bare_phi"], s[f"{leg}_bare_mass"])
            z = z + _p4(s[f"{leg}_fsr_pt"], s[f"{leg}_fsr_eta"], s[f"{leg}_fsr_phi"], 0.0 * pt)
            out[f"{leg}_pt_refit"] = pt
        out.update({f"Z_{k}_refit": v for k, v in _coords(z).items()})
        out["Z_mass_refit_err"] = np.where(np.isfinite(err), err, DUMMY)
        for h, a in candidates:
            good = s[f"{a}_pt"] > 0
            p = _coords(z + _p4(*[s[f"{a}_{f}"] for f in ("pt", "eta", "phi", "mass")]))
            out.update({f"{h}_{k}_refit": np.where(good, v, DUMMY) for k, v in p.items()})
    names = [f"{leg}_pt_refit" for leg in LEGS] + [f"Z_{k}_refit" for k in ("pt", "eta", "phi", "mass")] + ["Z_mass_refit_err"]
    names += [f"{h}_{k}_refit" for h, _ in candidates for k in ("pt", "eta", "phi", "mass")]
    for n in names:
        col = np.full(len(frame), DUMMY)
        if ok.any():
            col[ok] = out[n]
        frame[n] = col
    print(f"[z_refit] {era}: refitted {int(ok.sum())}/{len(frame)} events")
    return frame
