"""Custom-ID photon variables as BDT inputs, built from branches that Data and MC scored files both store.

  pho{i}_hoe    = ALP_<w>_photon_hoe_PUcorr
  pho{i}_chiso  = ALP_<w>_photon_chiso            (Run 3: identical to chiso_PUcorr, both pfRelIso03_chg_quadratic)
  pho{i}_hcaliso = ALP_<w>_photon_hcalPFClusterIso - (EA1 * rho + EA2 * rho^2)
                 (PFHCalIso_EA_* of HiggsDNA taggers/za_tagger_resolved.py, eta ranges and strict inequalities of
                  photon_selections._apply_quadratic_ea_corr; equals the MC hcalPFClusterIso_PUcorr within 2e-6 GeV.
                  Data scored files do not store hcalPFClusterIso_PUcorr or chiso_PUcorr.)
These are the three quantities the custom photon ID cuts on (phid_custom_tight = H/E & charged iso & HCAL iso).
"""
import numpy as np

EA_PFHCALISO = [   # (|eta| low, |eta| high, EA1, EA2)
    (0.0, 1.0, 0.17005, -0.000835),
    (1.0, 1.4442, 0.208571, -0.000905),
    (1.566, 2.0, 0.246494, -0.000722),
    (2.0, 2.2, 0.306529, -0.000608),
    (2.2, 2.3, 0.322673, -0.000750),
    (2.3, 2.4, 0.315793, -0.000795),
    (2.4, 2.5, 0.36531, -0.000439),
]
CUSTOMID_FEATURES = ["pho1_hoe", "pho1_chiso", "pho1_hcaliso", "pho2_hoe", "pho2_chiso", "pho2_hcaliso"]
CUSTOMID_RAW = [f"ALP_{w}_photon_{v}" for w in ("lead", "sublead")
                for v in ("hoe_PUcorr", "chiso", "hcalPFClusterIso", "eta")] + ["fixedGridRhoAll"]


def hcal_ea_rho(eta, rho):
    a, r = np.abs(np.asarray(eta, dtype=np.float64)), np.asarray(rho, dtype=np.float64)
    out = np.zeros(np.broadcast(a, r).shape, dtype=np.float64)
    for lo, hi, c1, c2 in EA_PFHCALISO:
        out = np.where((a > lo) & (a < hi), r * c1 + r ** 2 * c2, out)
    return out


def customid_column(a, name):
    w = "lead" if name.startswith("pho1") else "sublead"
    v = name.split("_", 1)[1]
    if v == "hoe":
        return np.asarray(a[f"ALP_{w}_photon_hoe_PUcorr"], dtype=np.float64)
    if v == "chiso":
        return np.asarray(a[f"ALP_{w}_photon_chiso"], dtype=np.float64)
    if v == "hcaliso":
        return (np.asarray(a[f"ALP_{w}_photon_hcalPFClusterIso"], dtype=np.float64)
                - hcal_ea_rho(a[f"ALP_{w}_photon_eta"], a["fixedGridRhoAll"]))
    raise KeyError(name)
