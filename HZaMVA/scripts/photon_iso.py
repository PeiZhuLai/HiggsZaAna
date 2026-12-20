"""ECAL PF-cluster isolation input of the high-mass BDT (pho{1,2}PIso_corr), numpy only.

  pho{i}PIso_corr = max(ecalPFClusterIso_i - pT_j * [dR(g1, g2) < 0.3], 0) - (EA1 * rho + EA2 * rho^2)

j is the other photon of the a candidate. This is the ecalPFClusterIso_PUcorr that HiggsDNA
selections/photon_selections.py was meant to store: the photons of the pair are removed from each
other's isolation cone, then the quadratic effective-area pileup correction is applied. In the ntuples
produced before the photon_selections.py fix the overlap subtraction was never applied (numpy.add.at on
an awkward Array raised and the fallback kept the raw value), and Data files do not store the _PUcorr
branch at all. The quantity is therefore rebuilt here from the raw branches:
ALP_{lead,sublead}_photon_{ecalPFClusterIso,pt,eta}, var_dR_g1g2 and fixedGridRhoAll (the rho HiggsDNA used).
EA1 * rho + EA2 * rho^2 rebuilt this way equals ecalPFClusterIso - ecalPFClusterIso_PUcorr of the MC
ntuples within 2e-5 GeV (float32 rounding). Only the a-candidate partner is subtracted (the fixed HiggsDNA
code subtracts every photon of the collection within 0.3), so the variable does not depend on which
HiggsDNA version wrote the ntuple.

Effective areas: PFECalIso_EA_* of HiggsDNA taggers/za_tagger_resolved.py; the eta ranges and the strict
inequalities follow photon_selections._apply_quadratic_ea_corr (photons in the EB-EE gap or at |eta| >= 2.5
get no correction).
"""
import numpy as np

EA_PFECALISO = [   # (|eta| low, |eta| high, EA1, EA2)
    (0.0, 1.0, 0.0866519, -0.0002296),
    (1.0, 1.4442, 0.0730397, -0.0002134),
    (1.566, 2.0, 0.0542479, -0.00010934),
    (2.0, 2.2, 0.0486181, -6.2098e-05),
    (2.2, 2.3, 0.0412923, -9.63732e-06),
    (2.3, 2.4, 0.03555, -5.79549e-05),
    (2.4, 2.5, 0.0360895, -7.28546e-06),
]
OVERLAP_DR = 0.3
ISO_CORR_FEATURES = ("pho1PIso_corr", "pho2PIso_corr")
# raw branches needed to build ISO_CORR_FEATURES
ISO_CORR_RAW = ["ALP_lead_photon_ecalPFClusterIso", "ALP_sublead_photon_ecalPFClusterIso",
                "ALP_lead_photon_pt", "ALP_sublead_photon_pt",
                "ALP_lead_photon_eta", "ALP_sublead_photon_eta",
                "var_dR_g1g2", "fixedGridRhoAll"]


def _f64(x):
    return np.asarray(x, dtype=np.float64)


def ecal_ea_rho(eta, rho):
    """EA1 * rho + EA2 * rho^2 for the PF-cluster ECAL isolation."""
    a, rho = np.abs(_f64(eta)), _f64(rho)
    out = np.zeros(np.broadcast(a, rho).shape, dtype=np.float64)
    for lo, hi, c1, c2 in EA_PFECALISO:
        m = (a > lo) & (a < hi)
        out = np.where(m, rho * c1 + rho ** 2 * c2, out)
    return out


def ecal_iso_corr(a, which):
    """pho1PIso_corr (which='lead') or pho2PIso_corr (which='sublead') from a dict / DataFrame of raw branches."""
    other = {"lead": "sublead", "sublead": "lead"}[which]
    raw = _f64(a["ALP_%s_photon_ecalPFClusterIso" % which])
    sub = np.where(_f64(a["var_dR_g1g2"]) < OVERLAP_DR, _f64(a["ALP_%s_photon_pt" % other]), 0.0)
    return np.maximum(raw - sub, 0.0) - ecal_ea_rho(a["ALP_%s_photon_eta" % which], a["fixedGridRhoAll"])


def iso_corr_columns(a):
    """{'pho1PIso_corr': ..., 'pho2PIso_corr': ...} (float64)."""
    return {"pho1PIso_corr": ecal_iso_corr(a, "lead"), "pho2PIso_corr": ecal_iso_corr(a, "sublead")}
