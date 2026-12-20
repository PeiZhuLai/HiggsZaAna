#!/usr/bin/env python3
"""Torch-free shared data layer for the HZa classifiers (NN and BDT).

Holds the feature definitions + ROOT loading so that BOTH environments can import the SAME
code without pulling in torch:
  - hza_NN (torch)        : train_nn.py / apply_nn.py
  - higgs-alp-ana (xgboost): compare_nn_vs_bdt.py (BDT scoring)
The 16-feature order here is identical to run3_Za_BDT.py `variables + ['param']`, so one
_feat() matrix scores either model (NN standardizes by mu/sd; BDT feeds it raw).
"""
from __future__ import annotations
import os
import numpy as np, uproot
from photon_iso import ISO_CORR_FEATURES, ISO_CORR_RAW, ecal_iso_corr
from customid_feats import CUSTOMID_FEATURES, CUSTOMID_RAW, customid_column

ROOT_DIR = os.environ.get("HZA_P2ROOT_BASE", "/eos/home-p/pelai/HZa/root_P2Root/run3_bdt_inputs_fsrfix")
MASSES   = [1,2,3,4,5,6,7,8,9,10,15,20,25,30]
# BDT input variables (mirror run3_Za_BDT.py `variables` + param; photon/Higgs pT are H_m-normalized)
BASE_VARS = ["pho1Pt_oHm","pho1R9","pho1IetaIeta55","pho1PIso_noCorr","pho2Pt_oHm","pho2R9",
             "pho2IetaIeta55","pho2PIso_noCorr","ALP_calculatedPhotonIso","var_dR_Za",
             "var_dR_g1g2","var_dR_g1Z","var_PtaOverMh","H_pt_oHm"]   # + pho_pt_asym + param
FEATURES  = BASE_VARS + ["pho_pt_asym", "param"]
NFEAT     = len(FEATURES)
READ      = BASE_VARS + ["H_m","ALP_m","factor"]

# HZgamma ggF-style candidate variables (2026-06-15), produced by Parque2Root_BDT.py.
# Largely orthogonal to m_llgammagamma: lepton/photon angles, dR(gamma,l), sigmaE/E, jets.
# Pass as `extra=` to _load() and feed to build_matrix(); pick a subset during training.
HZG_GGF_VARS = [
    "H_ptt",                                    # pTt (system pT balance)
    "Z_cos_theta", "lep_cos_theta", "lep_phi",  # cosTheta / costheta / phi
    "min_lg_deltaR", "max_lg_deltaR",           # min/max dR(gamma, lepton)
    "lead_lepton_eta", "sublead_lepton_eta", "gamma_eta_raw",
    "gamma_ptRelErr",                           # sigmaE/E
]   # NOTE: jet variables deliberately excluded for HZa (inclusive low-mass search)

def build_matrix(a, mhyp, var_list):
    """Flexible feature matrix for an arbitrary var_list (BASE_VARS + HZG_GGF_VARS + derived).
    'pho_pt_asym' and 'param' are derived; everything else is read straight from the array."""
    cols = []
    for v in var_list:
        if v == "pho_pt_asym":
            cols.append((a["pho1Pt_oHm"]-a["pho2Pt_oHm"])/(a["pho1Pt_oHm"]+a["pho2Pt_oHm"]+1e-6))
        elif v == "param":
            cols.append((a["ALP_m"]-mhyp)/a["H_m"])
        else:
            cols.append(a[v])
    return np.column_stack(cols)
# Low-mass model inputs that are not in the 16-variable set (low-mass BDT = low_swapPt_relE2):
# pho{1,2}_relEerr = sigma_E / E = energyErr / (pT cosh eta) of the leading / sub-leading photon (GeV pT; no m_llgg).
# Same definition as the variable search (bdt_varsearch/search_job.column) that trained the deployed model.
def relerr_extra(feats):
    """Raw branches _load() must read (extra=) for the pho{1,2}_relEerr features in feats."""
    out = []
    for f in feats:
        if f in ("pho1_relEerr", "pho2_relEerr"):
            w, p = ("lead", "pho1Pt") if f.startswith("pho1") else ("sublead", "pho2Pt")
            out += [p, "ALP_%s_photon_energyErr" % w, "ALP_%s_photon_eta" % w]
    if any(f in ISO_CORR_FEATURES for f in feats):   # pho{1,2}PIso_corr (previous high-mass inputs)
        out += [b for b in ISO_CORR_RAW if b not in READ and b not in out]
    if any(f in CUSTOMID_FEATURES for f in feats):   # H/E, charged-hadron and HCAL isolation (high-mass inputs)
        out += [b for b in CUSTOMID_RAW if b not in READ and b not in out]
    return out

# High-mass BDT (m_a 4-30) inputs: FEATURES with the raw ECAL isolation pho{1,2}PIso_noCorr replaced by
# pho{1,2}PIso_corr (pair-overlap subtracted and EA x rho corrected, photon_iso.py). Load with extra=ISO_CORR_EXTRA.
# Previous high-mass inputs (ECAL isolation and sigma_ietaieta), kept for reference / reproduction of older models.
HIGH_FEATURES_ECALISO = [{"pho1PIso_noCorr": "pho1PIso_corr", "pho2PIso_noCorr": "pho2PIso_corr"}.get(f, f) for f in FEATURES]
ISO_CORR_EXTRA = [b for b in ISO_CORR_RAW if b not in READ]
# High-mass BDT (m_a 4-30) inputs: sigma_ietaieta and the ECAL isolation are not used (no scale factor for them in the
# custom photon ID); instead H/E, charged-hadron isolation and HCAL isolation of both photons, the quantities the custom ID
# cuts on (customid_feats.py, built from branches Data and MC both store). Load with extra=CUSTOMID_EXTRA.
HIGH_FEATURES = [
    "pho1Pt_oHm", "pho1R9", "pho2Pt_oHm", "pho2R9",
    "ALP_calculatedPhotonIso", "var_dR_Za", "var_dR_g1g2", "var_dR_g1Z",
    "var_PtaOverMh", "H_pt_oHm", "pho_pt_asym",
    "pho1_hoe", "pho1_chiso", "pho1_hcaliso", "pho2_hoe", "pho2_chiso", "pho2_hcaliso",
    "param",
]
CUSTOMID_EXTRA = [b for b in CUSTOMID_RAW if b not in READ]

def feature_matrix(a, mhyp, feats):
    """Matrix in the order of feats: names of FEATURES (as _feat) plus pho{1,2}_relEerr and pho{1,2}PIso_corr
    (the latter need extra=ISO_CORR_EXTRA in _load; a stored branch of that name is ignored and rebuilt).
    mhyp may be a scalar or a per-event array (background mass hypothesis)."""
    cols = []
    for f in feats:
        if f in ISO_CORR_FEATURES:
            cols.append(ecal_iso_corr(a, "lead" if f.startswith("pho1") else "sublead"))
        elif f in CUSTOMID_FEATURES:
            cols.append(customid_column(a, f))
        elif f == "pho_pt_asym":
            cols.append((a["pho1Pt_oHm"]-a["pho2Pt_oHm"])/(a["pho1Pt_oHm"]+a["pho2Pt_oHm"]+1e-6))
        elif f == "param":
            cols.append((a["ALP_m"]-mhyp)/a["H_m"])
        elif f in ("pho1_relEerr", "pho2_relEerr"):
            w, p = ("lead", "pho1Pt") if f.startswith("pho1") else ("sublead", "pho2Pt")
            cols.append(a["ALP_%s_photon_energyErr" % w] / (a[p] * np.cosh(a["ALP_%s_photon_eta" % w])))
        else:
            cols.append(a[f])
    return np.column_stack(cols)

# Extra branches the sideband reweighter needs on the background frame
# (Z_m is a reweight step variable; event drives the per-event mass hypothesis).
REWEIGHT_EXTRA = ["Z_m", "event"]

def _load(path, tree, nmax=None, seed=0, extra=()):
    a = uproot.open(path)[tree].arrays(list(READ)+list(extra), library="np")
    m = (a["H_m"]>95)&(a["H_m"]<180)&np.isfinite(a["factor"])
    a = {k:a[k][m].astype(np.float64) for k in a}
    if nmax and len(a["H_m"])>nmax:
        rng = np.random.default_rng(seed); idx = rng.choice(len(a["H_m"]), nmax, replace=False)
        a = {k:v[idx] for k,v in a.items()}
    return a

def _feat(a, mhyp):
    asym  = (a["pho1Pt_oHm"]-a["pho2Pt_oHm"])/(a["pho1Pt_oHm"]+a["pho2Pt_oHm"]+1e-6)
    param = (a["ALP_m"]-mhyp)/a["H_m"]
    return np.column_stack([a[b] for b in BASE_VARS]+[asym, param])

def _sideband_reweight(frame_dict, param=None):
    """Per-event sideband reweight factor (1.0 if JSON/helper missing). Needs Z_m/event + the
    _oHm pT branches, so the frame must be loaded with extra=REWEIGHT_EXTRA.
    Mirrors run3_Za_BDT.apply_sideband_reweight. Background: call with the raw dict -> the
    mass-hypothesis 'param' step uses the per-event event-hash hypothesis. Signal: pass
    param=<(ALP_m-mA_true)/H_m array> so the SAME factor set is applied with the signal's
    TRUE param instead of the background hypothesis."""
    n = len(frame_dict["H_m"])
    try:
        import pandas as pd
        from sideband_reweight import load_sideband_reweighter
    except Exception as e:
        print("[reweight] helper import failed, using weight=1:", e); return np.ones(n)
    rw = load_sideband_reweighter()
    if rw is None:
        print("[reweight] no sideband JSON found, using weight=1"); return np.ones(n)
    frame = pd.DataFrame({k: frame_dict[k] for k in frame_dict})   # _oHm pT, Z_m, H_m, ALP_m, event
    if param is not None:
        frame["param"] = np.asarray(param, dtype=float)            # signal: use true-mass param
    rwgt = rw.weights_for_dataframe(frame)
    print(f"[reweight] applied sideband reweight: mean={np.nanmean(rwgt):.3f}")
    return np.where(np.isfinite(rwgt), rwgt, 1.0)

def signal_weight(sig_dict, mass):
    """Signal per-event training weight = nominal factor x sideband reweight, evaluated with the
    signal's TRUE mass 'param' (same factor set as the background reweight). The signal dict must
    carry the reweight step branches, i.e. be loaded with extra=REWEIGHT_EXTRA."""
    param = (sig_dict["ALP_m"] - mass) / sig_dict["H_m"]
    return sig_dict["factor"] * _sideband_reweight(sig_dict, param=param)

def build_training_set(n_sig_per=8000, n_bkg=150000, tree="train"):
    """Build a balanced (sig vs bkg) feature/label/weight set from a given tree.
    tree="train" for training; tree="validation"/"test" gives an independent set for the
    overtraining check (the p2root files carry inclusive/train/validation/test splits)."""
    sig = [_load(f"{ROOT_DIR}/mA_M{m}/run3.root",tree,n_sig_per, extra=REWEIGHT_EXTRA) for m in MASSES]
    Xs  = np.vstack([_feat(s,m) for s,m in zip(sig,MASSES)])
    ws  = np.concatenate([signal_weight(s,m) for s,m in zip(sig,MASSES)])  # signal: factor x sideband reweight
    bkg = _load(f"{ROOT_DIR}/All_Bkg/run3.root",tree,n_bkg, extra=REWEIGHT_EXTRA)
    bhyp= np.random.default_rng(1).choice(MASSES, size=len(bkg["H_m"]))
    Xb  = _feat(bkg,0); Xb[:,-1] = (bkg["ALP_m"]-bhyp)/bkg["H_m"]
    wb  = bkg["factor"] * _sideband_reweight(bkg)   # apply sideband reweight to the background weight
    X   = np.vstack([Xs, Xb]); y = np.concatenate([np.ones(len(Xs)), np.zeros(len(Xb))])
    wsig= ws*(np.clip(wb,0,None).sum()/np.clip(ws,0,None).sum())          # balance to equal yield
    w   = np.clip(np.concatenate([wsig, wb]), 0, None)                     # NN needs w>=0
    mass= np.concatenate([np.zeros(len(Xs)), bkg["H_m"]])                  # bkg m_llgg for DisCo
    isb = np.concatenate([np.zeros(len(Xs)), np.ones(len(Xb))]).astype(bool)
    # ALP_m / H_m per event -> needed to recompute param at a FIXED mass hypothesis for per-mass DisCo
    alp = np.concatenate([np.concatenate([s["ALP_m"] for s in sig]), bkg["ALP_m"]])
    hm  = np.concatenate([np.concatenate([s["H_m"]   for s in sig]), bkg["H_m"]])
    return X, y, w, mass, isb, alp, hm
