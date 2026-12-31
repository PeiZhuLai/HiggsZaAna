#!/usr/bin/env python3
"""Convert merged low-mA ML friend parquet -> flashggFinalFit ROOT trees,
with a PER-mA ROI on the ML-regressed merged-photon mass.

This is the CORRECT per-mA merged analysis (supersedes the mA-inclusive
`pass_allcuts_merged_AN2020` + single-multipdf path used in progress-doc s.11):

  * Selection : pass_allcuts_merged_ML == 1  (reco ML merged candidate).
  * ROI       : per-mA window on MLPhoton_lead_mass (reco lead ML-photon mass,
                available in BOTH signal MC and data -- NOTE MergedML_mass is
                gen-truth-matched and MC-only, so it MUST NOT be used for data).
                Each m_a selects a different sub-sample -> per-mA background,
                exactly like the resolved analysis bins by m_gamma-gamma ~ m_a.
  * Observable: CMS_hza_mass = H_merged_ML_mass = (Z + MLPhoton_lead).mass,
                recomputed offline from the stored Z_* and MLPhoton_lead_*
                4-vectors (it is NOT saved in the parquet; the parquet's own
                H_mass is the resolved candidate and peaks ~135, wrong here).

Output = the exact flashgg DiphotonTree format Trees2WS reads unchanged:
  signal : sig/mA_<tag>/output_<year>.root
             DiphotonTree/ggh_125_Za_<ele|mu>_13p6TeV_cat0[_<Syst><Up|Down>01sigma]
  data   : data/Data_merged_<tag>/run3.root          (PER-mA now)
             DiphotonTree/Data_13p6TeV

Branches kept (what Trees2WS config reads): CMS_hza_mass, weight(=weight_central,
data=1), dZ(=0). Single category cat0 (merged has no MVA split). Lepton split via
|Z_lead_lepton_id| (11=ele, 13=mu). Run in env `higgs-alp-ana` (uproot + pyarrow).
"""
import argparse
import glob
import os

import numpy as np
import pyarrow.parquet as pq
import uproot

SQRTS = "13p6TeV"
SEL = "pass_allcuts_merged_ML"
# opt-1 verification toggle: when SEL_MERGED_GE1=1, recompute the merged
# selection as (n_MLPhoton_diphoton >= 1) directly from the parquet instead of
# reading the stored pass_allcuts_merged_ML flag. For SIGNAL this is exactly
# equivalent to re-running HiggsDNA with the >=1 tagger change (verified:
# pass_allcuts_merged_ML == (n_dip==1) for every mass, and all n_dip events pass
# the upstream trigger/Z/H cuts). Default OFF so DATA (which has genuine upstream
# failures) keeps using the full stored flag. Once HiggsDNA is re-run with the
# >=1 tagger, the stored flag is already correct and this toggle is unnecessary.
SEL_GE1 = os.environ.get("SEL_MERGED_GE1", "0") == "1"

# Signal ML parquet (all 9 sub-GeV mass points; nominal + 16 syst per tag).
#
# 🔴 SIGNAL, DATA AND ROI WINDOWS MUST COME FROM THE SAME MLPhoton MODEL.
# The retrained regressor moves the whole MLPhoton_lead_mass scale (M0p1 median
# 0.334 -> 0.201), so a window from one model applied to parquet from the other
# selects the wrong slice of the spectrum entirely. MERGED_ML_VERSION switches
# the signal input AND the ROI windows together; DATA_ML_GLOB below is still the
# ORIGINAL EXO-22-022 model production, so keep "old" until data is redone with
# the new models (see RegressMergedPhoton/training/README.md 5d).
_ML_VER = os.environ.get("MERGED_ML_VERSION", "old")
# Only the production with the photon-lepton dR>0.3 cleaning inside the tagger is supported; the
# earlier parquet_merged_DNA_tmp / parquet_friend pair (no cleaning) is retired.
if _ML_VER not in ("old", "v8b"):
    raise SystemExit(f"MERGED_ML_VERSION={_ML_VER}: no lepton-cleaned data production with this model")
# v8b: regressor trained on the gun with continuous mass; merged photon = cluster plus the PF photons missing
# in it, matched to the leading barrel photon with the resolved photon ID, no classifier, m >= 0, and the same
# 90-200 GeV Higgs window as resolved (za_tagger_merged on the branch merged_v8b).
# old: EXO-22-022 model, cluster only, classifier > 0.5, 95-180 GeV.
_SUF = "PF" if _ML_VER == "v8b" else ""
ROI_VAR = "MLPhoton_lead_mass" + _SUF
RESOLVED_H_WINDOW = (90.0, 200.0) if _ML_VER == "v8b" else (95.0, 180.0)
_PROD = os.environ.get("MERGED_PROD", "lepclean")
if _PROD != "lepclean":
    raise SystemExit(f"MERGED_PROD={_PROD!r}: only 'lepclean' is supported (the old production is retired)")
_SIG_BASE, _DATA_BASE = "parquet_merged_DNA_lepclean_old", "parquet_friend_lepclean"
SIG_ML = f"/eos/cms/store/group/phys_susy/pelai/HZa_merged/{_SIG_BASE}/Sig_MC_MLNANO_all"
# Data ML friend parquet (per-dataset dirs from run_merged_data_ml_friend.sh).
# Covers all Run-3 years: Data_2022*, Data_2023* (produced on IHEP, synced to
# <tag>/merged/) and Data_2024_* — one glob picks up every per-dataset merged file.
DATA_ML_GLOB = (f"/eos/cms/store/group/phys_susy/pelai/HZa_merged/{_DATA_BASE}/"
                "Data_202*_*/*/merged_nominal.parquet")
if _ML_VER == "v8b":
    SIG_ML = "/eos/cms/store/group/phys_susy/pelai/HZa_merged/parquet_merged_v8b"
    DATA_ML_GLOB = f"{SIG_ML}/Data_20*_*/*/merged_nominal.parquet"

# Per-mA ROI window on MLPhoton_lead_mass = [q16, q84] of the signal reco
# distribution (contains the central 68% of signal; tracks m_a).
#
# These windows are a property of the REGRESSOR, not of the analysis, so they
# MUST be re-derived (RegressMergedPhoton/training/derive_roi_windows.py)
# whenever the .onnx changes.
#   old : model shipped with EXO-22-022, from Sig_MC_MLNANO_all (parquet_merged_DNA_tmp)
#   v4  : retrained regressor v4 + classifier v3, from parquet_merged_DNA_v4
# Width v4 vs old: M0p1 0.28x, M0p2 0.24x, M0p3 0.27x, M0p4 0.49x, M0p5 0.72x,
# M0p6 0.94x, but M0p7-M0p9 are 1.31-1.83x, i.e. WIDER. The retraining wins
# where merged is irreplaceable (sub-GeV) and loses in the range where the
# resolved analysis is stronger anyway.
# See RegressMergedPhoton/training/README.md sections 5c-5e.
_ROI_WINDOWS_BY_VER = {
    "old": {
        "M0p1": (0.154, 0.947), "M0p2": (0.176, 0.887), "M0p3": (0.226, 0.917),
        "M0p4": (0.326, 0.796), "M0p5": (0.413, 0.821), "M0p6": (0.489, 0.878),
        "M0p7": (0.583, 0.925), "M0p8": (0.666, 0.996), "M0p9": (0.747, 1.079),
        # M1p0 from the lepclean signal after the resolved veto (below): [q16, q84] of the
        # core above 0.5 GeV (median 0.999). The lepclean signal has a 0.1-0.3 GeV tail
        # (33% of the selected events at M0p9 and M1p0) that the M0p* windows above, taken
        # from the earlier production, never saw; over all events the window would be
        # [0.151, 1.138] and take in nearly the whole spectrum.
        "M1p0": (0.803, 1.288),
    },
    "v4": {
        "M0p1": (0.132, 0.352), "M0p2": (0.168, 0.342), "M0p3": (0.222, 0.409),
        "M0p4": (0.263, 0.493), "M0p5": (0.287, 0.581), "M0p6": (0.304, 0.672),
        "M0p7": (0.311, 0.761), "M0p8": (0.325, 0.852), "M0p9": (0.330, 0.938),
    },
}
# v8b: [q16, q84] of MLPhoton_lead_massPF of the selected signal; to be filled in after the v8b signal production
# (a mass without a window stops the script).
ROI_WINDOWS = _ROI_WINDOWS_BY_VER.get(_ML_VER, {})

# Chain label -> signal parquet tag (mA_MLNANO_<tag>_2024). The merged 1 GeV point is
# labelled 1p0 so that its signal models and datacards (named <label>_...) never
# overwrite the resolved m_a = 1 files in the shared flashggFinalFit directories.
PARQUET_TAG = {"M1p0": "M1"}

# Masses that the resolved analysis also covers: events with a resolved candidate are
# removed so the two categories stay disjoint and can be combined. The resolved
# preselection flag of the tagger, pass_allcuts_resolved, equals
#   ALP_mass > 0 (Z + two-photon candidate) and H_mass in RESOLVED_H_WINDOW
# event by event (0 differences in 6 signal samples), and only these columns are in the
# data friend parquet, so signal and data are vetoed on them.
RESOLVED_VETO_TAGS = {"M1p0"}
_VETO_COLS = ["ALP_mass", "H_mass"]

# Offline photon-lepton overlap removal, same radius as the tagger's
# MLPHOTON_LEPTON_MIN_DR. Parquet produced before that tagger fix let a Z
# electron be picked as the merged photon; m(Z + e) = m_Z*sqrt(1+f) with f the
# electron's energy fraction carried by the "photon", so these fakes pile up at
# ~129 GeV, on top of the signal. Only the LEAD candidate can be vetoed here
# (the tagger instead drops it and picks the next one), so this keeps slightly
# fewer events than a re-production would. On re-produced parquet it removes
# nothing. Set MERGED_LEPCLEAN_DR=0 to disable.
LEPCLEAN_DR = float(os.environ.get("MERGED_LEPCLEAN_DR", "0.3"))
_LEP_ANG = ["Z_lead_lepton_eta", "Z_lead_lepton_phi",
            "Z_sublead_lepton_eta", "Z_sublead_lepton_phi"]
_lepclean_stats = {"before": 0, "removed": 0}
_veto_stats = {"before": 0, "removed": 0}

# Optional offline cuts on the lead MLPhoton, applied to signal (all syst trees)
# and data alike, for the photon-selection scan (MergedAna/photon_sel_scan/).
# pfIsolation = MLPhoton energy / PF energy in a 0.3 cone, so larger = more
# isolated. A pT cut also moves the m_llG turn-on up towards the signal region.
# MERGED_PHO_ABSISO_MAX cuts instead on the PF energy in the cone other than the
# photon, E * (1/pfIsolation - 1) in GeV, which does not prefer hard photons and
# moves the turn-on down instead.
# 0 = no cut (default, the selection is unchanged).
PHO_ISO_MIN = float(os.environ.get("MERGED_PHO_ISO_MIN", "0"))
PHO_PT_MIN = float(os.environ.get("MERGED_PHO_PT_MIN", "0"))
PHO_ABSISO_MAX = float(os.environ.get("MERGED_PHO_ABSISO_MAX", "0"))

# merged_<key>.parquet  ->  flashgg tree-name suffix
SYST_MAP = {
    "FNUF_up": "FNUFUp01sigma", "FNUF_down": "FNUFDown01sigma",
    "Material_up": "MaterialUp01sigma", "Material_down": "MaterialDown01sigma",
    "Electron_scale_up": "ElectronScaleUp01sigma", "Electron_scale_down": "ElectronScaleDown01sigma",
    "Electron_smear_up": "ElectronSmearUp01sigma", "Electron_smear_down": "ElectronSmearDown01sigma",
    "Muon_scale_up": "MuonScaleUp01sigma", "Muon_scale_down": "MuonScaleDown01sigma",
    "Muon_smear_up": "MuonSmearUp01sigma", "Muon_smear_down": "MuonSmearDown01sigma",
    "Photon_scale_up": "PhotonScaleUp01sigma", "Photon_scale_down": "PhotonScaleDown01sigma",
    "Photon_smear_up": "PhotonSmearUp01sigma", "Photon_smear_down": "PhotonSmearDown01sigma",
}

_Z = ["Z_pt", "Z_eta", "Z_phi", "Z_mass"]
_ML = [f"MLPhoton_lead_{x}{_SUF}" for x in ("pt", "eta", "phi", "mass")]
_COLS = _Z + _ML + ["MLPhoton_lead_eta", "MLPhoton_lead_phi"] + _LEP_ANG + _VETO_COLS + [SEL, "n_MLPhoton_diphoton", "weight_central", "Z_lead_lepton_id",
                    "MLPhoton_lead_pfIsolation",
                    "run", "luminosityBlock", "event"]  # run/lumi/event for data event-dedup


# MERGED_Z_REFIT=1 adds the branch CMS_hza_mass_refit = (refit Z + MLPhoton_lead).mass with the
# HZgamma Z line-shape refit (Parquet2Rootfile/z_refit.py). The fit observable stays CMS_hza_mass.
# Needs parquet with the refit inputs (HiggsDNA after 2026-12-26).
Z_REFIT = os.environ.get("MERGED_Z_REFIT", "0") == "1"
if Z_REFIT:
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Parquet2Rootfile"))
    import z_refit
    _COLS = list(dict.fromkeys(_COLS + z_refit.COLUMNS))
_OUT = ["CMS_hza_mass", "weight", "dZ"] + (["CMS_hza_mass_refit"] if Z_REFIT else [])


def _p4(pt, eta, phi, m):
    px = pt * np.cos(phi); py = pt * np.sin(phi); pz = pt * np.sinh(eta)
    E = np.sqrt(px * px + py * py + pz * pz + m * m)
    return E, px, py, pz


def _h_merged_ml_mass(d):
    """CMS_hza_mass = (Z + MLPhoton_lead).mass, recomputed per event."""
    Ez, zx, zy, zz = _p4(d["Z_pt"].to_numpy(), d["Z_eta"].to_numpy(),
                         d["Z_phi"].to_numpy(), d["Z_mass"].to_numpy())
    Eg, gx, gy, gz = _p4(*(d[c].to_numpy() for c in _ML))
    E = Ez + Eg; px = zx + gx; py = zy + gy; pz = zz + gz
    return np.sqrt(np.clip(E * E - px * px - py * py - pz * pz, 0.0, None))


def _min_dr_to_z_leptons(d):
    eta = d["MLPhoton_lead_eta"].to_numpy(); phi = d["MLPhoton_lead_phi"].to_numpy()
    out = np.full(len(d), np.inf)
    for lep in ("Z_lead_lepton", "Z_sublead_lepton"):
        dphi = np.abs(phi - d[f"{lep}_phi"].to_numpy())
        dphi = np.where(dphi > np.pi, 2 * np.pi - dphi, dphi)
        out = np.minimum(out, np.hypot(eta - d[f"{lep}_eta"].to_numpy(), dphi))
    return out


def load(path, tag, mlo, mhi, use_weight=True):
    """Read one parquet -> pass_ML + per-mA ROI + recomputed observable."""
    fs = glob.glob(path)
    if not fs:
        return None
    have = pq.ParquetFile(fs[0]).schema.names
    want = [c for c in dict.fromkeys(_COLS) if c in have]
    d = pq.read_table(fs[0], columns=want).to_pandas()
    if SEL_GE1 and "n_MLPhoton_diphoton" in d.columns:
        d = d[d["n_MLPhoton_diphoton"] >= 1]
    else:
        if SEL not in d.columns:
            return None
        d = d[d[SEL] == 1]
    if tag in RESOLVED_VETO_TAGS:
        missing = [c for c in _VETO_COLS if c not in d.columns]
        if missing:
            raise RuntimeError(f"{fs[0]}: resolved veto for {tag} needs {missing}")
        resolved = (d["ALP_mass"].fillna(-999).to_numpy() > 0) & \
                   (d["H_mass"].to_numpy() > RESOLVED_H_WINDOW[0]) & (d["H_mass"].to_numpy() < RESOLVED_H_WINDOW[1])
        _veto_stats["before"] += len(d)
        _veto_stats["removed"] += int(resolved.sum())
        d = d[~resolved]
    if LEPCLEAN_DR > 0:
        missing = [c for c in _LEP_ANG if c not in d.columns]
        if missing:
            raise RuntimeError(f"{fs[0]}: lepton cleaning needs {missing}; "
                               "set MERGED_LEPCLEAN_DR=0 to run without it")
        keep = _min_dr_to_z_leptons(d) > LEPCLEAN_DR
        _lepclean_stats["before"] += len(d)
        _lepclean_stats["removed"] += int((~keep).sum())
        d = d[keep]
    if PHO_ISO_MIN > 0 or PHO_PT_MIN > 0 or PHO_ABSISO_MAX > 0:
        if "MLPhoton_lead_pfIsolation" not in d.columns:
            raise RuntimeError(f"{fs[0]}: MERGED_PHO_* cuts need MLPhoton_lead_pfIsolation")
        r = d["MLPhoton_lead_pfIsolation"].to_numpy()
        keep = (r > PHO_ISO_MIN) & (d["MLPhoton_lead_pt"].to_numpy() > PHO_PT_MIN)
        if PHO_ABSISO_MAX > 0:
            e = d["MLPhoton_lead_pt"].to_numpy() * np.cosh(d["MLPhoton_lead_eta"].to_numpy())
            keep &= e * (1.0 / np.clip(r, 1e-6, None) - 1.0) < PHO_ABSISO_MAX
        d = d[keep]
    if ROI_VAR not in d.columns:
        return None
    lo, hi = ROI_WINDOWS[tag]
    roi = d[ROI_VAR].to_numpy()
    d = d[(roi > lo) & (roi < hi)]
    if len(d) == 0:
        return {"CMS_hza_mass": np.array([], "float64"), "weight": np.array([], "float64"),
                "dZ": np.array([], "float64"), "_lepid": np.array([], "float64"),
                "_run": np.array([], "int64"), "_lumi": np.array([], "int64"),
                "_event": np.array([], "int64"),
                **({"CMS_hza_mass_refit": np.array([], "float64")} if Z_REFIT else {})}
    h = _h_merged_ml_mass(d)
    m = np.isfinite(h) & (h > mlo) & (h < mhi)
    out = {"CMS_hza_mass": h[m].astype("float64")}
    if Z_REFIT:
        dm = d[m].copy()
        for x, c in zip(("pt", "eta", "phi", "mass"), _ML):
            dm[f"MLPhoton_lead_{x}"] = dm[c]
        r = z_refit.add_refit_branches(dm, z_refit.era_from_path(fs[0]), (("H", "MLPhoton_lead"),))
        out["CMS_hza_mass_refit"] = r["H_mass_refit"].to_numpy()
    if use_weight and "weight_central" in d.columns:
        out["weight"] = d["weight_central"].to_numpy()[m].astype("float64")
    else:
        out["weight"] = np.ones(int(m.sum()), dtype="float64")
    out["dZ"] = np.zeros(int(m.sum()), dtype="float64")
    out["_lepid"] = (d["Z_lead_lepton_id"].to_numpy()[m] if "Z_lead_lepton_id" in d.columns
                     else np.full(int(m.sum()), 11))
    # run/lumi/event carried for data event-dedup (0 if absent, e.g. MC)
    for idc, col in (("_run", "run"), ("_lumi", "luminosityBlock"), ("_event", "event")):
        out[idc] = (d[col].to_numpy()[m].astype("int64") if col in d.columns
                    else np.zeros(int(m.sum()), dtype="int64"))
    return out


def split_lep(arrs, lep):
    aid = np.abs(arrs["_lepid"])
    m = (aid == 11) if lep == "ele" else (aid == 13)
    return {k: v[m] for k, v in arrs.items() if k != "_lepid"}


def _report_lepclean(label):
    b, r = _lepclean_stats["before"], _lepclean_stats["removed"]
    if LEPCLEAN_DR > 0 and b:
        print(f"{label} lepton cleaning dR>{LEPCLEAN_DR}: removed {r}/{b} ({r / b:.1%})")
    _lepclean_stats["before"] = _lepclean_stats["removed"] = 0
    b, r = _veto_stats["before"], _veto_stats["removed"]
    if b:
        print(f"{label} resolved veto: removed {r}/{b} ({r / b:.1%})")
    _veto_stats["before"] = _veto_stats["removed"] = 0


def build_signal(tag, indir, mlo, mhi):
    _report_lepclean("")
    base = f"{indir}/mA_MLNANO_{PARQUET_TAG.get(tag, tag)}_2024" if _ML_VER == "old" else f"{indir}/mA_{PARQUET_TAG.get(tag, tag)}/mA_{PARQUET_TAG.get(tag, tag)}_2024"
    if not os.path.isdir(base):
        print(f"[{tag}] no signal ML dir {base}")
        return None
    trees = {}
    nom = load(f"{base}/merged_nominal.parquet", tag, mlo, mhi)
    if nom is None:
        print(f"[{tag}] missing/invalid merged_nominal.parquet")
        return None
    for lep in ("ele", "mu"):
        trees[f"DiphotonTree/ggh_125_Za_{lep}_{SQRTS}_cat0"] = split_lep(nom, lep)
    for key, suf in SYST_MAP.items():
        s = load(f"{base}/merged_{key}.parquet", tag, mlo, mhi)
        if s is None:
            print(f"[{tag}]   [warn] missing merged_{key}.parquet -> tree skipped")
            continue
        for lep in ("ele", "mu"):
            trees[f"DiphotonTree/ggh_125_Za_{lep}_{SQRTS}_cat0_{suf}"] = split_lep(s, lep)
    n_e = len(trees[f"DiphotonTree/ggh_125_Za_ele_{SQRTS}_cat0"]["CMS_hza_mass"])
    n_m = len(trees[f"DiphotonTree/ggh_125_Za_mu_{SQRTS}_cat0"]["CMS_hza_mass"])
    print(f"[{tag}] ROI={ROI_WINDOWS[tag]} nominal ele={n_e} mu={n_m}; "
          f"{len([k for k in trees if 'sigma' in k])} syst trees")
    _report_lepclean(f"[{tag}]")
    return trees


def build_data(tag, data_glob, mlo, mhi):
    """Single combined Data_13p6TeV tree for this m_a (ele+mu, weight=1)."""
    _report_lepclean("")
    fs = sorted(set(glob.glob(data_glob)))
    if not fs:
        print(f"[data {tag}] no DATA ML parquet found ({data_glob})")
        return None
    # A short glob silently drops whole datasets (the 2024 partial-merge episode
    # looked exactly like a normal run). For the lepclean production the full set
    # is known: 32 x 2024 + 36 x 2022/23.
    if _ML_VER != "old" and "MERGED_EXPECT_DATA_FILES" not in os.environ:
        raise SystemExit(f"[data {tag}] set MERGED_EXPECT_DATA_FILES to the number of data files of this production")
    want = int(os.environ.get("MERGED_EXPECT_DATA_FILES", "68" if _ML_VER == "old" else "0"))
    if want and len(fs) != want:
        raise SystemExit(f"[data {tag}] {len(fs)} data parquet files, expected {want} ({data_glob})")
    parts = []
    for f in fs:
        a = load(f, tag, mlo, mhi, use_weight=False)
        if a and len(a["CMS_hza_mass"]):
            parts.append(a)
    if not parts:
        print(f"[data {tag}] 0 events in ROI")
        cat = {k: np.array([], "float64") for k in _OUT}
        return {f"DiphotonTree/Data_{SQRTS}": cat}
    full = {k: np.concatenate([p[k] for p in parts])
            for k in _OUT + ["_run", "_lumi", "_event"]}
    # Event-level dedup by (run, lumi, event): 2022 has overlapping muon PDs
    # (DoubleMuon + SingleMuon + Muon), so the same event can appear in several
    # streams; concatenating without dedup would double-count real data.
    n_raw = len(full["CMS_hza_mass"])
    rle = np.stack([full["_run"], full["_lumi"], full["_event"]], axis=1)
    _, keep = np.unique(rle, axis=0, return_index=True)
    keep = np.sort(keep)
    cat = {k: full[k][keep] for k in _OUT}
    n_dup = n_raw - len(keep)
    print(f"[data {tag}] ROI={ROI_WINDOWS[tag]} Data_{SQRTS} events in [{mlo},{mhi}] = "
          f"{len(cat['CMS_hza_mass'])} (raw {n_raw}, deduped {n_dup} overlapping)")
    _report_lepclean(f"[data {tag}]")
    return {f"DiphotonTree/Data_{SQRTS}": cat}


def write_root(trees, out):
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with uproot.recreate(out) as f:
        for name, arr in trees.items():
            f[name] = {k: v for k, v in arr.items()}
    print(f"  wrote {out}  ({len(trees)} trees)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=SIG_ML, help="signal ML parquet base (Sig_MC_MLNANO_all)")
    ap.add_argument("--outdir", default="/eos/cms/store/group/phys_susy/pelai/HZa_merged/root_MVAcut")
    ap.add_argument("--mass-lo", type=float, default=100.0)
    ap.add_argument("--mass-hi", type=float, default=180.0)
    ap.add_argument("--signals", default="M0p1,M0p2,M0p3,M0p4,M0p5,M0p6,M0p7,M0p8,M0p9")
    ap.add_argument("--data-glob", default=DATA_ML_GLOB)
    ap.add_argument("--year", default="2024")
    ap.add_argument("--do-signal", action="store_true")
    ap.add_argument("--do-data", action="store_true")
    args = ap.parse_args()
    if not (args.do_signal or args.do_data):
        args.do_signal = args.do_data = True
    # Signal and data must come from the same production. An explicit --indir
    # silently overrode MERGED_PROD once (lepclean data + pre-cleaning signal).
    if args.do_signal and os.path.normpath(args.indir) != os.path.normpath(SIG_ML) \
            and os.environ.get("MERGED_ALLOW_SIG_OVERRIDE", "0") != "1":
        raise SystemExit(f"--indir {args.indir} differs from the signal of this production "
                         f"({SIG_ML}, MERGED_PROD={_PROD!r}); set MERGED_ALLOW_SIG_OVERRIDE=1 if intended")

    print(f"photon cuts: pfIsolation > {PHO_ISO_MIN}, pT > {PHO_PT_MIN}, "
          f"abs iso < {PHO_ABSISO_MAX or 'none'} GeV")
    tags = [t for t in args.signals.split(",") if t]
    for tag in tags:
        if tag not in ROI_WINDOWS:
            # a skipped mass left the previous run's ROOT files in place downstream
            raise SystemExit(f"[{tag}] no ROI window for MERGED_ML_VERSION={_ML_VER}")
        if args.do_signal:
            trees = build_signal(tag, args.indir, args.mass_lo, args.mass_hi)
            if trees:
                write_root(trees, f"{args.outdir}/sig/mA_{tag}/output_{args.year}.root")
        if args.do_data:
            trees = build_data(tag, args.data_glob, args.mass_lo, args.mass_hi)
            if trees:
                # PER-mA data file (ROI selects a different sub-sample per m_a).
                # Path mirrors signal (sig/mA_<tag>) so makeYields' _inputWSFile
                # (data/mA_M<mass>/ws/run3.root) resolves to a real file.
                write_root(trees, f"{args.outdir}/data/mA_{tag}/run3.root")


if __name__ == "__main__":
    main()
