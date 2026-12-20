#!/usr/bin/env python3
"""Sandbox A/B of the high-mass BDT inputs (m_a 4-30): replace sigma_ietaieta and the ECAL isolation
by the three variables of the custom photon ID. The production model is only read.

  nominal  : hza_features.HIGH_FEATURES (16 inputs, production; retrained here to check reproduction)
  drop4    : nominal without pho{1,2}IetaIeta55 and pho{1,2}PIso_corr (12 inputs)
  customid : drop4 + H/E, charged-hadron isolation and HCAL isolation of both photons, the quantities the
             custom ID cuts on (customid_feats.py: built from branches Data and MC both store; 18 inputs)
  noovl    : nominal with pho{1,2}PIso_corr replaced by pho{1,2}PIso_noovl = ecalPFClusterIso - (EA1*rho + EA2*rho^2),
             i.e. the photons of the pair are NOT removed from each other's ECAL isolation cone (16 inputs)
  noovl_nosieie : noovl without pho{1,2}IetaIeta55 (14 inputs)
  relerr   : nominal + the photon energy resolution pho{1,2}_relEerr = energyErr / (pT cosh eta), the definition
             of the low-mass model (hza_features.feature_matrix); 18 inputs

Same hyperparameters, masses, 600k random background events from the train tree, and the same
training weights as HZaMVA/scripts/train_highmass_final.py. The sideband reweighting is the
production one (derived with the production inputs) for every variant, so only the inputs differ.

Figure of merit: for each m_a, the background efficiency of the production model at the
production working point (Plot/output/MVAcut_points_run3.json) on the background test tree;
each variant is cut at the same background efficiency and its signal efficiency (signal test
tree) is compared. With the background fixed, the expected limit scales roughly as 1/signal eff.

  python3 ab_train.py nominal|drop4|customid|noovl|noovl_nosieie|relerr

Record of the study, not runnable as is: "production" here is the model before customid was deployed, when
hza_features.HIGH_FEATURES was the list now called HIGH_FEATURES_ECALISO. The customid variant is the current
production model; retrain it with HZaMVA/scripts/train_highmass_final.py.
"""
import json, os, pickle, sys
import numpy as np, xgboost as xgb

sys.path.insert(0, "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/HZaMVA/scripts")
from hza_features import (_load, feature_matrix, HIGH_FEATURES, ISO_CORR_EXTRA, _sideband_reweight,
                          signal_weight, ROOT_DIR, READ, relerr_extra)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from customid_feats import CUSTOMID_FEATURES, CUSTOMID_RAW, customid_column
from photon_iso import ecal_ea_rho

VARIANT = sys.argv[1]
assert VARIANT in ("nominal", "drop4", "customid", "noovl", "noovl_nosieie", "relerr"), VARIANT
HERE = os.path.dirname(os.path.abspath(__file__))
PROD_MODEL = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/HZaMVA/scripts/model_Za_BDT_highmass_run3.pkl"
WP_JSON = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/Plot/output/MVAcut_points_run3.json"

LOWM = [4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30]
DROP = ["pho1IetaIeta55", "pho2IetaIeta55", "pho1PIso_corr", "pho2PIso_corr"]
IDV = list(CUSTOMID_FEATURES)   # computed by customid_feats.py from branches Data and MC both store
FEATS = {"nominal": list(HIGH_FEATURES),
         "drop4": [f for f in HIGH_FEATURES if f not in DROP]}
FEATS["customid"] = FEATS["drop4"][:-1] + IDV + ["param"]   # keep param last
NOOVL = ["pho1PIso_noovl", "pho2PIso_noovl"]   # ECAL iso without the pair-overlap subtraction (EA x rho only)
FEATS["noovl"] = [{"pho1PIso_corr": NOOVL[0], "pho2PIso_corr": NOOVL[1]}.get(f, f) for f in HIGH_FEATURES]
FEATS["noovl_nosieie"] = [f for f in FEATS["noovl"] if f not in ("pho1IetaIeta55", "pho2IetaIeta55")]
FEATS["relerr"] = list(HIGH_FEATURES)[:-1] + ["pho1_relEerr", "pho2_relEerr", "param"]   # keep param last
EXTRA = ["Z_m", "event"] + ISO_CORR_EXTRA + [b for b in CUSTOMID_RAW if b not in ISO_CORR_EXTRA]
EXTRA += [b for b in relerr_extra(["pho1_relEerr", "pho2_relEerr"]) if b not in EXTRA and b not in READ]
WP_BKG_EFF = 0.002


def fm(a, mhyp, feats):
    """feature_matrix plus the raw custom-ID branches (read straight from the array)."""
    base = [f for f in feats if f not in IDV and f not in NOOVL]
    Xb = feature_matrix(a, mhyp, base)
    cols, j = [], 0
    for f in feats:
        if f in IDV:
            cols.append(customid_column(a, f))
        elif f in NOOVL:
            w = "lead" if f.startswith("pho1") else "sublead"
            cols.append(np.asarray(a[f"ALP_{w}_photon_ecalPFClusterIso"], dtype=np.float64)
                        - ecal_ea_rho(a[f"ALP_{w}_photon_eta"], a["fixedGridRhoAll"]))
        else:
            cols.append(Xb[:, j]); j += 1
    return np.column_stack(cols)


def weighted_auc(vals, y, w):
    o = np.argsort(vals, kind="mergesort"); y = y[o]; w = w[o]; is_b = y < 0.5
    below_b = np.cumsum(w * is_b) - w * is_b
    return (w[~is_b] * below_b[~is_b]).sum() / (w[~is_b].sum() * w[is_b].sum() + 1e-12)


def wq(v, wt, q):
    o = np.argsort(v); c = np.cumsum(wt[o]) / wt.sum(); return np.interp(q, c, v[o])


def load_sets(tree, n_bkg=600000):
    sig = {m: _load(f"{ROOT_DIR}/mA_M{m}/run3.root", tree, None, extra=EXTRA) for m in LOWM}
    bk = _load(f"{ROOT_DIR}/All_Bkg/run3.root", tree, n_bkg, extra=EXTRA)
    return sig, bk


def build(sig, bk, feats):
    Xs = np.vstack([fm(sig[m], m, feats) for m in LOWM])
    ws = np.concatenate([np.clip(signal_weight(sig[m], m), 0, None) for m in LOWM])
    bhyp = np.random.default_rng(1).choice(LOWM, size=len(bk["H_m"]))
    Xb = fm(bk, bhyp, feats)
    wb = np.clip(bk["factor"] * _sideband_reweight(bk), 0, None)
    X = np.vstack([Xs, Xb]); y = np.concatenate([np.ones(len(Xs)), np.zeros(len(Xb))])
    w = np.concatenate([ws * (wb.sum() / ws.sum()), wb])
    return X, y, w


feats = FEATS[VARIANT]
print(f"[cfg] variant={VARIANT}  n={len(feats)}  inputs={ROOT_DIR}")
print(f"[cfg] features={feats}")

print("[build] train ...")
sig_tr, bk_tr = load_sets("train")
Xtr, ytr, wtr = build(sig_tr, bk_tr, feats)
clf = xgb.XGBClassifier(max_depth=4, n_estimators=300, learning_rate=0.1, subsample=0.8,
                        min_child_weight=5, eval_metric="logloss", n_jobs=4, verbosity=0)
clf.fit(Xtr, ytr, sample_weight=wtr)
pickle.dump(clf, open(os.path.join(HERE, f"model_{VARIANT}.pkl"), "wb"))
del Xtr, ytr, wtr, sig_tr, bk_tr

print("[build] test ...")
sig_te, bk_te = load_sets("test", n_bkg=None)
Xte, yte, wte = build(sig_te, bk_te, feats)
auc_pooled = float(weighted_auc(clf.predict_proba(Xte)[:, 1], yte, wte))
prod = pickle.load(open(PROD_MODEL, "rb"))
if VARIANT == "nominal":   # reproduction check against the production model
    d = np.abs(clf.predict_proba(Xte[:20000])[:, 1] - prod.predict_proba(Xte[:20000])[:, 1]).max()
    print(f"[check] max |score(retrained) - score(production)| on 20000 test rows = {d:.2e}")

wp = {int(r["mA"]): float(r["MVAcut"]) for r in json.load(open(WP_JSON))["results"]}
wb_te = np.clip(bk_te["factor"] * _sideband_reweight(bk_te), 0, None)
bk_in = _load(f"{ROOT_DIR}/All_Bkg/run3.root", "inclusive", extra=EXTRA)
wBe = np.clip(bk_in["factor"], 0, None); Hmb = bk_in["H_m"]
peak = (Hmb > 120) & (Hmb < 130); frac = wBe[peak].sum() / wBe.sum()

per_mass = {}
for m in LOWM:
    ssig = clf.predict_proba(fm(sig_te[m], m, feats))[:, 1]
    wsig = np.clip(signal_weight(sig_te[m], m), 0, None)
    sbk = clf.predict_proba(fm(bk_te, m, feats))[:, 1]
    # production background efficiency at the production working point
    pbk = prod.predict_proba(fm(bk_te, m, list(HIGH_FEATURES)))[:, 1]
    beff_wp = float(wb_te[pbk >= wp[m]].sum() / wb_te.sum())
    thr_wp = wq(sbk, wb_te, 1 - beff_wp)
    eff_wp = float(wsig[ssig >= thr_wp].sum() / wsig.sum())
    thr2 = wq(sbk, wb_te, 1 - WP_BKG_EFF)
    eff2 = float(wsig[ssig > thr2].sum() / wsig.sum())
    yy = np.concatenate([np.ones(len(ssig)), np.zeros(len(sbk))])
    auc_m = float(weighted_auc(np.concatenate([ssig, sbk]), yy,
                               np.concatenate([wsig / wsig.sum(), wb_te / wb_te.sum()])))
    sin = clf.predict_proba(fm(bk_in, m, feats))[:, 1]
    tin = wq(sin, wBe, 1 - WP_BKG_EFF); p = sin > tin
    R = float((wBe[p & peak].sum() / wBe[p].sum()) / frac) if wBe[p].sum() > 0 else float("nan")
    dr = np.asarray(sig_te[m]["var_dR_g1g2"], dtype=np.float64)
    f_ovl = float(wsig[dr < 0.3].sum() / wsig.sum())
    print(f"[mA{m:>2}] signal fraction with dR(g1,g2) < 0.3 = {f_ovl:.3f}")
    per_mass[m] = {"sig_frac_dR_lt_0p3": f_ovl, "auc_test": auc_m, "prod_wp": wp[m], "bkg_eff_at_prod_wp": beff_wp,
                   "sig_eff_at_prod_bkg_eff": eff_wp, "sig_eff_at_bkg_eff_0p002": eff2, "R": R}
    print(f"[mA{m:>2}] AUC={auc_m:.4f}  bkg eff(prod WP)={beff_wp:.5f}  sig eff there={eff_wp:.4f}  "
          f"sig eff@0.2%={eff2:.4f}  R={R:.2f}")

imp = clf.get_booster().get_score(importance_type="gain")
imp = {feats[int(k[1:])]: float(v) for k, v in imp.items()}
tot = sum(imp.values())
imp = dict(sorted(((k, v / tot) for k, v in imp.items()), key=lambda kv: -kv[1]))
print(f"[result] pooled AUC(test)={auc_pooled:.4f}")
print("[result] gain importance: " + "  ".join(f"{k}={v:.3f}" for k, v in list(imp.items())[:8]))
json.dump({"variant": VARIANT, "features": feats, "pooled_auc_test": auc_pooled, "per_mass": per_mass,
           "gain_importance": imp}, open(os.path.join(HERE, f"result_{VARIANT}.json"), "w"), indent=2)
open(os.path.join(HERE, f"{VARIANT}.DONE"), "w").close()
print(f"[save] result_{VARIANT}.json")
