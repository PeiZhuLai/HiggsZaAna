#!/usr/bin/env python3
"""Regenerate ONLY the high-mass overtraining plot (train/test BDT score + capped-KS) from the
DEPLOYED model pkl -- NO retraining, so it matches bit-exact the model that produced the limits.
Mirrors the build()/ks/plot logic of train_highmass_final.py, with the CMS-Preliminary + lumi
label of plot_overtrain_lowmass.py so the two overtraining plots share the same format.
CPU (higgs-alp-ana).
"""
import json, pickle
import numpy as np
from hza_features import _load, feature_matrix, relerr_extra, _sideband_reweight, signal_weight, ROOT_DIR

_HZAMVA = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/HZaMVA"
MODEL = f"{_HZAMVA}/using/model_Za_BDT_highmass_run3.pkl"
META  = f"{_HZAMVA}/using/model_Za_BDT_highmass_run3.meta.json"
PLOT  = "/eos/home-p/pelai/HZa/output_plots/plots_MVA/run3_highmass/overtrain_highmass_run3.pdf"
HIGHM = [4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30]

meta = json.load(open(META)); FEATS = meta["features"]
EXTRA = ["Z_m", "event"] + relerr_extra(FEATS)
clf = pickle.load(open(MODEL, "rb"))
print(f"[cfg] features={FEATS}")

def wq(v, wt, q): o = np.argsort(v); c = np.cumsum(wt[o]) / wt.sum(); return np.interp(q, c, v[o])

def weighted_ks(x1, w1, x2, w2):
    x1=np.asarray(x1,float); x2=np.asarray(x2,float); w1=np.abs(w1); w2=np.abs(w2)
    o1=np.argsort(x1); o2=np.argsort(x2); x1,w1=x1[o1],w1[o1]; x2,w2=x2[o2],w2[o2]
    c1=np.cumsum(w1)/w1.sum(); c2=np.cumsum(w2)/w2.sum(); xa=np.sort(np.concatenate([x1,x2]))
    i1=np.searchsorted(x1,xa,side="right")-1; i2=np.searchsorted(x2,xa,side="right")-1
    s=np.max(np.abs(np.where(i1>=0,c1[np.maximum(i1,0)],0)-np.where(i2>=0,c2[np.maximum(i2,0)],0)))
    n1=w1.sum()**2/(w1**2).sum(); n2=w2.sum()**2/(w2**2).sum(); en=np.sqrt(n1*n2/(n1+n2))
    from math import exp
    return s, 2*sum((-1)**(k-1)*exp(-2*k*k*(en*s)**2) for k in range(1,101))

def ks_capped(x1,w1,x2,w2,cap=4000,reps=25,seed=0):
    rng=np.random.default_rng(seed); ps=[]
    for _ in range(reps):
        i1=rng.choice(len(x1),min(cap,len(x1)),replace=False); i2=rng.choice(len(x2),min(cap,len(x2)),replace=False)
        ps.append(weighted_ks(x1[i1],w1[i1],x2[i2],w2[i2])[1])
    return float(np.median(ps))

def build(tree, n_sig=None, n_bkg=600000):
    sig = {m: _load(f"{ROOT_DIR}/mA_M{m}/run3.root", tree, n_sig, extra=EXTRA) for m in HIGHM}
    bk  = _load(f"{ROOT_DIR}/All_Bkg/run3.root", tree, n_bkg, extra=EXTRA)
    Xs = np.vstack([feature_matrix(sig[m], m, FEATS) for m in HIGHM])
    ws = np.concatenate([np.clip(signal_weight(sig[m], m), 0, None) for m in HIGHM])  # signal: factor x sideband reweight
    bhyp = np.random.default_rng(1).choice(HIGHM, size=len(bk["H_m"]))
    Xb = feature_matrix(bk, bhyp, FEATS)
    wb = np.clip(bk["factor"] * _sideband_reweight(bk), 0, None)
    X = np.vstack([Xs, Xb]); y = np.concatenate([np.ones(len(Xs)), np.zeros(len(Xb))])
    w = np.concatenate([ws * (wb.sum()/ws.sum()), wb])
    return X, y, w

print("[build] train / test ...")
Xtr, ytr, wtr = build("train"); Xte, yte, wte = build("test")
str_ = clf.predict_proba(Xtr)[:, 1]; ste = clf.predict_proba(Xte)[:, 1]
sig_tr, bk_tr = str_[ytr>0.5], str_[ytr<0.5]; sig_te, bk_te = ste[yte>0.5], ste[yte<0.5]
wst, wbt = wtr[ytr>0.5], wtr[ytr<0.5]; wse, wbe = wte[yte>0.5], wte[yte<0.5]
p_sig = ks_capped(sig_tr, wst, sig_te, wse, seed=1); p_bk = ks_capped(bk_tr, wbt, bk_te, wbe, seed=2)
print(f"[result] capped-KS p: sig={p_sig:.3g}  bkg={p_bk:.3g}")

import os; os.makedirs(os.path.dirname(PLOT), exist_ok=True)
# Scores, weights and K-S p-values are cached next to the plot; plot_overtrain_draw.py draws from the cache,
# so the style can be changed later without recomputing the BDT scores.
CACHE = os.path.splitext(PLOT)[0] + "_cache.npz"
np.savez(CACHE, sig_tr=sig_tr, bk_tr=bk_tr, sig_te=sig_te, bk_te=bk_te, wst=wst, wbt=wbt, wse=wse, wbe=wbe,
         p_sig=p_sig, p_bk=p_bk)
print(f"[cache] {CACHE}")
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_overtrain_draw import draw
draw(CACHE, PLOT, r"$m_{a} \geq 4$ GeV BDT score")
