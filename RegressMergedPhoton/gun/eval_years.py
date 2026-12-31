#!/usr/bin/env python3
"""v8b mass peak in each data-taking year, relative to 2024 (output of submit_year_check.sh).

    python3 eval_years.py <dir with <year>_<mass>.npz> <regressor.pt> [out.json]
a -> gg with 15 < pT < 70 GeV, matched cluster, no classifier, clusters with m < 0 dropped.
Peak = mode of a Gaussian-smoothed density (width 0.06), error from 100 bootstraps.
"""
import glob, json, os, sys
import numpy as np, torch
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../training"))
from eval_regressor_by_mass import load, predict  # noqa: E402

torch.set_num_threads(1)
D, W = sys.argv[1:3]
_, model = load("v8b=linear:" + W)
g = np.linspace(0, 2.5, 251); rng = np.random.default_rng(1); res = {}
Y = ["2016preVFP", "2016postVFP", "2017", "2018", "2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024"]


def peak(x):
    h, e = np.histogram(x, np.arange(-.5, 3.005, .01)); c = .5 * (e[1:] + e[:-1])
    return g[(np.exp(-.5 * ((g[:, None] - c) / .06) ** 2) * h).sum(1).argmax()]


print("mass  year           n     E/Egen  found  peak          +-20%   <0.5    m<0    PF:+-20%  <0.5   PFpeak")
for m in os.environ.get("MASS", "0p2 0p5 0p9").split():
    mg = float(m.replace("p", "."))
    for y in Y:
        f = f"{D}/{y}_{m}.npz"
        if not os.path.exists(f):
            print(f"{m}   {y:13s} missing"); continue
        z = np.load(f); q = z["isa"] & (z["pt_gen"] > 15) & (z["pt_gen"] < 70); found = z["found"][q].mean(); q &= z["found"]
        im = z["image"][q].reshape(-1, 1, 30, 30).astype(np.float32); im = im / np.maximum(im.sum((1, 2, 3), keepdims=True), 1e-9)
        moe = predict(model, torch.from_numpy(im), torch.from_numpy(z["c_eta"][q].astype(np.float32)[:, None]), 512).ravel()
        E = z["energy"][q]; r = moe * E / mg; k = r > 0; x = r[k]
        b = np.std([peak(rng.choice(x, len(x))) for _ in range(100)])
        mm = np.clip(moe, 0, .9) * E; p = np.sqrt(E ** 2 - mm ** 2); pt = p / np.cosh(z["c_eta_pv"][q]); v = [pt * np.cos(z["c_phi"][q]), pt * np.sin(z["c_phi"][q]), pt * np.sinh(z["c_eta_pv"][q])]
        v = [a + z["pf2_" + c][q] for a, c in zip(v, ("px", "py", "pz"))]; M = np.sqrt(np.maximum((E + z["pf2_e"][q]) ** 2 - sum(a ** 2 for a in v), 0)) / mg
        w = M[k | (z["pf2_n"][q] > 0)]
        o = res[f"{y}|{m}"] = dict(n=int(q.sum()), eratio=float(np.median(E / z["e_gen"][q])), found=float(found), peak=float(peak(x)), err=float(b), f20=float((abs(x - 1) < .2).mean()),
                                  low=float((x < .5).mean()), pfpeak=float(peak(w)), neg=float(1 - k.mean()), pf20=float((abs(w - 1) < .2).mean()), pflow=float((w < .5).mean()))
        print(f"{m}   {y:13s} {o['n']:5d}  {o['eratio']:.3f}  {found:.3f}  {o['peak']:.2f} +- {b:.2f}  {o['f20']:.3f}  {o['low']:.3f}  {o['neg']:.3f}  {o['pf20']:.3f}  {o['pflow']:.3f}  {o['pfpeak']:.2f}", flush=True)
if len(sys.argv) > 3:
    json.dump(res, open(sys.argv[3], "w"), indent=1)
