#!/usr/bin/env python3
"""Reconstructed mass of gun objects versus generated mass, for several regressors,
without and with the PF photons whose crystals MiniAOD dropped.

    python3 eval_gun.py '<glob of make_gun_eval npz>' name=log:<pt> name=linear:<pt> name=deployed:<onnx> [--json out]
Per bin of m_gen: median and peak of m_rec/m_gen, fraction within 20%, fraction < 0.5.
Peak = mode of a Gaussian-smoothed density (width 0.06).
Linear-head models (name=linear:<pt>) can predict m/E < 0: such clusters are dropped, unless
PF photons are added back (then the cluster counts as massless). `kept` = fraction left.
`clip20` = fraction within 20% of all clusters, if negative masses were set to 0 instead.
"""
import glob
import json
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../training"))
from eval_regressor_by_mass import load, predict  # noqa: E402

a = [x for x in sys.argv[1:]]
js = a.pop(a.index("--json") + 1) if "--json" in a else None
a = [x for x in a if x != "--json"]
fs = sorted(glob.glob(a[0]))
Z = [np.load(f) for f in fs]
D = {k: np.concatenate([z[k] for z in Z]) for k in Z[0].files}
f, isa = D["found"], D["isa"]
print(f"{len(fs)} files, {isa.sum()} a, {(~isa).sum()} photons; cluster found {f[isa].mean():.3f} / {f[~isa].mean():.3f}")
s = D["image"].reshape(len(f), -1).sum(1)
img = torch.from_numpy((D["image"].reshape(len(f), -1) / np.maximum(s, 1e-9)[:, None]).reshape(-1, 1, 30, 30).astype(np.float32))
eta = torch.from_numpy(D["c_eta"].astype(np.float32)[:, None])
low = 15 < D["pt_gen"]
base = f & low & (D["pt_gen"] < 70)            # pT range of the signal
g = np.linspace(0, 2.5, 501)


def mrec(moe, pf):
    E = D["energy"]; m = np.clip(moe, 0, .9) * E
    p = np.sqrt(np.maximum(E ** 2 - m ** 2, 0)); pt = p / np.cosh(D["c_eta_pv"])
    v = [pt * np.cos(D["c_phi"]), pt * np.sin(D["c_phi"]), pt * np.sinh(D["c_eta_pv"]), E.copy()]
    if pf:
        v = [x + D[f"pf{pf}_{k}"] for x, k in zip(v, ("px", "py", "pz", "e"))]
    return np.sqrt(np.maximum(v[3] ** 2 - v[0] ** 2 - v[1] ** 2 - v[2] ** 2, 0))


def stat(x):
    k = np.exp(-.5 * ((g[:, None] - x[None]) / .06) ** 2).sum(1)
    return [float(np.median(x)), float(g[k.argmax()]), float(np.mean(abs(x - 1) < .2)), float(np.mean(x < .5))]


res = {}
for c in (1, 2, 5):
    r = D[f"rnd{c}"][D[f"rnd{c}"] >= 0]
    print(f"PF pT>{c}: added to {np.mean(D[f'pf{c}_n'][base & isa] > 0):.3f} of a, {np.mean(D[f'pf{c}_n'][base & ~isa] > 0):.3f} of single photons; random cone {np.mean(r > 0):.3f}")
for spec in a[1:]:
    name, model = load(spec)
    try:
        moe = predict(model, img, eta).ravel()
    except Exception:
        moe = predict(model, img, eta[:, 0]).ravel()
    for pf in (0, 1, 2):
        M = mrec(moe, pf)
        kept = (moe > 0) | (D[f"pf{pf}_n"] > 0 if pf else False)
        print(f"\n{name}  {'cluster only' if not pf else f'+ PF pT>{pf}'}\n  m_gen     n   median  peak  +-20%  <0.5   kept  clip20")
        for i in range(1, 15):
            q = base & isa & (abs(D["m_gen"] - i / 10) < .05)
            x = M / np.maximum(D["m_gen"], 1e-9)
            r = stat(x[q & kept]) + [float(kept[q].mean()), float(np.mean(abs(x[q] - 1) < .2))]
            res[f"{name}|{pf}|{i / 10}"] = [int(q.sum())] + r
            print(f"  {i / 10:.1f}  {q.sum():5d}   {r[0]:5.2f}  {r[1]:5.2f}  {r[2]:5.2f}  {r[3]:5.2f}  {r[4]:5.2f}  {r[5]:5.2f}")
        q = base & ~isa
        res[f"{name}|{pf}|photon"] = np.quantile(M[q & kept], [.16, .5, .84]).tolist() + [float(kept[q].mean())]
        print("  single photon m_rec 16/50/84%:", np.quantile(M[q & kept], [.16, .5, .84]).round(3), f"kept {kept[q].mean():.3f}")
if js:
    json.dump(res, open(js, "w"), indent=1)
