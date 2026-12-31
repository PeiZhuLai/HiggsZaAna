#!/usr/bin/env python3
"""Effect of the PF add-back on the DY background, per event, for several regressors.

    python3 eval_bkg.py '<glob of make_bkg_eval npz>' '<glob of make_gun_eval npz>' <lists dir> name=log:<pt> name=deployed:<onnx> [--json out]
Selection: merged preselection, 100 < m_llgamma < 180 GeV recomputed with the new photon.
Per sample: how often a photon is added, m_llgamma, and the yield in mass windows after/before.
Combined (weights x sampled fraction x coverage; DY events with a prompt photon dropped because
DYG covers them): background B and gun signal S in a window 68% wide around the peak of each
mass point, and S/sqrt(B) relative to the first model without PF. S has no m_llgamma cut.
Linear-head models can predict m/E < 0: such clusters are dropped, in S and in B, unless PF
photons are added back. The window still holds 50% of all signal clusters, dropped ones included.
CLASSIFIER=<classifier.onnx> in the environment: require diphotonScore > 0.5 in S and in B.
"""
import glob
import json
import os
import sys

import numpy as np
import torch

H = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(H, "../training")]
from eval_regressor_by_mass import load, predict  # noqa: E402
from models import build_from_onnx  # noqa: E402

a = sys.argv[1:]
js = a.pop(a.index("--json") + 1) if "--json" in a else None
a = [x for x in a if x != "--json"]
COV = json.loads(os.environ.get("COVERAGE", "{}"))
rd = lambda fs: {k: np.concatenate([np.load(f)[k] for f in fs]) for k in np.load(fs[0]).files}


def prep(D):
    n = len(D["energy"]); x = D["image"].reshape(n, -1)
    D["img"] = torch.from_numpy((x / np.maximum(x.sum(1), 1e-9)[:, None]).reshape(-1, 1, 30, 30).astype(np.float32))
    D["teta"] = torch.from_numpy(D["c_eta"].astype(np.float32)[:, None])


def p4(D, moe, pf):
    E = D["energy"]; m = np.clip(moe, 0, .9) * E
    pt = np.sqrt(np.maximum(E ** 2 - m ** 2, 0)) / np.cosh(D["c_eta_pv"])
    v = np.array([pt * np.cos(D["c_phi"]), pt * np.sin(D["c_phi"]), pt * np.sinh(D["c_eta_pv"]), E])
    return v + np.array([D[f"pf{pf}_{k}"] for k in ("px", "py", "pz", "e")]) if pf else v


mass = lambda v: np.sqrt(np.maximum(v[3] ** 2 - v[0] ** 2 - v[1] ** 2 - v[2] ** 2, 0))


def moe_of(model, D):
    try:
        return predict(model, D["img"], D["teta"]).ravel()
    except Exception:
        return predict(model, D["img"], D["teta"][:, 0]).ravel()


bk = {}
for f in sorted(glob.glob(a[0])):
    bk.setdefault("_".join(os.path.basename(f).split("_")[1:-1]), []).append(f)
bk = {s: rd(f) for s, f in bk.items()}
SG = rd(sorted(glob.glob(a[1])))
prep(SG)
sb = SG["found"] & SG["isa"] & (SG["pt_gen"] > 15) & (SG["pt_gen"] < 70)
CLF = os.environ.get("CLASSIFIER")
if CLF:
    net = build_from_onnx("classifier", CLF).eval()
    raw = torch.from_numpy(SG["image"].astype(np.float32).reshape(-1, 1, 30, 30))
    with torch.no_grad():
        sb &= torch.cat([net(raw[i:i + 4096]).exp()[:, 1] for i in range(0, len(raw), 4096)]).numpy() > .5
for s, D in bk.items():
    prep(D)
    p = np.array([D["Z_pt"] * np.cos(D["Z_phi"]), D["Z_pt"] * np.sin(D["Z_phi"]), D["Z_pt"] * np.sinh(D["Z_eta"])], float)
    D["Z"] = np.vstack([p, np.sqrt((p ** 2).sum(0) + D["Z_mass"].astype(float) ** 2)])
    # sampled events of the jobs that finished; a missing job must not count as sampled
    done = {os.path.basename(f)[4:] for f in glob.glob(a[0])}
    ns = sum(len(np.load(f)["event"]) for f in glob.glob(f"{a[2]}/{s}_*.npz") if os.path.basename(f) in done)
    D["w"] = D["weight_central"].astype(float) * COV.get(s, [1, 1])[0] * COV.get(s, [1, ns])[1] / ns
    print(f"\n{s}: {len(D['event'])}/{ns} events; near the cluster at gen level: prompt photon {np.mean(D['gen'] == 1):.3f}, e/mu {np.mean(D['gen'] == 2):.3f}, neither {np.mean(D['gen'] == 0):.3f}")
    for c in (1, 2, 5):
        n = D[f"pf{c}_n"] > 0
        print(f"  PF pT>{c}: added to {n.mean():.3f} (prompt {n[D['gen'] == 1].mean():.3f}, neither {n[D['gen'] == 0].mean():.3f}); of these, within 0.4 of a lepton {np.mean(D[f'drl{c}'][n] < .4):.3f}")
g = np.linspace(0, 2.5, 251)
models = [load(x) for x in a[3:]]
ref, res = {}, {}
for name, model in models:
    mb = {s: moe_of(model, D) for s, D in bk.items()}
    ms = moe_of(model, SG)
    for s, D in bk.items():
        d = mass(p4(D, mb[s], 0)) - D["MLPhoton_lead_mass"]
        print(f"\n{name} {s}: |m - m(MLNanoAOD)| < 0.01 GeV in {np.mean(abs(d) < .01):.3f}")
    for pf in (0, 1, 2):
        S = mass(p4(SG, ms, pf)); V = {s: p4(D, mb[s], pf) for s, D in bk.items()}
        print(f"\n== {name} {'cluster only' if not pf else f'+ PF pT>{pf}'}")
        M, MH = {s: mass(v) for s, v in V.items()}, {s: mass(V[s] + bk[s]["Z"]) for s in V}
        keep = lambda D, moe: (moe > 0) | (D[f"pf{pf}_n"] > 0 if pf else False)
        ks = keep(SG, ms)
        pool = []
        for s, D in bk.items():
            k = (MH[s] > 100) & (MH[s] < 180)
            kb = keep(D, mb[s]); fk = np.sum(D["w"][k & kb]) / np.sum(D["w"][k]); k &= kb
            q = np.quantile(M[s][k], [.16, .5, .84, .95])
            print(f"  {s:18s} n(100-180) {k.sum():6d} kept {fk:.3f}  m 16/50/84/95% {q.round(3)}  m_llg sideband 105-115/135-145: {np.sum(k & (MH[s] > 105) & (MH[s] < 115)) / max(1, np.sum(k & (MH[s] > 135) & (MH[s] < 145))):.2f}")
            if CLF:
                k &= D["MLPhoton_lead_diphotonScore"] > .5
            k &= ~((D["gen"] == 1) & (not s.startswith("DYG")))
            pool.append((M[s][k], D["w"][k], D["MLPhoton_lead_diphotonScore"][k]))
        Mb, W, sc = (np.concatenate(x) for x in zip(*pool))
        print("  mA   window [GeV]     S eff   B(no clf)  err  S/sqrtB rel | B(clf>0.5)  err")
        for i in range(1, 11):
            mg = i / 10; q = sb & (abs(SG["m_gen"] - mg) < .05)
            x = np.sort((S - SG["m_gen"] + mg)[q & ks])                  # shortest interval holding 50%
            n = int(.5 * q.sum()); j = (x[n:] - x[:-n]).argmin(); lo, hi = x[j], x[j + n]
            b = (Mb > lo) & (Mb < hi); B = W[b].sum(); e = np.sqrt((W[b] ** 2).sum())
            c = b & (sc > .5); r = .5 / np.sqrt(B); ref.setdefault(i, r)
            res[f"{name}|{pf}|{mg}"] = [lo, hi, B, e, r / ref[i]]
            print(f"  {mg:.1f}  {lo:.3f}-{hi:.3f}   0.50  {B:10.1f} {e:6.1f}   {r / ref[i]:5.2f}   | {W[c].sum():9.1f} {np.sqrt((W[c] ** 2).sum()):6.1f}")
if js:
    json.dump({k: [float(x) for x in v] for k, v in res.items()}, open(js, "w"), indent=1)
