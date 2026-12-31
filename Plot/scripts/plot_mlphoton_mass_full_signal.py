#!/usr/bin/env python3
"""v8b mass of all 2024 signal clusters matched to the generated a (dR < 0.1, pT(a) > 10 GeV, barrel), no classifier.

  full_M0pX : cluster only; with the PF photons added back; the part of the latter that holds the a
              (photon separation < 0.15 and pT > 90% of the generated one)
Input : <out>/full_signal/0pX.npz (match_mlphoton_to_gen.py). Output: <out>/full_M0pX.pdf|.png, <out>/full_signal.json
Run in LCG_104.
"""
import json
import sys

import numpy as np
import ROOT

import plot_mlphoton_mass_versions as base
from hzg_style import PETROFF, canvas_single, cms_header, color, house_legend, panel_label, save, style_axes, _keep

OUT = sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_v8"
R = {}
for i in range(1, 10):
    z = np.load(f"{OUT}/full_signal/0p{i}.npz"); mg = i / 10; m, pf = z["mass"], z["massPF"]
    whole = (z["dr"] < .15) & (z["ptPF"] > .9 * z["pt_gen"]); low = (pf > 0) & (pf < min(.3, mg / 2)); out = z["dr"] >= .15
    soft = ~out & (z["soft"] < 2); part = ~out & ~soft & ~whole
    R[f"0.{i}"] = dict(n=len(m), neg=float(np.mean(pf < 0)), f20=float(np.mean(abs(m / mg - 1) < .2)), pf20=float(np.mean(abs(pf / mg - 1) < .2)),
                       low=float(np.mean((m > 0) & (m < min(.3, mg / 2)))), pflow=float(low.mean()),
                       src={k: float(np.mean(s[low])) for k, s in (("outside", out), ("soft", soft), ("partial", part), ("whole", ~out & ~soft & whole))})
    w = .02 if i < 5 else .04; lo = -.32 if i >= 5 else -.3; hi = 1.2 if i < 5 else 1.6; nb = round((hi - lo) / w)
    name = f"full_M0p{i}"; c = canvas_single(name); notes = [base.TITLE, f"m_{{a}} = 0.{i} GeV", "This work (v8b), no classifier"]
    ser = [(m, "cluster only", color(PETROFF[2]), 1), (pf, "+ PF photons", ROOT.kBlack, 1), (pf[whole], "a fully contained", color(PETROFF[0]), 2)]
    leg = house_legend(c, [s[1] for s in ser], clear_label=notes[0], clear_notes=notes[1:]); hs = []
    for k, (x, lab, col, st) in enumerate(ser):
        h = base.hist(x, f"h_{name}_{k}", lo, hi, nb, col, st); h.Scale(np.sum((x >= lo) & (x < hi)) / len(m)); leg.AddEntry(h, lab, "l"); hs.append(h)
    top = max(h.GetMaximum() for h in hs)
    style_axes(hs[0], c, base.XTITLE, "A.U. / %.0f MeV" % (1000 * w)); hs[0].SetMinimum(0); hs[0].SetMaximum(2.4 * top)
    for k, h in enumerate(hs):
        h.Draw("HIST SAME" if k else "HIST")
    ln = ROOT.TLine(mg, 0, mg, 1.05 * top); ln.SetLineStyle(7); ln.SetLineWidth(3); ln.SetLineColor(ROOT.kGray + 2); ln.Draw(); _keep.append(ln)
    c.Update(); b = ROOT.TBox(c.GetUxmin(), c.GetUymin(), 0, c.GetUymax()); b.SetFillColorAlpha(ROOT.kGray + 1, .35); b.SetLineWidth(0); b.Draw(); _keep.append(b); c.RedrawAxis()
    leg.Draw(); cms_header(c, None, "13.6"); panel_label(c, notes[0], notes[1:]); save(c, f"{OUT}/{name}")
json.dump(R, open(f"{OUT}/full_signal.json", "w"), indent=1)
for k, r in R.items():
    print(k, r["n"], "neg %.2f f20 %.2f->%.2f low %.2f->%.2f" % (r["neg"], r["f20"], r["pf20"], r["low"], r["pflow"]), {a: round(x, 2) for a, x in r["src"].items()})
