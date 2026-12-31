#!/usr/bin/env python3
"""Merged-photon mass of the 2024 signal with and without the MLPhoton classifier.

  all_<ver>_<sel>   all m_a overlaid (area normalized)
  M0pX_<ver>        one m_a, no classifier: events with gen dR(gg) < 0.05 and > 0.05 against the total
  summary_<ver>     median and 16-84% of m_reco / m_a against m_a, with and without the classifier

Input : <out>/mass_preselection.npz (extract_mlphoton_mass_preselection.py)
Output: <out>/*.pdf|.png and <out>/summary.txt. Run in LCG_104.
"""
import sys

import numpy as np
import ROOT

import plot_mlphoton_mass_versions as base
from hzg_style import (PETROFF, canvas_single, cms_header, color, house_legend,
                       panel_label, save, style_axes, _keep)

OUT = sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_preselection"
VER = {"old": "EXO-22-022 model", "v4cur": "retrained v4"}
SEL = {"clf": "diphoton score > 0.5", "pre": "no classifier"}
DR = 0.05
NINE = [color(c) for i, c in enumerate(PETROFF) if i not in (3, 8)][:8] + [ROOT.kBlack]  # no grays
z = np.load(f"{OUT}/mass_preselection.npz")
lines = ["version  mA   selection  N       median  med/mA  sig_eff  f(+-20%)  f(dRgg>0.05)"]

for v, vlab in VER.items():
    for s, slab in SEL.items():
        series = [(z[f"{v}_{i}_{s}_m"], f"m_{{a}} = 0.{i} GeV", NINE[i - 1], 1) for i in range(1, 10)]
        save(base.draw_overlay(f"c_{v}_{s}", series, 0.0, 1.5, 50, [vlab, slab], headroom=3.4, ncols=2),
             f"{OUT}/all_{v}_{s}")
        for i in range(1, 10):
            m, d = z[f"{v}_{i}_{s}_m"], z[f"{v}_{i}_{s}_drgg"]
            n, med, se, f20 = base.stats(m, i / 10)
            lines.append(f"{v:7s}  0.{i}  {s:9s}  {n:6d}  {med:.3f}   {med * 10 / i:.2f}    {se:.3f}    {f20:.3f}     {np.mean(d > DR):.3f}")
    for i in range(1, 10):
        m, d = z[f"{v}_{i}_pre_m"], z[f"{v}_{i}_pre_drgg"]
        lo, hi, nb = base.x_range(i / 10)
        c = canvas_single(f"s_{v}_{i}")
        labs = ["all", "#DeltaR_{#gamma#gamma} < 0.05", "#DeltaR_{#gamma#gamma} > 0.05"]
        notes = [vlab, f"m_{{a}} = 0.{i} GeV", SEL["pre"]]
        leg = house_legend(c, labs, clear_label=base.TITLE, clear_notes=notes)
        hs = []
        for k, (x, lab, col) in enumerate(zip((m, m[d < DR], m[d >= DR]), labs, (ROOT.kBlack, color(PETROFF[0]), color(PETROFF[2])))):
            h = base.hist(x, f"hs_{v}_{i}_{k}", lo, hi, nb, col, 1)
            h.Scale(len(x) / len(m))
            leg.AddEntry(h, lab, "l")
            hs.append(h)
        top = hs[0].GetMaximum()
        style_axes(hs[0], c, base.XTITLE, "A.U. / %.0f MeV" % (1000 * (hi - lo) / nb))
        hs[0].SetMinimum(0)
        hs[0].SetMaximum(1.75 * top)
        for k, h in enumerate(hs):
            h.Draw("HIST" + (" SAME" if k else ""))
        ln = ROOT.TLine(i / 10, 0, i / 10, 1.05 * top)
        ln.SetLineStyle(7); ln.SetLineWidth(3); ln.SetLineColor(ROOT.kGray + 2); ln.Draw()
        _keep.append(ln)
        leg.Draw(); cms_header(c, None, "13.6"); panel_label(c, base.TITLE, notes); c.RedrawAxis()
        save(c, f"{OUT}/M0p{i}_{v}")
    c = canvas_single(f"sum_{v}")
    fr = ROOT.TH1D(f"fr_{v}", "", 9, 0.05, 0.95)
    style_axes(fr, c, "m_{a} [GeV]", "m_{#gamma#gamma}^{reco} / m_{a}")
    fr.SetMinimum(0); fr.SetMaximum(16 if v == "old" else 6); fr.Draw("AXIS")
    one = ROOT.TLine(0.05, 1, 0.95, 1); one.SetLineStyle(7); one.SetLineColor(ROOT.kGray + 2); one.SetLineWidth(3); one.Draw()
    notes = [vlab, "median, 16-84% range"]
    leg = house_legend(c, list(SEL.values()), clear_label=base.TITLE, clear_notes=notes)
    for k, (s, col, st) in enumerate((("clf", ROOT.kBlack, 20), ("pre", ROOT.kRed + 1, 21))):
        g = ROOT.TGraphAsymmErrors()
        for i in range(1, 10):
            a, b, e = np.quantile(z[f"{v}_{i}_{s}_m"], [.16, .5, .84]) * 10 / i
            g.SetPoint(i - 1, i / 10 + (k - 0.5) * 0.024, b); g.SetPointError(i - 1, 0, 0, b - a, e - b)
        g.SetMarkerStyle(st); g.SetMarkerSize(1.4); g.SetMarkerColor(col); g.SetLineColor(col); g.SetLineWidth(3)
        g.Draw("P SAME"); leg.AddEntry(g, SEL[s], "pl"); _keep.append(g)
    _keep.extend([fr, one]); leg.Draw(); cms_header(c, None, "13.6"); panel_label(c, base.TITLE, notes); c.RedrawAxis()
    save(c, f"{OUT}/summary_{v}")
open(f"{OUT}/summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
