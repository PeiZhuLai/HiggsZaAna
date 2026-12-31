#!/usr/bin/env python3
"""Merged-photon mass of signal clusters for the EXO-22-022, v4 and v8b regressors.

  M0pX_<clf|pre>  one m_a, EXO-22-022 and v8b on the same clusters
  all_<ver>_<clf|pre>   all m_a overlaid
  photon_<gun|dyg>      single photons: gun, and prompt photons of 2024 DYGto2LG
  map_<ev|mean>_<sample>  energy per crystal in the cluster image: one cluster, and the average
  peak_<clf|pre>      peak of m_reco / m_a against m_a (bootstrap errors)
  within20_<clf|pre>  fraction within 20% of m_a
  sb_<clf|pre>        S/sqrt(B) relative to the EXO-22-022 model, against 2024 DY
  pf_M0pX             v8b on the gun, with and without the PF photons (pT > 2 GeV) added back
m < 0 (v8b only) is drawn in the shaded area: these clusters are dropped in the analysis.
Input : <out>/clusters.npz (validation clusters of train_packed_v4 and the predictions),
        <out>/dy_background_<clf|pre>.json (RegressMergedPhoton/gun/eval_bkg.py with and without
        CLASSIFIER), <out>/gun_clusters.npz,
        <out>/single_photon_<gun|dyg>.npz, <out>/energy_maps.npz
Output: <out>/*.pdf|.png, <out>/summary.json. Run in LCG_104.
"""
import json
import sys

import numpy as np
import ROOT

import plot_mlphoton_mass_versions as base
from hzg_style import PETROFF, canvas_single, cms_header, color, house_legend, panel_label, save, style_axes, _keep

OUT = sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_v8"
VER = {"old": ("EXO-22-022", ROOT.kBlack, 20), "v4": ("v4", color(PETROFF[0]), 21), "v8b": ("This work (v8b)", color(PETROFF[2]), 22)}
DRAW = {v: x for v, x in VER.items() if v != "v4"}   # v4 stays in summary.json and single_photon.json only
SEL = {"clf": "diphoton score > 0.5", "pre": "no classifier"}
z = np.load(f"{OUT}/clusters.npz")
B = {s: json.load(open(f"{OUT}/dy_background_{s}.json")) for s in SEL}
rng = np.random.default_rng(1)
ctr = (np.arange(250) + .5) / 100
K = np.exp(-.5 * ((ctr[:, None] - ctr[None]) / .06) ** 2)
R = {}


def values(v, i, s):
    q = abs(z["m_gen"] - i / 10) < .02
    return z[v][q & (z["score"] > .5)] if s == "clf" else z[v][q]


MLO = -.3


def shade(c):
    c.Update()
    b = ROOT.TBox(c.GetUxmin(), c.GetUymin(), 0, c.GetUymax())
    b.SetFillColorAlpha(ROOT.kGray + 1, .35); b.SetLineWidth(0); b.Draw(); _keep.append(b); c.RedrawAxis()


def overlay(name, ser, notes, lo, hi, nb, mark=None, head=1.75):
    """ser: [(values, label, color)]; the area of each histogram is its fraction inside the range."""
    c = canvas_single(name)
    leg = house_legend(c, [x[1] for x in ser], clear_label=notes[0], clear_notes=notes[1:])
    hs = []
    for k, (m, lab, col) in enumerate(ser):
        h = base.hist(m, f"h_{name}_{k}", lo, hi, nb, col, 1)
        h.Scale(np.mean((m >= lo) & (m < hi))); leg.AddEntry(h, lab, "l"); hs.append(h)
    top = max(h.GetMaximum() for h in hs)
    style_axes(hs[0], c, base.XTITLE, "A.U. / %.0f MeV" % (1000 * (hi - lo) / nb))
    hs[0].SetMinimum(0); hs[0].SetMaximum(head * top)
    for k, h in enumerate(hs):
        h.Draw("HIST SAME" if k else "HIST")
    if mark is not None:
        ln = ROOT.TLine(mark, 0, mark, 1.05 * top); ln.SetLineStyle(7); ln.SetLineWidth(3); ln.SetLineColor(ROOT.kGray + 2); ln.Draw(); _keep.append(ln)
    shade(c); leg.Draw(); cms_header(c, None, "13.6"); panel_label(c, notes[0], notes[1:]); save(c, f"{OUT}/{name}")


for s, slab in SEL.items():
    for i in range(1, 10):
        lo, hi, nb = base.x_range(i / 10)
        ser = []
        for v, (lab, col, _) in VER.items():
            m = values(v, i, s); k = m[m > 0]; r = k * 10 / i
            h = np.histogram(r, 250, (0, 2.5))[0]
            R[f"{v}|{i}|{s}"] = dict(n=len(m), kept=len(k) / len(m), median=float(np.median(r)), peak=float(ctr[(K @ h).argmax()]),
                                     err=float(np.std([ctr[(K @ rng.poisson(h)).argmax()] for _ in range(200)])),
                                     f20=float(np.sum(abs(r - 1) < .2) / len(m)), low=float(np.mean(r < .5)))
            if v in DRAW: ser.append((m, lab, col))
        w = (hi - lo) / nb
        overlay(f"M0p{i}_{s}", ser, [base.TITLE, f"m_{{a}} = 0.{i} GeV", slab], -round(-MLO / w + .49) * w, hi, nb + round(-MLO / w + .49), i / 10)
NINE = [color(c) for i, c in enumerate(PETROFF) if i not in (3, 8)][:8] + [ROOT.kBlack]
for v, (lab, _, _) in DRAW.items():
    for s, slab in SEL.items():
        c = base.draw_overlay(f"all_{v}_{s}", [(values(v, i, s), f"m_{{a}} = 0.{i} GeV", NINE[i - 1], 1) for i in range(1, 10)],
                              MLO, 1.5, 60, [lab, slab], headroom=3.4, ncols=2)
        shade(c); save(c, f"{OUT}/all_{v}_{s}")

P = {}
for w, lab in (("gun", "single-photon gun"), ("dyg", "prompt photons, DYG 2024")):
    y = np.load(f"{OUT}/single_photon_{w}.npz")
    overlay(f"photon_{w}", [(y[v], VER[v][0], VER[v][1]) for v in DRAW], ["Single photons", lab, SEL["pre"]], -.4, 1., 70)
    for v in VER:
        m = y[v]; h, e = np.histogram(m, np.arange(-.4, 1.001, .02))
        P[f"{v}|{w}"] = dict(n=len(m), neg=float(np.mean(m < 0)), peak=float(e[h.argmax()] + .01), median=float(np.median(m)),
                             q84=float(np.quantile(m, .84)), clf=float(np.mean(y["score"] > .5)))
json.dump(P, open(f"{OUT}/single_photon.json", "w"), indent=1)

M = np.load(f"{OUT}/energy_maps.npz")
ROOT.gStyle.SetPalette(ROOT.kBird); ROOT.gStyle.SetNumberContours(99)
for k, lab in (("M0p1", "m_{a} = 0.1 GeV"), ("M0p5", "m_{a} = 0.5 GeV"), ("M0p9", "m_{a} = 0.9 GeV"), ("photon", "single photon")):
    for t, im in (("ev", M["ex_" + k][0]), ("mean", M["mean_" + k])):
        c = canvas_single(f"map_{t}_{k}"); c.SetRightMargin(.19); c.SetLogz()
        r = 12          # the cluster reaches 0.15 / 0.0174 = 8.6 crystals from its center
        assert im[15 - r:16 + r, 15 - r:16 + r].sum() > (.9999 if t == "ev" else .995) * im.sum(), (k, "energy outside the plot")
        h = ROOT.TH2D(f"m_{t}_{k}", "", 2 * r + 1, -r - .5, r + .5, 2 * r + 1, -r - .5, r + .5)
        for x in range(2 * r + 1):
            for yy in range(2 * r + 1):
                h.SetBinContent(x + 1, yy + 1, im[x + 15 - r, yy + 15 - r])
        style_axes(h, c, "#Deltai#eta [crystals]", "#Deltai#phi [crystals]")
        ztop = float(im.max()); h.SetMinimum(ztop * (2e-3 if t == "ev" else 1e-4)); h.SetMaximum(ztop)
        h.GetZaxis().SetTitle("E [GeV]" if t == "ev" else "Average fraction of cluster energy")
        h.GetZaxis().SetTitleSize(.05); h.GetZaxis().SetLabelSize(.045); h.GetZaxis().SetTitleOffset(1.25)
        h.Draw("COLZ"); _keep.append(h); cms_header(c, None, "13.6", right_edge=1 - c.GetRightMargin())
        x0 = c.GetLeftMargin() + .015
        tx = ROOT.TPaveText(x0, .83, x0 + .012 * len(lab.replace("_{a}", "a")) + .06, .89, "NDC")
        tx.SetFillColor(ROOT.kWhite); tx.SetBorderSize(1); tx.SetTextFont(42); tx.SetTextSize(.045); tx.AddText(lab); tx.Draw(); _keep.append(tx)
        c.RedrawAxis(); save(c, f"{OUT}/map_{t}_{k}")


N = np.load(f"{OUT}/gun_clusters.npz")
for i in range(1, 10):
    q = N["isa"] & (abs(N["m_gen"] - i / 10) < .05)
    sh = lambda x: x[q] - N["m_gen"][q] + i / 10          # the gun mass is continuous: move to the nominal one
    lo, hi, nb = base.x_range(i / 10); w = (hi - lo) / nb; k = round(-MLO / w + .49)
    if i in (1, 3, 5, 7, 9):
        overlay(f"pf_M0p{i}", [(sh(N["v8b"]), "cluster only", color(PETROFF[2])), (sh(N["v8b_pf"]), "+ PF photons", ROOT.kBlack)],
                ["Gun, a #rightarrow #gamma#gamma", f"m_{{a}} = 0.{i} GeV", "This work (v8b), " + SEL["pre"]], -k * w, hi, nb + k, i / 10)
    for v in VER:
        for t in ("", "_pf"):
            x = N[v + t][q] / N["m_gen"][q]
            R[f"{v}{t}|{i}|gun"] = dict(n=int(q.sum()), f20=float(np.mean(abs(x - 1) < .2)), low=float(np.mean(x < .5)))


def sb(v, i, s, pf=0):
    a, b = B[s][f"old|0|{i / 10}"], B[s][f"{v}|{pf}|{i / 10}"]
    r = (a[2] / b[2]) ** .5
    return r, .5 * r * b[3] / b[2]


def points(name, ytitle, lo, hi, get, notes, band=None, ser=None):
    ser = ser or [(v,) + x for v, x in DRAW.items()]
    c = canvas_single(name); fr = ROOT.TH1D("f" + name, "", 9, .05, .95)
    style_axes(fr, c, "m_{a} [GeV]", ytitle); fr.SetMinimum(lo); fr.SetMaximum(hi); fr.Draw("AXIS"); _keep.append(fr)
    if band:
        bx = ROOT.TBox(.05, 1 - band, .95, 1 + band); bx.SetFillColor(ROOT.kGray); bx.Draw(); _keep.append(bx)
    if "within20" not in name:
        ln = ROOT.TLine(.05, 1, .95, 1); ln.SetLineStyle(7); ln.SetLineWidth(3); ln.SetLineColor(ROOT.kGray + 2); ln.Draw(); _keep.append(ln)
    leg = house_legend(c, [x[1] for x in ser], clear_label=base.TITLE, clear_notes=notes)
    for k, (v, lab, col, st) in enumerate(ser):
        g = ROOT.TGraphErrors()
        for i in range(1, 10):
            y, e = get(v, i); g.SetPoint(i - 1, i / 10 + (k - (len(ser) - 1) / 2) * .018, y); g.SetPointError(i - 1, 0, e)
        g.SetMarkerStyle(st); g.SetMarkerSize(1.4); g.SetMarkerColor(col); g.SetLineColor(col); g.SetLineWidth(3)
        g.Draw("P SAME"); leg.AddEntry(g, lab, "pl"); _keep.append(g)
    leg.Draw(); cms_header(c, None, "13.6"); panel_label(c, base.TITLE, notes); c.RedrawAxis(); save(c, f"{OUT}/{name}")


for s, slab in SEL.items():
    q = lambda v, i: R[f"{v}|{i}|{s}"]
    points(f"peak_{s}", "Peak of m_{#gamma#gamma}^{reco} / m_{a}", .7, 1.9 if s == "pre" else 2.7, lambda v, i: (q(v, i)["peak"], q(v, i)["err"]), [slab, "band: #pm 5%"], .05)
    points(f"within20_{s}", "Fraction within #pm 20% of m_{a}", 0, 1.15 if s == "clf" else .9, lambda v, i: (q(v, i)["f20"], (q(v, i)["f20"] * (1 - q(v, i)["f20"]) / q(v, i)["n"]) ** .5), [slab])
S4 = [(v,) + x for v, x in DRAW.items()] + [("v8b+", "This work (v8b) + PF", color(PETROFF[1]), 23)]
for s, slab in SEL.items():
    points(f"sb_{s}", "S/#sqrt{B} relative to EXO-22-022", 0 if s == "pre" else .5, 7 if s == "pre" else 4,
           lambda v, i: sb(v.rstrip("+"), i, s, 2 if v[-1] == "+" else 0), [slab, "50% signal window"], ser=S4)
    for v in VER:
        for i in range(1, 10):
            R[f"{v}|{i}|sb_{s}"], R[f"{v}_pf|{i}|sb_{s}"] = sb(v, i, s), sb(v, i, s, 2)
json.dump(R, open(f"{OUT}/summary.json", "w"), indent=1)
for s in SEL:
    print(s)
    for i in range(1, 10):
        q = lambda v: R[f"{v}|{i}|{s}"]
        print(i / 10, q("old")["n"], *["%s %.2f+-%.2f %.2f %.2f sb %.2f/%.2f |" % (v, q(v)["peak"], q(v)["err"], q(v)["f20"], q(v)["low"], R[f"{v}|{i}|sb_{s}"][0], R[f"{v}_pf|{i}|sb_{s}"][0]) for v in VER])
for i in range(1, 10):
    print("gun", i / 10, *["%s %.2f/%.2f low %.2f/%.2f |" % (v, R[f"{v}|{i}|gun"]["f20"], R[f"{v}_pf|{i}|gun"]["f20"], R[f"{v}|{i}|gun"]["low"], R[f"{v}_pf|{i}|gun"]["low"]) for v in VER])
