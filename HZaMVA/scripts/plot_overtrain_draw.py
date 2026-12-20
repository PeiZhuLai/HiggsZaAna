#!/usr/bin/env python3
"""Draw the train/test BDT-score (overtraining) plot from the cache written by plot_overtrain_{low,high}mass.py.
Keeping the drawing separate lets the style be changed without recomputing the BDT scores.
Usage: plot_overtrain_draw.py <cache.npz> <out.pdf> <x-axis title>
Overlap guard: the y range is raised until the legend box sits above every bar and test point under it.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AXIS_TITLE_SIZE = 22
TICK_LABEL_SIZE = 18
LEGEND_SIZE = 16
CMS_SIZE = 20
LUMI_TEXT = r"$172.13\ \mathrm{fb}^{-1}\ (13.6\ \mathrm{TeV})$"


def add_cms_preliminary(fig, cms_fontsize):
    if fig.subplotpars.top > 0.88:
        fig.subplots_adjust(top=0.88)
    left = max(fig.subplotpars.left, 0.02)
    right = min(fig.subplotpars.right, 0.98)
    prelim_x = min(left + 2.7 * cms_fontsize / 72.0 / fig.get_figwidth(), right - 0.20)
    fig.text(left, 0.965, "CMS", fontsize=cms_fontsize, fontweight="bold", ha="left", va="top")
    fig.text(prelim_x, 0.965, "Preliminary", fontsize=cms_fontsize - 4, fontstyle="italic", ha="left", va="top")
    fig.text(right, 0.965, LUMI_TEXT, fontsize=cms_fontsize - 4, ha="right", va="top")


def _bbox_overlap(a, b):
    return not (a.x1 <= b.x0 or b.x1 <= a.x0 or a.y1 <= b.y0 or b.y1 <= a.y0)


def draw(cache, out, xlabel):
    d = np.load(cache)
    p_sig, p_bk = float(d["p_sig"]), float(d["p_bk"])
    fig = plt.figure(figsize=(8, 6)); rng = (0, 1); bins = 40
    ax = plt.gca()
    plt.plot([], [], " ", label=f"Sig K-S p = {p_sig:.3g}")
    plt.plot([], [], " ", label=f"Bkg K-S p = {p_bk:.3g}")
    tops = []   # (x_lo, x_hi, y_top) of every drawn bar / test point incl. error bar
    for v, ww, c, lab in ((d["sig_tr"], d["wst"], "r", "Sig (Train)"), (d["bk_tr"], d["wbt"], "b", "Bkg (Train)")):
        h, e, _ = plt.hist(v, color=c, alpha=0.5, range=rng, bins=bins, density=True, weights=ww,
                           histtype="stepfilled", label=lab)
        tops += list(zip(e[:-1], e[1:], h))
    for v, ww, c, lab in ((d["sig_te"], d["wse"], "r", "Sig (Test)"), (d["bk_te"], d["wbe"], "b", "Bkg (Test)")):
        h, e = np.histogram(v, bins=bins, range=rng, density=True, weights=ww); ctr = (e[:-1] + e[1:]) / 2
        err = np.sqrt(np.clip(h * len(v) / max(h.sum(), 1e-9), 0, None)) / (len(v) / max(h.sum(), 1e-9))
        plt.errorbar(ctr, h, yerr=err, fmt=".", c=c, label=lab, markersize=10)
        tops += list(zip(e[:-1], e[1:], h + err))
    plt.xlim(-0.1, 1.1)
    plt.xlabel(xlabel, fontsize=AXIS_TITLE_SIZE); plt.ylabel("Arbitrary Units", fontsize=AXIS_TITLE_SIZE)
    ax.tick_params(axis="both", labelsize=TICK_LABEL_SIZE)
    leg = plt.legend(loc="upper center", fontsize=LEGEND_SIZE, frameon=False)
    ymax = max(t[2] for t in tops)
    scale = 1.05
    for _ in range(40):
        ax.set_ylim(0, scale * ymax)
        fig.tight_layout(rect=[0, 0, 1, 0.93])
        fig.canvas.draw()
        lb = leg.get_window_extent().transformed(ax.transData.inverted())
        hit = [t for t in tops if t[1] > lb.x0 and t[0] < lb.x1 and t[2] > lb.y0]
        if not hit:
            break
        scale *= 1.08
    else:
        raise RuntimeError("legend still overlaps the histograms")
    add_cms_preliminary(fig, CMS_SIZE)
    fig.canvas.draw()
    # text-on-text guard: tick labels, axis titles, CMS/lumi labels must not touch each other or leave the canvas
    r = fig.canvas.get_renderer()
    def shown(locs, labels, lim):   # tick labels outside the axis range are not drawn
        lo, hi = min(lim), max(lim); eps = 1e-9 * (hi - lo)
        return [t for x, t in zip(locs, labels) if lo - eps <= x <= hi + eps and t.get_text()]
    texts = [t for t in fig.texts] + [ax.xaxis.label, ax.yaxis.label] + \
            shown(ax.get_xticks(), ax.get_xticklabels(), ax.get_xlim()) + \
            shown(ax.get_yticks(), ax.get_yticklabels(), ax.get_ylim())
    boxes = [(t.get_text(), t.get_window_extent(r)) for t in texts]
    fb = fig.bbox
    for name, b in boxes:
        if b.x0 < fb.x0 - 1 or b.x1 > fb.x1 + 1 or b.y0 < fb.y0 - 1 or b.y1 > fb.y1 + 1:
            raise RuntimeError(f"text outside the canvas: {name!r}")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if _bbox_overlap(boxes[i][1], boxes[j][1]):
                raise RuntimeError(f"text overlap: {boxes[i][0]!r} / {boxes[j][0]!r}")
    lw = leg.get_window_extent(r)
    for name, b in boxes:
        if _bbox_overlap(lw, b):
            raise RuntimeError(f"legend overlaps {name!r}")
    fig.savefig(out, dpi=200)
    print(f"[plot] {out}  (y max scale {scale:.2f}, K-S p sig {p_sig:.3g} bkg {p_bk:.3g})")


if __name__ == "__main__":
    draw(sys.argv[1], sys.argv[2], sys.argv[3])
