#!/usr/bin/env python3
"""Draw the BDT ROC plot (Train + Test + random guess) from the cache written by
plot_mva_diagnostics.py --roc-only, so the style can be changed without recomputing the BDT scores.
Usage: plot_roc_draw.py <cache.npz> <out.pdf>
Overlap guard: no curve point may fall inside the legend box, and no text may overlap other text
or leave the canvas.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AXIS_TITLE_SIZE = 24
TICK_LABEL_SIZE = 20
LEGEND_SIZES = (19, 18, 17, 16)   # largest size whose legend stays clear of the curves is used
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


def _overlap(a, b):
    return not (a.x1 <= b.x0 or b.x1 <= a.x0 or a.y1 <= b.y0 or b.y1 <= a.y0)


def _draw(d, out, legend_size):
    auc, auc_v = float(d["auc"]), float(d["auc_v"])
    fig, ax = plt.subplots(figsize=(8, 6))
    label_v = str(d["label_v"]) if "label_v" in d.files else "Validation"   # second curve: Train (older caches: Validation)
    ax.plot(d["tp_v"], 1 - d["fp_v"], color="darkorange", lw=2.5, label=f"{label_v} (AUC = {auc_v:.4f})")
    ax.plot(d["tp_t"], 1 - d["fp_t"], color="darkgreen", lw=2.5, ls=(0, (6, 2)), label=f"Test (AUC = {auc:.4f})")
    ax.plot([1, 0], [0, 1], color="navy", lw=2.5, ls="--", label="Random Guess")
    ax.set_xlim(0.01, 1.1); ax.set_ylim(0.0, 1.1)
    ax.set_xlabel("Signal Efficiency", fontsize=AXIS_TITLE_SIZE, labelpad=8)
    ax.set_ylabel("Background Rejection", fontsize=AXIS_TITLE_SIZE, labelpad=8)
    ax.tick_params(axis="both", labelsize=TICK_LABEL_SIZE, direction="in", top=True, right=True, length=11)
    leg = ax.legend(loc="lower left", fontsize=legend_size, frameon=False, borderaxespad=0.2, handlelength=1.6)
    fig.subplots_adjust(left=0.17, right=0.96, top=0.88, bottom=0.17)
    add_cms_preliminary(fig, CMS_SIZE)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    # curves vs legend (display coordinates)
    lb = leg.get_window_extent(r)
    for line in ax.get_lines():
        xy = ax.transData.transform(np.column_stack(line.get_data()))
        if len(xy) == 2:   # straight line: sample it
            t = np.linspace(0, 1, 400)[:, None]; xy = xy[0] + t * (xy[1] - xy[0])
        inside = (xy[:, 0] > lb.x0) & (xy[:, 0] < lb.x1) & (xy[:, 1] > lb.y0) & (xy[:, 1] < lb.y1)
        if inside.any():
            plt.close(fig); return False

    def shown(locs, labels, lim):
        lo, hi = min(lim), max(lim); eps = 1e-9 * (hi - lo)
        return [t for x, t in zip(locs, labels) if lo - eps <= x <= hi + eps and t.get_text()]
    texts = list(fig.texts) + [ax.xaxis.label, ax.yaxis.label] + \
        shown(ax.get_xticks(), ax.get_xticklabels(), ax.get_xlim()) + \
        shown(ax.get_yticks(), ax.get_yticklabels(), ax.get_ylim())
    boxes = [(t.get_text(), t.get_window_extent(r)) for t in texts]
    fb = fig.bbox
    for name, b in boxes:
        if b.x0 < fb.x0 - 1 or b.x1 > fb.x1 + 1 or b.y0 < fb.y0 - 1 or b.y1 > fb.y1 + 1:
            raise RuntimeError(f"text outside the canvas: {name!r}")
        if _overlap(lb, b):
            raise RuntimeError(f"legend overlaps {name!r}")
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if _overlap(boxes[i][1], boxes[j][1]):
                raise RuntimeError(f"text overlap: {boxes[i][0]!r} / {boxes[j][0]!r}")
    fig.savefig(out); plt.close(fig)
    print(f"[plot] {out} (Test AUC={auc:.4f}, {label_v} AUC={auc_v:.4f}, legend {legend_size} pt)")
    return True


def draw(cache, out):
    d = np.load(cache)
    for size in LEGEND_SIZES:
        if _draw(d, out, size):
            return
    raise RuntimeError("legend overlaps a curve at every legend size")


if __name__ == "__main__":
    draw(sys.argv[1], sys.argv[2])
