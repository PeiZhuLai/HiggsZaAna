#!/usr/bin/env python3
"""Slides on the retrained merged-photon mass regression (v8b against v4 and EXO-22-022).

Input : <plot-dir>/*.pdf, summary.json and single_photon.json (plot_mlphoton_mass_v8.py); all
        results are read from the two json files. The main slides have no classifier.
Output: <plot-dir>/slides/merged_photon_mass_v8.{tex,pdf}
"""
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3/plot/scripts")
from build_slides import Deck  # noqa: E402

D = Path(sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_v8")
R = json.load(open(D / "summary.json"))
P = json.load(open(D / "single_photon.json"))
q = lambda v, i, s="pre": R[f"{v}|{i}|{s}"]
pc = lambda x: f"{100 * x:.0f}\\%"
rng = lambda f, I: "--".join(f"{x:.2f}" for x in (min(map(f, I)), max(map(f, I))))
prng = lambda f, I: "--".join(dict.fromkeys(f"{100 * x:.0f}" for x in (min(map(f, I)), max(map(f, I))))) + r"\%"
pk = lambda v, i, s="pre": rf"${q(v, i, s)['peak']:.2f}\pm{q(v, i, s)['err']:.2f}$"
sb = lambda v, i, s="pre": R[f"{v}|{i}|sb_{s}"][0]
gun = lambda v, i, x: R[f"{v}|{i}|gun"][x]

k = Deck(D / "slides" / "merged_photon_mass_v8.tex", "Merged-photon mass regression: v8b", 3, 5.2)
k.preamble()
p = lambda *n: [D / f"{x}.pdf" for x in n]
items = lambda *t: [r"  \small\begin{itemize}\setlength{\itemsep}{5pt}"] + [r"    \item " + x for x in t] + [r"  \end{itemize}"]
note = lambda *t: [r"  \par\vspace{4pt}\footnotesize\raggedright"] + [r"  \textbullet\ " + x + r"\par" for x in t]


MID, ALL = range(2, 10), range(1, 10)
k.frame(r"v8b puts the merged-photon mass peak at $m_a$ without a classifier", items(
    rf"\textbf{{Peak}}, no classifier: v8b is at {rng(lambda i: q('v8b', i)['peak'], ALL)} of $m_a$ for 0.1--0.9 GeV. v4 peaks at {rng(lambda i: q('v4', i)['peak'], range(6, 10))} of $m_a$ for 0.6--0.9 GeV.",
    rf"\textbf{{Single photons}}: with v8b their mass peaks at 0, and {pc(P['v8b|dyg']['neg'])} of the prompt photons get $m < 0$ and are dropped.",
    rf"\textbf{{Lost photon}}: at high $m_a$ one photon is often missing from the cluster. Adding it back from particle flow raises the signal within $\pm20\%$ at 0.9 GeV from {pc(gun('v8b', 9, 'f20'))} to {pc(gun('v8b_pf', 9, 'f20'))}.",
    rf"\textbf{{$S/\sqrt{{B}}$}}, no classifier, with the photons added back: {rng(lambda i: sb('v8b_pf', i), range(1, 9))} times EXO-22-022 for 0.1--0.8 GeV. At 0.1--0.2 GeV v4 is better ({sb('v4_pf', 1):.2f} and {sb('v4_pf', 2):.2f}, v8b {sb('v8b_pf', 1):.2f} and {sb('v8b_pf', 2):.2f}).",
    r"\textbf{Not solved}: the peak at 0.1 GeV is wide, and a low-mass tail remains at high $m_a$."))
k.frame("Merged photon in the ECAL: the two photons move apart as $m_a$ grows",
        k.row(p("map_ev_M0p1", "map_ev_M0p5", "map_ev_M0p9"), ["0.1 GeV", "0.5 GeV", "0.9 GeV"])
        + note(r"One randomly chosen cluster of signal simulation per mass, cluster energy 30--60 GeV. One crystal is $0.0174$ in $\eta$ and in $\phi$.",
               r"The image is centered on the first crystal of the cluster, usually the one with the highest energy."))
k.frame("Average energy deposit: 0.1 GeV looks like a single photon",
        k.row(p("map_mean_photon", "map_mean_M0p1", "map_mean_M0p9"), ["Single photon (gun)", r"$m_a = 0.1$ GeV (signal)", r"$m_a = 0.9$ GeV (signal)"])
        + note(r"Average of the clusters with 30--60 GeV, each normalized to its own energy.",
               r"The opening angle is about $2m_a/E$: 0.3 crystals at 0.1 GeV and 2.6 crystals at 0.9 GeV, for $E = 40$ GeV."))
k.frame("Training sample: a dedicated gun with continuous mass", items(
    r"\textbf{Generator}: Pythia8 particle gun, 4 objects per event, at least $\Delta R = 0.8$ apart: 80\% $a\to\gamma\gamma$ and 20\% single photons.",
    r"\textbf{Flat distributions}: $m_a = 0$--$1.5$ GeV, $p_T = 10$--$100$ GeV, $|\eta| < 1.44$. The signal at 0.1--0.9 GeV is then away from the edges of the training range.",
    r"\textbf{Simulation}: the same chain as the central 2024 signal: GEN-SIM, premixed pileup, HLT, RECO in CMSSW 14\_0\_21, MiniAODv6 in 15\_0\_4.",
    r"\textbf{Size}: 2500 jobs with 250 events, 625k events, 2.0M $a\to\gamma\gamma$ and 0.5M single photons.",
    r"\textbf{Why not the $H\to Za$ samples}: they have only a few fixed masses. A continuous mass gives the network no preferred values."))
k.frame("Training technique (1): input and labels", items(
    r"\textbf{Input}: $30\times30$ crystal image of the cluster, normalized to unit sum, and the cluster $\eta$.",
    r"\textbf{Network}: 4 convolution layers, 2 max-pooling steps, 3 dense layers, as in EXO-22-022. The output is $m/E$.",
    r"\textbf{Clean labels}: only clusters with more than 90\% of the generated energy. This keeps 67\% of the $a$ and 87\% of the single photons, and removes clusters with one photon labeled with the full $m_a$.",
    r"\textbf{Sets}, split by file: 1.20M clusters for training (0.23M single photons), 0.15M for validation, and a separate test set."))
k.frame("Training technique (2): single photons with negative mass", items(
    r"\textbf{Problem}: a mass that cannot go below 0 is pushed up near 0, so single photons and 0.1 GeV signals pile up at a false positive mass.",
    r"\textbf{Domain continuation} (arXiv:2204.12313): each single photon gets a random target between $-0.3$ and $0$ GeV, with the same density per GeV as $a\to\gamma\gamma$ just above 0.",
    r"\textbf{Linear output}: v4 predicted $\log(m/E)$, which is always positive. v8b predicts $m/E$ directly.",
    r"\textbf{Loss}: mean absolute error. It follows the median, while the squared error of v4 follows the mean and shifts the peak.",
    r"\textbf{Use}: clusters with $m < 0$ are dropped. Adam, learning rate $10^{-3}$, stopped after 30 epochs without improvement (epoch 137)."))
k.frame("How the models are compared", items(
    r"\textbf{Mass plots}: $H\to Za$ signal simulation, the same validation clusters for all models. v8b was not trained on this sample; v4 was trained on its training part.",
    r"\textbf{Limit of this sample}: clusters are matched to the generated $a$, and very low or high $m/E$ is not included.",
    r"\textbf{$S/\sqrt{B}$}: signal from the gun test set ($p_T$ 15--70 GeV), background from 2024 DY and $Z\gamma$ simulation after the merged preselection, in the shortest mass window that holds 50\% of the signal.",
    r"\textbf{No classifier}, as in the planned preselection, unless stated otherwise.",
    r"\textbf{Shaded area}: $m < 0$, dropped in the analysis.",
    r"These numbers compare models. They are not expected limits, and data are not used."))
k.frame("Single photons: the v8b mass peaks at 0", k.row(p("photon_gun", "photon_dyg"), ["Single-photon gun, test set", r"Prompt photons in 2024 $Z\gamma$ simulation"])
        + note(rf"v8b gives $m < 0$ (shaded, dropped) for {pc(P['v8b|gun']['neg'])} of the gun photons and {pc(P['v8b|dyg']['neg'])} of the prompt photons in $Z\gamma$.",
               rf"Median in $Z\gamma$: EXO-22-022 {P['old|dyg']['median']:.2f} GeV, v4 {P['v4|dyg']['median']:.2f} GeV, v8b {P['v8b|dyg']['median']:.2f} GeV. The logarithmic output of v4 cannot reach 0."))
k.frame(r"Without a classifier, v8b peaks follow $m_a$", k.row(p("all_old_pre", "all_v4_pre", "all_v8b_pre"), ["EXO-22-022", "v4", "v8b"])
        + note(r"Many of the entries near 0 at high $m_a$ are clusters with only one of the two photons."))
for g in ((1, 2, 3), (4, 5, 6), (7, 8, 9)):
    k.frame(f"Same clusters, three models, no classifier: 0.{g[0]}--0.{g[2]} GeV", k.row(p(*(f"M0p{i}_pre" for i in g)), [f"0.{i} GeV" for i in g])
            + note(rf"Dashed line: generated $m_a$. v8b drops {prng(lambda i: 1 - q('v8b', i)['kept'], g)} of these clusters because $m < 0$ (shaded)."))
k.frame(r"Peak position without a classifier", k.row(p("peak_pre", "within20_pre"), ["Peak position", r"Fraction within $\pm20\%$"])
        + note(r"Peak errors are from bootstrap. The peak of v4 jumps to the low-mass clusters above 0.5 GeV.",
               r"All fractions stay near 40\% partly because one third of the clusters hold less than 90\% of the energy of the $a$. The regression alone cannot recover the missing photon."))
k.frame("Adding back the photon that is missing from the cluster", k.row(p("pf_M0p5", "pf_M0p7", "pf_M0p9"), ["0.5 GeV", "0.7 GeV", "0.9 GeV"])
        + note(r"MiniAOD keeps only part of the ECAL crystals, so the softer photon can be missing. Its particle-flow (PF) photon is still stored.",
               r"PF photons with $p_T > 2$ GeV within $\Delta R < 0.15$ of the cluster are added, if their crystals are not in the cluster.",
               rf"Within $\pm20\%$, before $\to$ after: 0.5 GeV {pc(gun('v8b', 5, 'f20'))} $\to$ {pc(gun('v8b_pf', 5, 'f20'))}, 0.7 GeV {pc(gun('v8b', 7, 'f20'))} $\to$ {pc(gun('v8b_pf', 7, 'f20'))}, 0.9 GeV {pc(gun('v8b', 9, 'f20'))} $\to$ {pc(gun('v8b_pf', 9, 'f20'))}."))
k.frame(r"$S/\sqrt{B}$: without a classifier, v8b needs the PF photons at 0.9 GeV", k.row(p("sb_pre", "sb_clf"), ["No classifier (planned preselection)", r"Diphoton score $> 0.5$"])
        + note(rf"0.9 GeV, no classifier: v8b {sb('v8b', 9):.2f} $\to$ {sb('v8b_pf', 9):.2f} with PF photons. EXO-22-022 is very poor there, so this ratio overstates the gain.",
               rf"At 0.1--0.2 GeV without a classifier v4 is better than v8b: {sb('v4', 1):.2f} and {sb('v4', 2):.2f} against {sb('v8b', 1):.2f} and {sb('v8b', 2):.2f}, no PF photons.",
               r"Errors are from the background statistics of each model only."))
t = [r"  \centering\footnotesize", r"  \begin{tabular}{c|ccc|ccc|ccc}", r"  \toprule",
     r"  $m_a$ & \multicolumn{3}{c|}{Peak / $m_a$} & \multicolumn{3}{c|}{Within $\pm20\%$} & \multicolumn{3}{c}{Below $0.5\,m_a$} \\",
     r"  {[GeV]}" + r" & EXO & v4 & v8b" * 3 + r" \\", r"  \midrule"]
V = ("old", "v4", "v8b")
for i in ALL:
    t.append(f"  0.{i} & " + " & ".join([f"{q(v, i)['peak']:.2f}" for v in V] + [pc(q(v, i)["f20"]) for v in V] + [pc(q(v, i)["low"]) for v in V]) + r" \\")
k.frame("Numbers without a classifier", t + [r"  \bottomrule", r"  \end{tabular}"]
        + note(r"Cluster only, no PF photons added. EXO: EXO-22-022 model. ``Below $0.5\,m_a$'' does not include the v8b clusters with $m < 0$."))
k.frame("Next step", items(
    r"\textbf{Done}: v8b is in the MLNanoAOD producer. The cluster $\eta$ is corrected (it used $|z|$ and shifted with the vertex). The output agrees with the offline code to $10^{-5}$.",
    r"\textbf{Running}: small MLNanoAOD test with signal at 0.2 GeV, the gun and DY.",
    r"\textbf{To decide}: add the PF photons in the producer.",
    r"\textbf{After that}: data and background production, and the merged preselection."))
k.frame("Backup: with the classifier", k.row(p("all_old_clf", "all_v4_clf", "all_v8b_clf"), ["EXO-22-022", "v4", "v8b"])
        + note(rf"Diphoton score $> 0.5$ removes most one-photon clusters, but keeps only {pc(q('v8b', 1, 'clf')['n'] / q('v8b', 1)['n'])} of these clusters at 0.1 GeV and {pc(q('v8b', 9, 'clf')['n'] / q('v8b', 9)['n'])} at 0.9 GeV."))
for g in ((1, 2, 3), (4, 5, 6), (7, 8, 9)):
    k.frame(f"Backup: classifier applied, 0.{g[0]}--0.{g[2]} GeV", k.row(p(*(f"M0p{i}_clf" for i in g)), [f"0.{i} GeV" for i in g]))
k.write()
for _ in range(2):
    r = subprocess.run(["/usr/bin/pdflatex", "-interaction=nonstopmode", k.tex_path.name], cwd=k.tex_path.parent,
                       env={"PATH": "/usr/bin:/bin", "HOME": "/tmp"}, capture_output=True, text=True, errors="replace")
print("rc", r.returncode, k.tex_path.with_suffix(".pdf"))
for e in ("aux", "nav", "out", "snm", "toc"):
    k.tex_path.with_suffix("." + e).unlink(missing_ok=True)
