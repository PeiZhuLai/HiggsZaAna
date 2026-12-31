#!/usr/bin/env python3
"""Slides on the merged-photon mass reconstruction (2024 signal, m_a = 0.1-0.9 GeV).

Input : <plot-dir>/*.pdf, summary.txt (plot_mlphoton_mass_preselection.py) and
        lowmass_origin.json (check_mlphoton_lowmass_origin.py); all numbers are read from these.
Output: <plot-dir>/slides/merged_photon_mass.{tex,pdf}
"""
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3/plot/scripts")
from build_slides import Deck  # noqa: E402

D = Path(sys.argv[1] if len(sys.argv) > 1 else "/eos/home-p/pelai/HZa_merged/output_plots/MLPhoton_mass_preselection")
R = {}
for ln in (D / "summary.txt").read_text().splitlines()[1:]:
    v, m, s, n, med, r, se, f, far = ln.split()
    R[v, round(float(m) * 10), s] = dict(n=int(n), r=float(r), f=float(f), far=float(far))
O = json.load(open(D / "lowmass_origin.json"))
low = lambda v, i: O[f"{v}_0.{i}"]["low"]["n"] / O[f"{v}_0.{i}"]["n"]
one = lambda v, i, k: 100 * O[f"{v}_0.{i}"][k]["one_photon"]
win = lambda v, i, s: R[v, i, s]["n"] * R[v, i, s]["f"] / 1000
pc = lambda x: f"{100 * x:.0f}\\%"

k = Deck(D / "slides" / "merged_photon_mass.tex", "Merged-photon mass reconstruction", 3, 5.2)
k.preamble()
p = lambda *n: [D / f"{x}.pdf" for x in n]
items = lambda *t: [r"  \small\begin{itemize}\setlength{\itemsep}{5pt}"] + [r"    \item " + x for x in t] + [r"  \end{itemize}"]
note = lambda *t: [r"  \par\vspace{4pt}\footnotesize\raggedright"] + [r"  \textbullet\ " + x + r"\par" for x in t]

k.frame(r"Merged-photon mass can be reconstructed from 0.2 GeV, not at 0.1 GeV", items(
    r"\textbf{Question}: before fixing the merged-photon preselection, how well is $m_\Gamma$ reconstructed for $m_a = 0.1$--$0.9$ GeV?",
    r"\textbf{0.1 GeV}: both models give a median of about 0.2 GeV, so 0.1 and 0.2 GeV cannot be separated by mass.",
    r"\textbf{0.2--0.6 GeV}: a peak close to $m_a$, with a low-mass tail that grows with $m_a$.",
    rf"\textbf{{0.7--0.9 GeV}}: a peak near $m_a$, but {pc(low('old', 7))}--{pc(low('old', 9))} (EXO-22-022 model) and {pc(low('v4cur', 7))}--{pc(low('v4cur', 9))} (retrained model) of the events fall below $0.5\,m_a$ without the classifier.",
    r"\textbf{Proposal}: keep the preselection as resolved photon ID plus a window on $m_\Gamma$. The low-mass events fail the window, so they cost efficiency but do not enter the signal region."))
k.frame("What is compared", items(
    r"\textbf{Sample}: 2024 signal $H\to Za$, $a\to\gamma\gamma$, $Z\to\ell\ell$; $m_a = 0.1$--$0.9$ GeV.",
    r"\textbf{Models} (mass regression and classifier): EXO-22-022, now in the analysis, and our retrained version (v4).",
    r"\textbf{No classifier} (new preselection): trigger, $Z\to\ell\ell$, lepton $p_T$, at least one photon passing the resolved photon ID, $100 < m_{\ell\ell\Gamma} < 180$ GeV.",
    r"\textbf{Classifier} (current selection): diphoton score $> 0.5$, no resolved photon ID.",
    r"The two selections are not nested, and each model picks its own leading cluster, so the event counts also differ.",
    r"Signal simulation only. Data and simulation have not been compared yet."))
k.frame("Without the classifier, a second peak appears near 0.1--0.2 GeV for high $m_a$",
        k.row(p("all_old_pre", "all_v4cur_pre"), ["EXO-22-022 model", "Retrained model"])
        + note(r"The second peak is at the same place for all $m_a$ and overlaps the 0.1--0.2 GeV signals."))
k.frame("Median response is near 1 from 0.2 to 0.5 GeV and drops above",
        k.row(p("summary_old", "summary_v4cur"), ["EXO-22-022 model (vertical axis up to 16)", "Retrained model (vertical axis up to 6)"])
        + note(r"The drop of the red points comes mainly from the low-mass events. The main peak stays at $m_a$ for the EXO-22-022 model and is about 10\% low for the retrained model."))
t = [r"  \centering\footnotesize", r"  \begin{tabular}{c|cc|cc|cc}", r"  \toprule",
     r"  $m_a$ & \multicolumn{2}{c|}{Median / $m_a$} & \multicolumn{2}{c|}{Within $\pm20\%$} & \multicolumn{2}{c}{Below $0.5\,m_a$} \\",
     r"  {[GeV]} & EXO-22-022 & Retrained & EXO-22-022 & Retrained & EXO-22-022 & Retrained \\", r"  \midrule"]
for i in range(1, 10):
    a, b = R["old", i, "pre"], R["v4cur", i, "pre"]
    t.append(rf"  0.{i} & {a['r']:.2f} & {b['r']:.2f} & {pc(a['f'])} & {pc(b['f'])} & {pc(low('old', i))} & {pc(low('v4cur', i))} \\")
k.frame("Retrained model is better at 0.2--0.4 GeV, EXO-22-022 model at 0.6--0.9 GeV",
        t + [r"  \bottomrule", r"  \end{tabular}"] + note(r"No classifier. ``Better'' refers to the fraction within $\pm20\%$. Fractions are relative to all events passing the preselection."))
k.frame("At 0.1 GeV both models reconstruct about 0.2 GeV",
        k.row(p("M0p1_old", "M0p1_v4cur", "M0p2_v4cur"), ["0.1 GeV, EXO-22-022 model", "0.1 GeV, retrained model", "0.2 GeV, retrained model"])
        + note(r"The two photons are typically less than one crystal apart. $m_\Gamma$ is only a weak selection at 0.1 GeV."))
k.frame("Low-mass events: often only one of the two photons is in the cluster",
        k.row(p("M0p5_old", "M0p7_old", "M0p9_old"), ["0.5 GeV", "0.7 GeV", "0.9 GeV"])
        + note(rf"EXO-22-022 model. $\Delta R_{{\gamma\gamma}} > 0.05$ for {pc(R['old', 5, 'pre']['far'])}, {pc(R['old', 7, 'pre']['far'])} and {pc(R['old', 9, 'pre']['far'])} of the events at 0.5, 0.7 and 0.9 GeV.",
               rf"At 0.9 GeV the cluster matches a single generated photon in {one('old', 9, 'low'):.0f}\% of the events below $0.5\,m_a$, against {one('old', 9, 'peak'):.0f}\% in the peak.",
               r"The remaining low-mass events are not explained by this match."))
k.frame("Classifier selection has a much smaller low-mass peak",
        k.row(p("all_old_clf", "all_v4cur_clf"), ["EXO-22-022 model", "Retrained model"])
        + note(rf"Median / $m_a$ at 0.9 GeV, no classifier $\to$ classifier: EXO-22-022 {R['old', 9, 'pre']['r']:.2f} $\to$ {R['old', 9, 'clf']['r']:.2f}; retrained {R['v4cur', 9, 'pre']['r']:.2f} $\to$ {R['v4cur', 9, 'clf']['r']:.2f}.",
               rf"Signal within $\pm20\%$ at 0.9 GeV: EXO-22-022 {win('old', 9, 'pre'):.1f}k $\to$ {win('old', 9, 'clf'):.1f}k events; retrained {win('v4cur', 9, 'pre'):.1f}k $\to$ {win('v4cur', 9, 'clf'):.1f}k.",
               r"A fixed score cut also moves the background turn-on in $m_{\ell\ell\Gamma}$ up, which is why it is not in the new preselection."))
k.frame("Open points and next step", items(
    r"\textbf{Model choice}: signal alone does not decide it. The retrained model has no data or background samples yet.",
    r"\textbf{Data / simulation}: scale and resolution of $m_\Gamma$ are not measured. $\eta\to\gamma\gamma$ gives a clear peak in data, but the simulated sample is too small.",
    r"\textbf{0.1 GeV}: the sensitivity has to come from the event-level BDT, not from $m_\Gamma$.",
    r"\textbf{Next}: estimate and test the production of 2024 data and background with the retrained model."))
for v, lab in (("old", "EXO-22-022 model"), ("v4cur", "retrained model")):
    for g in ((1, 2, 3), (4, 5, 6), (7, 8, 9)):
        k.frame(f"Backup: {lab}, no classifier, 0.{g[0]}--0.{g[2]} GeV",
                k.row(p(*(f"M0p{i}_{v}" for i in g)), [f"0.{i} GeV" for i in g]))
k.write()
for _ in range(2):
    r = subprocess.run(["/usr/bin/pdflatex", "-interaction=nonstopmode", k.tex_path.name], cwd=k.tex_path.parent,
                       env={"PATH": "/usr/bin:/bin", "HOME": "/tmp"}, capture_output=True, text=True, errors="replace")
print("rc", r.returncode, k.tex_path.with_suffix(".pdf"))
