#!/usr/bin/env python3
"""Run one HiggsDNA job locally on one NanoAOD file, with the merged or the resolved tagger.

    python3 scripts/test_merged_job.py merged|resolved <tag> <nano file> <out dir> [year] [--ml-dir D --map M --base CFG --syst]
Used to compare the merged selection with the resolved one on the same events.
"""
import argparse
import json
import os

os.environ.setdefault("HIGGSDNA_LOG_LEVEL", "INFO")
ap = argparse.ArgumentParser()
for x in ("tagger", "tag", "file", "out"):
    ap.add_argument(x)
ap.add_argument("year", nargs="?", default="2024")
for x in ("ml-dir", "map", "base"):
    ap.add_argument("--" + x)
ap.add_argument("--syst", action="store_true")
a = ap.parse_args()
kind = "data" if a.tag.startswith("Data") else "bkgmc" if not a.tag.startswith("mA") else "signal"
c = json.load(open(a.base or f"metadata/za_{'merged_' if a.tagger == 'merged' else ''}{kind}_{'run2' if a.year < '2020' else 'run3'}.json"))
name = f"{a.tag}_{a.year}"
os.makedirs(a.out, exist_ok=True)
for t in c["tag_sequence"]:
    t["kwargs"].update(is_data=kind == "data", year=a.year)
lumi = 109.82
c.update(job_id=1, name=name + "_1", dir=a.out, output_dir=a.out, output_name="output_job_1", summary_file=os.path.join(a.out, "summary_job1.json"), files=[a.file],
         sample=dict(name=name, process=a.tag, year=a.year, is_data=kind == "data", bf=1.0, xs=0.1, lumi=lumi, norm_factor=0.1, files=None, fpo=None, process_id=1),
         log_level="INFO", with_skimmed=False)
if not a.syst:
    c["systematics"]["independent_collections"] = {}
if a.tagger == "merged":  # Run 2 has no merged config yet: use the resolved one with the merged tagger
    for t in c["tag_sequence"]:
        t.update(module_name="higgs_dna.taggers.za_tagger_merged")
if a.ml_dir:
    c.update(mlphoton_friend=True, mlphoton_parent_map=a.map, mlphoton_dir=a.ml_dir, mlphoton_tag=a.tag)
from higgs_dna.analysis import run_analysis  # noqa: E402
run_analysis(c)
print("JOB_DONE", os.listdir(a.out))
