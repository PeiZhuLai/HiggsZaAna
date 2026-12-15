"""Event weight of the simulated samples, built at the p2root step.

HiggsDNA (Task.merge_outputs) writes two central weights per event:
    weight_central_no_lumi = xs * 1000 / sum(genWeight) * genWeight * (product of every weight_<name>_central factor)
    weight_central         = weight_central_no_lumi * LUMI[era]
The luminosity used to be taken from weight_central, i.e. fixed when the parquet was merged. It is now applied here,
from the single luminosity table of the analyses (HZgamma metaconditions constants.py), so that a change of the
luminosity only needs a new p2root step.

The unmatched-lepton factors (1 - eff_data) / (1 - eff_MC), weight_*_nomatch_*_central, are divided out: both leptons of
the Z candidate are required to be selected, so a gen lepton without a reconstructed partner does not describe a
selection inefficiency of these events (L3 review of AN v10, L589). The factors stay in the tree as separate branches.

The weight written to the trees is therefore
    weight = weight_central_no_lumi / prod(nomatch factors) * LUMI[era]
and weight_no_lumi is the same without LUMI. Data (no weight_central_no_lumi column) keep weight_central.
The luminosity used at the merge is read back from the parquet, weight_central / weight_central_no_lumi, which must be one
constant per file (else the file is inconsistent and the conversion stops). If it differs from LUMI[era] of the table, a
warning gives both values and the table value is used: this is how a luminosity update reaches the trees without a new
HiggsDNA merge. The conversion also stops if the era cannot be told from the path or is not in the table.
"""
import ast
import os
import re

import numpy as np

LUMI_CONSTANTS = os.environ.get(
    "HZA_LUMI_CONSTANTS",
    "/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3/higgs_dna/metaconditions/corrections/constants.py")
NOMATCH_FACTORS = (
    "weight_electron_wplid_sf_nomatch_SelectedGenNoRecoElectron_central",
    "weight_muon_looseid_sf_nomatch_SelectedGenNoRecoMuon_central",
)
ERAS = ("2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024")


def load_lumi(path=LUMI_CONSTANTS):
    """LUMI dict [fb^-1] of constants.py, parsed (not imported: the file has unhashable set keys elsewhere)."""
    tree = ast.parse(open(path).read())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "LUMI" for t in node.targets):
            return ast.literal_eval(node.value)
    raise RuntimeError("no LUMI assignment in %s" % path)


def era_of(input_path):
    """Era from the parquet directory name, <sample>_<era>/merged_<corr>.parquet."""
    d = os.path.basename(os.path.dirname(os.path.abspath(input_path)))
    hits = [e for e in ERAS if re.search(r"_%s$" % e, d)]
    if len(hits) != 1:
        raise RuntimeError("cannot tell the era of %s (directory %s)" % (input_path, d))
    return hits[0]


def mc_weights(data, input_path, lumi_table=None):
    """Return (weight, weight_no_lumi, info) for a simulated sample, or None for data."""
    if "weight_central_no_lumi" not in data.columns:
        return None
    era = era_of(input_path)
    table = lumi_table or load_lumi()
    if era not in table:
        raise RuntimeError("era %s of %s is not in the luminosity table %s" % (era, input_path, LUMI_CONSTANTS))
    lumi = table[era]
    no_lumi = data["weight_central_no_lumi"].to_numpy(dtype=float)
    old = data["weight_central"].to_numpy(dtype=float)
    nz = no_lumi != 0
    merge_lumi = float(np.median(old[nz] / no_lumi[nz])) if np.any(nz) else lumi
    if not np.allclose(no_lumi * merge_lumi, old, rtol=1e-6, atol=0.0):
        raise RuntimeError("weight_central / weight_central_no_lumi is not one constant in %s: inconsistent file" % input_path)
    if not np.isclose(merge_lumi, lumi, rtol=1e-6):
        print("WARNING: %s was merged with LUMI = %.6g fb-1 for %s; the table now gives %.6g fb-1, which is applied"
              % (input_path, merge_lumi, era, lumi))
    factors = [c for c in NOMATCH_FACTORS if c in data.columns]
    nomatch = np.ones(len(data))
    for c in factors:
        f = data[c].to_numpy(dtype=float)
        if np.any(f <= 0) or not np.all(np.isfinite(f)):
            raise RuntimeError("non-positive or non-finite %s in %s" % (c, input_path))
        nomatch *= f
    w_no_lumi = no_lumi / nomatch
    info = "era %s, LUMI %.2f fb-1 (merge %.2f), nomatch factors divided out: %s (%.3f%% of events != 1, mean %.5f)" % (
        era, lumi, merge_lumi, ", ".join(factors) or "none", 100.0 * np.mean(np.abs(nomatch - 1) > 1e-12), np.mean(nomatch))
    return w_no_lumi * lumi, w_no_lumi, info
