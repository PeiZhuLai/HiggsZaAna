import json
import awkward
import numpy

from correctionlib import _core

import logging
logger = logging.getLogger(__name__)

from higgs_dna.utils import awkward_utils, misc_utils

PU_REWEIGHTING_FILE = {
    "2016preVFP" : "jsonpog-integration/POG/LUM/2016preVFP_UL/puWeights.json",
    "2016postVFP" : "jsonpog-integration/POG/LUM/2016postVFP_UL/puWeights.json",
    "2017" : "jsonpog-integration/POG/LUM/2017_UL/puWeights.json",
    "2018" : "jsonpog-integration/POG/LUM/2018_UL/puWeights.json",
    "2022preEE" : "jsonpog-integration/POG/LUM/2022_Summer22/puWeights.json",
    "2022postEE" : "jsonpog-integration/POG/LUM/2022_Summer22EE/puWeights.json",
    "2023preBPix" : "jsonpog-integration/POG/LUM/2023_Summer23/puWeights.json",
    "2023postBPix" : "jsonpog-integration/POG/LUM/2023_Summer23BPix/puWeights.json",
    "2024" : "higgs_dna/systematics/data/2024_UL/puWeights_BCDEFGHI.json",
    # same payloads as HZgamma; both reweight the 2024 (Summer24) MC used for these eras
    "2025" : "higgs_dna/systematics/data/2025_UL/puWeights_2025pp_Golden_Summer24_25ns_69200ub.json",
    "2026" : "higgs_dna/systematics/data/2026_UL/puWeights_2026BD_Golden_Summer24_25ns_69200ub.json",
}

PU_CAMPAIGN = {
    "2016preVFP" : "Collisions16_UltraLegacy_goldenJSON",
    "2016postVFP" : "Collisions16_UltraLegacy_goldenJSON",
    "2017" : "Collisions17_UltraLegacy_goldenJSON",
    "2018" : "Collisions18_UltraLegacy_goldenJSON",
    "2022preEE" : "Collisions2022_355100_357900_eraBCD_GoldenJson",
    "2022postEE" : "Collisions2022_359022_362760_eraEFG_GoldenJson",
    "2023preBPix" : "Collisions2023_366403_369802_eraBC_GoldenJson",
    "2023postBPix" : "Collisions2023_369803_370790_eraD_GoldenJson",
    "2024" : "Collisions24_BCDEFGHI_goldenJSON",
    "2025" : "Collisions25_goldenJSON",
    "2026" : "Collisions26_goldenJSON",
}

# Pileup profile of the MC. The weights above are data / MC of the same year; for MC of another year (samples that
# exist on disk for one year only) they are multiplied by MC(year) / MC(year of the sample).
MC_PROFILE = {"2016preVFP": "2016", "2016postVFP": "2016", "2022preEE": "2022", "2022postEE": "2022", "2025": "2024", "2026": "2024"}
CAMPAIGNS = [  # in the NanoAOD file name -> profile
    ("Summer20UL16", "2016"), ("Summer20UL17", "2017"), ("Summer20UL18", "2018"), ("Summer22", "2022"),
    ("Summer23BPix", "2023postBPix"), ("Summer23", "2023preBPix"), ("Summer24", "2024"),
]
PROFILE_NAMES = ["2016", "2017", "2018", "2022", "2023preBPix", "2023postBPix", "2024"]


def mc_profile_index(file_name):
    """Index in PROFILE_NAMES of the pileup profile of an MC file; -1 if the campaign is not in the name (taken as the MC of the year)."""
    for tag, profile in CAMPAIGNS:
        if tag in file_name:
            return PROFILE_NAMES.index(profile)
    return -1


def mc_profile_ratio(num_true_interactions, year, source):
    """MC profile of the year / MC profile of the sample; 1 for MC of the same year."""
    ratio = numpy.ones(len(num_true_interactions))
    target = MC_PROFILE.get(year, year)
    others = [i for i in numpy.unique(source) if i >= 0 and PROFILE_NAMES[int(i)] != target]
    if others:
        with open(misc_utils.expand_path("higgs_dna/systematics/data/mc_pileup_profiles.json")) as f:
            profiles = {k: numpy.array(v) for k, v in json.load(f)["profiles"].items()}
        n = numpy.clip(num_true_interactions.astype(int), 0, len(profiles[target]) - 1)
        for i in others:
            old = profiles[PROFILE_NAMES[int(i)]][n]
            ratio = numpy.where(source == i, numpy.divide(profiles[target][n], old, out=numpy.zeros(len(n)), where=old > 0), ratio)
    return ratio


def pu_reweight_sf(events, year, central_only):
    """
    See:
        - https://cms-nanoaod-integration.web.cern.ch/commonJSONSFs/LUMI_puWeights_Run2_UL/LUMI_puWeights_2017_UL.html
    """

    required_fields = ["Pileup_nTrueInt"]
    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(PU_REWEIGHTING_FILE[year]))

    num_true_interactions = awkward.to_numpy(events.Pileup_nTrueInt).astype(float)

    source = awkward.to_numpy(events.mcPileupProfile) if "mcPileupProfile" in events.fields else numpy.full(len(num_true_interactions), -1)
    ratio = mc_profile_ratio(num_true_interactions, year, source)

    # Calculate SF and syst
    variations = {}

    variations["central"] = awkward.from_numpy(evaluator[PU_CAMPAIGN[year]].evalv(
            num_true_interactions,
            "nominal"
    ) * ratio)

    if not central_only:
        for var in ["up", "down"]:
            variations[var] = awkward.from_numpy(evaluator[PU_CAMPAIGN[year]].evalv(
                    num_true_interactions,
                    var
            ) * ratio)

    # Cap variations at 10 to avoid extremely large weights
    for key in variations:
        variations[key] = awkward.where(variations[key] > 10, 10, variations[key])

    return variations
