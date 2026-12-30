import awkward
import numpy
import json

from correctionlib import _core
import correctionlib
# logger = logging.getLogger(__name__)
from higgs_dna.utils.logger_utils import simple_logger
logger = simple_logger(__name__)

from higgs_dna.utils import awkward_utils, misc_utils
from higgs_dna.systematics.utils import systematic_from_bins
from higgs_dna.systematics.MuonScaRe import pt_resol, pt_scale, pt_resol_var, pt_scale_var 

MUON_ID_SF_FILE = {
    "2016" : "higgs_dna/systematics/data/2016postVFP_UL/muid_2016_2016APV.json",
    "2016preVFP" : "higgs_dna/systematics/data/2016preVFP_UL/muid_2016_2016APV.json",
    "2016postVFP" : "higgs_dna/systematics/data/2016postVFP_UL/muid_2016_2016APV.json",
    "2017" : "higgs_dna/systematics/data/2017_UL/muid_2017.json",
    "2018" : "higgs_dna/systematics/data/2018_UL/muid_2018.json",
    "2022preEE" : "higgs_dna/systematics/data/2022preEE_UL/muid_2022.json",
    "2022postEE" : "higgs_dna/systematics/data/2022postEE_UL/muid_2022EE.json",
    "2023preBPix" : "higgs_dna/systematics/data/2023preBPix_UL/hzg_muid_2023_scalefactors.json",
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/hzg_muid_2023BPix_scalefactors.json",
    "2024" : "higgs_dna/systematics/data/2024_UL/hza_muid_2024_scalefactors.json",
    "2025" : "higgs_dna/systematics/data/2025_UL/hza_muid_2025_scalefactors.json"
}

def _eta_axis_is_abs(path, correction="sf_pass"):
    """True if the eta axis of `correction` starts at 0, i.e. the table is binned in |eta|.
    The 2022 muon ID tables are in signed eta, the 2023-2025 ones in |eta|; evaluating an |eta|
    table with signed eta silently puts every eta < 0 muon in the first (|eta| < 0.9) bin."""
    with open(misc_utils.expand_path(path)) as f:
        corr = [c for c in json.load(f)["corrections"] if c["name"] == correction][0]
    data = corr["data"]
    return data["edges"][data["inputs"].index("eta")][0] >= 0


def muon_LooseID_sf(events, year, central_only, input_collection):

    required_fields = [
        (input_collection, "eta"), (input_collection, "pt")
    ]

    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(MUON_ID_SF_FILE[year]))

    # 1. Handle reconstructed muons
    reco_muons = events[input_collection]
    n_reco_muons = awkward.num(reco_muons)
    reco_muons_flattened = awkward.flatten(reco_muons)

    reco_muon_eta = numpy.clip(
        awkward.to_numpy(reco_muons_flattened.eta),
        -2.39999,
        2.39999 # SFs only valid up to eta 2.5
    )
    if _eta_axis_is_abs(MUON_ID_SF_FILE[year]):
        reco_muon_eta = numpy.abs(reco_muon_eta)
    reco_muon_pt = numpy.clip(
        awkward.to_numpy(reco_muons_flattened.pt),
        5.0, # SFs only valid for pT >= 10.0
        499.999 # and pT < 500.
    )

    reco_variations = {}
    sf = evaluator["sf_pass"].evalv(reco_muon_pt, reco_muon_eta)
    reco_variations["central"] = awkward.unflatten(sf, n_reco_muons)

    if not central_only:
        syst = evaluator["unc_pass"].evalv(reco_muon_pt, reco_muon_eta)
        reco_variations["up"] = awkward.unflatten(syst + sf, n_reco_muons)
        reco_variations["down"] = awkward.unflatten(sf - syst, n_reco_muons)

    for var in reco_variations.keys():
        reco_variations[var] = awkward.where(
            (reco_muons.pt < 5.0) | (reco_muons.pt >= 500.0) | (abs(reco_muons.eta) >= 2.4),
            awkward.ones_like(reco_variations[var], dtype=float),
            reco_variations[var]
        )

    return reco_variations


def muon_LooseID_sf_nomatch(events, year, central_only, input_collection):
    required_fields = [
        (input_collection, "eta"), (input_collection, "pt"), (input_collection, "pdgId")
    ]
    missing_fields = awkward_utils.missing_fields(events, required_fields)
    if missing_fields:
        logger.warning(f"Missing fields for muon_LooseID_sf_nomatch: {missing_fields}")
        # return None

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(MUON_ID_SF_FILE[year]))
    unmatched_gen_muons = events[input_collection]
    n_unmatched_gen = awkward.num(unmatched_gen_muons)
    unmatched_gen_flattened = awkward.flatten(unmatched_gen_muons)

    unmatched_variations = {}
    if len(unmatched_gen_flattened) > 0:
        gen_muon_eta = numpy.clip(awkward.to_numpy(unmatched_gen_flattened.eta), -2.39999, 2.39999)
        if _eta_axis_is_abs(MUON_ID_SF_FILE[year], "sf_fail"):
            gen_muon_eta = numpy.abs(gen_muon_eta)
        gen_muon_pt = numpy.clip(awkward.to_numpy(unmatched_gen_flattened.pt), 5.0, 499.999)
        sf = evaluator["sf_fail"].evalv(gen_muon_pt, gen_muon_eta)
        unmatched_variations["central"] = awkward.unflatten(sf, n_unmatched_gen)

        if not central_only:
            syst = evaluator["unc_fail"].evalv(gen_muon_pt, gen_muon_eta)
            unmatched_variations["up"] = awkward.unflatten(syst + sf, n_unmatched_gen)
            unmatched_variations["down"] = awkward.unflatten(sf - syst, n_unmatched_gen)

        for var in unmatched_variations.keys():
            unmatched_variations[var] = awkward.where(
                (unmatched_gen_muons.pt < 5.0) | (unmatched_gen_muons.pt >= 500.0) | (abs(unmatched_gen_muons.eta) >= 2.4),
                awkward.ones_like(unmatched_variations[var], dtype=float),
                unmatched_variations[var]
            )
    else:
        event_counts = awkward.num(events, axis=0)
        dummy_event_structure = awkward.ArrayBuilder()
        for i in range(event_counts):
            dummy_event_structure.begin_list()
            dummy_event_structure.end_list()
        
        dummy_event_structure = dummy_event_structure.snapshot()

        unmatched_variations = { "central": dummy_event_structure }
        if not central_only:
            unmatched_variations["up"] = dummy_event_structure
            unmatched_variations["down"] = dummy_event_structure

    return unmatched_variations


MUON_ISO_SF_FILE = {
    "2016" : ["higgs_dna/systematics/data/2016postVFP_UL/hzg_muiso0p1_2016_efficiencies.json", "higgs_dna/systematics/data/2016postVFP_UL/hzg_muiso0p15_2016_efficiencies.json"],
    "2016preVFP" : ["higgs_dna/systematics/data/2016preVFP_UL/hzg_muiso0p1_2016APV_efficiencies.json", "higgs_dna/systematics/data/2016preVFP_UL/hzg_muiso0p15_2016APV_efficiencies.json"],
    "2016postVFP" : ["higgs_dna/systematics/data/2016postVFP_UL/hzg_muiso0p1_2016_efficiencies.json", "higgs_dna/systematics/data/2016postVFP_UL/hzg_muiso0p15_2016_efficiencies.json"],
    "2017" : ["higgs_dna/systematics/data/2017_UL/hzg_muiso0p1_2017_efficiencies.json", "higgs_dna/systematics/data/2017_UL/hzg_muiso0p15_2017_efficiencies.json"],
    "2018" : ["higgs_dna/systematics/data/2018_UL/hzg_muiso0p1_2018_efficiencies.json", "higgs_dna/systematics/data/2018_UL/hzg_muiso0p15_2018_efficiencies.json"],
    "2022preEE" : ["higgs_dna/systematics/data/2022preEE_UL/hzg_muiso0p1_2022_efficiencies.json", "higgs_dna/systematics/data/2022preEE_UL/hzg_muiso0p15_2022_efficiencies.json"],
    "2022postEE" : ["higgs_dna/systematics/data/2022postEE_UL/hzg_muiso0p1_2022EE_efficiencies.json", "higgs_dna/systematics/data/2022postEE_UL/hzg_muiso0p15_2022EE_efficiencies.json"],
    "2023preBPix" : ["higgs_dna/systematics/data/2023preBPix_UL/hzg_muiso0p1_2023_efficiencies.json", "higgs_dna/systematics/data/2023preBPix_UL/hzg_muiso0p15_2023_efficiencies.json"],
    "2023postBPix" : ["higgs_dna/systematics/data/2023postBPix_UL/hzg_muiso0p1_2023BPix_efficiencies.json", "higgs_dna/systematics/data/2023postBPix_UL/hzg_muiso0p15_2023BPix_efficiencies.json"]
}

def muon_ISO_sf(events, year, central_only, input_collection):
    boundaries = [0.1, 0.15]
    required_fields = [
        (input_collection, "eta"), (input_collection, "pt"), (input_collection, "miniPFRelIso_all")
    ]
    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluators = []
    for file in MUON_ISO_SF_FILE[year]:
        evaluators.append(_core.CorrectionSet.from_file(misc_utils.expand_path(file)))
    
    muons = events[input_collection]
    n_muons = awkward.num(muons)
    muons_flattened = awkward.flatten(muons)

    variations_list = []

    muon_eta = numpy.clip(
        numpy.abs(awkward.to_numpy(muons_flattened.eta)),
        0,
        2.39999 # SFs only valid up to eta 2.4
    )
    muon_pt = numpy.clip(
        awkward.to_numpy(muons_flattened.pt),
        5.0, # SFs only valid for pT >= 10.0
        499.999 # and pT < 500.
    )

    for evaluator in evaluators:
        # Calculate SF and syst
        sub_variations = {}
        sf_data = evaluator["effdata"].evalv(
                muon_pt,
                muon_eta
        )
        sf_mc = evaluator["effmc"].evalv(
                muon_pt,
                muon_eta
        )
        sf = sf_data / sf_mc
        sub_variations["central"] = awkward.unflatten(sf, n_muons)

        if not central_only:
            syst_data = evaluator["systdata"].evalv(
                muon_pt,
                muon_eta
            )
            syst_mc = evaluator["systmc"].evalv(
                muon_pt,
                muon_eta
            )
            syst = sf * numpy.sqrt(
                (syst_data / sf_data)**2 + (syst_mc / sf_mc)**2
            )
            sub_variations["up"] = awkward.unflatten(syst+sf, n_muons)
            sub_variations["down"] = awkward.unflatten(sf-syst, n_muons)

        variations_list.append(sub_variations)

    evaluator = evaluators[1]
    sub_variations = {}
    sf_data = evaluator["effdata"].evalv(
            muon_pt,
            muon_eta
    )
    sf_mc = evaluator["effmc"].evalv(
            muon_pt,
            muon_eta
    )
    sf = (1-sf_data)/(1-sf_mc)
    sub_variations["central"] = awkward.unflatten(sf, n_muons)
    if not central_only:
        syst_data = evaluator["systdata"].evalv(
            muon_pt,
            muon_eta
        )
        syst_mc = evaluator["systmc"].evalv(
            muon_pt,
            muon_eta
        )
        syst = numpy.sqrt((syst_data/(1-sf_mc))**2 + (syst_mc/(1-sf_mc)*sf)**2)
        sub_variations["up"] = awkward.unflatten(syst+sf, n_muons)
        sub_variations["down"] = awkward.unflatten(sf-syst, n_muons)
    variations_list.append(sub_variations)

    variations = {}
    for var in variations_list[0].keys():
        variations[var] = awkward.where(
            (muons.pt < 5.0) | (muons.pt >= 500.0) | (abs(muons.eta) >= 2.4) | (muons.miniPFRelIso_all >= boundaries[-1]),
            awkward.ones_like(variations_list[0][var], dtype=float),
            awkward.where(muons.miniPFRelIso_all < boundaries[0], variations_list[0][var], awkward.where(muons.miniPFRelIso_all > boundaries[1], variations_list[2][var], variations_list[1][var]))
        )
    return variations

# run2: low: pT 8-40 med: pT 40-60 high: P > 50
# run3: high P > 50
MUON_RECO_SF_FILE = {
    "2016preVFP" : ["higgs_dna/systematics/data/2016preVFP_UL/muon_lowpT_recoSF2016preVFP.json", "higgs_dna/systematics/data/2016preVFP_UL/muon_medpT_recoSF2016preVFP.json", "higgs_dna/systematics/data/2016preVFP_UL/muon_highpT_recoSF2016preVFP.json"],
    "2016postVFP" : ["higgs_dna/systematics/data/2016postVFP_UL/muon_lowpT_recoSF2016postVFP.json","higgs_dna/systematics/data/2016postVFP_UL/muon_medpT_recoSF2016postVFP.json","higgs_dna/systematics/data/2016postVFP_UL/muon_highpT_recoSF2016postVFP.json"],
    "2017" : ["higgs_dna/systematics/data/2017_UL/muon_lowpT_recoSF2017.json","higgs_dna/systematics/data/2017_UL/muon_medpT_recoSF2017.json","higgs_dna/systematics/data/2017_UL/muon_highpT_recoSF2017.json"],
    "2018" : ["higgs_dna/systematics/data/2018_UL/muon_lowpT_recoSF2018.json","higgs_dna/systematics/data/2018_UL/muon_medpT_recoSF2018.json","higgs_dna/systematics/data/2018_UL/muon_highpT_recoSF2018.json"],
    "2022preEE" : "higgs_dna/systematics/data/2022preEE_UL/muon_highpT_recoSF2022preEE.json",
    "2022postEE" : "higgs_dna/systematics/data/2022postEE_UL/muon_highpT_recoSF2022postEE.json",
    "2023preBPix" : "higgs_dna/systematics/data/2023preBPix_UL/muon_highpT_recoSF2023preBPix.json",
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/muon_highpT_recoSF2023postBPix.json",
    "2024" : "higgs_dna/systematics/data/2024_UL/muon_highpT_recoSF2024.json"
}

def get_run2_reco_sf_from_json(sf_dict, eta, pt, syst):
    # Find eta bin
    eta_bin = None
    for key in sf_dict["NUM_TrackerMuons_DEN_genTracks"]["abseta_pt"]:
        if "abseta" not in key:
            continue
        eta_range = key.split(":")[1][1:-1].split(",")
        low_eta, high_eta = float(eta_range[0]), float(eta_range[1])
        if low_eta <= abs(eta) < high_eta:
            eta_bin = sf_dict["NUM_TrackerMuons_DEN_genTracks"]["abseta_pt"][key]
            break
    if eta_bin is None:
        return 1.0

    # Find pt bin
    pt_bin = None
    for key in eta_bin:
        if "pt" not in key:
            continue
        pt_range = key.split(":")[1][1:-1].split(",")
        low_pt, high_pt = float(pt_range[0]), float(pt_range[1])
        if low_pt <= pt < high_pt:
            pt_bin = eta_bin[key]
            break
    if pt_bin is None:
        return 1.0

    sf = pt_bin.get("value", 1.0)
    if syst == "central":
        return sf
    
    # For low pT, error is 'error'. For med pT, it's 'stat' and 'syst'.
    err = 0.0
    if "error" in pt_bin: # low pT
        err = pt_bin["error"]
    elif "stat" in pt_bin and "syst" in pt_bin: # med pT
        err = numpy.sqrt(pt_bin["stat"]**2 + pt_bin["syst"]**2)

    if syst == "up":
        return sf + err
    elif syst == "down":
        return sf - err
    
    return sf


def muon_reco_sf(events, year, central_only, input_collection):
    """
    See:
        - https://twiki.cern.ch/twiki/bin/view/CMS/MuonUL2016
        - https://twiki.cern.ch/twiki/bin/view/CMS/MuonUL2017
        - https://twiki.cern.ch/twiki/bin/view/CMS/MuonUL2018
    """
    
    required_fields = [
        (input_collection, "eta"), (input_collection, "pt")
    ]

    missing_fields = awkward_utils.missing_fields(events, required_fields)
    if missing_fields:
        logger.warning("[muon_reco_sf] The events array is missing the following fields: %s." % str(missing_fields))
        if not central_only:
            return {"central" : awkward.ones_like(events.event), "up" : awkward.ones_like(events.event), "down" : awkward.ones_like(events.event)}
        else:
            return {"central" : awkward.ones_like(events.event)}

    muons = events[input_collection]
    n_muons = awkward.num(muons)
    muons_flattened = awkward.flatten(muons)

    is_run2 = not year.startswith(("2022", "2023", "2024", "2025", "2026"))

    if is_run2:
        with open(misc_utils.expand_path(MUON_RECO_SF_FILE[year][0])) as f:
            sf_dict_low = json.load(f)
        with open(misc_utils.expand_path(MUON_RECO_SF_FILE[year][1])) as f:
            sf_dict_med = json.load(f)
        evaluator_high = _core.CorrectionSet.from_file(misc_utils.expand_path(MUON_RECO_SF_FILE[year][2]))
    else:
        evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(MUON_RECO_SF_FILE[year]))

    muon_eta = numpy.clip(
            awkward.to_numpy(muons_flattened.eta),
            -2.3999,
            2.3999
    )

    variations = {}
    var_names = ["central", "up", "down"] if not central_only else ["central"]

    for var in var_names:
        syst = "sf"
        if var == "up":
            syst = "sfup"
        elif var == "down":
            syst = "sfdown"

        if is_run2:
            muon_pt_flattened = awkward.to_numpy(muons_flattened.pt)
            muon_eta_flattened = awkward.to_numpy(muons_flattened.eta)
            
            syst_arg = "central"
            if var == "up":
                syst_arg = "up"
            elif var == "down":
                syst_arg = "down"

            sf_low = numpy.array([get_run2_reco_sf_from_json(sf_dict_low, eta, pt, syst_arg) for eta, pt in zip(muon_eta_flattened, muon_pt_flattened)])
            sf_med = numpy.array([get_run2_reco_sf_from_json(sf_dict_med, eta, pt, syst_arg) for eta, pt in zip(muon_eta_flattened, muon_pt_flattened)])

            muon_p_high = muon_pt_flattened * numpy.cosh(muon_eta_flattened)
            muon_p_high_clipped = numpy.clip(muon_p_high, 50.0, 4999.999)
            muon_eta_abs_high = numpy.clip(numpy.abs(muon_eta_flattened), 0.0, 2.3999)
            
            syst_arg_high = "nominal"
            if var == "up":
                syst_arg_high = "systup"
            elif var == "down":
                syst_arg_high = "systdown"

            sf_high = evaluator_high["NUM_GlobalMuons_DEN_TrackerMuonProbes"].evalv(muon_eta_abs_high, muon_p_high_clipped, syst_arg_high)

            sf = numpy.where(
                    muon_pt_flattened < 40.0,
                    sf_low,
                    numpy.where(
                        muon_pt_flattened < 60.0,
                        sf_med,
                        sf_high
                    )
            )
        else:
            muon_pt_np = awkward.to_numpy(muons_flattened.pt)
            muon_eta_np = awkward.to_numpy(muons_flattened.eta)
            muon_p_np = muon_pt_np * numpy.cosh(muon_eta_np)

            muon_eta_abs = numpy.clip(numpy.abs(muon_eta_np), 0, 2.3999)
            muon_p_clipped = numpy.clip(muon_p_np, 50.0, 4999.999) # SFs are in p, not pt

            syst_arg = syst
            if syst == "sf":
                syst_arg = "nominal"
            elif syst == "sfup":
                syst_arg = "systup"
            elif syst == "sfdown":
                syst_arg = "systdown"
            
            valid_mask = (muon_p_clipped >= 50.0) & (muon_p_clipped < 5000.0) & (muon_eta_abs >= 0.0) & (muon_eta_abs < 2.4)

            # 默认值设为 1.0
            sf = numpy.ones_like(muon_eta_abs)

            # 对合法区域进行计算
            sf[valid_mask] = evaluator["NUM_GlobalMuons_DEN_TrackerMuonProbes"].evalv(
                muon_eta_abs[valid_mask], muon_p_clipped[valid_mask], syst_arg
            )

        variations[var] = awkward.unflatten(sf, n_muons)

    is_run2_pt_low = awkward.ones_like(muons.pt, dtype=bool)
    if is_run2:
        is_run2_pt_low = (muons.pt >= 5.0)
    else:
        is_run2_pt_low = (muons.pt >= 50.0)

    for var in variations.keys():
        variations[var] = awkward.where(
            (is_run2_pt_low) & (muons.pt < 500.0) & (abs(muons.eta) < 2.4),
            variations[var],
            awkward.ones_like(variations[var], dtype=float)
        )

    return variations


ELECTRON_ID_SF_FILE = {
    "2016" : "higgs_dna/systematics/data/2016postVFP_UL/hzg_elid_2016_scalefactors.json",
    "2016preVFP" : "higgs_dna/systematics/data/2016preVFP_UL/hzg_elid_2016APV_scalefactors.json",
    "2016postVFP" : "higgs_dna/systematics/data/2016postVFP_UL/hzg_elid_2016_scalefactors.json",
    "2017" : "higgs_dna/systematics/data/2017_UL/hzg_elid_2017_scalefactors.json",
    "2018" : "higgs_dna/systematics/data/2018_UL/hzg_elid_2018_scalefactors.json",
    "2022preEE" : "higgs_dna/systematics/data/2022preEE_UL/hzg_elid_2022_scalefactors.json",
    "2022postEE" : "higgs_dna/systematics/data/2022postEE_UL/hzg_elid_2022EE_scalefactors.json",
    "2023preBPix" : "higgs_dna/systematics/data/2023preBPix_UL/hzg_elid_2023_scalefactors.json",
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/hzg_elid_2023BPix_scalefactors.json",
    "2024" : "higgs_dna/systematics/data/2024_UL/hza_elid_2024_scalefactors.json",
    "2025" : "higgs_dna/systematics/data/2025_UL/hza_elid_2025_scalefactors.json"
}

ELECTRON_ID_SF_FILE_HOLE = {
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/hzg_elid_2023BPixHole_scalefactors.json"
}

def electron_WPL_sf(events, year, central_only, input_collection):
    """
    See:
        - https://cms-nanoaod-integration.web.cern.ch/commonJSONSFs/EGM_electron_Run2_UL/EGM_electron_2017_UL.html
        - https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/blob/master/examples/electronExample.py
    """

    required_fields = [
        (input_collection, "eta"), (input_collection, "pt")
    ]
    
    # For 2023postBPix, we also need phi to determine which SF file to use
    if year == "2023postBPix":
        required_fields.append((input_collection, "phi"))

    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(ELECTRON_ID_SF_FILE[year]))
    
    # For 2023postBPix, also load the Hole file
    evaluator_hole = None
    if year == "2023postBPix":
        evaluator_hole = _core.CorrectionSet.from_file(misc_utils.expand_path(ELECTRON_ID_SF_FILE_HOLE[year]))

    # 1. Handle reconstructed electrons
    reco_electrons = events[input_collection]
    n_reco_electrons = awkward.num(reco_electrons)
    reco_electrons_flattened = awkward.flatten(reco_electrons)

    reco_ele_eta = numpy.clip(
        awkward.to_numpy(reco_electrons_flattened.eta),
        -2.49999,
        2.49999    )

    reco_ele_pt = numpy.clip(
        awkward.to_numpy(reco_electrons_flattened.pt),
        7.0,        499.999    )
    
    reco_ele_phi = None
    if year == "2023postBPix":
        reco_ele_phi = awkward.to_numpy(reco_electrons_flattened.phi)

    reco_variations = {}
    
    if year == "2023postBPix":
        hole_mask = (reco_ele_eta > -1.566) & (reco_ele_eta < 0) & (reco_ele_phi > -1.2) & (reco_ele_phi < -0.8)
        sf_normal = evaluator["sf_pass"].evalv(reco_ele_pt, reco_ele_eta)
        sf_hole = evaluator_hole["sf_pass"].evalv(reco_ele_pt, reco_ele_eta)
        sf = numpy.where(hole_mask, sf_hole, sf_normal)
        reco_variations["central"] = awkward.unflatten(sf, n_reco_electrons)

        if not central_only:
            syst_normal = evaluator["unc_pass"].evalv(reco_ele_pt, reco_ele_eta)
            syst_hole = evaluator_hole["unc_pass"].evalv(reco_ele_pt, reco_ele_eta)
            syst = numpy.where(hole_mask, syst_hole, syst_normal)
            reco_variations["up"] = awkward.unflatten(syst + sf, n_reco_electrons)
            reco_variations["down"] = awkward.unflatten(sf - syst, n_reco_electrons)
    else:
        sf = evaluator["sf_pass"].evalv(reco_ele_pt, reco_ele_eta)
        reco_variations["central"] = awkward.unflatten(sf, n_reco_electrons)

        if not central_only:
            syst = evaluator["unc_pass"].evalv(reco_ele_pt, reco_ele_eta)
            reco_variations["up"] = awkward.unflatten(syst + sf, n_reco_electrons)
            reco_variations["down"] = awkward.unflatten(sf - syst, n_reco_electrons)

    for var in reco_variations.keys():
        reco_variations[var] = awkward.where(
            (reco_electrons.pt < 7.0) | (reco_electrons.pt >= 500.0) | (abs(reco_electrons.eta) >= 2.5),
            awkward.ones_like(reco_variations[var], dtype=float),
            reco_variations[var]
        )

    return reco_variations


def electron_WPL_sf_nomatch(events, year, central_only, input_collection):
    """
    See:
        - https://cms-nanoaod-integration.web.cern.ch/commonJSONSFs/EGM_electron_Run2_UL/EGM_electron_2017_UL.html
        - https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/blob/master/examples/electronExample.py
    """

    required_fields = [
        (input_collection, "eta"), (input_collection, "pt"), (input_collection, "pdgId")
    ]
    
    # For 2023postBPix, we also need phi to determine which SF file to use
    if year == "2023postBPix":
        required_fields.append((input_collection, "phi"))

    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(ELECTRON_ID_SF_FILE[year]))
    
    # For 2023postBPix, also load the Hole file
    evaluator_hole = None
    if year == "2023postBPix":
        evaluator_hole = _core.CorrectionSet.from_file(misc_utils.expand_path(ELECTRON_ID_SF_FILE_HOLE[year]))

    unmatched_gen_electrons = events[input_collection]
    n_unmatched_gen = awkward.num(unmatched_gen_electrons)
    unmatched_gen_flattened = awkward.flatten(unmatched_gen_electrons)

    unmatched_variations = {}
    if len(unmatched_gen_flattened) > 0:
        gen_ele_eta = numpy.clip(awkward.to_numpy(unmatched_gen_flattened.eta), -2.49999, 2.49999)
        gen_ele_pt = numpy.clip(awkward.to_numpy(unmatched_gen_flattened.pt), 7.0, 499.999)
        
        gen_ele_phi = None
        if year == "2023postBPix":
            gen_ele_phi = awkward.to_numpy(unmatched_gen_flattened.phi)

        if year == "2023postBPix":
            hole_mask = (gen_ele_eta > -1.566) & (gen_ele_eta < 0) & (gen_ele_phi > -1.2) & (gen_ele_phi < -0.8)
            sf_normal = evaluator["sf_fail"].evalv(gen_ele_pt, gen_ele_eta)
            sf_hole = evaluator_hole["sf_fail"].evalv(gen_ele_pt, gen_ele_eta)
            sf = numpy.where(hole_mask, sf_hole, sf_normal)
            unmatched_variations["central"] = awkward.unflatten(sf, n_unmatched_gen)

            if not central_only:
                syst_normal = evaluator["unc_fail"].evalv(gen_ele_pt, gen_ele_eta)
                syst_hole = evaluator_hole["unc_fail"].evalv(gen_ele_pt, gen_ele_eta)
                syst = numpy.where(hole_mask, syst_hole, syst_normal)
                unmatched_variations["up"] = awkward.unflatten(syst + sf, n_unmatched_gen)
                unmatched_variations["down"] = awkward.unflatten(sf - syst, n_unmatched_gen)
        else:
            sf = evaluator["sf_fail"].evalv(gen_ele_pt, gen_ele_eta)
            unmatched_variations["central"] = awkward.unflatten(sf, n_unmatched_gen)

            if not central_only:
                syst = evaluator["unc_fail"].evalv(gen_ele_pt, gen_ele_eta)
                unmatched_variations["up"] = awkward.unflatten(syst + sf, n_unmatched_gen)
                unmatched_variations["down"] = awkward.unflatten(sf - syst, n_unmatched_gen)

        for var in unmatched_variations.keys():
            unmatched_variations[var] = awkward.where(
                (unmatched_gen_electrons.pt < 7.0) | (unmatched_gen_electrons.pt >= 500.0) | (abs(unmatched_gen_electrons.eta) >= 2.5),
                awkward.ones_like(unmatched_variations[var], dtype=float),
                unmatched_variations[var]
            )
    else:
        event_counts = awkward.num(events, axis=0)
        dummy_event_structure = awkward.ArrayBuilder()
        for i in range(event_counts):
            dummy_event_structure.begin_list()
            dummy_event_structure.end_list()
        
        dummy_event_structure = dummy_event_structure.snapshot()

        unmatched_variations = { "central": dummy_event_structure }
        if not central_only:
            unmatched_variations["up"] = dummy_event_structure
            unmatched_variations["down"] = dummy_event_structure

    return unmatched_variations


ELECTRON_ISO_SF_FILE = {
    "2016" : ["higgs_dna/systematics/data/2016postVFP_UL/hzg_eliso0p1_2016_efficiencies.json", "higgs_dna/systematics/data/2016postVFP_UL/hzg_eliso0p15_2016_efficiencies.json"],
    "2016preVFP" : ["higgs_dna/systematics/data/2016preVFP_UL/hzg_eliso0p1_2016APV_efficiencies.json", "higgs_dna/systematics/data/2016preVFP_UL/hzg_eliso0p15_2016APV_efficiencies.json"],
    "2016postVFP" : ["higgs_dna/systematics/data/2016postVFP_UL/hzg_eliso0p1_2016_efficiencies.json", "higgs_dna/systematics/data/2016postVFP_UL/hzg_eliso0p15_2016_efficiencies.json"],
    "2017" : ["higgs_dna/systematics/data/2017_UL/hzg_eliso0p1_2017_efficiencies.json", "higgs_dna/systematics/data/2017_UL/hzg_eliso0p15_2017_efficiencies.json"],
    "2018" : ["higgs_dna/systematics/data/2018_UL/hzg_eliso0p1_2018_efficiencies.json", "higgs_dna/systematics/data/2018_UL/hzg_eliso0p15_2018_efficiencies.json"],
    "2022preEE" : ["higgs_dna/systematics/data/2022preEE_UL/hzg_eliso0p1_2022_efficiencies.json", "higgs_dna/systematics/data/2022preEE_UL/hzg_eliso0p15_2022_efficiencies.json"],
    "2022postEE" : ["higgs_dna/systematics/data/2022postEE_UL/hzg_eliso0p1_2022EE_efficiencies.json", "higgs_dna/systematics/data/2022postEE_UL/hzg_eliso0p15_2022EE_efficiencies.json"],
    "2023preBPix" : ["higgs_dna/systematics/data/2023preBPix_UL/hzg_eliso0p1_2023_efficiencies.json", "higgs_dna/systematics/data/2023preBPix_UL/hzg_eliso0p15_2023_efficiencies.json"],
    "2023postBPix" : ["higgs_dna/systematics/data/2023postBPix_UL/hzg_eliso0p1_2023BPix_efficiencies.json", "higgs_dna/systematics/data/2023postBPix_UL/hzg_eliso0p15_2023BPix_efficiencies.json"],
    "2024" : ["higgs_dna/systematics/data/2024_UL/hza_eliso0p1_2024_efficiencies.json", "higgs_dna/systematics/data/2024_UL/hza_eliso0p15_2024_efficiencies.json"],
    "2025" : ["higgs_dna/systematics/data/2025_UL/hza_eliso0p1_2025_efficiencies.json", "higgs_dna/systematics/data/2025_UL/hza_eliso0p15_2025_efficiencies.json"]
}

ELECTRON_ISO_SF_FILE_HOLE = {
    "2023postBPix" : ["higgs_dna/systematics/data/2023postBPix_UL/hzg_eliso0p1_2023BPixHole_efficiencies.json", "higgs_dna/systematics/data/2023postBPix_UL/hzg_eliso0p15_2023BPixHole_efficiencies.json"]
}

def electron_ISO_sf(events, year, central_only, input_collection):
    """
    See:
        - https://cms-nanoaod-integration.web.cern.ch/commonJSONSFs/EGM_electron_Run2_UL/EGM_electron_2017_UL.html
        - https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/blob/master/examples/electronExample.py
    """

    boundaries = [0.1, 0.15]
    required_fields = [
        (input_collection, "eta"), (input_collection, "pt"), (input_collection, "miniPFRelIso_all")
    ]
    
    # For 2023postBPix, we also need phi to determine which SF file to use
    if year == "2023postBPix":
        required_fields.append((input_collection, "phi"))
        
    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluators = []
    evaluators_hole = []
    
    for file in ELECTRON_ISO_SF_FILE[year]:
        evaluators.append(_core.CorrectionSet.from_file(misc_utils.expand_path(file)))
    
    # For 2023postBPix, also load the Hole files
    if year == "2023postBPix":
        for file in ELECTRON_ISO_SF_FILE_HOLE[year]:
            evaluators_hole.append(_core.CorrectionSet.from_file(misc_utils.expand_path(file)))
    
    electrons = events[input_collection]
    n_electrons = awkward.num(electrons)
    electrons_flattened = awkward.flatten(electrons)

    variations_list = []

    ele_eta = numpy.clip(
        awkward.to_numpy(electrons_flattened.eta),
        -2.49999,
        2.49999 # SFs only valid up to eta 2.5
    )
    ele_pt = numpy.clip(
        awkward.to_numpy(electrons_flattened.pt),
        7.0, # SFs only valid for pT >= 10.0
        499.999 # and pT < 500.
    )
    
    # Get phi for 2023postBPix
    ele_phi = None
    hole_mask = None
    if year == "2023postBPix":
        ele_phi = awkward.to_numpy(electrons_flattened.phi)
        # Hole region: -1.566 < eta < 0 and -1.2 < phi < -0.8
        hole_mask = (ele_eta > -1.566) & (ele_eta < 0) & (ele_phi > -1.2) & (ele_phi < -0.8)

    for i, evaluator in enumerate(evaluators):
        # Calculate SF and syst
        sub_variations = {}
        
        if year == "2023postBPix":
            # For 2023postBPix, combine normal and hole regions
            evaluator_hole = evaluators_hole[i]
            
            # Calculate SF for normal regions
            sf_data_normal = evaluator["effdata"].evalv(ele_pt, ele_eta)
            sf_mc_normal = evaluator["effmc"].evalv(ele_pt, ele_eta)
            sf_normal = sf_data_normal / sf_mc_normal
            
            # Calculate SF for hole regions
            sf_data_hole = evaluator_hole["effdata"].evalv(ele_pt, ele_eta)
            sf_mc_hole = evaluator_hole["effmc"].evalv(ele_pt, ele_eta)
            sf_hole = sf_data_hole / sf_mc_hole
            
            # Combine SFs based on the hole mask
            sf = numpy.where(hole_mask, sf_hole, sf_normal)
            sub_variations["central"] = awkward.unflatten(sf, n_electrons)

            if not central_only:
                # Calculate uncertainties for normal regions
                syst_data_normal = evaluator["systdata"].evalv(ele_pt, ele_eta)
                syst_mc_normal = evaluator["systmc"].evalv(ele_pt, ele_eta)
                syst_normal = sf_normal * numpy.sqrt(
                    (syst_data_normal / sf_data_normal)**2 + (syst_mc_normal / sf_mc_normal)**2
                )
                
                # Calculate uncertainties for hole regions
                syst_data_hole = evaluator_hole["systdata"].evalv(ele_pt, ele_eta)
                syst_mc_hole = evaluator_hole["systmc"].evalv(ele_pt, ele_eta)
                syst_hole = sf_hole * numpy.sqrt(
                    (syst_data_hole / sf_data_hole)**2 + (syst_mc_hole / sf_mc_hole)**2
                )
                
                # Combine uncertainties based on the hole mask
                syst = numpy.where(hole_mask, syst_hole, syst_normal)
                
                sub_variations["up"] = awkward.unflatten(syst+sf, n_electrons)
                sub_variations["down"] = awkward.unflatten(sf-syst, n_electrons)
        else:
            # For other years, use the standard approach
            sf_data = evaluator["effdata"].evalv(
                    ele_pt,
                    ele_eta
            )
            sf_mc = evaluator["effmc"].evalv(
                    ele_pt,
                    ele_eta
            )
            sf = sf_data / sf_mc
            sub_variations["central"] = awkward.unflatten(sf, n_electrons)

            if not central_only:
                syst_data = evaluator["systdata"].evalv(
                    ele_pt,
                    ele_eta
                )
                syst_mc = evaluator["systmc"].evalv(
                    ele_pt,
                    ele_eta
                )
                syst = sf * numpy.sqrt(
                    (syst_data / sf_data)**2 + (syst_mc / sf_mc)**2
                )
                sub_variations["up"] = awkward.unflatten(syst+sf, n_electrons)
                sub_variations["down"] = awkward.unflatten(sf-syst, n_electrons)

        variations_list.append(sub_variations)
    
    # Handle the third evaluator (for isolation > 0.15)
    if year == "2023postBPix":
        evaluator = evaluators[1]
        evaluator_hole = evaluators_hole[1]
        
        sub_variations = {}
        
        # Calculate SF for normal regions
        sf_data_normal = evaluator["effdata"].evalv(ele_pt, ele_eta)
        sf_mc_normal = evaluator["effmc"].evalv(ele_pt, ele_eta)
        sf_normal = (1-sf_data_normal)/(1-sf_mc_normal)
        
        # Calculate SF for hole regions
        sf_data_hole = evaluator_hole["effdata"].evalv(ele_pt, ele_eta)
        sf_mc_hole = evaluator_hole["effmc"].evalv(ele_pt, ele_eta)
        sf_hole = (1-sf_data_hole)/(1-sf_mc_hole)
        
        # Combine SFs based on the hole mask
        sf = numpy.where(hole_mask, sf_hole, sf_normal)
        sub_variations["central"] = awkward.unflatten(sf, n_electrons)

        if not central_only:
            # Calculate uncertainties for normal regions
            syst_data_normal = evaluator["systdata"].evalv(ele_pt, ele_eta)
            syst_mc_normal = evaluator["systmc"].evalv(ele_pt, ele_eta)
            syst_normal = numpy.sqrt((syst_data_normal/(1-sf_mc_normal))**2 + (syst_mc_normal/(1-sf_mc_normal)*sf_normal)**2)
            
            # Calculate uncertainties for hole regions
            syst_data_hole = evaluator["systdata"].evalv(ele_pt, ele_eta)
            syst_mc_hole = evaluator["systmc"].evalv(ele_pt, ele_eta)
            syst_hole = numpy.sqrt((syst_data_hole/(1-sf_mc_hole))**2 + (syst_mc_hole/(1-sf_mc_hole)*sf_hole)**2)
            
            # Combine uncertainties based on the hole mask
            syst = numpy.where(hole_mask, syst_hole, syst_normal)
            
            sub_variations["up"] = awkward.unflatten(syst+sf, n_electrons)
            sub_variations["down"] = awkward.unflatten(sf-syst, n_electrons)
    else:
        evaluator = evaluators[1]
        sub_variations = {}
        sf_data = evaluator["effdata"].evalv(
                ele_pt,
                ele_eta
        )
        sf_mc = evaluator["effmc"].evalv(
                ele_pt,
                ele_eta
        )
        sf = (1-sf_data)/(1-sf_mc)
        sub_variations["central"] = awkward.unflatten(sf, n_electrons)
        if not central_only:
            syst_data = evaluator["systdata"].evalv(
                ele_pt,
                ele_eta
            )
            syst_mc = evaluator["systmc"].evalv(
                ele_pt,
                ele_eta
            )
            syst = numpy.sqrt((syst_data/(1-sf_mc))**2 + (syst_mc/(1-sf_mc)*sf)**2)
            sub_variations["up"] = awkward.unflatten(syst+sf, n_electrons)
            sub_variations["down"] = awkward.unflatten(sf-syst, n_electrons)
            
    variations_list.append(sub_variations)

    variations = {}
    for var in variations_list[0].keys():
        variations[var] = awkward.where(
            (electrons.pt < 7.0) | (electrons.pt >= 500.0) | (abs(electrons.eta) >= 2.5) | (electrons.miniPFRelIso_all >= boundaries[-1]),
            awkward.ones_like(variations_list[0][var], dtype=float),
            awkward.where(electrons.miniPFRelIso_all < boundaries[0], variations_list[0][var], awkward.where(electrons.miniPFRelIso_all > boundaries[1], variations_list[2][var], variations_list[1][var]))
        )

    return variations

ELECTRON_RECO_SF_FILE = {
    "2016" : "higgs_dna/systematics/data/2016preVFP_UL/electron_recoSF2016postVFP.json",
    "2016preVFP" : "higgs_dna/systematics/data/2016preVFP_UL/electron_recoSF2016preVFP.json",
    "2016postVFP" : "higgs_dna/systematics/data/2016postVFP_UL/electron_recoSF2016postVFP.json",
    "2017" : "higgs_dna/systematics/data/2017_UL/electron_recoSF2017.json",
    "2018" : "higgs_dna/systematics/data/2018_UL/electron_recoSF2018.json",
    "2022preEE" : "higgs_dna/systematics/data/2022preEE_UL/electron_recoSF2022.json",
    "2022postEE" : "higgs_dna/systematics/data/2022postEE_UL/electron_recoSF2022EE.json",
    "2023preBPix" : "higgs_dna/systematics/data/2023preBPix_UL/electron_recoSF2023.json",
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/electron_recoSF2023BPix.json",
    # official EGM Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15 electron.json (2025-12-15); the older
    # electron_recoSF2024.json has no RecoBelow20, its Reco20to75/RecoAbove75 values are identical
    "2024" : "higgs_dna/systematics/data/2024_UL/electron_recoSF2024_withBelow20.json"
}

def electron_reco_sf(events, year, central_only, input_collection):
    """
    See:
        - https://cms-nanoaod-integration.web.cern.ch/commonJSONSFs/EGM_electron_Run2_UL/EGM_electron_2017_UL.html
        - https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/blob/master/examples/electronExample.py
    """

    required_fields = [
        (input_collection, "eta"), (input_collection, "pt")
    ]

    missing_fields = awkward_utils.missing_fields(events, required_fields)

    evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(ELECTRON_RECO_SF_FILE[year]))

    electrons = events[input_collection]

    # Flatten electrons then convert to numpy for compatibility with correctionlib
    n_electrons = awkward.num(electrons)
    electrons_flattened = awkward.flatten(electrons)

    ele_eta = numpy.clip(
        awkward.to_numpy(electrons_flattened.eta),
        -2.49999,
        2.49999 # SFs only valid up to eta 2.5
    )

    ele_pt_orig = awkward.to_numpy(electrons_flattened.pt)
    ele_pt = numpy.clip(
        ele_pt_orig,
        10.0, # SFs only valid for pT >= 10.0
        499.999 # and pT < 500.
    )

    # Calculate SF and syst
    variations = {}

    if year == "2024":
        evaluator_name = "Electron-ID-SF"
        year_key = "2024Prompt"
        below20_mask = ele_pt_orig < 20.0
        reco20to75_mask = ele_pt_orig < 75.0

        def _eval_2024_reco(val_type):
            sf_below20 = evaluator[evaluator_name].evalv(
                year_key,
                val_type,
                "RecoBelow20",
                ele_eta,
                numpy.clip(ele_pt_orig, 10.0, 19.999),
            )
            sf_20to75 = evaluator[evaluator_name].evalv(
                year_key,
                val_type,
                "Reco20to75",
                ele_eta,
                numpy.clip(ele_pt_orig, 20.0, 74.999),
            )
            sf_above75 = evaluator[evaluator_name].evalv(
                year_key,
                val_type,
                "RecoAbove75",
                ele_eta,
                numpy.clip(ele_pt_orig, 75.0, 499.999),
            )
            return numpy.where(below20_mask, sf_below20, numpy.where(reco20to75_mask, sf_20to75, sf_above75))

        sf = _eval_2024_reco("sf")
        variations["central"] = awkward.unflatten(sf, n_electrons)

        if not central_only:
            variations["up"] = awkward.unflatten(_eval_2024_reco("sfup"), n_electrons)
            variations["down"] = awkward.unflatten(_eval_2024_reco("sfdown"), n_electrons)
    else:
        sf = evaluator["sf_pass"].evalv(
            ele_pt,
            ele_eta
        )
        variations["central"] = awkward.unflatten(sf, n_electrons)

        if not central_only:
            syst = evaluator["unc_pass"].evalv(
                ele_pt,
                ele_eta
            )
            variations["up"] = awkward.unflatten(syst+sf, n_electrons)
            variations["down"] = awkward.unflatten(sf-syst, n_electrons)

    min_valid_pt = 10.0
    for var in variations.keys():
        # Set SFs = 1 for leptons which are not applicable
        variations[var] = awkward.where(
                (electrons.pt < min_valid_pt) | (electrons.pt >= 500.0) | (abs(electrons.eta) >= 2.5),
                awkward.ones_like(variations[var], dtype=float),
                variations[var]
        )

    return variations

#################################
### Electron Scale and Smear ###
#################################

electron_scale_FILE = {
    "2022preEE" : "jsonpog-integration/POG/EGM/2022_Summer22/electronSS_EtDependent.json",
    "2022postEE" : "jsonpog-integration/POG/EGM/2022_Summer22EE/electronSS_EtDependent.json",
    "2023preBPix" : "jsonpog-integration/POG/EGM/2023_Summer23/electronSS_EtDependent.json",
    "2023postBPix" : "jsonpog-integration/POG/EGM/2023_Summer23BPix/electronSS_EtDependent.json",
    "2024" : "jsonpog-integration/POG/EGM/2024_Summer24/electronSS_EtDependent.json",
    # official EGM payloads (same files n2p and HZgamma use; not yet in jsonpog-integration)
    "2025" : "higgs_dna/systematics/data/2025_UL/electronSS_EtDependent_v1.json",
    "2026" : "higgs_dna/systematics/data/2026_UL/electronSS_EtDependent_2026.json",
}

# eras whose payload has the 2024 layout (compound "Scale" + EGMSmearAndSyst_ElePT_<era>)
ELECTRON_SS_2024_LAYOUT = ("2024", "2025", "2026")

electron_smear_names = {
    "2022preEE" : "EGMSmearAndSyst_ElePTsplit_2022preEE",
    "2022postEE" : "EGMSmearAndSyst_ElePTsplit_2022postEE",
    "2023preBPix" : "EGMSmearAndSyst_ElePTsplit_2023preBPIX",
    "2023postBPix" : "EGMSmearAndSyst_ElePTsplit_2023postBPIX",
    "2024" : "EGMSmearAndSyst_ElePT_2024",
    "2025" : "EGMSmearAndSyst_ElePT_2025",
    "2026" : "EGMSmearAndSyst_ElePT_2026",
}

electron_scale_names = {
    "2022preEE": "EGMScale_Compound_Ele_2022preEE",
    "2022postEE": "EGMScale_Compound_Ele_2022postEE",
    "2023preBPix": "EGMScale_Compound_Ele_2023preBPIX",
    "2023postBPix": "EGMScale_Compound_Ele_2023postBPIX",
    "2024": "Scale",
    "2025": "Scale",
    "2026": "Scale",
}

def electron_sigma_pt(electrons, pt_raw, pt_corr, rho):
    """Electron sigma_pT [GeV] as nano2pico / HZgamma "n2p": energyErr * sin(theta), with the
    smearing width rho added in quadrature and scaled with the pt correction. Flat numpy inputs."""
    eta = awkward.to_numpy(electrons.eta)
    err = awkward.to_numpy(electrons.energyErr)
    sigma_e = numpy.hypot(err, pt_raw * numpy.cosh(eta) * rho)
    return sigma_e * numpy.where(pt_raw > 0, pt_corr / numpy.where(pt_raw > 0, pt_raw, 1.0), 1.0) / numpy.cosh(eta)


ELECTRON_SMEAR_SEED = 8011


def electron_scale_smear_run3(events, year, is_data):
    """
    See:
        - https://gitlab.cern.ch/cms-egamma/EgammaPostRecoTools/-/tree/master/EgammaAnalysis/ElectronTools/data/Run3
    """

    required_fields = [
        ("Electron", "eta"), ("Electron", "pt"), ("Electron", "r9"), ("Electron", "deltaEtaSC")
    ]
    if is_data:
        required_fields.append(("Electron", "seedGain"))
        required_fields.append("run")

    missing_fields = awkward_utils.missing_fields(events, required_fields)

    if missing_fields:
        logger.warning(
            "[Lepton Systematics] Electron scale and smear corrections will not be applied, because the following fields are missing: %s" % str(missing_fields)
        )
        return events

    if is_data:
        evaluator = correctionlib.CorrectionSet.from_file(misc_utils.expand_path(electron_scale_FILE[year]))
    else:
        evaluator = _core.CorrectionSet.from_file(misc_utils.expand_path(electron_scale_FILE[year]))

    electrons = events["Electron"]
    n_electrons = awkward.num(electrons)
    electrons_flattened = awkward.flatten(electrons)

    electrons_scEta = awkward.to_numpy(electrons_flattened.eta + electrons_flattened.deltaEtaSC)
    electrons_AbsScEta = numpy.abs(electrons_scEta)
    electrons_pt = awkward.to_numpy(electrons_flattened.pt)
    electrons_r9 = awkward.to_numpy(electrons_flattened.r9)
    electrons_smear_eta = electrons_scEta if year in ELECTRON_SS_2024_LAYOUT else electrons_AbsScEta
    electron_pt_min = 10.0

    # NEW: log first 10 electron pt before applying corrections (smear/scale)
    _nprint = int(min(10, len(electrons_pt)))
    logger.debug("[Lepton Systematics] =========================================================")
    logger.debug(
        "[Lepton Systematics] Electron pt BEFORE scale+smear (first %d): %s",
        _nprint,
        electrons_pt[:_nprint],
    )

    if is_data:
        electrons_seedGain = awkward.to_numpy(electrons_flattened.seedGain)
        if year in ELECTRON_SS_2024_LAYOUT:
            # FIX: broadcast per-event run to per-electron, then flatten
            run_arr_flattened = awkward.to_numpy(
                awkward.flatten(awkward.broadcast_arrays(electrons.pt, events["run"])[1])
            )
        else:
            run_arr_flattened = numpy.repeat(awkward.to_numpy(events["run"]), n_electrons)

    if is_data:
        if year in ELECTRON_SS_2024_LAYOUT:
            # FIX: compound "Scale" expects 6 inputs: syst, run, ScEta, r9, pt, seedGain
            scale = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale",  # syst
                run_arr_flattened,
                electrons_scEta,
                electrons_r9,
                electrons_pt,
                electrons_seedGain,
            )
            # NEW: also compute scale up/down
            scale_up = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale_up",
                run_arr_flattened,
                electrons_scEta,
                electrons_r9,
                electrons_pt,
                electrons_seedGain,
            )
            scale_down = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale_down",
                run_arr_flattened,
                electrons_scEta,
                electrons_r9,
                electrons_pt,
                electrons_seedGain,
            )
        else:
            scale = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale", run_arr_flattened, electrons_scEta, electrons_r9, electrons_AbsScEta, electrons_pt, electrons_seedGain
            )
            # NEW: also compute scale up/down
            scale_up = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale_up", run_arr_flattened, electrons_scEta, electrons_r9, electrons_AbsScEta, electrons_pt, electrons_seedGain
            )
            scale_down = evaluator.compound[electron_scale_names[year]].evaluate(
                "scale_down", run_arr_flattened, electrons_scEta, electrons_r9, electrons_AbsScEta, electrons_pt, electrons_seedGain
            )

        scale = awkward.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
            awkward.ones_like(electrons_pt, dtype=float),
            scale
        )
        # NEW: apply same validity mask to up/down
        scale_up = awkward.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
            awkward.ones_like(electrons_pt, dtype=float),
            scale_up
        )
        scale_down = awkward.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
            awkward.ones_like(electrons_pt, dtype=float),
            scale_down
        )

        corrected_pt = awkward.to_numpy(electrons_pt * scale)
        events["Electron", "corrected_pt"] = awkward.unflatten(corrected_pt, n_electrons)
        events["Electron", "pt"] = awkward.unflatten(corrected_pt, n_electrons)
        # data are not smeared; the width (at the scaled pt) only enters the error, as nano2pico
        rho = numpy.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min), 0.0,
            evaluator[electron_smear_names[year]].evaluate("smear", corrected_pt, electrons_r9, electrons_smear_eta),
        )
        events["Electron", "ptErr"] = awkward.unflatten(
            electron_sigma_pt(electrons_flattened, electrons_pt, corrected_pt, rho), n_electrons)

        # NEW: pt scale up/down for logging (data)
        corrected_pt_up = awkward.to_numpy(electrons_pt * scale_up)
        corrected_pt_down = awkward.to_numpy(electrons_pt * scale_down)

        logger.debug("[Lepton Systematics] Electron pt before scale correction (data): %s", electrons.pt)
        logger.debug("[Lepton Systematics] Electron pt after scale correction (data): %s", corrected_pt)

        # NEW: print pt scale up/down (first 10)
        logger.debug(
            "[Lepton Systematics] Electron pt Scale Up (data) (first %d): %s",
            _nprint,
            corrected_pt_up[:_nprint],
        )
        logger.debug(
            "[Lepton Systematics] Electron pt Scale Down (data) (first %d): %s",
            _nprint,
            corrected_pt_down[:_nprint],
        )

        logger.debug("[Lepton Systematics] =========================================================")
        return events

    # Apply smear corrections first
    smear = evaluator[electron_smear_names[year]].evalv("smear", electrons_pt, electrons_r9, electrons_smear_eta)
    if "smear_random" in events["Electron"].fields:  # set by analysis.py when only part of the events is read
        smear_random = awkward.to_numpy(awkward.flatten(events["Electron"].smear_random))
    else:
        rng = numpy.random.default_rng(seed=ELECTRON_SMEAR_SEED)
        smear_random = rng.normal(loc=0.0, scale=1.0, size=len(electrons_pt))
    smear_val = awkward.where(
        (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
        awkward.ones_like(electrons_pt, dtype=float),
        1.0 + numpy.abs(smear) * smear_random,
    )

    # Central smeared pt
    corrected_pt = awkward.to_numpy(electrons_pt * smear_val)
    events["Electron", "corrected_pt"] = awkward.unflatten(corrected_pt, n_electrons)
    rho = numpy.where((electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min), 0.0, numpy.abs(smear))
    events["Electron", "ptErr"] = awkward.unflatten(
        electron_sigma_pt(electrons_flattened, electrons_pt, corrected_pt, rho), n_electrons)

    # Calculate smear systematics: store DELTA wrt central corrected_pt (match naming dEsigma*)
    for syst in ["smear_up", "smear_down"]:
        smear_syst = evaluator[electron_smear_names[year]].evalv(syst, electrons_pt, electrons_r9, electrons_smear_eta)
        smear_val_syst = awkward.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
            awkward.ones_like(electrons_pt, dtype=float),
            1.0 + numpy.abs(smear_syst) * smear_random,
        )
        pt_syst = awkward.to_numpy(electrons_pt * smear_val_syst)
        events["Electron", "dEsigma" + syst.replace("smear_", "").capitalize()] = awkward.unflatten(
            pt_syst - corrected_pt,  # delta wrt central
            n_electrons,
        )

    # Calculate scale systematics: apply multiplicative factor on central smeared pt
    for syst in ["scale_up", "scale_down"]:
        scale_syst = evaluator[electron_smear_names[year]].evalv(syst, electrons_pt, electrons_r9, electrons_smear_eta)
        scale_factor = awkward.where(
            (electrons_AbsScEta > 3.0) | (electrons_pt < electron_pt_min),
            awkward.ones_like(electrons_pt, dtype=float),
            scale_syst,
        )
        pt_syst = awkward.to_numpy(corrected_pt * scale_factor)
        events["Electron", "dEscale" + syst.replace("scale_", "").capitalize()] = awkward.unflatten(
            pt_syst,
            n_electrons,
        )

    logger.debug(
        "[Lepton Systematics] Electron pt AFTER scale+smear (first %d): %s",
        _nprint,
        corrected_pt[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Electron pt Scale Up (dEscaleUp) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEscaleUp"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Electron pt Scale Down (dEscaleDown) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEscaleDown"]))[:_nprint],
    )

    # NEW: also print absolute pt for scale up/down (central + delta)
    logger.debug(
        "[Lepton Systematics] Electron pt Scale Up (abs pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEscaleUp"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Electron pt Scale Down (abs pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEscaleDown"]))[:_nprint],
    )

    logger.debug(
        "[Lepton Systematics] Electron pt Smear Up (dEsigmaUp) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEsigmaUp"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Electron pt Smear Down (dEsigmaDown) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Electron", "dEsigmaDown"]))[:_nprint],
    )

    # NEW: also print absolute pt for smear up/down (central + delta)
    logger.debug(
        "[Lepton Systematics] Electron pt Smear Up (abs pt) (first %d): %s",
        _nprint,
        (corrected_pt[:_nprint] + awkward.to_numpy(awkward.flatten(events["Electron", "dEsigmaUp"]))[:_nprint]),
    )
    logger.debug(
        "[Lepton Systematics] Electron pt Smear Down (abs pt) (first %d): %s",
        _nprint,
        (corrected_pt[:_nprint] + awkward.to_numpy(awkward.flatten(events["Electron", "dEsigmaDown"]))[:_nprint]),
    )

    logger.info("[Lepton Systematics] Applied Electron scale and smear corrections for year %s", year)
    logger.debug("[Lepton Systematics] =========================================================")

    events["Electron", "pt"] = awkward.unflatten(corrected_pt, n_electrons)

    return events

##########################
### Muon Scale Run3 ###
##########################

# MUO ScaRe payload for the beam-spot-constrained muon pt (*_VXBS), md5-identical to HZgamma and
# nano2pico. It must be paired with Muon_bsConstrainedPt, which muon_scale_smear_run3 uses as input.
# (muon_scalesmearing.json is the variant for Muon_pt; muon_scale_<era>.json is an older version.)
# 2026 reuses 2025, as nano2pico and HZgamma do.
MUON_SCALE_FILE = {
    "2022preEE" : "higgs_dna/systematics/data/2022preEE_UL/muon_scalesmearing_VXBS.json",
    "2022postEE" : "higgs_dna/systematics/data/2022postEE_UL/muon_scalesmearing_VXBS.json",
    "2023preBPix" : "higgs_dna/systematics/data/2023preBPix_UL/muon_scalesmearing_VXBS.json",
    "2023postBPix" : "higgs_dna/systematics/data/2023postBPix_UL/muon_scalesmearing_VXBS.json",
    "2024" : "higgs_dna/systematics/data/2024_UL/muon_scalesmearing_VXBS.json",
    "2025" : "higgs_dna/systematics/data/2025_UL/muon_scalesmearing_VXBS.json",
    "2026" : "higgs_dna/systematics/data/2025_UL/muon_scalesmearing_VXBS.json",
}

def muon_scale_smear_run3(events, year, is_data):
    """Apply Run-3 muon momentum scale (data & MC) and resolution smearing (MC).

    This mirrors the official Muon POG MuonScaRe reference implementation:
      - Data: apply scale only
      - MC  : apply scale + resolution smearing

    The correction JSON is expected to be in correctionlib format and contain the
    keys used by MuonScaRe (e.g. a_data/m_data, a_mc/m_mc, cb_params, ...).

    Input pt = Muon_bsConstrainedPt (as nano2pico / HZgamma), matching the VXBS payload. The
    result is written to Muon.pt; the NanoAOD Muon_pt is kept as Muon.pt_nanoaod, and Muon.ptErr
    becomes Muon_bsConstrainedPtErr for data and MC alike.

    Notes:
      - For MC smearing, we prefer to use event/lumi numbers for deterministic smearing.
        If they are missing, we fall back to sequential indices (still deterministic
        within one pass, but not stable across different skims).
    """

    # No fallback to Muon_pt: it would silently pair the wrong pt with the VXBS payload.
    absent = [f for f in ("bsConstrainedPt", "bsConstrainedPtErr") if f not in events["Muon"].fields]
    if absent:
        raise RuntimeError(
            "[Lepton Systematics] Muon scale+smear (Run3) needs %s; add Muon_<name> to the "
            "'branches' list of the analysis config." % absent
        )

    required_fields = [("Muon", "pt"), ("Muon", "eta"), ("Muon", "phi"), ("Muon", "charge"), ("Muon", "nTrackerLayers")]
    if not is_data:
        # Needed for deterministic smearing
        required_fields += [("Muon","nTrackerLayers"), "event", "luminosityBlock"]

    missing_fields = awkward_utils.missing_fields(events, required_fields)
    if missing_fields:
        logger.warning(
            "[Lepton Systematics] Muon scale+smear (Run3) skipped because the following fields are missing: %s",
            str(missing_fields),
        )
        return events


    # Load correction set
    cset_path = misc_utils.expand_path(MUON_SCALE_FILE.get(year, MUON_SCALE_FILE.get(str(year), "")))
    # fail loudly: returning the uncorrected events here used to let a job finish with no muon
    # scale/smearing and no scaleUp/Down branches (silent for any flow that skips the EGM step)
    if not cset_path:
        raise KeyError("[Lepton Systematics] No MUON_SCALE_FILE entry for year=%s" % year)
    cset = correctionlib.CorrectionSet.from_file(cset_path)

    events["Muon", "pt_nanoaod"] = events["Muon", "pt"]
    events["Muon", "ptErr"] = events["Muon", "bsConstrainedPtErr"]
    muons = events["Muon"]
    n_muons = awkward.num(muons)
    mu_flat = awkward.flatten(muons)

    pt  = awkward.to_numpy(mu_flat.bsConstrainedPt)
    eta = awkward.to_numpy(mu_flat.eta)
    phi = awkward.to_numpy(mu_flat.phi)
    q   = awkward.to_numpy(mu_flat.charge)
    nL  = awkward.to_numpy(mu_flat.nTrackerLayers)

    # NEW: log first 10 muon pt before applying corrections
    _nprint = int(min(10, len(pt)))
    logger.debug("[Lepton Systematics] Muon pt BEFORE scale+smear (first %d): %s", _nprint, pt[:_nprint])

    # ---- Scale (data & MC) ----
    pt_scale_nom = pt_scale(is_data, pt, eta, phi, q, cset, nested=False)

    # Scale systematics (Up/Down) — meaningful for both data and MC in MuonScaRe
    try:
        pt_scale_up = pt_scale_var(pt_scale_nom, eta, phi, q, "up", cset, nested=False)
        pt_scale_dn = pt_scale_var(pt_scale_nom, eta, phi, q, "dn", cset, nested=False)
    except Exception as e:
        # If scale variations are not available (or MuonScaRe implementation errors), fall back to nominal
        logger.warning("[Lepton Systematics] pt_scale_var failed; falling back to nominal. year=%s, err=%s", year, str(e))
        pt_scale_up = pt_scale_nom
        pt_scale_dn = pt_scale_nom

    if is_data:
        # Data: scale only
        events["Muon", "corrected_pt"] = awkward.unflatten(pt_scale_nom, n_muons)
        events["Muon", "pt"] = awkward.unflatten(pt_scale_nom, n_muons)
        events["Muon", "scaleUp_pt"]    = awkward.unflatten(pt_scale_up, n_muons)
        events["Muon", "scaleDown_pt"]  = awkward.unflatten(pt_scale_dn, n_muons)
        events["Muon", "smearUp_pt"]    = awkward.unflatten(pt_scale_nom, n_muons)
        events["Muon", "smearDown_pt"]  = awkward.unflatten(pt_scale_nom, n_muons)

        # NEW: log first 10 muon pt after applying corrections (data)
        logger.debug(
            "[Lepton Systematics] Muon pt AFTER scale (data) (first %d): %s",
            _nprint,
            pt_scale_nom[:_nprint],
        )
        logger.debug("[Lepton Systematics] =========================================================")

        logger.info("[Lepton Systematics] Muon scale applied (data).")
        return events

    # ---- Resolution smearing (MC only) ----
    # event/lumi are per-event, broadcast to muons
    evt = awkward.to_numpy(awkward.flatten(awkward.broadcast_arrays(muons.pt, events["event"])[1]))
    lumi = awkward.to_numpy(awkward.flatten(awkward.broadcast_arrays(muons.pt, events["luminosityBlock"])[1]))

    # Nominal smeared pt (scale + resol)
    pt_corr = pt_resol(pt_scale_nom, eta, phi, nL, evt, lumi, cset, nested=False)

    pt_corr_scale_up = pt_resol(pt_scale_up, eta, phi, nL, evt, lumi, cset, nested=False)
    pt_corr_scale_dn = pt_resol(pt_scale_dn, eta, phi, nL, evt, lumi, cset, nested=False)

    # Resolution systematics (Up/Down)
    try:
        pt_corr_resup = pt_resol_var(pt_scale_nom, pt_corr, eta, "up", cset, nested=False)
        pt_corr_resdn = pt_resol_var(pt_scale_nom, pt_corr, eta, "dn", cset, nested=False)
    except Exception:
        pt_corr_resup = pt_corr
        pt_corr_resdn = pt_corr

    events["Muon", "corrected_pt"] = awkward.unflatten(pt_corr, n_muons)
    events["Muon", "pt"] = awkward.unflatten(pt_corr, n_muons)


    events["Muon", "scaleUp_pt"]   = awkward.unflatten(pt_corr_scale_up, n_muons)
    events["Muon", "scaleDown_pt"] = awkward.unflatten(pt_corr_scale_dn, n_muons)
    events["Muon", "smearUp_pt"]   = awkward.unflatten(pt_corr_resup - pt_corr, n_muons)
    events["Muon", "smearDown_pt"] = awkward.unflatten(pt_corr_resdn - pt_corr, n_muons)

    # NEW: align MC printing style with electron scale+smear logs
    logger.debug(
        "[Lepton Systematics] Muon pt AFTER scale+smear (MC) (first %d): %s",
        _nprint,
        pt_corr[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Muon pt Scale Up (scaleUp_pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Muon", "scaleUp_pt"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Muon pt Scale Down (scaleDown_pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Muon", "scaleDown_pt"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Muon pt Smear Up (smearUp_pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Muon", "smearUp_pt"]))[:_nprint],
    )
    logger.debug(
        "[Lepton Systematics] Muon pt Smear Down (smearDown_pt) (first %d): %s",
        _nprint,
        awkward.to_numpy(awkward.flatten(events["Muon", "smearDown_pt"]))[:_nprint],
    )

    logger.info("[Lepton Systematics] Applied Muon scale and smear corrections for year %s", year)
    logger.debug("[Lepton Systematics] =========================================================")

    return events
