import os
import subprocess
import time
import datetime
import copy
import json
import pickle
import dill
import numpy
import re

import uproot
import awkward
import pyarrow.parquet

import logging
import orjson
# logger = logging.getLogger(__name__)
from higgs_dna.utils.logger_utils import simple_logger
from higgs_dna.systematics.pileup_systematics import mc_profile_index
from higgs_dna.tools.SC_eta import add_photon_SC_eta
logger = simple_logger(__name__)

from higgs_dna.samples.sample_manager import SampleManager
from higgs_dna.samples.sample import Sample
from higgs_dna.job_management.managers import LocalManager, CondorManager
from higgs_dna.job_management.task import Task
from higgs_dna.systematics.systematics_producer import SystematicsProducer
from higgs_dna.taggers.tag_sequence import TagSequence
from higgs_dna.utils.misc_utils import load_config, update_dict, is_json_serializable
from higgs_dna.constants import NOMINAL_TAG, CENTRAL_WEIGHT, BRANCHES
from higgs_dna.utils.metis_utils import do_cmd
from higgs_dna.taggers.golden_json_tagger import GoldenJsonTagger
from higgs_dna.taggers.duplicated_samples_tagger import DuplicatedSamplesTagger
from higgs_dna.taggers.mc_overlap_tagger import MCOverlapTagger
from higgs_dna.systematics.photon_systematics import photon_scale_smear_run3, PHOTON_SMEAR_SEED
from higgs_dna.systematics.egm_zeezmmg_systematics import (
    photon_scale_smear_zeezmmg_run3,
    zeezmmg_supported,
)
from higgs_dna.systematics.lepton_systematics import electron_scale_smear_run3, muon_scale_smear_run3, ELECTRON_SMEAR_SEED
from higgs_dna.systematics.muon_systematics_run2 import muon_pt_rochester_run2
import higgs_dna.systematics.run2_systematics  # noqa: F401  (Run 2 weights / variations, see metadata/za_signal_run2.json)
from higgs_dna.systematics.jet_systematics import pt_correction_data, pt_correction_mc

condor=False

# NanoAOD stores the LHE scale and PDF variations as variable-length arrays
# (LHEScaleWeight, LHEPdfWeight), but higgs_dna.systematics.theory_systematics
# expects flat per-event fields (LHEScaleWeight_Zero ... _Eight,
# LHEPdfWeight_Unit/_Up/_Down). Those flat names do not exist in NanoAOD, and
# load_events silently drops any requested branch that is not in the tree, so
# the theory systematics could never see their inputs. Unroll the arrays here.
#
# LHEScaleWeight ordering (NanoAOD branch title):
#   [0] muF=0.5 muR=0.5   [1] muF=1.0 muR=0.5   [2] muF=2.0 muR=0.5
#   [3] muF=0.5 muR=1.0   [4] muF=1.0 muR=1.0   [5] muF=2.0 muR=1.0
#   [6] muF=0.5 muR=2.0   [7] muF=1.0 muR=2.0   [8] muF=2.0 muR=2.0
# Index 4 is the nominal; the 7-point envelope drops the [2] and [6] corners.
LHE_SCALE_INDEX_NAMES = ["Zero", "One", "Two", "Three", "Four",
                         "Five", "Six", "Seven", "Eight"]


def _local_scratch_dir():
    """Node-local scratch for staged NanoAOD copies."""
    for var in ("_CONDOR_SCRATCH_DIR", "TMPDIR"):
        d = os.environ.get(var)
        if d and os.path.isdir(d):
            return d
    d = "/tmp/hza_stage_%d" % os.getpid()
    os.makedirs(d, exist_ok=True)
    return d


def stage_and_open(path, label = "input"):
    """Copy a remote file to node-local scratch, then open it from disk.

    Streaming NanoAOD over xrootd goes through fsspec_xrootd's VECTOR read --
    one request carrying many non-contiguous ranges -- and against a
    high-latency site that request times out as a whole:
        OSError: File did not vector_read properly: [ERROR] Operation expired
    On 2026-09-15 that was 237 of 250 sampled job failures, and the shortfall
    tracked job size exactly (DYGto2LG 770/776 chunks complete, Data_2024 only
    1556/2550). A sequential whole-file copy does not have that failure mode.

    Measured on worker nodes the same day, same file, same branches:
        DYJetsToLL_2022postEE  STREAM  FAIL after 122.3 s (vector_read expired)
                               XRDCP   ok in 6.5 s (37.5 MB/s), local read 1.6 s
    Copying is not generally FASTER -- for healthy files the two are comparable
    -- it is that copying either works or fails fast, where streaming can hang
    for the whole walltime. Node-local scratch had ~3 TB free, so staging fpo=4
    files costs nothing.

    The pre-existing xrdcp path only ran when uproot.open() raised; these
    failures happen mid-read, long after a successful open, so it never fired.

    Returns (file_handle, local_path_or_None). The caller must delete
    local_path when done. Set HZA_STAGE_INPUTS=0 to go back to streaming.
    """
    if os.environ.get("HZA_STAGE_INPUTS", "1") != "1" or not path.startswith("root://"):
        return uproot.open(path, timeout = 300, num_workers = 1), None

    local = os.path.join(_local_scratch_dir(), "stage_%d_%s" % (os.getpid(), os.path.basename(path)))
    # xrdcp itself has no overall timeout: on 2026-10-30/11-01 a few hundred jobs sat 4-6 h
    # in a copy from xrootd-cms.infn.it with almost no CPU, while the same file copied from
    # lxplus in tens of seconds. Each attempt is therefore bounded (HZA_XRDCP_TIMEOUT, s),
    # and a /store/ LFN that fails or times out on its original redirector is retried on
    # the global and FNAL redirectors before giving up.
    timeout = float(os.environ.get("HZA_XRDCP_TIMEOUT", "900"))
    urls = [path]
    if "//store/" in path:
        lfn = "/store/" + path.split("//store/", 1)[1]
        urls += ["root://%s/%s" % (r, lfn) for r in ("cms-xrd-global.cern.ch", "cmsxrootd.fnal.gov")
                 if r not in path]
        # HZA_XRDCP_PREFER: comma-separated "host" or "host//prefix" tried before the original
        # redirector (a site without the file fails within seconds). Unset: order unchanged.
        prefer = [r.strip() for r in os.environ.get("HZA_XRDCP_PREFER", "").split(",") if r.strip()]
        urls = ["root://%s/%s" % (r, lfn) if "//" not in r else "root://%s%s" % (r, lfn) for r in prefer] + urls
    t0 = time.time()
    rcs = []
    for url in urls:
        try:
            rc = subprocess.run(["xrdcp", "-f", "--nopbar", "--retry", "2", url, local],
                                stdout = subprocess.DEVNULL, stderr = subprocess.DEVNULL,
                                timeout = timeout).returncode
        except subprocess.TimeoutExpired:
            rc = "timeout %.0fs" % timeout
        rcs.append(rc)
        if rc == 0 and os.path.exists(local):
            break
        logger.warning("[AnalysisManager : stage_and_open] xrdcp %s from %s (rc=%s)"
                       % (os.path.basename(path), url.split("//")[1].split("/")[0], rc))
        if os.path.exists(local):
            os.remove(local)
    else:
        # Genuinely unavailable inputs exist (12 of 250 sampled failures were
        # [3010] Unable to open, and xrdcp fails on those too). Fail loudly with
        # the path so the reconciliation can account for it, rather than falling
        # back to a stream that will fail slowly.
        raise RuntimeError("xrdcp failed (rc=%s) staging %s: %s" % ("/".join(map(str, rcs)), label, path))
    logger.debug("[AnalysisManager : stage_and_open] staged %s in %.1f s (%.2f GB)"
                 % (os.path.basename(path), time.time() - t0, os.path.getsize(local) / 1e9))
    return uproot.open(local, timeout = 300, num_workers = 1), local


# Hessian PDF sets seen in the NanoAOD LHEPdfWeight doc string ("LHA IDs <first> - <last>"):
# first LHA ID -> number of eigenvector members after the central member. Members beyond
# these (the alpha_s variations of the *_pdfas sets) are not part of the PDF uncertainty.
HESSIAN_PDF_SETS = {
    325500: 100,  # NNPDF31_nnlo_as_0118_nf_4_mc_hessian (HZa signal)
    325300: 100,  # NNPDF31_nnlo_as_0118_mc_hessian_pdfas
    306000: 100,  # NNPDF31_nnlo_hessian_pdfas
    331500: 50,   # NNPDF40_nnlo_hessian_pdfas
}


def _first_lhaid(title):
    m = re.search(r"LHA IDs\s+(\d+)", title or "")
    return int(m.group(1)) if m else None


def attach_lhe_weights(events_file, tree, event_cut):
    """Add flat LHE scale/PDF weight fields to ``events_file``.

    A sample without the LHE branches (data, or MC produced without them) gets 1.0 so that
    downstream code always finds the fields. If the branch exists but cannot be read, the job
    fails: falling back to 1.0 there silently removed the scale and PDF variations of a whole
    input file (mA_M7_2024, 42% of the sample), which went unnoticed until the acceptance
    study (largest QCD-scale acceptance deviation 2.92% instead of 0.39%).

    PDF band: for a symmetric-Hessian set (identified from the LHA IDs in the branch doc
    string) the per-event uncertainty is sqrt(sum_i (w_i - w_0)^2) over the eigenvector
    members; for MC-replica sets it is the standard deviation of the replicas. The signal
    set (NNPDF31 mc_hessian) used to be treated as replicas, which underestimated the band
    by about a factor of 10.
    """
    n_events = len(events_file)
    keys = tree.keys()

    scale = None
    if "LHEScaleWeight" in keys:
        try:
            scale = tree["LHEScaleWeight"].array(library="ak")[event_cut]
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError("[attach_lhe_weights] LHEScaleWeight present but unreadable: %s" % exc) from exc
    if scale is not None:
        n_scale = awkward.to_numpy(awkward.num(scale, axis=1))
        if len(n_scale) and (n_scale == len(LHE_SCALE_INDEX_NAMES) - 1).all():
            # Run 2 NanoAODv9 stores 8 weights without the nominal (MUF=1, MUR=1); the
            # Run 3 order has it at index 4. Insert 1.0 there so that the names below
            # mean the same variation in both runs.
            title = tree["LHEScaleWeight"].title
            if 'MUF="1.0" MUR="1.0"' in title or '[4] is MUF="2.0" MUR="1.0"' not in title:
                raise RuntimeError("[attach_lhe_weights] 8 LHEScaleWeight entries with an unexpected order: %s" % title)
            scale = awkward.concatenate([scale[:, :4], awkward.ones_like(scale[:, :1]), scale[:, 4:]], axis=1)
        padded = awkward.fill_none(
            awkward.pad_none(scale, len(LHE_SCALE_INDEX_NAMES), clip=True), 1.0)
        for i, name in enumerate(LHE_SCALE_INDEX_NAMES):
            events_file["LHEScaleWeight_%s" % name] = awkward.to_numpy(padded[:, i])
    else:
        for name in LHE_SCALE_INDEX_NAMES:
            events_file["LHEScaleWeight_%s" % name] = numpy.ones(n_events)

    pdf = None
    if "LHEPdfWeight" in keys:
        try:
            pdf = tree["LHEPdfWeight"].array(library="ak")[event_cut]
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError("[attach_lhe_weights] LHEPdfWeight present but unreadable: %s" % exc) from exc
    if pdf is not None and awkward.any(awkward.num(pdf, axis=1) > 1):
        central = awkward.to_numpy(awkward.fill_none(
            awkward.pad_none(pdf, 1, clip=True), 1.0)[:, 0])
        lhaid = _first_lhaid(tree["LHEPdfWeight"].title)
        if lhaid in HESSIAN_PDF_SETS:
            n_eig = HESSIAN_PDF_SETS[lhaid]
            eig = pdf[:, 1:1 + n_eig]
            unc = numpy.sqrt(awkward.to_numpy(awkward.fill_none(
                awkward.sum((eig - pdf[:, 0]) ** 2, axis=1), 0.0)))
        else:
            if lhaid is None or lhaid not in (303600, 320900, 331100, 331300):
                logger.warning("[attach_lhe_weights] PDF set with first LHA ID %s not in the Hessian list; "
                               "treating members as MC replicas (std).", lhaid)
            unc = awkward.to_numpy(awkward.fill_none(awkward.std(pdf[:, 1:], axis=1), 0.0))
        unc = numpy.nan_to_num(unc, nan=0.0)
        events_file["LHEPdfWeight_Unit"] = central
        events_file["LHEPdfWeight_Up"] = central + unc
        events_file["LHEPdfWeight_Down"] = central - unc
    else:
        events_file["LHEPdfWeight_Unit"] = numpy.ones(n_events)
        events_file["LHEPdfWeight_Up"] = numpy.ones(n_events)
        events_file["LHEPdfWeight_Down"] = numpy.ones(n_events)

    return events_file


def run_analysis(config):
    """
    Function that gets run for each individual job. Performs the following:
        1. Load events from input files
        2. Add any relevant ``Sample`` metadata to events
        3. Produce all ``WeightSystematic``s and ``SystematicWithIndependentCollection``s that **do not** rely on selections performed by or fields added by ``Tagger``s.
        4. Apply ``TagSequence``
        5. Produce all remaining ``WeightSystematic``s and ``SystematicWithIndependentCollection``s that **do** rely on selections performed by or fields added by ``Tagger``s.
        6. Write output events 

    In general, you should not have to call this function yourself.
    It will be configured by the ``AnalysisManager`` for each job.

    :param config: dictionary/json that specifies the physics content (samples, tag sequence, systematics) of a given job
    :type config: dict or str
    """
    t_start = time.time()

    config = load_config(config)
    job_summary = { 
            "config" : config
    }

    ### 1. Load events ###
    t_start_load = time.time()
    events, sum_weights = AnalysisManager.load_events(config)

    # Optional branch mapping in case you have different naming schemes, e.g. you want MET_T1smear_pt to be recast as MET_pt
    # Can be separate for data and MC
    if "branch_map" in config.keys():
        if config["sample"]["is_data"]:
            branch_map = config["branch_map"]["data"]
        else:
            branch_map = config["branch_map"]["mc"]

        if branch_map:
            for x in branch_map:
                logger.debug("[run_analysis] Replacing %s with %s." % (str(x[0]), str(x[1])))
                logger.debug("[run_analysis] variables in Photon: %s", awkward.fields(events["Photon"]))
                if isinstance(x[0], list):
                    try:
                        events[tuple(x[0])] = events[tuple(x[1])]
                    except Exception as exc:  # noqa: BLE001
                        # Not fatal: e.g. the zmmg tag-and-probe skips the EGM correction, so
                        # Electron.corrected_pt does not exist and Electron.pt stays as is.
                        logger.warning("[run_analysis] branch_map %s <- %s not applied (%s: %s); the "
                                       "original field is kept.", x[0], x[1], type(exc).__name__, exc)
                else:
                    events[x[0]] = events[x[1]]

    else:
        logger.debug("[run_analysis] No branch map.")
    if not os.path.exists(config["dir"]):
        output_dir = ""
        config["summary_file"] = os.path.split(config["summary_file"])[-1]
    else:
        output_dir = os.path.abspath(config["dir"]) + "/"

    # Record n_events and sum_weights for scale1fb calculation
    output_name = output_dir + config["output_name"]
    job_summary["n_events"] = len(events) + config.pop("n_events_not_read", 0)
    for initial in ("sum_weights_initial", "n_events_golden_json"):
        if initial in config:
            job_summary[initial] = config.pop(initial)
    job_summary["sum_weights"] = sum_weights
    if "sum_weights_mod25" in config:
        job_summary["sum_weights_mod25"] = config.pop("sum_weights_mod25")
    t_elapsed_load = time.time() - t_start_load

    ### 2. Add relevant sample metadata to events ###
    t_start_samples = time.time()
    sample = Sample(**config["sample"])
    events = sample.prep(events)
    t_elapsed_samples = time.time() - t_start_samples

    ### 3. Produce systematics ###
    t_start_syst = time.time()
    systematics_producer = SystematicsProducer(
        name = config["name"],
        options = config["systematics"],
        sample = sample
    )
    events = systematics_producer.produce_weights(events)
    tag_sequence = TagSequence(
        name = config["name"],
        tag_list = config["tag_sequence"],
        sample = sample,
        output_dir=config["output_dir"])
    if AnalysisManager.skim_resolved(config):  # the cutflow starts from all events, also those not read
        for tag_set in tag_sequence.tag_list:
            for tagger in tag_set:
                tagger.initial_events = (job_summary.get("n_events_golden_json", job_summary["n_events"]), job_summary.get("sum_weights_initial"))
    job_summary["outputs"] = {}
    job_summary["n_events_selected"] = {}
    t_elapsed_syst = 0.
    t_elapsed_taggers = 0.

    # Systematics variations
    for syst_name, ic_syst in systematics_producer.independent_collections.items():
        if not systematics_producer.do_variations:
            continue
        current_time = time.time()
        ics = ic_syst.produce(events)
        t_elapsed_syst += time.time() - current_time        

        for ic_name, events_ic in ics.items():
            # If the IC modifies the nominal value of a branch, update this in the nominal events
            if ic_name == "nominal":
                events = events_ic
                continue

            # Otherwise, this is an up/down variation
            syst_tag = syst_name + "_" + ic_name

            current_time = time.time()

            events_ic, tag_idx_map = tag_sequence.run(events_ic, syst_tag)
            t_elapsed_taggers += time.time() - current_time

            current_time = time.time()
            events_ic = systematics_producer.apply_remaining_weight_systs(events_ic, syst_tag, tag_idx_map)
            t_elapsed_syst += time.time() - current_time

            job_summary["outputs"][syst_tag] = AnalysisManager.write_events(events_ic, config["variables_of_interest"], output_name, syst_tag)       
            job_summary["n_events_selected"][syst_tag] = len(events_ic) 

    # Nominal events
    events, tag_idx_map = tag_sequence.run(events, NOMINAL_TAG)
    events = systematics_producer.apply_remaining_weight_systs(events, NOMINAL_TAG, tag_idx_map)
    job_summary["outputs"][NOMINAL_TAG] = AnalysisManager.write_events(events, config["variables_of_interest"], output_name, NOMINAL_TAG)
    job_summary["n_events_selected"][NOMINAL_TAG] = len(events)
    t_elapsed = time.time() - t_start

    # Calculate performance metrics
    job_summary["time"] = t_elapsed
    job_summary["time_frac_load"] = t_elapsed_load / t_elapsed
    job_summary["time_frac_samples"] = t_elapsed_samples / t_elapsed
    job_summary["time_frac_syst"] = t_elapsed_syst / t_elapsed
    job_summary["time_frac_taggers"] = t_elapsed_taggers / t_elapsed
    job_summary["successful"] = True
    if not os.path.exists(config["dir"]):
        output_dir = ""
        config["summary_file"] = os.path.split(config["summary_file"])[-1] 
    else: 
        output_dir = os.path.abspath(config["dir"]) + "/"
    output_name = output_dir + config["output_name"]
    # Dump json summary
    if condor:
      with open(config["summary_file"].split("/")[-1], "w") as f_out:
        # json.dump(job_summary, f_out, sort_keys = True, indent = 4)
        f_out.write(orjson.dumps(job_summary, option=orjson.OPT_SERIALIZE_NUMPY).decode("utf-8"))    
    else:
      with open(config["summary_file"], "w") as f_out:
        # json.dump(job_summary, f_out, sort_keys = True, indent = 4)
        f_out.write(orjson.dumps(job_summary, option=orjson.OPT_SERIALIZE_NUMPY).decode("utf-8"))
    return job_summary

def zip_collections(events, counters):
    """Group the jagged <collection>_<var> branches by name. uproot's how="zip" groups them by their counts instead,
    which mixes up collections in files with only a few events (e.g. no muon and no photon in any event)."""
    groups, out = {}, {}
    for name in events.fields:
        collection, _, var = name.partition("_")
        if var and "n" + collection in counters and events[name].ndim > 1:
            groups.setdefault(collection, {})[var] = events[name]
        else:
            out[name] = events[name]
    out.update({collection: awkward.zip(fields) for collection, fields in groups.items()})
    return awkward.zip(out, depth_limit = 1)


def min_objects_zmmg(tree):
    """At least two muons and one photon, as required by the Z->mumugamma tag-and-probe tagger."""
    return (tree["nMuon"].array(library = "np") >= 2) & (tree["nPhoton"].array(library = "np") >= 1)


def min_objects_resolved(tree):
    """At least two electrons or two muons, the first requirement of the resolved cutflow."""
    return (tree["nMuon"].array(library = "np") >= 2) | (tree["nElectron"].array(library = "np") >= 2)


def min_objects_or_first(tree, event_cut):
    """Events of ``event_cut`` passing min_objects_resolved; the first event when none passes, as the taggers need at least one."""
    event_cut = awkward.to_numpy(event_cut)
    keep = event_cut & min_objects_resolved(tree)
    if not keep.any():
        keep[numpy.flatnonzero(event_cut)[:1]] = True
    return keep


def initial_weight_sum(tree, branches, event_cut, config):
    """Sum of the central weight before the taggers over all events of ``event_cut``, the "all" of the weighted cutflow (the
    denominator of the selection efficiency). Same corrections and weights as in run_analysis (generator weight, pileup and
    trigger SFs), from the electron, muon and pileup branches only."""
    year = config["sample"]["year"]
    light = [x for x in branches if x.startswith(("Electron_", "Muon_"))
             or x in ("run", "event", "luminosityBlock", "Generator_weight", "Pileup_nTrueInt")]
    events = read_events(tree, light, event_cut)
    events = electron_scale_smear_run3(events, year, False)
    events = muon_scale_smear_run3(events, year, False)
    sample = Sample(**config["sample"])
    events = SystematicsProducer(name = config["name"], options = config["systematics"], sample = sample).produce_weights(sample.prep(events))
    return float(numpy.sum(awkward.to_numpy(events[CENTRAL_WEIGHT]).astype("float64")))


def golden_json_count(tree, event_cut, year):
    """Number of events of ``event_cut`` in the golden json, applied to data by the tag sequence before the resolved tagger."""
    events = tree.arrays(["run", "luminosityBlock", "event"], library = "ak")[event_cut]
    return int(awkward.sum(GoldenJsonTagger(is_data = True, year = year).calculate_selection(events)[0]))


def add_smear_randoms(events, tree, event_cut, keep):
    """Give each photon and electron of the read events the random number it gets when all events of ``event_cut`` are read."""
    for collection, seed in (("Photon", PHOTON_SMEAR_SEED), ("Electron", ELECTRON_SMEAR_SEED)):
        n = tree["n" + collection].array(library = "np")[event_cut]
        randoms = numpy.random.default_rng(seed = seed).normal(loc = 0.0, scale = 1.0, size = int(n.sum()))
        events[collection, "smear_random"] = awkward.unflatten(randoms, n)[keep[event_cut]]
    return events


def read_events(tree, branches, keep, step = 200000):
    """Read the events selected by the mask ``keep`` in steps. Files hold up to 2M events and need 5-8 GB when read whole."""
    counters = {x for x in tree.keys() if x.startswith("n")}
    parts = [
        zip_collections(awkward.to_packed(tree.arrays(branches, library = "ak", entry_start = i, entry_stop = i + step)[keep[i:i + step]]), counters)
        for i in range(0, max(tree.num_entries, 1), step)
    ]
    return awkward.concatenate(parts) if len(parts) > 1 else parts[0]


class AnalysisManager():
    """
    Manages the running of an entire analysis.
    See HiggsDNA tutorial for more details:
        - https://sam-may.github.io/higgs_dna_tutorial.github.io/

    The ``AnalysisManager`` class is designed such that you can launch an instance through ``scripts/run_analysis.py``, kill the script, and then relaunch to resume running your analysis.
    ``AnalysisManager`` will periodically pickle itself to enable saving/loading its progress.
    This is safe to do and you don't need to worry about jobs being forgotten about and/or being submitted multiple times.
    Most attributes are not allowed to change when loading to prevent things like inconsistent mappings between input files and jobs between runnings. 
    
    If you are running an entirely new analysis, you must specify a ``config`` json or dict with the fields listed in ``REQUIRED_FIELDS``.

    If you are resuming a previously paused/killed instance, it is enough to just pass the ``output_dir`` of your previous run.
    When resuming a previously paused/killed instance (i.e. same ``output_dir``), it is possible to change the attributes listed in ``OVERWRITABLE_FIELDS``.
    All other attributes will be taken from the pickled instance.

    :param output_dir: path to output directory
    :type output_dir: str
    :param config: json/dictionary that specifies the physics content (samples, tag sequence, systematics) of an entire analysis
    :type config: dict or str, optional if and only if you specify an ``output_dir`` that has a pickled ``AnalysisManager`` instance from a previous run
    """
    REQUIRED_FIELDS = ["variables_of_interest", "tag_sequence", "systematics", "samples", "branches"] # these fields **must** be present in config file
    OVERWRITABLE_FIELDS = ["merge_outputs", "unretire_jobs", "retire_jobs", "reconfigure_jobs", "n_cores", "log-level", "log-file", "short", "with_skimmed"] # these fields can be safely changed between different runs
    # TODO: add functionality for switching between batch_system = "local" and batch_system = "condor" between runs
    DEFAULTS = { # kwargs with default values
            "name" : "my_analysis", # doesn't affect actual code, just for more informative printouts
            "function" : {
                "module_name" : "higgs_dna.analysis",
                "function_name" : "run_analysis"
            },
            "batch_system" : "condor",
            #"batch_system" : "local",
            "fpo" : None, # number of input files per output file (i.e. per job)
            "n_cores" : 5, # number of cores for local running
            "merge_outputs" : False,
            "unretire_jobs" : False,
            "retire_jobs" : False,
            "reconfigure_jobs" : False,
            "short" : False, # run only 1 job per sample x year
            "with_skimmed": False # whether to process skimmed files
    }

    def __init__(self, output_dir = "output", config = {}, **kwargs):
        self.output_dir = os.path.abspath(output_dir)
        self.pickle_file = self.output_dir + "/analysis_manager.pkl"
        self.summary_file = self.output_dir + "/summary.json"

        # Resuming a previous run?
        #   Check if there is a pickled AnalysisManager instance. If so, you only need to properly specify ``output_dir`` and everything else will be loaded from the pkl.
        if os.path.exists(self.pickle_file): # resuming a previous run
            logger.warning("[AnalysisManager : __init__] We are loading a saved pickle file '%s' -- please be sure this behavior is inteneded. If you want to run a completely new analysis, please specify a new ``output_dir``." % (self.pickle_file))
            if config:
                logger.warning("[AnalysisManager : __init__] A non-empty ``config`` arg was passed. This will be ignored and the ``AnalysisManager`` state will be loaded from the pkl file. If you are passing the same ``config`` that was used previously, it is safe to ignore this warning.")
            
            # Load pickled ``AnalysisManager`` instance
            with open(self.pickle_file, "rb") as f_in:
                saved_analysis_manager = dill.load(f_in)
            for attr, value in saved_analysis_manager.__dict__.items():
                logger.debug("[AnalysisManager : __init__] Setting attribute '%s' as : %s" % (attr, str(value)))
                setattr(self, attr, value)
            
            # Update overwritable kwargs and warn about any others
            for k,v in kwargs.items():
                if k in self.OVERWRITABLE_FIELDS:
                    # Check if this is already present in pickled instance, and if so, let the user know if it is being changed from its previous value.
                    if hasattr(self, k):
                        if not v == getattr(self, k):
                            logger.info("[AnalysisManager : __init__] Attribute '%s' is being updated from its previous value of '%s' -> '%s'." % (k, getattr(self, k), v))
                    logger.debug("[AnalysisManager : __init__] Setting attribute '%s' as : '%s'." % (k, v)) 
                    setattr(self, k, v)
                elif hasattr(self, k):
                    logger.warning("[AnalysisManager : __init__] kwarg '%s' with value '%s' was given to constructor, but will be ignored in favor of the pickled value '%s'." % (k, v, getattr(self, k)))
                else:
                    logger.warning("[AnalysisManager : __init__] Not sure what to do with kwarg '%s' with value '%s'." % (k, v))

            # Modify ``JobsManager`` and ``Task`` objects based on any updated values for ``OVERWRITABLE_FIELDS``
            self.modify_jobs()


        # Running a new analysis
        else:
            self.config = copy.deepcopy(load_config(config))
            logger.info("[AnalysisManager : __init__] Initializing a new AnalysisManager instance, as no previous pkl file was found to load state from.")

            # Check for required fields in config
            if any([x not in config.keys() for x in self.REQUIRED_FIELDS]):
                logger.exception("[AnalysisManager : __init__] The fields '%s' are required to be present in the ``config`` json/dict, but one or more were not found. The found keys were : '%s'." % (str(self.REQUIRED_FIELDS), str(config.keys())))
                raise ValueError()
            # Set config and kwargs as attributes
            for dicts in [config, kwargs]:
                for k,v in dicts.items():
                    logger.debug("[AnalysisManager : __init__] Setting attribute '%s' as : '%s'." % (k, v))
                    setattr(self, k, v)
            # Set any remaining attributes from default values
            for k,v in self.DEFAULTS.items():
                if not hasattr(self, k):
                    setattr(self, k, v)

            self.update_samples()

            # make output dir
            os.system("mkdir -p %s" % (self.output_dir))

            if self.variables_of_interest is None:
                self.variables_of_interest = []
            
            
            # Create jobs manager
            if self.batch_system.lower() in ["condor", "htcondor"]:
                self.jobs_manager = CondorManager(output_dir = self.output_dir)
            elif self.batch_system.lower() == "local":
                self.jobs_manager = LocalManager(output_dir = self.output_dir, n_cores = self.n_cores)

            # Check if --no_systematics option was given
            if self.no_systematics:
                self.systematics["no_systematics"] = True

            # Create samples manager
            self.sample_manager = SampleManager(**self.samples)

            # Test construction of tag sequence and systematics producer
            self.test_construction()

            self.prepared_analysis = False


    def update_samples(self):
        """
        Propagate correct behavior of --sample_list and --years args from command line.
        """
        # Check for command line updates to samples
        if hasattr(self, "years"):
            years = self.years.split(",")
            if not years == self.samples["years"]:
                logger.warning("[AnalysisManager : update_samples] Years were provided through the config as '%s', but were also specified from the command line as '%s', which is the version we will use." % (str(self.samples["years"]), str(years)))
                self.samples["years"] = years

        if hasattr(self, "sample_list"):
            samples = self.sample_list.split(",")
            if not samples == self.samples["sample_list"]:
                logger.warning("[AnalysisManager : update_samples] Sample list was provided through the config as '%s', but was also specified from the command line as '%s', which is the version we will use." % (str(self.samples["sample_list"]), str(samples)))
                self.samples["sample_list"] = samples

    def modify_jobs(self):
        """
        Modify the behavior of ``JobsManager`` and ``Task`` instances based on new values given through kwargs.
        """
        # Check if we switched batch system
        if self.batch_system == "local" and not isinstance(self.jobs_manager, LocalManager):
            logger.info("[AnalysisManager : modify_jobs] Converting all unfinished jobs from CondorJob -> LocalJob.")
            self.jobs_manager = self.jobs_manager.convert_to_local() # convert from CondorManager -> LocalManager
        elif self.batch_system.lower() in ["condor", "HTCondor"] and not isinstance(self.jobs_manager, CondorManager):
            logger.info("[AnalysisManager : modify_jobs] Converting all unfinished jobs from LocalJob -> CondorJob.")
            self.jobs_manager = self.jobs_manager.convert_to_condor() # convert from LocalManager -> CondorManager
            

        # Update n_cores for ``LocalManager``
        if isinstance(self.jobs_manager, LocalManager):
            self.jobs_manager.n_cores = self.n_cores

        # Check if we were previously running with --short, but was removed for this run
        if not self.short:
            prev_short = any([task.max_jobs >= 0 for task in self.jobs_manager.tasks])
            if prev_short:
                logger.info("[AnalysisManager : modify_jobs] It appears you previously ran with the ``--short`` option but have now removed it. Will submit the full set of jobs for each task.")
                for task in self.jobs_manager.tasks:
                    task.max_jobs = -1
                    task.create_jobs() # create the new jobs (old ones will not be overwritten)
                    self.jobs_manager.customized_jobs = False # need to configure the new jobs
                self.jobs_manager.remerge = self.merge_outputs

        # Reconfigure jobs
        if self.reconfigure_jobs:
            logger.info("[AnalysisManager : modify_jobs] Forcing reconfiguration of jobs (rewriting python configs, executables and condor_submit files).")
            self.jobs_manager.customized_jobs = False
            self.jobs_manager.submit_jobs(summarize = False, dry_run = True)

        # Retire jobs
        if self.retire_jobs:
            logger.warning("[AnalysisManager : modify_jobs] Retiring all unfinished jobs.")
            for task in self.jobs_manager.tasks:
                task.retire_jobs()

        # If ``merge_outputs`` and ``unretire_jobs`` selected, check if any jobs actually get unretired. If so, we need to remerge.
        if self.unretire_jobs:
            logger.info("[AnalysisManager : modify_jobs] Unretiring jobs that failed up to the maximum number of retries.")
            unretired_jobs = False
            for task in self.jobs_manager.tasks:
                task_unretired_jobs = task.unretire_jobs()
                unretired_jobs = unretired_jobs or task_unretired_jobs 

            self.jobs_manager.remerge = unretired_jobs and self.merge_outputs


    def test_construction(self):
        """
        Construct, but do not run, TagSequence and SystematicsProducer.
        """
        logger.info("[AnalysisManager: test_construction] Testing TagSequence and SystematicsProducer construction.")
        test_syst = SystematicsProducer(options = self.systematics)
        test_tags = TagSequence(tag_list = self.tag_sequence)
        logger.info("[AnalysisManager: test_construction] Constructed TagSeqeunce and SystematicsProducer successfully.")


    def run(self):
        """
        Prepare and run analysis until finished, then merge outputs if requested and print out some diagnostic info.
        The AnalysisManager frequently pickles itself throughout this function, so it can easily pick up right where it
        left off if the script is paused or killed.
        """
        logger.debug("[AnalysisManager : run] Running analysis '%s'." % self.name)

        # Measure runtime
        start = time.time()

        # Load samples
        logger.debug("[AnalysisManager : run] Loading samples.")
        self.samples = self.sample_manager.get_samples()
        self.save()

        if not self.prepared_analysis:
            self.prepare_analysis()
            self.save()

        logger.info("[AnalysisManager : run] Running %d tasks with %d total input files split over %d total jobs." % (len(self.jobs_manager.tasks), sum([len(x.files) for x in self.jobs_manager.tasks]), sum([len(x.jobs) for x in self.jobs_manager.tasks])))

        try:
            summary = self.jobs_manager.submit_jobs()
            if self.merge_outputs and self.jobs_manager.merge_completed_task_outputs():
                self.save()
            while not self.jobs_manager.complete():
                self.save()
                summary = self.jobs_manager.submit_jobs()
                if self.merge_outputs and self.jobs_manager.merge_completed_task_outputs():
                    self.save()
        except Exception:
            logger.exception("[AnalysisManager : run] Analysis failed while jobs were being submitted or monitored. Saving current state before exiting.")
            self.save()
            raise

        if self.merge_outputs and self.jobs_manager.merge_completed_task_outputs():
            self.save()

        self.jobs_manager.summarize()

        end = time.time() - start
        logger.info("[AnalysisManager : run] Finished running analysis '%s'. Elapsed time: %s (hours:minutes:seconds)." % (self.name, str(datetime.timedelta(seconds = end))))

        for task, info in summary.items():
            logger.debug("\n[AnalysisManager : run] Task '%s', PERFORMANCE summary" % (task))
            logger.debug(f"n_events_initial = {info['physics']['n_events_initial']}")
            logger.debug(f"runtime = {info['performance']['time']}")

            rate = float(info["physics"]["n_events_initial"]) / info["performance"]["time"] if info["performance"]["time"] > 0 else 0.0
            logger.debug("\t [PERFORMANCE : %s] Processed %d total events in %s (hours:minutes:seconds) of total runtime (%.2f Hz)." %
            (task,
             info["physics"]["n_events_initial"],
             str(datetime.timedelta(seconds = info["performance"]["time"])),
             rate))

            for portion in ["load", "syst", "taggers"]:
                if not info["performance"]["time"] > 0:
                    continue
                logger.debug("\t [PERFORMANCE : %s] Fraction of runtime spent on %s: %.2f percent" % (task, portion, (100. * info["performance"]["time_%s" % portion]) / info["performance"]["time"]))

            logger.debug("[AnalysisManager : run] Task '%s', PHYSICS summary" % (task)) 
            for syst_tag, n_events in info["physics"]["n_events_selected"].items():
                if not info["physics"]["n_events_initial"] > 0:
                    continue
                logger.debug("\t [PHYSICS : %s] events set '%s' has eff. of %.2f percent (all taggers)" % (task, syst_tag, (float(n_events) * 100.) / float(info["physics"]["n_events_initial"])))
            if "scale1fb" in info["physics"].keys():
                logger.info("\t [PHYSICS : %s] With a cross section times BF of %.9f pb and a sum of weights of %.9f, scale1fb for this sample is %.9f" % (task, info["physics"]["norm_factor"], info["physics"]["sum_weights"], info["physics"]["scale1fb"]))


        retired_jobs = []
        for task in self.jobs_manager.tasks:
            retired_jobs += [job for job in task.jobs if job.status == "retired"]

        if retired_jobs:
            logger.warning("[AnalysisManager : run] WARNING: there were %d retired jobs (meaning they failed up to the maximum number of retries). You may want to look into these:" % (len(retired_jobs)))
            for job in retired_jobs:
                logger.warning("\t %s" % job.name_full)

        self.summarize()


    def prepare_analysis(self):
        for sample in self.samples:
            task_branches = self.branches
            # Add extra branches which are always loaded, even if they are not explicitly specified in config
            if sample.is_data:
                task_branches += BRANCHES["data"][sample.year] + BRANCHES["data"]["any"]
            else:
                task_branches += BRANCHES["mc"][sample.year] + BRANCHES["mc"]["any"]

            # Make Sample instance json-able so we can save it in job config files
            jsonable_sample = copy.deepcopy(sample)
            jsonable_sample.files = [x.__dict__ for x in jsonable_sample.files]
            jsonable_sample = jsonable_sample.__dict__
            config = {
                "sample" : copy.deepcopy(jsonable_sample),
                "branches" : task_branches,
                "with_skimmed": self.with_skimmed # Pass the flag to the task config
            }
            # Add skimmed_files to task config if with_skimmed is True
            if self.with_skimmed:
                config["skimmed_files"] = [f.name for f in sample.skimmed_files] if hasattr(sample, "skimmed_files") and sample.skimmed_files else []
            else:
                config["skimmed_files"] = []

            # Pass MLPhoton friend-tree top-level config through to per-job configs.
            # Looked up from the top-level analysis config (config_dict).
            for k in ("mlphoton_friend", "mlphoton_parent_map", "mlphoton_dir", "mlphoton_tag"):
                if k in self.config:
                    config[k] = self.config[k]


            for x in ["systematics", "tag_sequence", "function", "variables_of_interest"]:
                config[x] = copy.deepcopy(getattr(self, x))

            if "branch_map" in self.config.keys():
                config["branch_map"] = copy.deepcopy(self.config["branch_map"])

            self.jobs_manager.add_task(
                    Task(
                        name = sample.name,
                        output_dir = self.output_dir + "/" + sample.name,
                        files = sample.files,
                        config = config,
                        fpo = self.fpo if self.fpo is not None else sample.fpo, 
                        max_jobs = 1 if self.short else -1
                    )
            )
        self.prepared_analysis = True


    def save(self):
        with open(self.pickle_file.replace(".pkl", "_temp.pkl"), "wb") as f_out:
            dill.dump(self, f_out)

        os.system("mv %s %s" % (self.pickle_file.replace(".pkl", "_temp.pkl"), self.pickle_file))


    def summarize(self):
        """
        Save map of sample_name : process_id so different samples can be distinguished in merged outputs.
        TODO: aggregate diagnostic info from Taggers and Systematics 
        """
        self.summary = {
            "sample_id_map" : self.sample_manager.process_id_map,
            "config" : self.config
        }

        for k,v in vars(self).items():
            if k == "summary":
                continue
            if k in self.summary["config"].keys():
                continue # don't double save things
            if is_json_serializable(v):
                self.summary[k] = v

        with open(self.summary_file, "w") as f_out:
            json.dump(self.summary, f_out, sort_keys = True, indent = 4)

    @staticmethod
    def get_file_handler(filename):
        xrootd_src = filename.startswith("root://")
        if not xrootd_src:
            return {"file_handler": uproot.MultithreadedFileSource} # otherwise the memory maps overload available Vmem
        elif xrootd_src:
            # uncomment below for MultithreadedXRootDSource
            return {"xrootd_handler": uproot.source.xrootd.MultithreadedXRootDSource}
        return {}

    @staticmethod
    def photon_scale_smear_method(config, year):
        """
        Pick the photon scale and smearing method for this era.

        "egm" is the central EGM calibration (Z->ee only, the historical
        default). "zeezmmg" is the two-stage Z->ee + Z->mumu+gamma calibration
        of ``egm_zeezmmg_systematics``. The analysis config wins, otherwise the
        HZA_PHOTON_SAS environment variable, otherwise "egm".
        """
        method = config.get("photon_scale_smear_method") or os.environ.get(
            "HZA_PHOTON_SAS", "egm"
        )
        method = str(method).lower()

        if method not in ("egm", "zeezmmg"):
            logger.warning(
                "[AnalysisManager] Unknown photon scale/smear method '%s', falling back to 'egm'.",
                method,
            )
            return "egm"

        if method == "zeezmmg" and not zeezmmg_supported(year):
            # Refuse to silently fall back: an era without a payload would then
            # be calibrated differently from the rest of the analysis.
            raise ValueError(
                "photon scale/smear method 'zeezmmg' requested for year %s, "
                "but no two-stage payload is shipped for it" % year
            )

        return method

    @staticmethod
    def skip_photon_scale_smear(config):
        for tag_config in config.get("tag_sequence", []):
            if tag_config.get("tagger") == "TnPZmmgTagger":
                return True
            if tag_config.get("module_name", "").endswith("tnp_zmmg_tagger"):
                return True
        return False

    @staticmethod
    def skip_mc_overlap(config):
        """
        The Z->mumugamma tag-and-probe takes its FSR photons from the DY sample itself and uses no
        DY+gamma sample, so the isolated-photon veto would remove the signal (pT > 9-10 GeV).
        """
        return any(
            t.get("tagger") == "TnPZmmgTagger" or t.get("module_name", "").endswith("tnp_zmmg_tagger")
            for t in config.get("tag_sequence", [])
        )

    @staticmethod
    def skim_resolved(config):
        """
        HZA_SKIM_RESOLVED=1: read only the events with the objects needed by the resolved tagger, to limit the memory.
        The initial events of the cutflow ("all") still count every event, as without the skim (Tagger.initial_events).
        """
        return os.environ.get("HZA_SKIM_RESOLVED", "0") == "1" and any(
            t.get("module_name", "").endswith("za_tagger_resolved") for t in config.get("tag_sequence", [])
        )

    @staticmethod
    def load_events(config):
        """
        Load all branches in ``branches`` from "Events" tree from all nanoAODs in ``files`` into a single zipped ``awkward.Array``.
        Also calculates and returns the sum of weights from nanoAOD "Runs" tree.        

        :param files: list of files
        :type files: list of str
        :param branches: list of branches. If any branches are requested that are not present in the input nanoAOD, they will be silently omitted.
        :type branches: list of str or tuple
        :returns: array of events, sum of weights
        :rtype: awkward.Array, float
        """
        events = []
        sum_weights = 0
        # Generator weight sum in each event % 25 class before any selection, for the 11:11:3 split of the 2024 MC
        # between 2024, 2025 and 2026 at the p2root step (kept in the job and task summaries)
        sum_weights_mod25 = numpy.zeros(25)
        n_not_read = 0  # events left out by the skim, still counted in n_events of the job summary
        n_golden = 0  # skim, data: "all" of the cutflow, which comes after the golden json
        sum_weights_initial = 0.  # skim, simulation: weighted "all" of the cutflow, see initial_weight_sum

        files = config["files"]
        # skimmed_files will be fetched conditionally
        branches = config["branches"]
        is_data = config["sample"]["is_data"]
        year = config["sample"]["year"]
        skip_photon_scale_smear = AnalysisManager.skip_photon_scale_smear(config)
        photon_sas_method = AnalysisManager.photon_scale_smear_method(config, year)

        with_skimmed = config.get("with_skimmed", False)
        skimmed_files_paths = config.get("skimmed_files", []) # Get paths, default to empty list

        # MLPhoton friend-tree integration (slim MLNanoAOD via event-ID JOIN).
        # Activated when the sample config defines mlphoton_friend = true and
        # provides mlphoton_parent_map / mlphoton_dir / mlphoton_tag.
        mlphoton_friend = config.get("mlphoton_friend", False)
        _ml_loader_attach = None
        if mlphoton_friend:
            try:
                from higgs_dna.utils.mlphoton_loader import attach_mlphoton, load_parent_map
                _ml_parent_map = load_parent_map(config["mlphoton_parent_map"])
                _ml_dir        = config["mlphoton_dir"]
                _ml_tag        = config["mlphoton_tag"]
                logger.info("[MLPhoton friend] enabled: dir=%s tag=%s map=%s",
                            _ml_dir, _ml_tag, config["mlphoton_parent_map"])
                def _ml_loader_attach(ev, nano_url):
                    return attach_mlphoton(ev, nano_url, _ml_parent_map, _ml_dir, _ml_tag, logger=logger)
            except Exception as e:
                # A requested friend that cannot be set up must fail the job:
                # silently running without it yields outputs that lack every
                # MLPhoton column (see mlphoton_loader.STRICT).
                if os.environ.get("HZA_MLPHOTON_STRICT", "1") == "1":
                    raise
                logger.warning(f"[MLPhoton friend] disabled — setup failed: {e}")
                _ml_loader_attach = None

        for file_idx, file in enumerate(files):
            # Process the main file first
            f, _staged_main = stage_and_open(file, label = "nanoaod")

            runs = f["Runs"]
            tree = f["Events"]

            if "Generator_weight" in tree.keys():
                sum_genWeight = numpy.sum(tree["Generator_weight"])
                sum_weights += sum_genWeight #FIXME: use genWeight or Generator_weight
                sum_weights_mod25 += numpy.bincount(
                    (tree["event"].array(library = "np") % 25).astype(int),
                    weights = tree["Generator_weight"].array(library = "np").astype(float), minlength = 25)
                logger.info("[AnalysisManager : GeneratorWeightSum] Sum of Generator_weight: {}".format(sum_genWeight))
                unique_values = numpy.unique(tree["Generator_weight"])
                for i, value in enumerate(unique_values):
                    unique_counts = numpy.sum(tree["Generator_weight"] == value)
                    logger.info("[AnalysisManager : GeneratorWeight] Unique values of Generator_weight: {}, numbers: {}".format(value, unique_counts))
                    
            # Get events that is not duplicated or overlapped
            if is_data:
                duplicated_sample_remover = DuplicatedSamplesTagger(is_data=is_data)
                duplicated_remove_cut = duplicated_sample_remover.calculate_selection(file, tree)

                trimmed_branches = [x for x in branches if x in tree.keys()]
                if AnalysisManager.skip_mc_overlap(config):  # zmmg tag-and-probe
                    events_file = read_events(tree, trimmed_branches, awkward.to_numpy(duplicated_remove_cut) & min_objects_zmmg(tree))
                elif AnalysisManager.skim_resolved(config):
                    n_not_read += int(awkward.sum(duplicated_remove_cut))
                    n_golden += golden_json_count(tree, awkward.to_numpy(duplicated_remove_cut), year)
                    events_file = read_events(tree, trimmed_branches, min_objects_or_first(tree, duplicated_remove_cut))
                    n_not_read -= len(events_file)
                else:
                    events_file = zip_collections(tree.arrays(trimmed_branches, library = "ak"), {x for x in tree.keys() if x.startswith("n")})
                    events_file = events_file[duplicated_remove_cut]
            else:
                mc_overlap_remover = MCOverlapTagger(is_data=is_data, year=year)
                if AnalysisManager.skip_mc_overlap(config):
                    logger.info("[AnalysisManager : LoadEvents] MC overlap veto not applied for zmmg tag-and-probe.")
                    overlap_cut = tree["run"].array(library = "ak") >= 0
                else:
                    overlap_cut = mc_overlap_remover.overlap_selection(file, tree)

                trimmed_branches = [x for x in branches if x in tree.keys()]
                if file_idx == 0:
                    _absent = sorted(set(branches) - set(trimmed_branches))
                    if _absent:
                        logger.warning("[AnalysisManager : LoadEvents] %d requested branches are not in the "
                                       "input and are skipped: %s", len(_absent), _absent)
                if AnalysisManager.skip_mc_overlap(config):  # the LHE weights are not used by the zmmg tag-and-probe
                    events_file = read_events(tree, trimmed_branches, awkward.to_numpy(overlap_cut) & min_objects_zmmg(tree))
                elif AnalysisManager.skim_resolved(config):
                    if int(year[:4]) < 2020:
                        raise NotImplementedError("HZA_SKIM_RESOLVED: the initial weight sum does not include the Run 2 muon corrections yet")
                    all_cut = awkward.to_numpy(overlap_cut)
                    n_not_read += int(all_cut.sum())
                    sum_weights_initial += initial_weight_sum(tree, trimmed_branches, all_cut, config)
                    overlap_cut = min_objects_or_first(tree, all_cut)
                    n_not_read -= int(overlap_cut.sum())
                    events_file = read_events(tree, trimmed_branches, overlap_cut)
                    events_file = add_smear_randoms(events_file, tree, all_cut, overlap_cut)
                    events_file = attach_lhe_weights(events_file, tree, overlap_cut)
                else:
                    events_file = zip_collections(tree.arrays(trimmed_branches, library = "ak"), {x for x in tree.keys() if x.startswith("n")})
                    events_file = events_file[overlap_cut]
                    events_file = attach_lhe_weights(events_file, tree, overlap_cut)

            # Year of the MC campaign for the pileup weight, which may differ from the year of the corrections
            if not is_data:
                events_file["mcPileupProfile"] = numpy.full(len(events_file), mc_profile_index(file))

            # Supercluster eta for the photon ID and electron-veto SFs and the effective-area regions of the Run 3 photon ID
            # (tools/SC_eta.py, as in HZgamma). Not set when the inputs are not in the branches; the users raise if it is needed.
            if "Photon" in events_file.fields:
                has_pv = all("PV_" + x in events_file.fields for x in "xyz")
                if {"isScEtaEB", "isScEtaEE"} <= set(events_file.Photon.fields) and (
                    has_pv or "superclusterEta" in events_file.Photon.fields
                ):
                    pv = awkward.zip({x: events_file["PV_" + x] for x in "xyz"}) if has_pv else None
                    events_file["Photon"] = add_photon_SC_eta(events_file.Photon, pv)

            # Uncalibrated photon pt, kept so the merged tagger can transfer the photon EGM
            # calibration (pt / pt_raw, nominal or the active scale/smearing variation) to the
            # dR-matched MLPhoton, whose pt comes from raw EB rechit clusters. Run 2 NanoAODv9
            # stores the calibrated pt and eCorr = calibrated/uncalibrated energy; without eCorr
            # pt_raw is not set and the merged tagger raises instead of leaving MLPhoton uncalibrated.
            if "Photon" in events_file.fields and "pt" in events_file.Photon.fields:
                if int(year[:4]) > 2020:
                    events_file["Photon", "pt_raw"] = events_file.Photon.pt
                elif "eCorr" in events_file.Photon.fields:
                    events_file["Photon", "pt_raw"] = events_file.Photon.pt / events_file.Photon.eCorr

            if int(year[:4]) < 2020:
                # Run 2 UL NanoAODv9: the EGM scale and smearing are already applied to
                # Electron/Photon pt; muons get the Rochester correction (as in HZgamma).
                if is_data != ("genWeight" not in events_file.fields):
                    raise RuntimeError("[AnalysisManager : LoadEvents] is_data=%s inconsistent with the "
                                       "presence of genWeight" % is_data)
                events_file = muon_pt_rochester_run2(None, events_file, year)
                if not is_data:
                    # Rochester scale / resolution uncertainties (nano2pico definitions, as in HZgamma
                    # 77c9ecff), stored like the Run 3 ScaRe branches used by the Muon_scale /
                    # Muon_smear systematics: scale = absolute pt, smear = difference to nominal
                    # (applied additively).
                    _mu_counts = awkward.num(events_file.Muon.pt)
                    _mu_nom = awkward.to_numpy(awkward.flatten(events_file.Muon.pt))
                    _mu_s = muon_pt_rochester_run2(None, events_file, year, unc_type="Scale", is_correction=False)
                    _mu_r = muon_pt_rochester_run2(None, events_file, year, unc_type="Resolution", is_correction=False)
                    events_file["Muon", "scaleUp_pt"] = awkward.unflatten(_mu_s[:, 0], _mu_counts)
                    events_file["Muon", "scaleDown_pt"] = awkward.unflatten(_mu_s[:, 1], _mu_counts)
                    events_file["Muon", "smearUp_pt"] = awkward.unflatten(_mu_r[:, 0] - _mu_nom, _mu_counts)
                    events_file["Muon", "smearDown_pt"] = awkward.unflatten(_mu_r[:, 1] - _mu_nom, _mu_counts)
                if file_idx == 0:
                    logger.info("[AnalysisManager : LoadEvents] Run 2: Rochester muon correction applied; "
                                "Muon ptErr is the NanoAODv9 ptErr (no bsConstrainedPtErr in v9).")

            if int(year[:4]) > 2020:
                if skip_photon_scale_smear:
                    logger.info(
                        "[AnalysisManager : LoadEvents] Skipping photon scale/smear for zmmg tag-and-probe."
                    )
                else:
                    if photon_sas_method == "zeezmmg":
                        events_file = photon_scale_smear_zeezmmg_run3(events_file, year, is_data)
                    else:
                        events_file = photon_scale_smear_run3(events_file, year, is_data)
                    # The Z->mumu+gamma stage is photon-only: electrons keep the
                    # central EGM calibration in both methods.
                    events_file = electron_scale_smear_run3(events_file, year, is_data)
                events_file = muon_scale_smear_run3(events_file, year, is_data)

                # events_file = muon_scale_smear_run3(events_file, year, is_data)
                # logger.info("Muon fields after MuonScaRe: %s", events_file["Muon"].fields)

                # events_file = muon_scale_run3(events_file, year, is_data)
                # jet pt correction
                # if is_data:
                #     if "2022postEE" in year:
                #         period = re.search(r"Run2022([A-Z]+)", file).group(1)
                #         events_file = pt_correction_data(events_file, year, period)
                #     else:
                #         events_file = pt_correction_data(events_file, year)
                # else:
                #     events_file = pt_correction_mc(events_file, year)

            f.close()
            # Drop the staged copies as soon as the file is closed: with fpo=4
            # keeping them all would hold several GB of scratch for no reason.
            for _p in (locals().get("_staged_main"), locals().get("_staged_skim")):
                if _p and os.path.exists(_p):
                    try:
                        os.remove(_p)
                    except OSError:
                        pass
            _staged_main = _staged_skim = None

            # MLPhoton friend-tree attach (event-ID JOIN). Happens BEFORE the
            # legacy with_skimmed merge so the tagger sees events.MLPhoton.
            if _ml_loader_attach is not None:
                try:
                    events_file = _ml_loader_attach(events_file, file)
                except Exception as e:
                    if os.environ.get("HZA_MLPHOTON_STRICT", "1") == "1":
                        raise
                    logger.warning(f"[MLPhoton friend] attach failed for {file}: {e}")

            # Process corresponding skimmed file if available (only for MC)
            if with_skimmed and not is_data and file_idx < len(skimmed_files_paths):
                skimmed_file = skimmed_files_paths[file_idx]
                logger.debug("[AnalysisManager : Load skimmed file] Processing skimmed file for %s: %s" % (file, skimmed_file))
                
                f_skimmed, _staged_skim = stage_and_open(skimmed_file, label = "skimmed")
                
                tree_skimmed = f_skimmed["Events"]
                
                if "Generator_weight" in tree_skimmed.keys():
                    sum_genWeight_skimmed = numpy.sum(tree_skimmed["Generator_weight"])
                    sum_weights += sum_genWeight_skimmed
                    logger.info("[AnalysisManager : GeneratorWeightSum Skimmed] Sum of Generator_weight: {}".format(sum_genWeight_skimmed))
                    unique_values = numpy.unique(tree_skimmed["Generator_weight"])
                    for i, value in enumerate(unique_values):
                        unique_counts = numpy.sum(tree_skimmed["Generator_weight"] == value)
                        logger.info("[AnalysisManager : GeneratorWeight Skimmed] Unique values of Generator_weight: {}, numbers: {}".format(value, unique_counts))

                trimmed_branches_skimmed = [x for x in branches if x in tree_skimmed.keys()]
                events_skimmed_file = tree_skimmed.arrays(trimmed_branches_skimmed, library = "ak", how = "zip") 
                events_skimmed_file = events_skimmed_file[overlap_cut]
                
                f_skimmed.close()
                logger.debug("[AnalysisManager : Load events_skimmed_file] Sample type for %s: %s" % (skimmed_file, events_skimmed_file.type))

                # Merge skimmed file data into main events
                # add muon sys
                if "Muon" in events_file.fields and "Muon" in events_skimmed_file.fields:
                    events_keys_muon = events_file.Muon.fields  
                    skimmed_keys_muon = events_skimmed_file.Muon.fields
                    extra_keys = [key for key in skimmed_keys_muon if key not in events_keys_muon] 
                    for key in extra_keys:
                        events_file['Muon'] = awkward.with_field(events_file['Muon'], events_skimmed_file['Muon'][key], key)
                
                # add photon sys (only for years < 2020)
                if (int(year[:4]) < 2020) and "Photon" in events_file.fields and "Photon" in events_skimmed_file.fields:
                    events_keys_photon = events_file.Photon.fields  
                    skimmed_keys_photon = events_skimmed_file.Photon.fields
                    extra_keys = [key for key in skimmed_keys_photon if key not in events_keys_photon] 
                    for key in extra_keys:
                        events_file['Photon'] = awkward.with_field(events_file['Photon'], events_skimmed_file['Photon'][key], key)
                
                # add jets sys
                if "Jet" in events_file.fields and "Jet" in events_skimmed_file.fields:
                    events_keys_jet = events_file.Jet.fields
                    skimmed_keys_jet = events_skimmed_file.Jet.fields
                    extra_keys = [key for key in skimmed_keys_jet if key not in events_keys_jet]
                    for key in extra_keys:
                        events_file['Jet'] = awkward.with_field(events_file['Jet'], events_skimmed_file['Jet'][key], key)
                
                # add MET sys and other fields
                events_keys_other = events_file.fields
                skimmed_keys_other = events_skimmed_file.fields
                extra_keys = [key for key in skimmed_keys_other if key not in events_keys_other]
                for key in extra_keys:
                    events_file = awkward.with_field(events_file, events_skimmed_file[key], key)
                    
            
            # # FIXME: DANGEROUS!
            # events_file = events_file[(events_file["run"]==316470) & (events_file["luminosityBlock"]==370) & (events_file["event"]==486186232)]
            events.append(events_file)

        events = awkward.concatenate(events)

        config["n_events_not_read"] = n_not_read
        if not is_data and AnalysisManager.skim_resolved(config):
            config["sum_weights_initial"] = sum_weights_initial
        if is_data and AnalysisManager.skim_resolved(config):
            config["n_events_golden_json"] = n_golden
        if not is_data and not with_skimmed:
            config["sum_weights_mod25"] = sum_weights_mod25.tolist()
        return events, float(sum_weights)


    @staticmethod
    def write_events(events, save_branches, name, syst_tag):
        """
        For each set of events in ``events``, saves all fields in ``save_branches`` to a .parquet file.

        :param events: dictionary of systematic variations with independent collections : array of events
        :type events: dict
        :param save_branches: list of fields to save in output file
        :type save_branches: list of str or tuple or list
        :param name: name template for output files, which will be updated based on each key of ``events``
        :type name: str
        :returns: dictionary of keys from ``events`` : parquet file
        :rtype: dict
        """
        out_name = "%s_%s.parquet" % (name, syst_tag)

        if len(events) == 0:
            logger.debug("[bold yellow]Empty events array, skipping writing to parquet.[/bold yellow]")
            return out_name

        save_map = {}
        for branch in save_branches:
            if isinstance(branch, tuple) or isinstance(branch, list):
                save_name = "_".join(branch)
                if isinstance(branch, list):
                    branch = tuple(branch)
            else:
                save_name = branch
            if isinstance(branch, tuple):
                present = branch[1] in events[branch[0]].fields
            else:
                present = branch in events.fields
            if not present:
                logger.warning("[AnalysisManager : write_events] Branch '%s' was not found in events array. This may be expected (e.g. gen info for a data file), but please ensure this makes sense to you." % str(branch))
                continue
            save_map[save_name] = events[branch]

        for field in events.fields:
            if "weight_" in field and not field in save_map.keys():
                save_map[field] = events[field]

        events = awkward.zip(save_map, depth_limit=1)
        logger.debug("[AnalysisManager : write_events] Writing output file '%s'." % (out_name))

        if len(events) == 1:
            logger.info("[bold yellow]Single event found, converting to pyarrow table before writing to parquet.[/bold yellow]")
            arrow_table = awkward.to_arrow_table(events)
            if condor:
                pyarrow.parquet.write_table(arrow_table, out_name.split("/")[-1])
            else:
                pyarrow.parquet.write_table(arrow_table, out_name)
        else:
            if condor:
                awkward.to_parquet(events, out_name.split("/")[-1])
            else:
                awkward.to_parquet(events, out_name)
        return out_name
