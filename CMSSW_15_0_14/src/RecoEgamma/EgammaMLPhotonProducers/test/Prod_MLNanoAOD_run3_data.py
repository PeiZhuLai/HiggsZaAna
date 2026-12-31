"""
MLPhoton + NanoAOD production for Run3 data, multi-era (2022 / 2023 / 2024).

Inputs : Run3 data MINIAOD (any 22Sep2023 re-reco for 2022/2023, MINIv6NANOv15 for 2024)
Outputs: standard NanoAOD tables + MLPhoton table

Usage:
    cmsRun Prod_MLNanoAOD_run3_data.py \\
        inputFiles=root://cms-xrd-global.cern.ch//store/...MINIAOD.root \\
        outputFile=mlnano_data.root \\
        year=2024 \\
        maxEvents=100

year accepts: 2022preEE, 2022postEE, 2023preBPix, 2023postBPix, 2024
"""

import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("year", "2024",
                 VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Data-taking year (2022preEE/2022postEE/2023preBPix/2023postBPix/2024)")
options.parseArguments()

# ---- era selection based on year ----
if options.year.startswith("2024"):
    from Configuration.Eras.Era_Run3_2024_cff import Run3_2024 as ERA
elif options.year.startswith("2023"):
    from Configuration.Eras.Era_Run3_2023_cff import Run3_2023 as ERA
elif options.year.startswith("2022"):
    from Configuration.Eras.Era_Run3_cff import Run3 as ERA
else:
    raise RuntimeError(f"Unsupported year: {options.year}")

process = cms.Process("MLNANO", ERA)

process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.EventContent.EventContent_cff")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("PhysicsTools.NanoAOD.nano_cff")
process.load("Configuration.StandardSequences.EndOfProcess_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*options.inputFiles),
    secondaryFileNames=cms.untracked.vstring(),
)
process.options = cms.untracked.PSet()
process.configurationMetadata = cms.untracked.PSet(
    annotation=cms.untracked.string("MLNANO_data nevts:{}".format(options.maxEvents)),
    name=cms.untracked.string("Applications"),
    version=cms.untracked.string("$Revision: 1.0 $"),
)

CMSSW_BASE = os.environ["CMSSW_BASE"]
process.mlphotons = cms.EDProducer(
    "MLPhotonProducer",
    collectionLabel=cms.string("mlphotons"),
    classifierPath=cms.string(CMSSW_BASE + "/src/RecoEgamma/EgammaMLPhotonProducers/data/classifier.onnx"),
    regressorPath=cms.string(CMSSW_BASE + "/src/RecoEgamma/EgammaMLPhotonProducers/data/regressor.onnx"),
    clusterInputTag=cms.InputTag("reducedEgamma", "reducedEBEEClusters"),
    HEEInputTag=cms.InputTag("reducedEgamma", "reducedEERecHits"),
    HEBInputTag=cms.InputTag("reducedEgamma", "reducedEBRecHits"),
    pfcandInputTag=cms.InputTag("packedPFCandidates"),
    vtxInputTag=cms.InputTag("offlineSlimmedPrimaryVertices"),
    pfCandInputTag=cms.InputTag("packedPFCandidates"),
)

from PhysicsTools.NanoAOD.common_cff import P4Vars, Var
process.mlphotonsTable = cms.EDProducer(
    "SimpleMLPhotonFlatTableProducer",
    src=cms.InputTag("mlphotons", "mlphotons"),
    name=cms.string("MLPhoton"),
    doc=cms.string("MLPhoton candidates: regressed m_Gamma + classifier scores"),
    singleton=cms.bool(False),
    cut=cms.string(""),
    variables=cms.PSet(
        P4Vars,
        massEnergyRatio=Var("massEnergyRatio()", float, doc="regressed m_Gamma / energy"),
        diphotonScore=Var("diphotonScore()", float, doc="Diphoton classifier score"),
        monophotonScore=Var("monophotonScore()", float, doc="Single-photon classifier score"),
        hadronScore=Var("hadronScore()", float, doc="Hadronic classifier score"),
        pfIsolation=Var("pfIsolation()", float, doc="PF cone-0.3 isolation ratio"),
        r1=Var("r1()", float, doc="shower-shape ratio r1"),
        r2=Var("r2()", float, doc="shower-shape ratio r2"),
        r3=Var("r3()", float, doc="shower-shape ratio r3"),
        pfAddN=Var("pfAddN()", int, doc="number of PF photons (pT > 2, dR < 0.15, no crystals in MiniAOD) added to the cluster"),
        ptPF=Var("ptPF()", float, doc="pt of the cluster plus the added PF photons"),
        etaPF=Var("etaPF()", float, doc="eta of the cluster plus the added PF photons"),
        phiPF=Var("phiPF()", float, doc="phi of the cluster plus the added PF photons"),
        massPF=Var("massPF()", float, doc="mass of the cluster plus the added PF photons; equal to mass if none"),
    ),
)

process.NANOAODoutput = cms.OutputModule(
    "NanoAODOutputModule",
    compressionAlgorithm=cms.untracked.string("LZMA"),
    compressionLevel=cms.untracked.int32(9),
    dataset=cms.untracked.PSet(
        dataTier=cms.untracked.string("NANOAOD"),
        filterName=cms.untracked.string(""),
    ),
    fileName=cms.untracked.string(options.outputFile or "mlnano_data_run3.root"),
    # Slim output: only keep MLPhoton flat table.
    # run/luminosityBlock/event come along automatically with the Events tree.
    # Standard NanoAOD content joins back from NanoAODv15 via friend tree.
    outputCommands=cms.untracked.vstring(
        "drop *",
        "keep nanoaodFlatTable_mlphotonsTable_*_*",
    ),
)

# `auto:run3_data` resolves to the correct GT for each Run3 era automatically.
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, "auto:run3_data", "")

process.mlphotons_step      = cms.Path(process.mlphotons)
process.mlphotonsTable_step = cms.Path(process.mlphotonsTable)
process.endjob_step         = cms.EndPath(process.endOfProcess)
process.NANOAODoutput_step  = cms.EndPath(process.NANOAODoutput)

# Slim production: skip nanoSequence entirely. We only need MLPhoton; the
# standard NanoAOD tables live in the upstream NanoAODv15 file.
process.schedule = cms.Schedule(
    process.mlphotons_step,
    process.mlphotonsTable_step,
    process.endjob_step,
    process.NANOAODoutput_step,
)

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from PhysicsTools.NanoAOD.nano_cff import nanoAOD_customizeCommon
process = nanoAOD_customizeCommon(process)

process.add_(cms.Service("InitRootHandlers", EnableIMT=cms.untracked.bool(False)))
process.MessageLogger.cerr.FwkReport.reportEvery = 1000

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
