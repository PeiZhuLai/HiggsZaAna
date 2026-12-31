"""
MLPhoton table for the Run 2 UL MiniAODv2 samples (simulation and data).
Same producer, columns and output as Prod_MLNanoAOD_run3_mc.py; only the era and the global tag differ.

    cmsRun Prod_MLNanoAOD_run2.py inputFiles=root://...  outputFile=x.root  year=2017  isMC=1
year: 2016preVFP, 2016postVFP, 2017, 2018
"""

import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.register("year", "2017", VarParsing.multiplicity.singleton, VarParsing.varType.string, "2016preVFP, 2016postVFP, 2017 or 2018")
options.register("isMC", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, "1 = simulation, 0 = data")
options.parseArguments()

if options.year == "2016preVFP":
    from Configuration.Eras.Era_Run2_2016_HIPM_cff import Run2_2016_HIPM as ERA
    _GT = "106X_mcRun2_asymptotic_preVFP_v11"
elif options.year == "2016postVFP":
    from Configuration.Eras.Era_Run2_2016_cff import Run2_2016 as ERA
    _GT = "106X_mcRun2_asymptotic_v17"
elif options.year == "2017":
    from Configuration.Eras.Era_Run2_2017_cff import Run2_2017 as ERA
    _GT = "106X_mc2017_realistic_v9"
elif options.year == "2018":
    from Configuration.Eras.Era_Run2_2018_cff import Run2_2018 as ERA
    _GT = "106X_upgrade2018_realistic_v16_L1v1"
else:
    raise RuntimeError(f"Unsupported year: {options.year}")
if not options.isMC:
    _GT = "106X_dataRun2_v37"   # UL data

process = cms.Process("MLNANO", ERA)

process.load("Configuration.StandardSequences.Services_cff")
process.load("SimGeneral.HepPDTESSource.pythiapdt_cfi")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.EventContent.EventContent_cff")
process.load("SimGeneral.MixingModule.mixNoPU_cfi")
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
    annotation=cms.untracked.string("MLNANO nevts:{}".format(options.maxEvents)),
    name=cms.untracked.string("Applications"),
    version=cms.untracked.string("$Revision: 1.0 $"),
)

# ----------------------------------------------------------------------
# MLPhotonProducer
# Note: InputTag process name is left empty so CMSSW auto-resolves
#       it against whatever PAT process the MiniAOD was written with.
# ----------------------------------------------------------------------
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

process.NANOAODSIMoutput = cms.OutputModule(
    "NanoAODOutputModule",
    compressionAlgorithm=cms.untracked.string("LZMA"),
    compressionLevel=cms.untracked.int32(9),
    dataset=cms.untracked.PSet(
        dataTier=cms.untracked.string("NANOAODSIM" if options.isMC else "NANOAOD"),
        filterName=cms.untracked.string(""),
    ),
    fileName=cms.untracked.string(options.outputFile or "mlnano_run3.root"),
    # Slim output: only keep MLPhoton flat table; run/luminosityBlock/event are
    # part of the Events tree skeleton and are written automatically.
    # Standard NanoAOD content (Photon, Electron, Muon, Jet, HLT, L1, ...) is
    # NOT duplicated — downstream HiggsDNA reads those from the existing
    # NanoAODv15 files via friend tree on (run, luminosityBlock, event).
    outputCommands=cms.untracked.vstring(
        "drop *",
        "keep nanoaodFlatTable_mlphotonsTable_*_*",
    ),
)

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, _GT, "")

process.mlphotons_step = cms.Path(process.mlphotons)
process.mlphotonsTable_step = cms.Path(process.mlphotonsTable)
process.endjob_step = cms.EndPath(process.endOfProcess)
process.NANOAODSIMoutput_step = cms.EndPath(process.NANOAODSIMoutput)

# Slim production: skip nanoSequenceMC entirely. We only need MLPhoton; the
# standard NanoAOD tables (Photon/Electron/Muon/Jet/HLT/L1/...) live in the
# upstream NanoAODv15 file that HiggsDNA reads as the main input.
process.schedule = cms.Schedule(
    process.mlphotons_step,
    process.mlphotonsTable_step,
    process.endjob_step,
    process.NANOAODSIMoutput_step,
)

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from PhysicsTools.NanoAOD.nano_cff import nanoAOD_customizeCommon
process = nanoAOD_customizeCommon(process)

process.add_(cms.Service("InitRootHandlers", EnableIMT=cms.untracked.bool(False)))
process.MessageLogger.cerr.FwkReport.reportEvery = 1000

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
