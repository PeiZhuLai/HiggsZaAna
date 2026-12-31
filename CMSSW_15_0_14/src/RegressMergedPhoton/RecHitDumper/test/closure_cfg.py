"""
cmsRun cfg for the MLPhoton CLOSURE TEST (and for building training samples).

Runs the online MLPhotonProducer and the EBRecHitDumper over the SAME events in
one job, so the output TTree contains, per event:

  * the raw EB RecHits the producer saw   (rh_*)
  * the primary vertex it used            (pv_*)
  * gen-level truth for labelling         (genALP_*, gp_*)
  * the producer's own MLPhoton output    (ml_*)

training/closure_test.py then re-clusters rh_* offline in python, runs the same
ONNX models, and requires the result to reproduce ml_* event by event. Only once
that passes is the offline preprocessing trusted enough to train on.

Usage:
    cmsRun closure_cfg.py \\
        inputFiles=root://...MiniAODSIM.root \\
        outputFile=/eos/home-p/pelai/HZa/root_rechit/closure_M0p5.root \\
        maxEvents=200

For data (no gen block), pass isMC=0.

Input : MiniAOD (Run3 2024 signal by default -- change globalTag/era for others)
Output: TTree 'dumper/rechits' in the file given by outputFile
"""

import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run3_2024_cff import Run3_2024

options = VarParsing("analysis")
options.register(
    "isMC", 1, VarParsing.multiplicity.singleton, VarParsing.varType.int,
    "1 = MC (fill gen block), 0 = data",
)
options.register(
    "globalTag", "150X_mcRun3_2024_realistic_v2",
    VarParsing.multiplicity.singleton, VarParsing.varType.string,
    "Global tag matching the input MiniAOD campaign",
)
options.register(
    "minHitEnergy", 0.0, VarParsing.multiplicity.singleton, VarParsing.varType.float,
    "RecHit energy threshold. Keep at 0.0: MLPhotonProducer clusters every hit "
    "with E > 0, so any higher cut here silently breaks the closure.",
)
options.register(
    "outFile", "", VarParsing.multiplicity.singleton, VarParsing.varType.string,
    "Output path, used verbatim. Prefer this over VarParsing's own outputFile, "
    "which silently rewrites the name to <stem>_numEvent<N>.root and so cannot "
    "be predicted by the caller.",
)
options.parseArguments()

process = cms.Process("MLCLOSURE", Run3_2024)

process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, options.globalTag, "")

process.MessageLogger.cerr.FwkReport.reportEvery = 10

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents or 200))

process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*options.inputFiles),
    secondaryFileNames=cms.untracked.vstring(),
)

CMSSW_BASE = os.environ["CMSSW_BASE"]
DATA_DIR = os.path.join(CMSSW_BASE, "src", "RecoEgamma", "EgammaMLPhotonProducers", "data")

# Online producer -- identical configuration to Prod_MLNanoAODv9_mc.py so the
# closure compares like with like.
process.mlphotons = cms.EDProducer(
    "MLPhotonProducer",
    collectionLabel=cms.string("mlphotons"),
    classifierPath=cms.string(os.path.join(DATA_DIR, "classifier.onnx")),
    regressorPath=cms.string(os.path.join(DATA_DIR, "regressor.onnx")),
    clusterInputTag=cms.InputTag("reducedEgamma", "reducedEBEEClusters"),
    HEEInputTag=cms.InputTag("reducedEgamma", "reducedEERecHits"),
    HEBInputTag=cms.InputTag("reducedEgamma", "reducedEBRecHits"),
    pfcandInputTag=cms.InputTag("packedPFCandidates"),
    vtxInputTag=cms.InputTag("offlineSlimmedPrimaryVertices"),
    pfCandInputTag=cms.InputTag("packedPFCandidates"),
)

process.dumper = cms.EDAnalyzer(
    "EBRecHitDumper",
    ebRecHits=cms.InputTag("reducedEgamma", "reducedEBRecHits"),
    genParticles=cms.InputTag("prunedGenParticles" if options.isMC else ""),
    minHitEnergy=cms.double(options.minHitEnergy),
    minGenParticlePt=cms.double(0.5),
    vertices=cms.InputTag("offlineSlimmedPrimaryVertices"),
    mlPhotons=cms.InputTag("mlphotons", "mlphotons"),
)

out_path = options.outFile or options.outputFile or "mlphoton_closure.root"
process.TFileService = cms.Service("TFileService", fileName=cms.string(out_path))

# Producer must run before the dumper mirrors its output.
process.p = cms.Path(process.mlphotons * process.dumper)
