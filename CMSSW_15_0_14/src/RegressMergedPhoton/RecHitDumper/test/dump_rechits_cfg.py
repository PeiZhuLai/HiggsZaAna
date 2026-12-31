"""
cmsRun cfg: dump 100 events of EB RecHits + gen ALP info from a MiniAOD file
into a TTree, for the PyROOT 2D plotter to consume.

Usage:
    cmsRun dump_rechits_cfg.py \\
        inputFiles=root://...MiniAOD.root \\
        outputFile=/afs/.../Plot/plots/rechits_2d/dumps/mA_M1_rechits_100ev.root \\
        maxEvents=100

The output TTree 'EBRecHitDumper/rechits' has per-event vectors of EB RecHits
plus the gen ALP 4-momentum (where present).
"""

import os
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run3_2024_cff import Run3_2024

options = VarParsing("analysis")
options.parseArguments()

process = cms.Process("RHDUMP", Run3_2024)

process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, "150X_mcRun3_2024_realistic_v2", "")

process.MessageLogger.cerr.FwkReport.reportEvery = 10

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents or 100))

process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*options.inputFiles),
    secondaryFileNames=cms.untracked.vstring(),
)

process.dumper = cms.EDAnalyzer(
    "EBRecHitDumper",
    ebRecHits=cms.InputTag("reducedEgamma", "reducedEBRecHits"),
    genParticles=cms.InputTag("prunedGenParticles"),
    minHitEnergy=cms.double(0.0),
    minGenParticlePt=cms.double(0.5),
    # Plot-only dump: no vertices, no MLPhoton mirror. An empty label switches
    # the block off entirely (see closure_cfg.py for the full version).
    vertices=cms.InputTag(""),
    mlPhotons=cms.InputTag(""),
)

out_path = options.outputFile or "rechits_dump.root"
process.TFileService = cms.Service(
    "TFileService",
    fileName=cms.string(out_path),
)

process.p = cms.Path(process.dumper)
