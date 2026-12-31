"""
MLPhoton table for the events that can enter the merged H -> Za selection.

The producer, the columns and the global tags are those of Prod_MLNanoAOD_{run2,run3_mc,run3_data}.py,
which this file loads; it adds
  - two leptons of the same flavor with m_ll > 40 GeV: electrons pT > 5, muons pT > 3 GeV, no ID, any charge.
    Looser than the analysis (m_ll > 50 GeV) because the energy corrections and the FSR photons come later.
  - one barrel photon with pT > 8 GeV (analysis: 10 GeV)
  - no ParameterSets in the output, 3 MB in every file
The other events are not in the output. run_mlnano_skim_job.sh writes the number of processed events into it.

    cmsRun Prod_MLNanoAOD_skim.py inputFiles=root://...  outputFile=x.root  year=2017  isMC=1
year: 2016preVFP, 2016postVFP, 2017, 2018, 2022preEE, 2022postEE, 2023preBPix, 2023postBPix, 2024
"""
import os
import sys

_arg = dict(x.split("=", 1) for x in sys.argv if "=" in x)
_isMC = _arg.get("isMC", "1") == "1"
if _arg["year"][:3] == "201":
    _base = "run2"
else:
    _base = "run3_mc" if _isMC else "run3_data"
    sys.argv = [x for x in sys.argv if not x.startswith("isMC=")]   # not an option of the Run 3 files
exec(open(os.path.join(os.environ["CMSSW_BASE"], f"src/RecoEgamma/EgammaMLPhotonProducers/test/Prod_MLNanoAOD_{_base}.py")).read())

process.skimElectrons = cms.EDFilter("PATElectronSelector", src=cms.InputTag("slimmedElectrons"), cut=cms.string("pt > 5"))
process.skimMuons = cms.EDFilter("PATMuonSelector", src=cms.InputTag("slimmedMuons"), cut=cms.string("pt > 3"))
_pair = dict(checkCharge=cms.bool(False), cut=cms.string("mass > 40"))
process.skimZee = cms.EDProducer("CandViewShallowCloneCombiner", decay=cms.string("skimElectrons skimElectrons"), **_pair)
process.skimZmm = cms.EDProducer("CandViewShallowCloneCombiner", decay=cms.string("skimMuons skimMuons"), **_pair)
process.skimZ = cms.EDProducer("CandViewMerger", src=cms.VInputTag("skimZee", "skimZmm"))
process.skimZFilter = cms.EDFilter("CandViewCountFilter", src=cms.InputTag("skimZ"), minNumber=cms.uint32(1))
process.skimPhotons = cms.EDFilter("PATPhotonSelector", src=cms.InputTag("slimmedPhotons"),
                                   cut=cms.string("pt > 8 && abs(superCluster.eta) < 1.4442"), filter=cms.bool(True))
process.skim_step = cms.Path(
    cms.ignore(process.skimElectrons) + cms.ignore(process.skimMuons) + process.skimZee + process.skimZmm + process.skimZ
    + process.skimZFilter + process.skimPhotons + process.mlphotons + process.mlphotonsTable)
for _p in (process.mlphotons_step, process.mlphotonsTable_step):
    process.schedule.remove(_p)
process.schedule.insert(0, process.skim_step)

_out = process.NANOAODoutput if hasattr(process, "NANOAODoutput") else process.NANOAODSIMoutput
_out.SelectEvents = cms.untracked.PSet(SelectEvents=cms.vstring("skim_step"))
_out.saveProvenance = cms.untracked.bool(False)
