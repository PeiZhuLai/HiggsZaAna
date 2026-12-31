// EBRecHitDumper: writes a flat TTree with per-event EB RecHit info
// plus gen-level truth, ready for (a) the PyROOT 2D plotter and (b) building
// training samples for the MLPhoton classifier / mass regressor.
//
// Designed for low-mA H->Z(ll) + a->gamma gamma signal MiniAOD. Each event
// produces variable-length vectors (one entry per RecHit with E>0) plus a
// per-event scalar block (leading gen ALP) and gen-particle / MLPhoton vectors.
//
// The RecHit block is byte-for-byte what MLPhotonProducer sees, so the same
// hits can be re-clustered offline in python (training/cluster_py.py) and the
// result compared against the online MLPhoton collection mirrored here -- that
// is the closure test that must pass before any retraining is trusted.
//
// Author: HZaAna (2026-05-28; training extension 2026-08-09)

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"

#include "DataFormats/EcalRecHit/interface/EcalRecHit.h"
#include "DataFormats/EcalRecHit/interface/EcalRecHitCollections.h"
#include "DataFormats/EcalDetId/interface/EBDetId.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/Common/interface/View.h"

#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/CaloGeometry/interface/CaloSubdetectorGeometry.h"
#include "Geometry/CaloGeometry/interface/CaloCellGeometry.h"
#include "Geometry/Records/interface/CaloGeometryRecord.h"
#include "DataFormats/DetId/interface/DetId.h"

#include "MLDataFormats/EgammaCandidates/interface/MLPhoton.h"
#include "MLDataFormats/EgammaCandidates/interface/MLPhotonFwd.h"

#include "TTree.h"

#include <memory>
#include <vector>
#include <cmath>

namespace {
constexpr int kALP_pdgId = 9000005;
constexpr int kPhoton_pdgId = 22;
}  // namespace

class EBRecHitDumper : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit EBRecHitDumper(const edm::ParameterSet&);
  ~EBRecHitDumper() override = default;

private:
  void analyze(const edm::Event&, const edm::EventSetup&) override;

  // Token / config
  const edm::EDGetTokenT<EBRecHitCollection> ebRecHitsToken_;
  const bool storeGen_;
  const edm::EDGetTokenT<edm::View<reco::GenParticle>> genToken_;
  const edm::ESGetToken<CaloGeometry, CaloGeometryRecord> caloGeomToken_;
  const double minHitEnergy_;
  const double minGenParticlePt_;

  // Optional inputs: empty InputTag label -> block not consumed, branches stay empty.
  const bool storeVertices_;
  const edm::EDGetTokenT<reco::VertexCollection> vtxToken_;
  const bool storeMLPhotons_;
  const edm::EDGetTokenT<reco::MLPhotonCollection> mlToken_;

  // TTree + branches
  TTree* tree_ = nullptr;

  // event-level
  unsigned int run_{0};
  unsigned int lumi_{0};
  unsigned long long event_{0};

  // EB RecHit vectors (variable length per event)
  std::vector<int>   rh_ieta_;
  std::vector<int>   rh_iphi_;
  std::vector<float> rh_eta_;
  std::vector<float> rh_phi_;
  std::vector<float> rh_energy_;

  // Primary vertex (MLPhotonProducer uses vtxs->front() for the eta' correction,
  // so the closure test needs exactly that z).
  float pv_x_{0.f};
  float pv_y_{0.f};
  float pv_z_{0.f};
  int   n_pv_{0};

  // gen ALP (first one found; pad with NaN if missing) -- kept for backward
  // compatibility with Plot/scripts/plot_rechits_2d.py.
  float genALP_pt_{0.f};
  float genALP_eta_{0.f};
  float genALP_phi_{0.f};
  float genALP_mass_{0.f};
  float genALP_energy_{0.f};
  int   genALP_found_{0};

  // Full gen-particle block used to build training labels:
  //   * every ALP (pdgId 9000005), whatever its multiplicity
  //   * every final-state photon above minGenParticlePt
  // The class label (diphoton / monophoton / hadronic) is decided downstream in
  // python from these, not here, so the labelling scheme can change without a
  // re-dump.
  std::vector<int>   gp_pdgId_;
  std::vector<int>   gp_status_;
  std::vector<float> gp_pt_;
  std::vector<float> gp_eta_;
  std::vector<float> gp_phi_;
  std::vector<float> gp_mass_;
  std::vector<float> gp_energy_;
  std::vector<int>   gp_motherPdgId_;
  std::vector<int>   gp_isPromptFinalState_;
  std::vector<int>   gp_isHardProcess_;

  // Mirror of the online MLPhoton collection (same event) for the closure test.
  std::vector<float> ml_pt_;
  std::vector<float> ml_eta_;
  std::vector<float> ml_phi_;
  std::vector<float> ml_mass_;
  std::vector<float> ml_moe_;
  std::vector<float> ml_diphotonScore_;
  std::vector<float> ml_monophotonScore_;
  std::vector<float> ml_hadronScore_;
  std::vector<float> ml_pfIsolation_;
  std::vector<float> ml_r1_;
  std::vector<float> ml_r2_;
  std::vector<float> ml_r3_;
};

EBRecHitDumper::EBRecHitDumper(const edm::ParameterSet& cfg)
    : ebRecHitsToken_(
          consumes<EBRecHitCollection>(cfg.getParameter<edm::InputTag>("ebRecHits"))),
      storeGen_(!cfg.getParameter<edm::InputTag>("genParticles").label().empty()),
      genToken_(storeGen_ ? consumes<edm::View<reco::GenParticle>>(
                                cfg.getParameter<edm::InputTag>("genParticles"))
                          : edm::EDGetTokenT<edm::View<reco::GenParticle>>()),
      caloGeomToken_(esConsumes<CaloGeometry, CaloGeometryRecord>()),
      minHitEnergy_(cfg.getParameter<double>("minHitEnergy")),
      minGenParticlePt_(cfg.getParameter<double>("minGenParticlePt")),
      storeVertices_(!cfg.getParameter<edm::InputTag>("vertices").label().empty()),
      vtxToken_(storeVertices_ ? consumes<reco::VertexCollection>(
                                     cfg.getParameter<edm::InputTag>("vertices"))
                               : edm::EDGetTokenT<reco::VertexCollection>()),
      storeMLPhotons_(!cfg.getParameter<edm::InputTag>("mlPhotons").label().empty()),
      mlToken_(storeMLPhotons_ ? consumes<reco::MLPhotonCollection>(
                                     cfg.getParameter<edm::InputTag>("mlPhotons"))
                               : edm::EDGetTokenT<reco::MLPhotonCollection>()) {
  usesResource("TFileService");

  edm::Service<TFileService> fs;
  tree_ = fs->make<TTree>("rechits", "EB RecHit dump (low-mA HZa)");

  tree_->Branch("run",   &run_,   "run/i");
  tree_->Branch("lumi",  &lumi_,  "lumi/i");
  tree_->Branch("event", &event_, "event/l");

  tree_->Branch("rh_ieta",   &rh_ieta_);
  tree_->Branch("rh_iphi",   &rh_iphi_);
  tree_->Branch("rh_eta",    &rh_eta_);
  tree_->Branch("rh_phi",    &rh_phi_);
  tree_->Branch("rh_energy", &rh_energy_);

  tree_->Branch("pv_x",  &pv_x_,  "pv_x/F");
  tree_->Branch("pv_y",  &pv_y_,  "pv_y/F");
  tree_->Branch("pv_z",  &pv_z_,  "pv_z/F");
  tree_->Branch("n_pv",  &n_pv_,  "n_pv/I");

  tree_->Branch("genALP_pt",     &genALP_pt_,     "genALP_pt/F");
  tree_->Branch("genALP_eta",    &genALP_eta_,    "genALP_eta/F");
  tree_->Branch("genALP_phi",    &genALP_phi_,    "genALP_phi/F");
  tree_->Branch("genALP_mass",   &genALP_mass_,   "genALP_mass/F");
  tree_->Branch("genALP_energy", &genALP_energy_, "genALP_energy/F");
  tree_->Branch("genALP_found",  &genALP_found_,  "genALP_found/I");

  tree_->Branch("gp_pdgId",               &gp_pdgId_);
  tree_->Branch("gp_status",              &gp_status_);
  tree_->Branch("gp_pt",                  &gp_pt_);
  tree_->Branch("gp_eta",                 &gp_eta_);
  tree_->Branch("gp_phi",                 &gp_phi_);
  tree_->Branch("gp_mass",                &gp_mass_);
  tree_->Branch("gp_energy",              &gp_energy_);
  tree_->Branch("gp_motherPdgId",         &gp_motherPdgId_);
  tree_->Branch("gp_isPromptFinalState",  &gp_isPromptFinalState_);
  tree_->Branch("gp_isHardProcess",       &gp_isHardProcess_);

  tree_->Branch("ml_pt",               &ml_pt_);
  tree_->Branch("ml_eta",              &ml_eta_);
  tree_->Branch("ml_phi",              &ml_phi_);
  tree_->Branch("ml_mass",             &ml_mass_);
  tree_->Branch("ml_moe",              &ml_moe_);
  tree_->Branch("ml_diphotonScore",    &ml_diphotonScore_);
  tree_->Branch("ml_monophotonScore",  &ml_monophotonScore_);
  tree_->Branch("ml_hadronScore",      &ml_hadronScore_);
  tree_->Branch("ml_pfIsolation",      &ml_pfIsolation_);
  tree_->Branch("ml_r1",               &ml_r1_);
  tree_->Branch("ml_r2",               &ml_r2_);
  tree_->Branch("ml_r3",               &ml_r3_);
}

void EBRecHitDumper::analyze(const edm::Event& ev, const edm::EventSetup& es) {
  run_   = ev.eventAuxiliary().run();
  lumi_  = ev.eventAuxiliary().luminosityBlock();
  event_ = ev.eventAuxiliary().event();

  // ECAL geometry
  const auto& cG = es.getData(caloGeomToken_);
  const CaloSubdetectorGeometry* ebGeom = cG.getSubdetectorGeometry(DetId::Ecal, EcalBarrel);

  // EB RecHits
  rh_ieta_.clear();
  rh_iphi_.clear();
  rh_eta_.clear();
  rh_phi_.clear();
  rh_energy_.clear();

  edm::Handle<EBRecHitCollection> ebHandle;
  ev.getByToken(ebRecHitsToken_, ebHandle);
  if (ebHandle.isValid()) {
    rh_ieta_.reserve(ebHandle->size());
    rh_iphi_.reserve(ebHandle->size());
    rh_eta_.reserve(ebHandle->size());
    rh_phi_.reserve(ebHandle->size());
    rh_energy_.reserve(ebHandle->size());

    for (const auto& rh : *ebHandle) {
      const float e = rh.energy();
      if (e < minHitEnergy_) continue;
      const EBDetId did(rh.detid());
      auto cell = ebGeom->getGeometry(did);
      float eta = 0.f, phi = 0.f;
      if (cell) {
        const auto pos = cell->getPosition();
        eta = pos.eta();
        phi = static_cast<float>(pos.phi());
      }
      rh_ieta_.push_back(did.ieta());
      rh_iphi_.push_back(did.iphi());
      rh_eta_.push_back(eta);
      rh_phi_.push_back(phi);
      rh_energy_.push_back(e);
    }
  }

  // Primary vertex: front() is what MLPhotonProducer uses.
  pv_x_ = std::nan("");
  pv_y_ = std::nan("");
  pv_z_ = std::nan("");
  n_pv_ = 0;
  if (storeVertices_) {
    edm::Handle<reco::VertexCollection> vtxHandle;
    ev.getByToken(vtxToken_, vtxHandle);
    if (vtxHandle.isValid() && !vtxHandle->empty()) {
      const reco::Vertex& pv = vtxHandle->front();
      pv_x_ = pv.position().x();
      pv_y_ = pv.position().y();
      pv_z_ = pv.position().z();
      n_pv_ = static_cast<int>(vtxHandle->size());
    }
  }

  // gen ALP (first prompt ALP from H decay) + full gen block
  genALP_pt_ = std::nan("");
  genALP_eta_ = std::nan("");
  genALP_phi_ = std::nan("");
  genALP_mass_ = std::nan("");
  genALP_energy_ = std::nan("");
  genALP_found_ = 0;

  gp_pdgId_.clear();
  gp_status_.clear();
  gp_pt_.clear();
  gp_eta_.clear();
  gp_phi_.clear();
  gp_mass_.clear();
  gp_energy_.clear();
  gp_motherPdgId_.clear();
  gp_isPromptFinalState_.clear();
  gp_isHardProcess_.clear();

  edm::Handle<edm::View<reco::GenParticle>> genHandle;
  if (storeGen_) ev.getByToken(genToken_, genHandle);
  if (storeGen_ && genHandle.isValid()) {
    for (const auto& g : *genHandle) {
      const int pid = std::abs(g.pdgId());
      const bool isALP = (pid == kALP_pdgId);
      const bool isFSPhoton = (pid == kPhoton_pdgId && g.status() == 1 && g.pt() > minGenParticlePt_);
      if (!isALP && !isFSPhoton) continue;

      if (isALP && genALP_found_ == 0) {
        genALP_pt_     = g.pt();
        genALP_eta_    = g.eta();
        genALP_phi_    = g.phi();
        genALP_mass_   = g.mass();
        genALP_energy_ = g.energy();
        genALP_found_  = 1;
      }

      gp_pdgId_.push_back(g.pdgId());
      gp_status_.push_back(g.status());
      gp_pt_.push_back(g.pt());
      gp_eta_.push_back(g.eta());
      gp_phi_.push_back(g.phi());
      gp_mass_.push_back(g.mass());
      gp_energy_.push_back(g.energy());
      gp_motherPdgId_.push_back(g.numberOfMothers() > 0 ? g.mother(0)->pdgId() : 0);
      gp_isPromptFinalState_.push_back(g.isPromptFinalState() ? 1 : 0);
      gp_isHardProcess_.push_back(g.isHardProcess() ? 1 : 0);
    }
  }

  // Online MLPhoton mirror (closure reference)
  ml_pt_.clear();
  ml_eta_.clear();
  ml_phi_.clear();
  ml_mass_.clear();
  ml_moe_.clear();
  ml_diphotonScore_.clear();
  ml_monophotonScore_.clear();
  ml_hadronScore_.clear();
  ml_pfIsolation_.clear();
  ml_r1_.clear();
  ml_r2_.clear();
  ml_r3_.clear();

  if (storeMLPhotons_) {
    edm::Handle<reco::MLPhotonCollection> mlHandle;
    ev.getByToken(mlToken_, mlHandle);
    if (mlHandle.isValid()) {
      for (const auto& m : *mlHandle) {
        ml_pt_.push_back(m.pt());
        ml_eta_.push_back(m.eta());
        ml_phi_.push_back(m.phi());
        ml_mass_.push_back(m.mass());
        ml_moe_.push_back(m.massEnergyRatio());
        ml_diphotonScore_.push_back(m.diphotonScore());
        ml_monophotonScore_.push_back(m.monophotonScore());
        ml_hadronScore_.push_back(m.hadronScore());
        ml_pfIsolation_.push_back(m.pfIsolation());
        ml_r1_.push_back(m.r1());
        ml_r2_.push_back(m.r2());
        ml_r3_.push_back(m.r3());
      }
    }
  }

  tree_->Fill();
}

DEFINE_FWK_MODULE(EBRecHitDumper);
