// Pythia8 gun for training the merged-photon mass regression: NParticles objects per
// event, flat in mass, pT, eta and phi, at least MinDR apart. A fraction PhotonFraction
// of them are single photons (m = 0), the rest are ParticleID with a mass drawn per
// object. Based on GeneratorInterface/Pythia8Interface/plugins/Py8PtGun.cc, which only
// has a fixed mass.
#include <memory>
#include <utility>
#include <vector>

#include "DataFormats/Math/interface/deltaR.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "GeneratorInterface/Core/interface/GeneratorFilter.h"
#include "GeneratorInterface/ExternalDecays/interface/ExternalDecayDriver.h"
#include "GeneratorInterface/Pythia8Interface/interface/Py8GunBase.h"

namespace gen {

  class Py8MassPtGun : public Py8GunBase {
  public:
    explicit Py8MassPtGun(edm::ParameterSet const& ps) : Py8GunBase(ps) {
      const auto p = ps.getParameter<edm::ParameterSet>("PGunParameters");
      n_ = p.getParameter<int>("NParticles");
      minEta_ = p.getParameter<double>("MinEta");
      maxEta_ = p.getParameter<double>("MaxEta");
      minPt_ = p.getParameter<double>("MinPt");
      maxPt_ = p.getParameter<double>("MaxPt");
      minM_ = p.getParameter<double>("MinMass");
      maxM_ = p.getParameter<double>("MaxMass");
      minDR_ = p.getParameter<double>("MinDR");
      fPho_ = p.getParameter<double>("PhotonFraction");
    }

    bool generatePartonsAndHadronize() override {
      auto& ev = fMasterGen->event;
      ev.reset();
      ev.append(990, -11, 0, 0, 2, 1 + n_, 0, 0, 0., 0., 0., 15000., 15000.);
      std::vector<std::pair<double, double>> used;
      for (int i = 0; i < n_; ++i) {
        double eta = 0., phi = 0.;
        bool ok = false;
        for (int t = 0; t < 1000 && !ok; ++t) {
          eta = flat(minEta_, maxEta_);
          phi = flat(fMinPhi, fMaxPhi);
          ok = true;
          for (auto const& u : used)
            ok = ok && reco::deltaR(eta, phi, u.first, u.second) > minDR_;
        }
        if (!ok)
          throw cms::Exception("Py8MassPtGun") << "no room for " << n_ << " objects with MinDR " << minDR_;
        used.emplace_back(eta, phi);
        const bool photon = randomEngine().flat() < fPho_;
        const double m = photon ? 0. : flat(minM_, maxM_);
        const double pt = flat(minPt_, maxPt_);
        const double pz = pt * std::sinh(eta);
        const double e = std::sqrt(pt * pt + pz * pz + m * m);
        ev.append(photon ? 22 : fPartIDs.at(0), 1, 1, 0, 0, 0, 0, 0, pt * std::cos(phi), pt * std::sin(phi), pz, e, m);
      }
      if (!fMasterGen->next())
        return false;
      evtGenDecay();
      event() = std::make_unique<HepMC::GenEvent>();
      return toHepMC.fill_next_event(fMasterGen->event, event().get());
    }

    const char* classname() const override { return "Py8MassPtGun"; }

  private:
    double flat(double lo, double hi) { return lo + (hi - lo) * randomEngine().flat(); }
    int n_;
    double minEta_, maxEta_, minPt_, maxPt_, minM_, maxM_, minDR_, fPho_;
  };

  typedef edm::GeneratorFilter<gen::Py8MassPtGun, gen::ExternalDecayDriver> Pythia8MassPtGun;
}  // namespace gen

using gen::Pythia8MassPtGun;
#include "FWCore/Framework/interface/MakerMacros.h"
DEFINE_FWK_MODULE(Pythia8MassPtGun);
