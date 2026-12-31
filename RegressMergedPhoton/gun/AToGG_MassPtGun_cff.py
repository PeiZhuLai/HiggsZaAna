import FWCore.ParameterSet.Config as cms

# a -> gamma gamma with flat mass and pT, plus single photons (m = 0), barrel only.
# The mass range ends well above the 0.9 GeV analysis point and pT covers the signal
# (5-95% of pT(a) is 17-68 GeV), so that no analysis point sits at a training edge.
generator = cms.EDFilter(
    "Pythia8MassPtGun",
    maxEventsToPrint=cms.untracked.int32(1),
    pythiaPylistVerbosity=cms.untracked.int32(1),
    pythiaHepMCVerbosity=cms.untracked.bool(False),
    PGunParameters=cms.PSet(
        ParticleID=cms.vint32(9000005),
        NParticles=cms.int32(4),
        PhotonFraction=cms.double(0.2),
        MinMass=cms.double(0.0),
        MaxMass=cms.double(1.5),
        MinPt=cms.double(10.0),
        MaxPt=cms.double(100.0),
        MinEta=cms.double(-1.44),
        MaxEta=cms.double(1.44),
        MinPhi=cms.double(-3.14159265359),
        MaxPhi=cms.double(3.14159265359),
        MinDR=cms.double(0.8),
    ),
    PythiaParameters=cms.PSet(
        particle=cms.vstring(
            "9000005:new = a a 1 0 0 0.5 0.0 0.0 0.0 0.0",
            "9000005:isResonance = off",
            "9000005:addChannel = 1 1.0 0 22 22",
            "9000005:mayDecay = on",
        ),
        parameterSets=cms.vstring("particle"),
    ),
)
