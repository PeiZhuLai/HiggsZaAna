CENTRAL_WEIGHT = "weight_central" # name of the central weight branch
NOMINAL_TAG = "nominal" # name of the nominal events (relevant when we have multiple sets of events corresponding to systematics with independent collections)

#https://indico.cern.ch/event/560226/contributions/2277448/attachments/1324704/1988050/wgm_vfp_change_ebutz.pdf
#pre-VFP  runs: 273150-278800 lumi: 19480.4566773 /pb
#post-VFP runs: 278801-284044 lumi: 16755.0362868 /pb

# 2024 without B
LUMI = {
    "2016preVFP" : 19.51, 
    "2016postVFP" : 16.80,
    "2016" : 36.31,
    "2017" : 41.48,
    "2018" : 59.83,
    "Run2" : 137.62,
    "2022preEE": 7.99,
    "2022postEE": 26.68,
    "2022" : 34.67,
    "2023preBPix": 17.96,
    "2023postBPix": 9.68,
    "2023" : 27.64,
    "Run2pRun3_22_23" : 199.93,
    "2024": 109.82,
    "2025": 110.59,
    "2025p2026": 135.90,
    "Run2pRun3_22_23_24_25" : 420.34,
    "2026": 25.31,
    "Run3" : 308.03,
    "Run2pRun3" : 445.65,
}

GOLDEN_JSON = {
    "2016" : "metadata/golden_json/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt",
    "2016preVFP" : "metadata/golden_json/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt",
    "2016postVFP" : "metadata/golden_json/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt",
    "2017" : "metadata/golden_json/Cert_294927-306462_13TeV_UL2017_Collisions17_GoldenJSON.txt",
    "2018" : "metadata/golden_json/Cert_314472-325175_13TeV_Legacy2018_Collisions18_JSON.txt",
    "2022" : "metadata/golden_json/Cert_Collisions2022_355100_362760_Golden.json",
    "2022preEE" : "metadata/golden_json/Cert_Collisions2022_355100_362760_Golden.json",
    "2022postEE" : "metadata/golden_json/Cert_Collisions2022_355100_362760_Golden.json",
    "2023" : "metadata/golden_json/Cert_Collisions2023_366442_370790_Golden.json",
    "2023preBPix" : "metadata/golden_json/Cert_Collisions2023_366442_370790_Golden.json",
    "2023postBPix" : "metadata/golden_json/Cert_Collisions2023_366442_370790_Golden.json",
    "2024" : "metadata/golden_json/Cert_Collisions2024_378981_386951_Golden.json",
    "2025" : "metadata/golden_json/Cert_Collisions2025_391658_398903_Golden.json",
    # standard golden (Run2026B + D, 25.31 /fb); the low-pileup Run2026C is not used, as in HZgamma
    "2026" : "metadata/golden_json/Cert_Collisions2026_401624_403937_golden.json"
}

# nanoAOD branches to always include
BRANCHES = {
    "data" : {
        "2016" : [
            "HLT_Diphoton30_18_R9Id_OR_IsoCaloId_AND_HE_R9Id_Mass90"
        ],
        "2016postVFP" : [
            "HLT_Diphoton30_18_R9Id_OR_IsoCaloId_AND_HE_R9Id_Mass90"
        ],
        "2016preVFP" : [
            "HLT_Diphoton30_18_R9Id_OR_IsoCaloId_AND_HE_R9Id_Mass90"
        ],
        "2017" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2018" : [
            "HLT_Diphoton30_22_R9Id_OR_IsoCaloId_AND_HE_R9Id_Mass90"
        ],
        "2022preEE" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2022postEE" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2023preBPix" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2023postBPix" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2024" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2025" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "2026" : [
            "HLT_Ele23_Ele12_CaloIdL_TrackIdL_IsoVL_DZ"
        ],
        "any" : ["event", "run", "luminosityBlock"]
    },
    "mc" : {
        "2016APV" : [],
        "2016" : [],
        "2016preVFP" : [],
        "2016postVFP" : [],
        "2017" : [],
        "2018" : [],
        "2022" : [],
        "2022preEE" : [],
        "2022postEE" : [],
        "2023" : [],
        "2023preBPix" : [],
        "2023postBPix" : [],
        "2024" : [],
        "2025" : [],
        "2026" : [],
        "any" : ["event", "run", "luminosityBlock"]
    }
}

COLOR = {
  "kP10Cyan": "#92dadd",
  "kP10Ash": "#717581",
  "kP10Green": "#b9ac70",
  "kP10Orange": "#e76300",
  "kP10Brown": "#a96b59",
  "kP10Violet": "#832db6",
  "kP10Gray": "#94a4a2",
  "kP10Red": "#bd1f01",
  "kP10Yellow": "#ffa90e",
  "kP10Blue": "#3f90da"
}