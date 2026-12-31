#!/bin/bash
# Stage + submit the whole MLPhoton training-dump campaign.
#
#   DRY_RUN=1 bash submit_all_training.sh          # stage + print, submit nothing
#   bash submit_all_training.sh                    # submit everything
#   bash submit_all_training.sh signal             # only the signal block
#   bash submit_all_training.sh gjets qcd          # only the background blocks
#
# Sample plan (see ../README.md §3 for the reasoning):
#
#   signal  19 mass points x N_SIG_FILES files  -> diphoton class + regression target
#   gjets    3 HT bins      x N_GJ_FILES  files -> monophoton class (prompt gamma)
#                                                  + hadronic class (jets)
#   qcd      3 EM-enriched PT bins x N_QCD_FILES -> hadronic class, the hard kind
#                                                  (EM-like fakes)
#
# The GJets/QCD datasets have ~3000 files each and we want a few hundred
# thousand events, so the per-dataset file caps matter -- do not drop them.
#
# Output : /eos/cms/store/group/phys_susy/pelai/HZa_merged/train_dump/<tag>/
# Logs   : ../condor/stage/<tag>/logs/
set -e

BLOCKS="${*:-signal gjets qcd}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUBMIT="${HERE}/submit_training_dump.sh"

# ~19k events per signal file, ~50k per GJets/QCD file.
N_SIG_FILES="${N_SIG_FILES:-6}"    # 6 x 19k x 19 points ~ 2.2M events
N_GJ_FILES="${N_GJ_FILES:-8}"      # 8 x 50k x 3 bins    ~ 1.2M events
N_QCD_FILES="${N_QCD_FILES:-6}"    # 6 x 50k x 3 bins    ~ 0.9M events

CAMPAIGN="RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM"

SIG_MASSES="0p1 0p2 0p3 0p4 0p5 0p6 0p7 0p8 0p9 1 2 3 4 5 6 7 8 9 10"

GJ_BINS="HT-40to100-PTG-10to100 HT-100to200-PTG-10to100 HT-200to400-PTG-10to100"
QCD_BINS="PT-30to50 PT-50to80 PT-80to120"

n_submitted=0

if [[ " ${BLOCKS} " == *" signal "* ]]; then
    echo "=================== SIGNAL ==================="
    for m in ${SIG_MASSES}; do
        ds="/HZa-Zto2L-ato2G_Par-M-${m}_TuneCP5_13p6TeV_madgraph-pythia8/${CAMPAIGN}"
        bash "${SUBMIT}" "sig_M${m}" "${ds}" "${N_SIG_FILES}"
        n_submitted=$((n_submitted + N_SIG_FILES))
        echo
    done
fi

if [[ " ${BLOCKS} " == *" gjets "* ]]; then
    echo "=================== GJETS ===================="
    for b in ${GJ_BINS}; do
        ds="/GJ-4Jets_Bin-${b}_Par-dRGJ-0p25_TuneCP5_13p6TeV_madgraphMLM-pythia8/${CAMPAIGN}"
        bash "${SUBMIT}" "gj_${b}" "${ds}" "${N_GJ_FILES}"
        n_submitted=$((n_submitted + N_GJ_FILES))
        echo
    done
fi

if [[ " ${BLOCKS} " == *" qcd "* ]]; then
    echo "==================== QCD ====================="
    for b in ${QCD_BINS}; do
        ds="/QCD_Bin-${b}_Fil-EMEnriched_TuneCP5_13p6TeV_pythia8/${CAMPAIGN}"
        bash "${SUBMIT}" "qcd_${b}" "${ds}" "${N_QCD_FILES}"
        n_submitted=$((n_submitted + N_QCD_FILES))
        echo
    done
fi

echo "=============================================="
echo "Total condor jobs staged: ${n_submitted}"
if [ "${DRY_RUN:-0}" = "1" ]; then
    echo "(dry run -- nothing submitted)"
fi
