#!/bin/bash
# Re-produce the signal MLNanoAOD with the retrained MLPhoton models (v3).
#
# Output goes to MLNanoAOD_v3/, NOT over the existing MLNanoAOD/: a partial
# failure must never leave a directory holding a mix of old-model and new-model
# files, and keeping both makes the before/after comparison possible.
#
# Usage:
#   bash submit_all_signal_v3.sh              # all 19 mass points
#   bash submit_all_signal_v3.sh M0p1 M0p2    # only these
#   DRY_RUN=1 bash submit_all_signal_v3.sh    # stage + print, submit nothing
#
# Output : /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v3/mA_<tag>/
# Logs   : RegressMergedPhoton/condor/stage/mA_<tag>/logs/
set -e

MASSES="${*:-M0p1 M0p2 M0p3 M0p4 M0p5 M0p6 M0p7 M0p8 M0p9 M1 M2 M3 M4 M5 M6 M7 M8 M9 M10}"

HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/condor
CAMPAIGN="RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM"
export OUT_EOS_BASE="${OUT_EOS_BASE:-/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v3}"
export X509_USER_PROXY="${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}"

total=0
for m in ${MASSES}; do
    tag="mA_${m}"
    ds="/HZa-Zto2L-ato2G_Par-M-${m#M}_TuneCP5_13p6TeV_madgraph-pythia8/${CAMPAIGN}"
    echo "=============== ${tag}"
    bash "${HERE}/submit_mass_point.sh" "${tag}" "${ds}" | tail -4
    jdl="${HERE}/stage/${tag}/job.jdl"
    n=$(wc -l < "${HERE}/stage/${tag}/args.txt")
    total=$((total + n))
    if [ "${DRY_RUN:-0}" = "1" ]; then
        echo "[dry-run] would submit ${n} jobs: condor_submit ${jdl}"
    else
        condor_submit "${jdl}" | tail -1
    fi
done

echo
echo "total jobs: ${total}"
echo "watch: condor_q -constraint 'regexp(\"MLPhoton_Regressing_\", JobBatchName)' -totals"
