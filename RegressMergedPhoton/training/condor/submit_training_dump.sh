#!/bin/bash
# Stage + submit one dataset's training dumps to CERN condor.
#
# Usage:
#   submit_training_dump.sh <tag> <DAS_dataset> [max_files]
#
#   MAX_FILES limits how many of the dataset's MiniAOD files to use. The GJets /
#   QCD datasets have ~3000 files each and we need a few percent of one, so this
#   is normally set -- see ../README.md for the sample plan.
#
# Env overrides:
#   FILES_PER_JOB (default 1)     input files per condor job
#   OUT_EOS_BASE                  output root on EOS
#   IS_MC (default 1), GLOBAL_TAG (default 150X_mcRun3_2024_realistic_v2)
#   DRY_RUN=1                     stage everything, print the submit command, do not submit
#
# Output : ${OUT_EOS_BASE}/<tag>/<tag>_<UUID>.root
# Logs   : <stage>/<tag>/logs/
set -e

TAG="${1:?Usage: $0 <tag> <DAS_dataset> [max_files]}"
DATASET="${2:?Usage: $0 <tag> <DAS_dataset> [max_files]}"
MAX_FILES="${3:-0}"     # 0 = all files in the dataset

FILES_PER_JOB="${FILES_PER_JOB:-1}"
IS_MC="${IS_MC:-1}"
GLOBAL_TAG="${GLOBAL_TAG:-150X_mcRun3_2024_realistic_v2}"
OUT_EOS_BASE="${OUT_EOS_BASE:-/eos/cms/store/group/phys_susy/pelai/HZa_merged/train_dump}"

BASE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/training
OUT_EOS="${OUT_EOS_BASE}/${TAG}"
STAGE="${BASE}/condor/stage/${TAG}"
LOG_DIR="${STAGE}/logs"
WORKER="${BASE}/condor/run_one_dump.sh"
PROXY="${X509_USER_PROXY_AFS:-/afs/cern.ch/user/p/pelai/.x509up_pelai}"

if [ ! -f "${PROXY}" ]; then
    echo "ERROR: voms proxy not found at ${PROXY}."
    echo "Run: voms-proxy-init --rfc --voms cms -valid 192:00 && \\"
    echo "     cp /tmp/x509up_u\$(id -u) ${PROXY} && chmod 600 ${PROXY}"
    exit 1
fi

mkdir -p "${OUT_EOS}" "${STAGE}" "${LOG_DIR}"

echo "Tag       : ${TAG}"
echo "Dataset   : ${DATASET}"
echo "Max files : ${MAX_FILES:-all}"
echo "EOS out   : ${OUT_EOS}"
echo "Stage     : ${STAGE}"
echo

source /cvmfs/cms.cern.ch/cmsset_default.sh > /dev/null
FILES_TXT="${STAGE}/files.txt"
if [ ! -s "${FILES_TXT}" ]; then
    dasgoclient -query "file dataset=${DATASET}" | sort > "${FILES_TXT}"
fi
NFILES_TOTAL=$(wc -l < "${FILES_TXT}")

USE_TXT="${STAGE}/files_used.txt"
if [ "${MAX_FILES}" -gt 0 ]; then
    head -n "${MAX_FILES}" "${FILES_TXT}" > "${USE_TXT}"
else
    cp "${FILES_TXT}" "${USE_TXT}"
fi
NFILES=$(wc -l < "${USE_TXT}")
echo "Dataset has ${NFILES_TOTAL} files; using ${NFILES}"

# args.txt: <inputs-list-file> <out_name> <out_dir>. Three whitespace-separated
# tokens, no commas -- condor treats commas as field separators too.
INPUTS_DIR="${STAGE}/inputs"
mkdir -p "${INPUTS_DIR}"
rm -f "${INPUTS_DIR}"/group_*.txt

ARGS_TXT="${STAGE}/args.txt"
> "${ARGS_TXT}"
i=0; gi=0; group_file=""
while IFS= read -r f; do
    i=$((i+1))
    if [ -z "${group_file}" ]; then
        gi=$((gi+1))
        group_file="${INPUTS_DIR}/group_$(printf '%04d' ${gi}).txt"
        > "${group_file}"
    fi
    echo "root://cms-xrd-global.cern.ch/${f}" >> "${group_file}"
    if [ $((i % FILES_PER_JOB)) -eq 0 ]; then
        echo "${group_file} ${TAG}_$(printf '%04d' ${gi}).root ${OUT_EOS}" >> "${ARGS_TXT}"
        group_file=""
    fi
done < "${USE_TXT}"
if [ -n "${group_file}" ]; then
    echo "${group_file} ${TAG}_$(printf '%04d' ${gi}).root ${OUT_EOS}" >> "${ARGS_TXT}"
fi
echo "Will submit ${gi} condor jobs (${FILES_PER_JOB} files per job)"

JDL="${STAGE}/job.jdl"
cat > "${JDL}" <<JDLEOF
Universe                = vanilla
Executable              = ${WORKER}
Arguments               = \$(input_url) \$(out_name) \$(out_dir) ${IS_MC} ${GLOBAL_TAG}
should_transfer_files   = NO
use_x509userproxy       = true
x509userproxy           = ${PROXY}
JobBatchName            = "MLPhotonTrain_${TAG}"
Log                     = ${LOG_DIR}/all_jobs.log
Output                  = ${LOG_DIR}/job_\$(Process).out
Error                   = ${LOG_DIR}/job_\$(Process).err
+JobFlavour             = "workday"
RequestCpus             = 1
RequestMemory           = 3000
RequestDisk             = 4000000
max_materialize         = 40
Queue input_url out_name out_dir from ${ARGS_TXT}
JDLEOF

echo "JDL: ${JDL}"
if [ "${DRY_RUN:-0}" = "1" ]; then
    echo "[dry-run] not submitting. To submit:  condor_submit ${JDL}"
else
    condor_submit "${JDL}"
fi
