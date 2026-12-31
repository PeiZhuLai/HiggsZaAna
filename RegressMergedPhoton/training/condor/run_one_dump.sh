#!/bin/bash
# Condor worker: run closure_cfg.py (MLPhotonProducer + EBRecHitDumper) over one
# or more MiniAOD files and copy the per-file dumps to EOS.
#
# These dumps are the raw material for retraining the MLPhoton classifier and
# mass regressor -- see ../README.md.
#
# Args:
#   $1  root:// URL, or a text file with one URL per line
#   $2  output basename prefix (the trailing _NNNN is stripped; each input file
#       gets its own <prefix>_<UUID>.root so a resubmit can tell what is missing)
#   $3  output EOS directory
#   $4  isMC  (1 default, 0 for data)
#   $5  globalTag (default 150X_mcRun3_2024_realistic_v2)
#
# Environment expected from condor:
#   X509_USER_PROXY -> user grid proxy

set -e

INPUT_ARG="$1"
OUTPUT_NAME="$2"
OUTPUT_DIR="$3"
IS_MC="${4:-1}"
GLOBAL_TAG="${5:-150X_mcRun3_2024_realistic_v2}"

if [[ "${INPUT_ARG}" == root://* ]] || [[ "${INPUT_ARG}" == http* ]]; then
    INPUT_URL="${INPUT_ARG}"
elif [ -f "${INPUT_ARG}" ]; then
    INPUT_URL=$(paste -sd, "${INPUT_ARG}")
else
    echo "ERROR: input arg is neither a URL nor a readable file: ${INPUT_ARG}"
    exit 1
fi

echo "==== MLPhoton training-dump worker ===="
echo "host=$(hostname)"
echo "date=$(date)"
echo "n_input_files=$(echo "${INPUT_URL}" | tr ',' '\n' | wc -l)"
echo "output=${OUTPUT_DIR}/${OUTPUT_NAME}"
echo "isMC=${IS_MC} globalTag=${GLOBAL_TAG}"
echo "======================================="

source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/CMSSW_15_0_14/src
eval $(scramv1 runtime -sh)

CFG=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/CMSSW_15_0_14/src/RegressMergedPhoton/RecHitDumper/test/closure_cfg.py

# Same XRootD tuning as the MLNanoAOD worker: reads through the global
# redirector to slow sites otherwise die on "Operation expired".
export XRD_REQUESTTIMEOUT=7200
export XRD_STREAMTIMEOUT=1800
export XRD_TIMEOUTRESOLUTION=30
export XRD_CONNECTIONWINDOW=120
export XRD_CONNECTIONRETRY=4

WORKDIR="${TMPDIR:-/tmp/$USER}/mltrain_$$"
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"
echo "workdir=${WORKDIR}"

tag_prefix=$(basename "${OUTPUT_NAME}" .root | sed -E 's/_[0-9]+$//')

i=0; nok=0; nfail=0; FAILED_URLS=""
for url in ${INPUT_URL//,/ }; do
    i=$((i+1))
    uuid=$(basename "${url}" .root)
    sub_out="${tag_prefix}_${uuid}.root"
    echo "---- cmsRun $i: ${url} -> ${sub_out}"
    ok=0
    for attempt in 1 2 3; do
        # outFile (not outputFile): VarParsing would rewrite the name to
        # <stem>_numEvent<N>.root and the copy loop below would miss it.
        if cmsRun "${CFG}" \
            inputFiles="${url}" \
            outFile="${sub_out}" \
            maxEvents=-1 \
            isMC="${IS_MC}" \
            globalTag="${GLOBAL_TAG}"; then
            ok=1; break
        fi
        echo "WARN: cmsRun attempt ${attempt}/3 failed for ${uuid}; cleaning partial + backoff"
        rm -f "${sub_out}"
        sleep $((attempt * 30))
    done
    if [ "${ok}" -eq 1 ]; then
        nok=$((nok+1))
    else
        echo "ERROR: cmsRun failed after 3 attempts for ${url} -- skipping"
        nfail=$((nfail+1)); FAILED_URLS="${FAILED_URLS} ${url}"
    fi
done
echo "cmsRun summary: ok=${nok} fail=${nfail} of ${i}"
[ -n "${FAILED_URLS}" ] && echo "FAILED_URLS:${FAILED_URLS}"
if [ "${nok}" -eq 0 ]; then
    echo "ERROR: no outputs produced by this job (all ${i} inputs failed)"
    exit 1
fi

EOS_MGM=""
case "${OUTPUT_DIR}" in
    /eos/home-*) inst=$(echo "${OUTPUT_DIR}" | sed -E 's#^/eos/(home-[a-z]).*#\1#'); EOS_MGM="root://eos${inst}.cern.ch" ;;
    /eos/user/*)   EOS_MGM="root://eosuser.cern.ch" ;;
    /eos/project*) EOS_MGM="root://eosproject.cern.ch" ;;
    /eos/cms/*)    EOS_MGM="root://eoscms.cern.ch" ;;
esac

mkdir -p "${OUTPUT_DIR}" 2>/dev/null || true
if [ -n "${EOS_MGM}" ]; then
    xrdfs "${EOS_MGM}" mkdir -p "${OUTPUT_DIR}" 2>/dev/null || true
fi

for sub_root in "${tag_prefix}"_*.root; do
    [ -f "${sub_root}" ] || continue
    dst="${OUTPUT_DIR}/${sub_root}"
    if cp "${sub_root}" "${dst}" 2>/dev/null; then
        echo "copied (cp): ${dst} ($(stat -c%s "${sub_root}") bytes)"
    elif [ -n "${EOS_MGM}" ] && xrdcp -f "${sub_root}" "${EOS_MGM}/${dst}"; then
        echo "copied (xrdcp): ${EOS_MGM}/${dst} ($(stat -c%s "${sub_root}") bytes)"
    else
        echo "ERROR: copy failed (cp and xrdcp): ${sub_root} -> ${dst}"
        exit 1
    fi
done
echo "==== done -> ${OUTPUT_DIR}/ ===="

cd /
rm -rf "${WORKDIR}"
