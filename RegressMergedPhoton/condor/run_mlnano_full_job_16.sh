#!/bin/bash
# Condor worker for the skimmed MLNanoAOD production, Run 2 and Run 3 (Prod_MLNanoAOD_skim.py).
#
# Args:
#   $1  input dataset DAS path or root:// url
#   $2  output file basename (no path)
#   $3  output EOS directory
#
# Environment expected from condor:
#   X509_USER_PROXY  -> path to user grid proxy

set -e
exec 2>&1   # one log file per job; the jdl drops stderr

export HOME=$PWD
PACK=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b_pack
fetch () { local i; for i in 1 2 3 4 5; do xrdcp -f -s "root://eoscms.cern.ch/$1" "$2" && return 0; sleep $((i * 20)); done; echo "ERROR: cannot fetch $1"; return 1; }
fetch "$PACK/v2_16/cmssw_$((RANDOM % 16)).tar.gz" "$PWD/cmssw.tar.gz"
# $1 is <list on EOS>:<first line>:<number of lines>
IFS=: read -r LIST FIRST NUM <<< "$1"
fetch "$PACK/lists/$LIST" "$PWD/list.txt"
INPUT_ARG=$PWD/input_files.txt
sed -n "${FIRST},$((FIRST+NUM-1))p" "$PWD/list.txt" | sed "s#^/store#root://cms-xrd-global.cern.ch//store#" > "$INPUT_ARG"
[ -s "$INPUT_ARG" ] || { echo "ERROR: no input files from $1"; exit 1; }
OUTPUT_NAME="$2"
OUTPUT_DIR="$3"
MODE="${4:-mc}"   # mc (default) or data
YEAR="${5:-2024}" # 2016preVFP / 2016postVFP / 2017 / 2018 / 2022preEE / 2022postEE / 2023preBPix / 2023postBPix / 2024

# INPUT_ARG is either:
#   (a) a single root://... URL, or
#   (b) a path to a text file containing one root://... URL per line (FILES_PER_JOB>1)
# Resolve to a comma-separated URL list for cmsRun inputFiles=.
if [[ "${INPUT_ARG}" == root://* ]] || [[ "${INPUT_ARG}" == http* ]]; then
    INPUT_URL="${INPUT_ARG}"
elif [ -f "${INPUT_ARG}" ]; then
    INPUT_URL=$(paste -sd, "${INPUT_ARG}")
else
    echo "ERROR: input arg is neither a URL nor a readable file: ${INPUT_ARG}"
    exit 1
fi

echo "==== MLNanoAOD worker ===="
echo "host=$(hostname)"
echo "date=$(date)"
echo "input_arg=${INPUT_ARG}"
echo "n_input_files=$(echo "${INPUT_URL}" | tr ',' '\n' | wc -l)"
echo "output=${OUTPUT_DIR}/${OUTPUT_NAME}"
echo "mode=${MODE} year=${YEAR}"
echo "proxy=${X509_USER_PROXY}"
echo "=========================="

source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13

TOP=$PWD
scram project CMSSW CMSSW_16_0_11 > /dev/null
tar xzf cmssw.tar.gz -C CMSSW_16_0_11
(cd CMSSW_16_0_11 && md5sum -c --quiet pack.md5) || { echo "ERROR: bad CMSSW pack"; exit 1; }
cd CMSSW_16_0_11/src
eval `scramv1 runtime -sh`

# XRootD timeout tuning: some dataset replicas (e.g. EGamma1_RunF at RAL-LCG2)
# are slow and reads die with "Operation expired" (code 206) under the default
# request timeout. Give slow remote reads a longer window before giving up, and
# more aggressive reconnection, so global-redirector reads to laggy sites finish
# instead of failing the whole file.
export XRD_REQUESTTIMEOUT=7200      # per-request timeout (s); default 1800
export XRD_STREAMTIMEOUT=1800       # idle stream timeout (s)
export XRD_TIMEOUTRESOLUTION=30
export XRD_CONNECTIONWINDOW=120     # time to establish a connection before retry
export XRD_CONNECTIONRETRY=4

# Workspace on local scratch
WORKDIR="$TOP/mlnano_$$"; trap 'cd "$TOP"; rm -rf "$WORKDIR" CMSSW_16_0_11 cmssw.tar.gz list.txt input_files.txt .cmsenv* .subversion' EXIT
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"
echo "workdir=${WORKDIR}"

CFG=${CMSSW_BASE}/src/RecoEgamma/EgammaMLPhotonProducers/test/Prod_MLNanoAOD_skim.py
COUNTS=${CMSSW_BASE}/add_skim_counts.py
[ "${MODE}" = data ] && ISMC=0 || ISMC=1

# Run cmsRun ONCE PER INPUT URL — one output per input file.
# Each output is named "<tag-prefix>_<MiniAOD-UUID>.root" so downstream HiggsDNA
# can pair it 1:1 with the NanoAODv15 child by querying DAS for the same UUID.
url_list_csv="${INPUT_URL}"
tag_prefix=$(basename "${OUTPUT_NAME}" .root | sed -E 's/_[0-9]+$//')   # strip trailing _NNNN
# Resilience: transient XrdAdaptor file-open failures via the global redirector
# are common at scale. Retry each file a few times; if it still fails, SKIP it
# (do NOT abort the whole job — that would throw away the other good outputs).
# Missing UUIDs are recovered by a resubmit pass (output-presence is the ledger).
EOS=root://eoscms.cern.ch
store () {   # copy under a temporary name, then rename, so that a partial file never has the final name
    local n; for n in 1 2 3 4; do
        xrdcp -f -s "$1" "$EOS/${OUTPUT_DIR}/.part_$1" && xrdfs "$EOS" mv "${OUTPUT_DIR}/.part_$1" "${OUTPUT_DIR}/$1" && { echo "copied: ${OUTPUT_DIR}/$1 ($(stat -c%s "$1") bytes)"; rm -f "$1"; return 0; }
        xrdfs "$EOS" rm "${OUTPUT_DIR}/$1" 2>/dev/null; sleep $((n * 30))
    done; echo "ERROR: copy failed: $1"; return 1; }
xrdfs "$EOS" mkdir -p "${OUTPUT_DIR}"
i=0; nok=0; nfail=0; FAILED_URLS=""
for url in ${url_list_csv//,/ }; do
    i=$((i+1))
    # MiniAOD basename without extension is its UUID-like identifier
    uuid=$(basename "${url}" .root)
    sub_out="${tag_prefix}_${uuid}.root"
    if [ -z "${MAXEVENTS}" ] && xrdfs "$EOS" stat "${OUTPUT_DIR}/${sub_out}" > /dev/null 2>&1; then echo "---- $i: stored before: ${sub_out}"; nok=$((nok+1)); continue; fi
    echo "---- cmsRun $i: ${url} -> ${sub_out}"
    ok=0
    for attempt in 1 2 3; do
        # some files are only found through another redirector
        case $attempt in 2) u=${url/cms-xrd-global.cern.ch/xrootd-cms.infn.it};; 3) u=${url/cms-xrd-global.cern.ch/cmsxrootd.fnal.gov};; *) u=$url;; esac
        if cmsRun -j fjr.xml "${CFG}" isMC=${ISMC} \
            inputFiles="${u}" \
            outputFile="${sub_out}" \
            maxEvents="${MAXEVENTS:--1}" \
            year="${YEAR}" > cmsrun.log 2>&1 && python3 "${COUNTS}" "$(ls ${sub_out%.root}*.root)" fjr.xml; then
            store "$(ls ${sub_out%.root}*.root)" && ok=1; break
        fi
        grep -v "Begin processing" cmsrun.log | grep -vE "^\s*$|^#" | tail -25 | cut -c1-300
        echo "WARN: cmsRun attempt ${attempt}/3 failed for ${uuid}; cleaning partial + backoff"
        rm -f "${sub_out%.root}"*.root
        sleep $((attempt * 30))
    done
    if [ "${ok}" -eq 1 ]; then
        nok=$((nok+1))
    else
        echo "ERROR: cmsRun failed after 3 attempts for ${url} (uuid ${uuid}) — skipping"
        nfail=$((nfail+1)); FAILED_URLS="${FAILED_URLS} ${url}"
    fi
done
echo "cmsRun summary: ok=${nok} fail=${nfail} of ${i}"
[ -n "${FAILED_URLS}" ] && echo "FAILED_URLS:${FAILED_URLS}"
# A job that produced nothing is a real failure → exit 1 so condor marks it.
if [ "${nok}" -eq 0 ]; then
    echo "ERROR: no outputs produced by this job (all ${i} inputs failed)"
    exit 1
fi

echo "==== done all UUID outputs to ${OUTPUT_DIR}/ ===="

cd /
rm -rf "${WORKDIR}"
