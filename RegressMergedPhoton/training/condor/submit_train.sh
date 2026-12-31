#!/bin/bash
# Submit an MLPhoton training run to a CERN condor GPU node.
#
#   bash submit_train.sh regressor  [epochs] [extra args...]
#   bash submit_train.sh classifier [epochs] [extra args...]
#   bash submit_train.sh both
#
# CERN GPU nodes are Tesla V100-PCIE-32GB with driver 580.173.02
# (DriverVersion 13.0, MaxSupportedVersion 13000), so the `hzgdna` env's
# torch 2.11.0+cu130 runs on them as-is -- no new environment needed.
#
# Note condor's Output/Error redirection to AFS silently fails on these nodes
# (the job returns 1 and no file appears), so job stdout goes to EOS and the
# worker also copies its own results there.
#
# Output : /eos/.../HZa_merged/train_runs/<name>/
# Logs   : /eos/.../HZa_merged/train_runs/<name>/condor.{out,err}
set -e

WHICH="${1:?usage: submit_train.sh <regressor|classifier|both> [epochs] [extra...]}"
EPOCHS="${2:-200}"
shift 2 2>/dev/null || shift 1 2>/dev/null || true
EXTRA=("$@")

BASE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/training
PACKED="${PACKED:-/eos/cms/store/group/phys_susy/pelai/HZa_merged/train_packed}"
RUNS="${RUNS:-/eos/cms/store/group/phys_susy/pelai/HZa_merged/train_runs}"
TAG="${TAG:-v1}"
# CPU=1: train on 8 CPU cores instead (fallback when the GPU queue is full).
if [ "${CPU:-0}" = 1 ]; then
    RES=$'request_CPUs            = 8\nRequestMemory           = 24000\nPriority                = 10\nenvironment             = "ALLOW_CPU=1 OMP_NUM_THREADS=8"'
else
    # require_gpus must stay: torch 2.11 wheels dropped Volta (CC 7.0), and on a V100
    # torch.cuda.is_available() still returns True while every kernel launch fails.
    # Verified: with this line the job landed on an H100 NVL and actually computed.
    RES=$'request_GPUs            = 1\nrequire_gpus            = Capability >= 7.5\nrequest_CPUs            = 4\nRequestMemory           = 16000'
fi
PROXY="${X509_USER_PROXY_AFS:-/afs/cern.ch/user/p/pelai/.x509up_pelai}"

submit_one() {
    local net="$1"
    local out="${RUNS}/${net}_${TAG}"
    local stage="${BASE}/condor/stage_train/${net}_${TAG}"
    mkdir -p "${out}" "${stage}"

    local jdl="${stage}/job.jdl"
    cat > "${jdl}" <<JDLEOF
Universe                = vanilla
Executable              = ${BASE}/condor/run_train.sh
Arguments               = ${net} ${PACKED} ${out} ${EPOCHS} ${EXTRA[@]}
should_transfer_files   = NO
use_x509userproxy       = true
x509userproxy           = ${PROXY}
JobBatchName            = "MLPhotonTrain_${net}_${TAG}"
# Standard schedds reject /eos paths in the submit file, so condor's own
# streams stay on AFS; the worker copies the full training log to EOS itself.
Log                     = ${stage}/condor.log
Output                  = ${stage}/condor.out
Error                   = ${stage}/condor.err
${RES}
RequestDisk             = 10000000
+JobFlavour             = "tomorrow"
Queue 1
JDLEOF
    echo "--- ${net}: ${out}"
    condor_submit "${jdl}"
}

case "${WHICH}" in
    both)       submit_one regressor; submit_one classifier ;;
    regressor)  submit_one regressor ;;
    classifier) submit_one classifier ;;
    *) echo "unknown target: ${WHICH}"; exit 1 ;;
esac

echo
echo "watch with:  condor_q -constraint 'regexp(\"MLPhotonTrain_\", JobBatchName)'"
echo "progress  :  tail -f ${RUNS}/<net>_${TAG}/condor.out"
