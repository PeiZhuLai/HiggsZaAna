#!/bin/bash
# Condor worker: train one MLPhoton network on a GPU node and copy the results
# back to EOS.
#
# Args:
#   $1  which network: "regressor" | "classifier"
#   $2  packed dataset dir (EOS)
#   $3  output dir (EOS)
#   $4  epochs
#   $5+ extra args passed straight to the training script
#
# Everything is written to node-local scratch first; EOS is only touched at the
# end. A training run that writes its checkpoints straight to EOS will sooner or
# later die on a transient mount error and lose the whole run.
set -e

WHICH="${1:?usage: run_train.sh <regressor|classifier> <packed> <out> <epochs> [extra...]}"
PACKED="${2:?}"
OUT_EOS="${3:?}"
EPOCHS="${4:-200}"
shift 4 || true
EXTRA=("$@")

BASE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/training
PY=/eos/home-p/pelai/App/Conda/.conda/envs/hzgdna/bin/python

echo "==== MLPhoton training worker ===="
echo "host=$(hostname) date=$(date)"
echo "which=${WHICH} epochs=${EPOCHS} extra=${EXTRA[*]}"
echo "packed=${PACKED}"
echo "out=${OUT_EOS}"
nvidia-smi || echo "WARNING: no nvidia-smi -- this will fall back to CPU"
echo "=================================="

# Fail loudly rather than silently training on CPU for a day: cu130 wheels on a
# CUDA<13 driver report is_available()=False and torch just uses the CPU.
# ALLOW_CPU=1 (submit_train.sh CPU=1) skips this on purpose.
[ "${ALLOW_CPU:-0}" = 1 ] || "${PY}" - <<'PY'
import sys, torch
print("torch", torch.__version__, "cuda_available", torch.cuda.is_available())
if not torch.cuda.is_available():
    print("FATAL: CUDA not available on this node; refusing to run a CPU training job")
    sys.exit(3)
print("device:", torch.cuda.get_device_name(0))
PY

WORKDIR="${TMPDIR:-/tmp/$USER}/mltrain_${WHICH}_$$"
mkdir -p "${WORKDIR}"
echo "workdir=${WORKDIR}"

# Stage the (small) packed dataset locally so the training loop is not doing
# random reads over EOS for hours.
LOCAL_PACKED="${WORKDIR}/packed"
mkdir -p "${LOCAL_PACKED}"
cp "${PACKED}/${WHICH}_train.npz" "${PACKED}/${WHICH}_val.npz" "${LOCAL_PACKED}/"
echo "staged: $(du -sh ${LOCAL_PACKED} | cut -f1)"

# Keep the full training log next to the checkpoints: condor's own stdout has
# to stay on AFS (the standard schedds reject /eos paths in the submit file),
# and that copy is easy to lose track of.
mkdir -p "${WORKDIR}/out"
set +e
"${PY}" "${BASE}/train_${WHICH}.py" \
    --packed "${LOCAL_PACKED}" \
    --out "${WORKDIR}/out" \
    --epochs "${EPOCHS}" \
    "${EXTRA[@]}" 2>&1 | tee "${WORKDIR}/out/train.log"
rc=${PIPESTATUS[0]}
set -e
echo "training exit code: ${rc}"

mkdir -p "${OUT_EOS}" 2>/dev/null || true
xrdfs root://eoscms.cern.ch mkdir -p "${OUT_EOS}" 2>/dev/null || true
for f in "${WORKDIR}"/out/*; do
    [ -f "$f" ] || continue
    if cp "$f" "${OUT_EOS}/" 2>/dev/null; then
        echo "copied (cp): ${OUT_EOS}/$(basename $f)"
    elif xrdcp -f "$f" "root://eoscms.cern.ch/${OUT_EOS}/$(basename $f)"; then
        echo "copied (xrdcp): ${OUT_EOS}/$(basename $f)"
    else
        echo "ERROR: copy failed for $f"
        exit 1
    fi
done
echo "==== done -> ${OUT_EOS} ===="
cd /
rm -rf "${WORKDIR}"
exit "${rc}"
