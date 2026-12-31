#!/bin/bash
# v6 regressor: v4 with the training window widened from m/E 0.002-0.03 to
# 0.002-0.05, so that M0p8-M1 (m/E up to ~0.036) are no longer at or beyond the
# upper edge.
#
# Why: on the same events and the same cluster, v4 beats the EXO-22-022 model up
# to M0p7 but loses from M0p8 on (M1: sigma_eff 0.242 vs 0.169, median 0.865).
# v4 pulls every prediction toward its training median (0.00775) and M1 sits at
# or past its upper edge; the old model was trained up to 0.07. At M0p8-M1 the
# photons are ~3 crystals apart, so the information is in the image (unlike
# M0p1, which is an information limit). Everything else is v4: same input npz
# (train_npz), log head, log(m/E)-flat resampling, classifier stays v3.
#
# Steps: build the packed set (lxplus, hzgdna env, ~minutes, EOS I/O) and submit
# the GPU training (submit_train.sh). Dry-run by default; APPLY=1 to run.
#   bash train_v6.sh
#   APPLY=1 bash train_v6.sh
#
# Output: /eos/.../HZa_merged/train_packed_<tag>/regressor_{train,val}.npz
#         /eos/.../HZa_merged/train_runs/regressor_<tag>/
# Log   : RegressMergedPhoton/training/logs/build_<tag>.log
set -euo pipefail

TAG="${TAG:-v6a}"
MOE_MIN="${MOE_MIN:-0.002}"
MOE_MAX="${MOE_MAX:-0.05}"
APPLY="${APPLY:-0}"

BASE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/training
EOSB=/eos/cms/store/group/phys_susy/pelai/HZa_merged
PACKED="${EOSB}/train_packed_${TAG}"
PY=/eos/home-p/pelai/App/Conda/.conda/envs/hzgdna/bin/python
LOG="${BASE}/logs/build_${TAG}.log"

[ -e "${PACKED}" ] && { echo "!! ${PACKED} exists"; exit 1; }
[ -e "${EOSB}/train_runs/regressor_${TAG}" ] && { echo "!! train_runs/regressor_${TAG} exists"; exit 1; }
tl=$(voms-proxy-info -file /afs/cern.ch/user/p/pelai/.x509up_pelai -timeleft 2>/dev/null || echo 0)
[ "${tl}" -lt 86400 ] && { echo "!! AFS proxy copy < 24 h (cp /tmp/x509up_u175325 ~/.x509up_pelai)"; exit 1; }

BUILD=("${PY}" "${BASE}/build_dataset.py" --out "${PACKED}" --skip-classifier
       --reg-moe-min "${MOE_MIN}" --reg-moe-max "${MOE_MAX}")
echo "+ ${BUILD[*]} > ${LOG}"
echo "+ TAG=${TAG} PACKED=${PACKED} bash ${BASE}/condor/submit_train.sh regressor"
[ "${APPLY}" = "1" ] || { echo "(dry-run; APPLY=1 to run)"; exit 0; }

"${BUILD[@]}" > "${LOG}" 2>&1
tail -6 "${LOG}"
TAG="${TAG}" PACKED="${PACKED}" bash "${BASE}/condor/submit_train.sh" regressor
