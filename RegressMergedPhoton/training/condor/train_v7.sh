#!/bin/bash
# v7 regressors: remove the two reasons v4 does not peak at the generated mass.
#   v7a  clean labels only: E(cluster)/E(gen a) > 0.9, otherwise v4
#        (14-35% of the v4 targets were clusters holding one photon)
#   v7b  v7a + mode-seeking loss (log_welsch, final width 0.25 in ln(m/E))
#   v7c  v7b + wider window, m/E 0.0008-0.06 instead of 0.002-0.03
# Packed sets come from build_dataset.py, logs/build_v7{a,c}.log. Dry-run unless APPLY=1.
# Output: /eos/.../HZa_merged/train_runs/regressor_v7{a,b,c}/
set -euo pipefail
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged
S=$(dirname "$(readlink -f "$0")")/submit_train.sh
W=(--welsch-h 0.25 --welsch-h0 2.0 --anneal 30)
go () {
    local tag=$1 packed=$2; shift 2
    [ -e $E/train_runs/regressor_$tag ] && { echo "!! regressor_$tag exists"; return 1; }
    [ -s $E/$packed/regressor_train.npz ] || { echo "!! $packed missing"; return 1; }
    echo "+ TAG=$tag PACKED=$E/$packed submit_train.sh regressor 200 $*"
    [ "${APPLY:-0}" = 1 ] || return 0
    TAG=$tag PACKED=$E/$packed bash $S regressor 200 "$@"
}
go v7a train_packed_v7a
go v7b train_packed_v7a "${W[@]}"
go v7c train_packed_v7c "${W[@]}"
