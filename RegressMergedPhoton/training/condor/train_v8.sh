#!/bin/bash
# v8 regressors: trained on the gun with continuous mass 0-1.5 GeV (gun/make_gun_packs.py).
#   v8a  same head, loss and m/E window as v7c; only the training sample changes
#   v8b  linear head that may go negative, MAE loss, single photons labeled with a random
#        mass in (-0.3, 0) GeV (domain continuation, arXiv:2204.12313)
# Dry-run unless APPLY=1.   [ONLY=v8a] [CPU=1] [APPLY=1] bash train_v8.sh
# CPU=1 trains on 8 CPU cores and writes to regressor_v8{a,b}_cpu.
# Output: /eos/.../HZa_merged/train_runs/regressor_v8{a,b}/
set -euo pipefail
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged
S=$(dirname "$(readlink -f "$0")")/submit_train.sh
go () {
    local pack=$1 tag=$1${CPU:+_cpu}; shift
    [ -z "${ONLY:-}" ] || [ "$ONLY" = "$pack" ] || return 0
    [ -e $E/train_runs/regressor_$tag ] && { echo "!! regressor_$tag exists"; return 1; }
    [ -s $E/train_packed_$pack/regressor_train.npz ] || { echo "!! train_packed_$pack missing"; return 1; }
    echo "+ TAG=$tag PACKED=$E/train_packed_$pack submit_train.sh regressor 200 $*"
    [ "${APPLY:-0}" = 1 ] || return 0
    TAG=$tag PACKED=$E/train_packed_$pack bash $S regressor 200 "$@"
}
go v8a --welsch-h 0.25 --welsch-h0 2.0 --anneal 30
go v8b --head linear --linear-loss mae
