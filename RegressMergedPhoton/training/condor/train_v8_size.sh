#!/bin/bash
# What limits the width of the single-photon mass in v8b? Two variants of v8b, everything else unchanged:
#   v8b_wide     15 times more parameters (64 channels, 256/64 dense units)
#   v8b_quarter  the first 300k of the 1.2M training clusters (the pack is shuffled)
# Dry-run unless APPLY=1.   [APPLY=1] bash train_v8_size.sh
# Output: /eos/.../HZa_merged/train_runs/regressor_v8b_{wide,quarter}/
set -euo pipefail
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged; P=$E/train_packed_v8b
S=$(dirname "$(readlink -f "$0")")/submit_train.sh
go () {
    local tag=$1; shift
    [ -e $E/train_runs/regressor_$tag ] && { echo "!! regressor_$tag exists"; return 1; }
    echo "+ TAG=$tag PACKED=$P submit_train.sh regressor 200 --head linear --linear-loss mae $*"
    [ "${APPLY:-0}" = 1 ] || return 0
    TAG=$tag PACKED=$P bash "$S" regressor 200 --head linear --linear-loss mae "$@"
}
go v8b_wide --nf 64 --nh 256
go v8b_quarter --max-train 300000
