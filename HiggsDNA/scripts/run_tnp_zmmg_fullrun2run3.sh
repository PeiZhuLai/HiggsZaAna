#!/usr/bin/env bash
# Z->mumugamma tag-and-probe parquet for the photon electron-veto (CSEV) scale factors of the full
# Run 2 + Run 3 analysis (EGM photon ID: charged isolation in GeV, fixedGridRhoFastjetAll; Run 2 ID
# from the VID bitmap). Separate catalog, configs and output from the 2022-24 production
# (parquet_tnp_zmmg), which is not touched.
#
# Usage: bash scripts/run_tnp_zmmg_fullrun2run3.sh <data|mc> <run2|run3> <smoke|full> [--go]   (default: dry run)
#   env: YEARS, SAMPLE_LIST, FPO (5), BATCH_SYSTEM (condor), UNRETIRE_JOBS (0), OUTBASE
set -eo pipefail
T=$1; R=$2; MODE=$3; GO=${4:-}
[[ $T =~ ^(data|mc)$ && $R =~ ^(run2|run3)$ && $MODE =~ ^(smoke|full)$ ]] || { sed -n 7,8p "$0"; exit 1; }
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); cd "$REPO"
CONFIG=metadata/za_${T}_tnp_zmmg_fullrun2run3_${R}.json
OUTBASE=${OUTBASE:-/eos/cms/store/group/phys_susy/pelai/HZa/parquet_tnp_zmmg_fullrun2run3}
[[ $MODE == smoke ]] && OUTBASE=${OUTBASE}_smoke
OUT=$OUTBASE/$T/$R
unset PYTHONPATH CPATH CPLUS_INCLUDE_PATH C_INCLUDE_PATH
export PYTHONNOUSERSITE=1 PYTHONPATH="$REPO" HIGGSDNA_CONDOR_REQ_MEMORY=3000 HZA_STAGE_INPUTS=1
export HIGGSDNA_CONDOR_SUBMIT_CHUNK_SIZE=500
export HZA_XRDCP_PREFER=${HZA_XRDCP_PREFER-eoscms.cern.ch//eos/cms,cmsxrootd-site.fnal.gov:1094}   # CERN EOS, then FNAL, before the global redirectors
export HZA_BMODE_PACK=${HZA_BMODE_PACK-root://eoscms.cern.ch//eos/cms/store/group/phys_susy/pelai/App/hza_ana_pack.tar.gz}
cmd=(python -s scripts/run_analysis.py --config "$CONFIG" --log-level INFO --n_cores 6 --output_dir "$OUT"
     --batch_system "${BATCH_SYSTEM:-condor}" --fpo "${FPO:-5}" --merge_outputs)
[[ -n ${YEARS:-} ]] && cmd+=(--years "$YEARS")
[[ -n ${SAMPLE_LIST:-} ]] && cmd+=(--sample_list "$SAMPLE_LIST")
[[ $MODE == smoke ]] && cmd+=(--short)
[[ ${UNRETIRE_JOBS:-0} == 1 ]] && cmd+=(--unretire_jobs)
printf '%q ' "${cmd[@]}"; echo; echo "output: $OUT"
[[ $GO == --go ]] || { echo "[dry run]"; exit 0; }
mkdir -p "$OUT"; exec "${cmd[@]}"
