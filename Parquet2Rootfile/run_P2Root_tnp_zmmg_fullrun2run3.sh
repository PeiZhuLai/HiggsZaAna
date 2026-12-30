#!/usr/bin/env bash
# parquet -> ROOT for the Z->mumugamma (CSEV) samples of the full Run 2 + Run 3 analysis.
# Input and output are separate from the 2022-24 production (parquet_tnp_zmmg, run3_tnp_zmmg).
# Usage: [RUNS=run2|run3] bash run_P2Root_tnp_zmmg_fullrun2run3.sh [--go]     (default: both runs, dry run; at most 5 in parallel)
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
IN=${IN:-/eos/cms/store/group/phys_susy/pelai/HZa/parquet_tnp_zmmg_fullrun2run3}
OUT=${OUT:-/eos/cms/store/group/phys_susy/pelai/HZa/root_P2Root/fullrun2run3_tnp_zmmg}
R2="2016preVFP 2016postVFP 2017 2018"; R3A="2022preEE 2022postEE 2023preBPix 2023postBPix"; R3B="2024 2025 2026"
case ${RUNS:-all} in run2) R3A=; R3B=;; run3) R2=;; all) ;; *) echo "RUNS must be run2 or run3"; exit 1;; esac
list(){ for y in $4; do case $y in 201*) r=run2;; *) r=run3;; esac; echo "$IN/$1/$r/$2_$y/merged_nominal.parquet $OUT/$3/$y.root"; done; }
jobs_all(){
  list data Data_tnp_zmmg Data_tnp_zmmg "$R2 $R3A $R3B"
  list mc DYJetsToLL DYJetsToLL "$R2 $R3A"
  list mc DYJetsTo2Mu DYJetsTo2Mu "$R3B"
  list mc DYJetsToLL_MLM DYJetsToLL_MLM "$R2 $R3A $R3B"
  list mc TT TT "$R2 $R3A $R3B"
}
if [[ ${1:-} != --go ]]; then jobs_all; echo "[dry run]"; exit 0; fi
miss=0; while read -r i o; do [[ -s $i ]] || { echo "MISSING $i"; miss=1; }; done < <(jobs_all)
[[ $miss == 0 ]] || { echo "inputs missing, nothing converted"; exit 1; }
jobs_all | xargs -P 5 -L 1 bash -c 'mkdir -p "$(dirname "$2")" && python "$0/Parque2Root_tnp_zmmg.py" -i "$1" -o "$2" || { echo "FAILED $2"; exit 1; }' "$HERE"
