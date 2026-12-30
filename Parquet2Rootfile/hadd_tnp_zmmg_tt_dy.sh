#!/usr/bin/env bash
# TT + NLO DY per era for the CSEV background variation (totWeight already includes lumi x cross section).
# DY: DYJetsToLL for 2016-2023, DYJetsTo2Mu for 2024-2026. Usage: bash hadd_tnp_zmmg_tt_dy.sh [--go]
set -eo pipefail
B=${B:-/eos/cms/store/group/phys_susy/pelai/HZa/root_P2Root/fullrun2run3_tnp_zmmg}
for e in 2016preVFP 2016postVFP 2017 2018 2022preEE 2022postEE 2023preBPix 2023postBPix 2024 2025 2026; do
  case $e in 202[456]) d=DYJetsTo2Mu;; *) d=DYJetsToLL;; esac
  c="hadd -f $B/TT_DY/$e.root $B/$d/$e.root $B/TT/$e.root"
  if [[ ${1:-} == --go ]]; then mkdir -p $B/TT_DY; echo "$c"; else echo "[dry run] $c"; fi
done | { if [[ ${1:-} == --go ]]; then xargs -P 4 -I{} bash -c '{} > /dev/null || echo "FAILED {}"'; else cat; fi; }
