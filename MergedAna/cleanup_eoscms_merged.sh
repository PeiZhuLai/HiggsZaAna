#!/bin/bash
# Tiered cleanup of /eos/cms/store/group/phys_susy/pelai/HZa_merged. DRY RUN by default.
# Replaces the tiers of HiggsDNA/scripts/cleanup_hza_merged_eos.sh, which still protects
# parquet_merged_DNA_tmp although the merged chain now defaults to MERGED_PROD=lepclean.
#
#   bash cleanup_eoscms_merged.sh [A|B|C]           # list that tier only
#   bash cleanup_eoscms_merged.sh A --apply         # delete it (recycle bin, 30 days)
#
# A  superseded, not an input of any current product
# B  superseded, but a script still points at it: repoint or retire the reader first
# C  obsolete only after the v4 re-production is done and validated
# Never listed: MLNanoAOD_v4 (v4 signal input), parquet_friend_lepclean and
#   parquet_merged_DNA_lepclean_old (inputs of the current limit), parquet_friend_ML_lepclean_covered
#   (photon scan, eta control), root_MVAcut, backup, train_npz / train_runs / train_packed_v4.
set -uo pipefail
TIER="${1:-A}"; APPLY=0; [[ "${2:-}" == "--apply" ]] && APPLY=1
B=/eos/cms/store/group/phys_susy/pelai/HZa_merged
export EOS_MGM_URL=root://eoscms.cern.ch
case "$TIER" in
A) L=(parquet_friend_ML_lepclean      # partial bkg (strict loader failures); replaced by *_lepclean_covered
      train_dump                      # converted into train_npz
      train_npz_r3 train_packed train_packed_merged train_packed_v5 train_packed_v6a  # models not adopted
      root_MVAcut/data_R1 root_MVAcut/data_backup_prodcut) ;;
B) L=(parquet_friend                  # no lepton cleaning; readers archived in MergedAna/archive
      parquet_friend_ML               # no lepton cleaning; HiggsDNA/scripts/*bkg_ml_friend*
      parquet_merged_DNA_tmp          # old signal; MERGED_PROD!=lepclean branch, bias_scan.py, plot_roi_residual.py
      root_MVAcut_phosel) ;;          # photon-iso / mass_ALP=0 variants; photon_sel_scan/run_variants.sh
C) L=(MLNanoAOD                       # old-model MLPhoton, input of the current friends and the eta control
      parquet_merged_DNA_lepclean_v4cur) ;;  # v4 signal without the MLPhoton scale/smearing
*) echo "tier must be A, B or C"; exit 2 ;;
esac
if [[ $APPLY == 1 && $TIER == C ]]; then echo "tier C is list-only until v4 is validated"; exit 2; fi
tot=0
for d in "${L[@]}"; do
  sz=$(timeout 60 eos ls -l "$B/$(dirname "$d")" | awk -v n="$(basename "$d")" '$NF==n{print $5}')
  [[ -z "$sz" ]] && { echo "  [absent] $d"; continue; }
  tot=$((tot+sz)); printf "  %9.2f GB  %s\n" "$(bc -l <<< "$sz/10^9")" "$d"
  if [[ $APPLY == 1 ]]; then timeout 600 eos rm -r "$B/$d" || echo "  !! rm failed: $d"; fi
done
printf "tier %s total %.1f GB logical (x2 raw)%s\n" "$TIER" "$(bc -l <<< "$tot/10^9")" "$([[ $APPLY == 1 ]] || echo '   [dry run]')"
