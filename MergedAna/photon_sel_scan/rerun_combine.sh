#!/bin/bash
# Re-run Stage 6 (blind AsymptoticLimits) of 1_grand_merged.sh for one variant from the
# workspaces archived in its LIMDIR/sigmodel_datacards.tgz, without the fixed-path chain
# outputs (Datacard/output_Datacard_leptons stays the production copy). Same combine
# options as the chain. Workspaces are unpacked to LIMDIR/rerun_ws/.
#   bash rerun_combine.sh <variant> [masses]          # dry-run
#   bash rerun_combine.sh <variant> [masses] --apply
# COMBINE_EXTRA adds combine options; TAG (default "") suffixes the log/root names.
set -uo pipefail
V=${1:?variant}; MASSES=${2:-"0p1 0p2 0p3 0p4 0p5 0p6 0p7 0p8 0p9"}
APPLY=0; [ "${3:-${2:-}}" = "--apply" ] && APPLY=1
[ "$MASSES" = "--apply" ] && MASSES="0p1 0p2 0p3 0p4 0p5 0p6 0p7 0p8 0p9"
CMSSW_SRC=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src
L=$CMSSW_SRC/flashggFinalFit/Combine/merged_limits_phosel/$V
W=$L/rerun_ws
TAG=${TAG:-}; COMBINE_EXTRA=${COMBINE_EXTRA:-}
echo "variant=$V masses=$MASSES  in: $L/sigmodel_datacards.tgz  out: $W, $L/combine_<m>${TAG}.log  extra: $COMBINE_EXTRA"
[ $APPLY = 1 ] || { echo "dry-run; add --apply"; exit 0; }
mkdir -p "$W"
[ -f "$W/ws_0p9_merged.root" ] || tar xzf "$L/sigmodel_datacards.tgz" -C "$W" --strip-components=2 --wildcards 'Datacard/output_Datacard_leptons/ws_*_merged.root'
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
cd "$CMSSW_SRC" && eval "$(scramv1 runtime -sh)"
cd "$W"
for m in $MASSES; do
    combine -M AsymptoticLimits "ws_${m}_merged.root" -m 125 -n "_merged_flashgg_M${m}${TAG}" \
        --freezeParameters MH --rMin 0 --rMax 1000 --rRelAcc 0.01 --run blind $COMBINE_EXTRA \
        > "$L/combine_${m}${TAG}.log" 2>&1
    rc=$?
    mv -f "higgsCombine_merged_flashgg_M${m}${TAG}.AsymptoticLimits.mH125.root" "$L/" 2>/dev/null
    echo "M${m} rc=$rc median: $(grep 'Expected 50' "$L/combine_${m}${TAG}.log" | sed 's/.*< //')"
done
