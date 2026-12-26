#!/bin/bash
# Archive the merged limit-chain outputs that 1_grand_merged.sh overwrites at fixed paths,
# before a production rerun: per-mA p2root ROOT files and Tree2WS workspaces (EOS),
# signal models, datacards, yields, bkg multipdfs and limits (flashggFinalFit, AFS).
# Restore with: tar xzPf <archive> (paths are stored absolute).
#   bash backup_merged_production.sh <tag>            # dry-run: list what would be archived
#   bash backup_merged_production.sh <tag> --apply
set -euo pipefail
TAG=${1:?usage: backup_merged_production.sh <tag> [--apply]}
APPLY=0; [ "${2:-}" = "--apply" ] && APPLY=1
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
R=/eos/cms/store/group/phys_susy/pelai/HZa_merged/root_MVAcut
OUT=/eos/cms/store/group/phys_susy/pelai/HZa_merged/backup/merged_chain_${TAG}.tgz

LIST=$(mktemp)
trap 'rm -f "$LIST"' EXIT
{
    find "$R"/sig/mA_M0p* "$R"/data/mA_M0p* -type f
    find "$F/Signal/outdir_ele" "$F/Signal/outdir_mu" "$F/Datacard/output_Datacard_leptons" \
         "$F/Datacard/yields_leptons" -type f -name "0p*"
    find "$F/Background/ALP_BkgModel_merged" "$F/Combine/merged_limits" -type f
} > "$LIST"
echo "files: $(wc -l < "$LIST")  size: $(xargs -d '\n' du -cb < "$LIST" | tail -1 | cut -f1) bytes"
echo "archive: $OUT"
[ -e "$OUT" ] && { echo "archive exists, choose another tag"; exit 1; }
[ $APPLY = 1 ] || { echo "dry-run; add --apply"; exit 0; }
mkdir -p "$(dirname "$OUT")"
tar czf "$OUT" -P -T "$LIST"
n=$(tar tzf "$OUT" | wc -l)
echo "archived $n files"
[ "$n" -eq "$(wc -l < "$LIST")" ] || { echo "file count mismatch"; exit 1; }
