#!/bin/bash
# Scan of the fixed Gaussian smearing in the merged (mass_ALP=0) background fit. For each
# sigma x m_a: fixtest_m0.sh (fTest + bkg plots on the abs20_m100 data WS, MERGED_SIGMA=<sigma>)
# into EOS_DEV/bkg_model/_sigscan_s<sigma>/<m>, then combine_test_bkg.sh with the abs20_mA0fixsig
# datacard + signal models into EOS_DEV/limits/_sigscan/s<sigma>/<m>; their logs go to the same
# dirs under LOG_DEV (dev_paths.sh).
# Runs at most NPAR combinations at a time on the local node; summary goes to logs/sigma_scan_*.txt.
#   bash sigma_scan.sh             # dry-run: list the combinations
#   bash sigma_scan.sh --apply
#   TAG=_envtest SIGMAS=2 bash sigma_scan.sh --apply   # other output dirs (default TAG=_sigscan)
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source $HERE/dev_paths.sh
SIGMAS=${SIGMAS:-"2 4 6"}
MASSES=${MASSES:-"0p1 0p3 0p5 0p8"}
NPAR=${NPAR:-4}
TAG=${TAG:-_sigscan}
STAMP=$(date +%Y%m%d_%H%M%S)
SUMMARY=$HERE/logs/sigma_scan${TAG}_$STAMP.txt

one() {
    s=$1; m=$2
    bkg=$EOS_DEV/bkg_model/${TAG}_s$s/$m
    lim=$EOS_DEV/limits/$TAG/s$s/$m
    r=$(MERGED_SIGMA=$s OUTSUB=${TAG}_s$s bash $HERE/fixtest_m0.sh $m | tr '\n' ' ')
    c=$(bash $HERE/combine_test_bkg.sh abs20_mA0fixsig $m $bkg/CMS-HGG_mva_13p6TeV_multipdf.root $lim --apply \
        | grep median | tr '\n' ' ')
    echo "s=$s m=$m :: $r :: $c"
}
export -f one; export HERE TAG EOS_DEV

echo "sigmas: $SIGMAS   masses: $MASSES   parallel: $NPAR"
echo "out: $EOS_DEV/bkg_model/${TAG}_s<sigma>/<m>"
echo "     $EOS_DEV/limits/$TAG/s<sigma>/<m>"
echo "logs: $LOG_DEV/{bkg_model,limits}/..."
echo "summary: $SUMMARY"
[ "${1:-}" = "--apply" ] || { echo "dry-run; add --apply"; exit 0; }
mkdir -p $HERE/logs
for s in $SIGMAS; do for m in $MASSES; do echo "$s $m"; done; done \
    | xargs -P $NPAR -L 1 bash -c 'one "$0" "$1"' > $SUMMARY 2>&1
echo "DONE rc=$?" >> $SUMMARY
