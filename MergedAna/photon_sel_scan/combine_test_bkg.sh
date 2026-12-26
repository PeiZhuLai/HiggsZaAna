#!/bin/bash
# Local combine check of a test bkg multipdf (e.g. from fixtest_m0.sh) for one m_a: takes the
# datacard and signal models archived for <variant> (LIMDIR/sigmodel_datacards.tgz), points the
# datacard's bkg_mass/data_obs shapes at <multipdf>, then text2workspace + blind
# AsymptoticLimits with the chain options, once with the default minimizer strategy and once
# with --cminDefaultMinimizerStrategy 0. The production Datacard/ and Signal/ dirs are untouched.
# An <outdir> under EOS_DEV (dev_paths.sh) gets its t2w/combine logs in the mirrored LOG_DEV dir;
# any other <outdir> keeps them next to the results.
#   bash combine_test_bkg.sh <variant> <m> <multipdf> <outdir>            # dry-run
#   bash combine_test_bkg.sh <variant> <m> <multipdf> <outdir> --apply
set -uo pipefail
V=${1:?variant}; m=${2:?m}; MP=${3:?multipdf}; OUT=${4:?outdir}
APPLY=0; [ "${5:-}" = "--apply" ] && APPLY=1
source /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/dev_paths.sh
LOG=$(dev_logdir "$OUT")
CMSSW_SRC=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src
F=$CMSSW_SRC/flashggFinalFit
TGZ=$F/Combine/merged_limits_phosel/$V/sigmodel_datacards.tgz
echo "in: $TGZ ($m), bkg $MP   out: $OUT   logs: $LOG"
[ -f "$MP" ] || { echo "missing $MP"; exit 1; }
[ $APPLY = 1 ] || { echo "dry-run; add --apply"; exit 0; }
mkdir -p "$OUT/ext" "$LOG"
tar xzf "$TGZ" -C "$OUT/ext" --wildcards "Datacard/output_Datacard_leptons/${m}_pruned_datacard_leptons.txt" \
    "Signal/outdir_*/signalFit/output/${m}_CMS-HGG_sigfit_*.root"
dc=$OUT/${m}_datacard.txt
bkg_old=$(awk '$1=="shapes" && $2=="bkg_mass"{print $4}' "$OUT/ext/Datacard/output_Datacard_leptons/${m}_pruned_datacard_leptons.txt")
sed -e "s#$F/Signal/#$OUT/ext/Signal/#g" -e "s#$bkg_old#$MP#g" \
    "$OUT/ext/Datacard/output_Datacard_leptons/${m}_pruned_datacard_leptons.txt" > "$dc"
grep "^shapes" "$dc"
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
cd "$CMSSW_SRC" && eval "$(scramv1 runtime -sh)"
cd "$OUT"
text2workspace.py "$dc" -o "ws_${m}.root" -m 125 > "$LOG/t2w.log" 2>&1 || { echo "t2w failed"; tail "$LOG/t2w.log"; exit 1; }
# rMax 5 (RMAX to override): the crossing search steps down from rMax/20 and each fit starts from
# the previous one. From r = 50 (rMax 1000) the M0p6 envelope fit never returned to the global
# minimum, delta(nll) stayed at 2.38 down to r = 0 and no limit came out; with rMax 5 it gives
# 0.1494, and the other m_a move by less than the 1% rRelAcc (expected r is 0.13-0.44).
for s in default s0; do
    extra=""; [ $s = s0 ] && extra="--cminDefaultMinimizerStrategy 0"
    combine -M AsymptoticLimits "ws_${m}.root" -m 125 -n "_${m}_${s}" --freezeParameters MH \
        --rMin 0 --rMax "${RMAX:-5}" --rRelAcc 0.01 --run blind $extra > "$LOG/combine_${s}.log" 2>&1
    echo "M${m} $s rc=$? median: $(grep 'Expected 50' "$LOG/combine_${s}.log" | sed 's/.*< //')"
done
[ "$LOG" = "$OUT" ] || mv -f combine_logger.out "$LOG/" 2>/dev/null
