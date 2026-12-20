#!/bin/bash
# Sandbox test (mA10) of the workspace check in pseudodata_closure/scripts/run_limits_pseudodata.sh of flashggFinalFit.
#   good: production signal files -> the workspace passes, limit, significance and best fit are made, exit code 0
#   bad:  signal files from before the muon fix (ele and mu objects with the same names) -> the workspace and the earlier
#         results of this mass are renamed to *.INVALID, nothing new is made, exit code 1
# The current production script is used with only its directories replaced; the input is pseudo-data. Production is only read.
# Usage: test_closure_ws_check.sh     Exit code 0 = both passed. Output: $TEST_OUT (default studies/pipeline_test)/closure
set -uo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd); T=${TEST_OUT:-$R/studies/pipeline_test}/closure
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit; PCP=$F/pseudodata_closure
OLD=$R/studies/mu_norm_fix_20261218/work/backup; c=10_pruned_datacard_leptons.txt
for ch in ele mu; do [ -s $OLD/output_named_$ch.tar ] || { echo "missing $OLD/output_named_$ch.tar"; exit 2; }; done
set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $F && eval "$(scramv1 runtime -sh)"; set -u
rm -rf $T; mkdir -p $T/oldsig
for ch in ele mu; do tar -C $T/oldsig -xf $OLD/output_named_$ch.tar --wildcards 'output_named/10_*'; done
RES="output_limits/higgsCombinePS10.AsymptoticLimits.mH125.38.root output_significance/higgsCombinePS10.Significance.mH125.38.root output_fitdiag/fitDiagnosticsPS10.root"
one() { local k=$1 W=$T/$1 P=$T/$1/pc x rc ok=1
  mkdir -p $W/cards $P/{fit_results_run3_pseudodata,output_limits,output_significance,output_fitdiag}
  cp $F/Datacard/output_Datacard_leptons/$c $W/cards/; ln -s $PCP/fit_results_run3_pseudodata/10 $P/fit_results_run3_pseudodata/10
  if [ $k = bad ]; then
    for ch in ele mu; do sed -i "s#$F/Signal/outdir_$ch/signalFit/output_named#$T/oldsig/output_named#" $W/cards/$c; done
    for x in $RES; do cp $PCP/$x $P/$x; done; fi
  sed -e "s#^PC=.*#PC=$P#" -e "s#^DCREAL=.*#DCREAL=$W/cards#" $PCP/scripts/run_limits_pseudodata.sh > $W/s.sh
  [ "$(grep -cE "^(PC=$P|DCREAL=$W/cards)\$" $W/s.sh)" = 2 ] || { echo "FAIL  $k: directories not replaced"; return 1; }
  ( cd $W && ALPMASS=10 NPROC=1 bash $W/s.sh ) > $W/out.txt 2>&1; rc=$?
  if [ $k = good ]; then [ $rc = 0 ] && grep -q -- '-> PASS' $P/logs/validate_10.txt || ok=0; for x in $RES; do [ -s $P/$x ] || ok=0; done
  else [ $rc = 1 ] && grep -q -- '-> FAIL' $P/logs/validate_10.txt && [ -s $P/root_t2w/10_pseudodata.root.INVALID ] && [ ! -e $P/root_t2w/10_pseudodata.root ] || ok=0
    for x in $RES; do [ -s $P/$x.INVALID ] && [ ! -e $P/$x ] || ok=0; done; fi
  echo "$([ $ok = 1 ] && echo PASS || echo FAIL)  $k (exit code $rc): $(tail -1 $P/logs/validate_10.txt)"; [ $ok = 1 ]; }
one good > $T/good.txt & p1=$!; one bad > $T/bad.txt & p2=$!
wait $p1; r1=$?; wait $p2; r2=$?; cat $T/good.txt $T/bad.txt
[ $r1 = 0 ] && [ $r2 = 0 ] && echo "ALL PASS" || { echo "NOT PASSED"; exit 1; }
