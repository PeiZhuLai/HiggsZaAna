#!/bin/bash
# Sandbox test of the signal -> datacard -> workspace -> limit steps of 1_grand.sh with mA10 (about 3 minutes, 1 process).
# The current production scripts are copied with only their base path replaced by the sandbox; the signal fits and
# makeDatacard.py are replaced by copies of their production output. Production is only read.
#   T1 normal run, limits = production    T2 ele and mu signal objects with the same names -> stops before the limits
#   T3 one signal fit missing             T4 cards renamed already     T5 card newer than its workspace
#   T6 observed-limit script with a stand-in for combine (no observed number)   T7 all production workspaces accepted
# Usage: test_pipeline_mA10.sh     Exit code 0 = all passed. Output: $TEST_OUT (default studies/pipeline_test)/mA10
set -uo pipefail
R=$(cd "$(dirname "$0")/../.." && pwd); D=${TEST_OUT:-$R/studies/pipeline_test}/mA10
CM=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src; F=$CM/flashggFinalFit
SB=$D/sandbox/flashggFinalFit; L=$D/logs; SUM=$D/test_summary.txt; IN=$D/sandbox/input
OLD=$R/studies/mu_norm_fix_20261218/work/backup   # signal files from before the muon fix (T2), not in git
for ch in ele mu; do [ -s $OLD/output_named_$ch.tar ] || { echo "missing $OLD/output_named_$ch.tar"; exit 2; }; done
rm -rf $D/sandbox; mkdir -p $L $IN/sig $IN/cards $SB/{Combine,Datacard/output_Datacard_leptons,Signal/scripts,shellScripts/sig_sys}; : > $SUM
set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $CM && eval "$(scramv1 runtime -sh)"; set -u; cd $D
say() { echo "$*" | tee -a $SUM; }
res() { [ "$2" = 1 ] && say "PASS  $1" || { say "FAIL  $1"; FAILED=1; }; }; FAILED=0
fix() { sed -e "s#$F#$SB#g" -e 's#^BASE="${CMSSW_TOP}/src/flashggFinalFit"#BASE="'$SB'"#' "$1" > "$2"; chmod 755 "$2"; }
# ---- code
for s in Combine/1_makeLimits.sh Combine/1b_makeLimits_observed.sh Combine/2_text2ws.sh Combine/check_ws_ready.sh Datacard/2b_apply_naming.sh shellScripts/sig_sys/3b_rename_sig_ws.sh; do fix $F/$s $SB/$s; done
for s in Combine/RunText2Workspace.py Combine/validate_ws.py Combine/models.py Datacard/apply_naming.py Datacard/align_datacard.py Signal/scripts/rename_ws.py Signal/scripts/rename_channel_nodes.py; do fix $F/$s $SB/$s; done
cp -r $F/Datacard/naming $SB/Datacard/; ln -s $F/Background $SB/Background
fix $R/1_grand.sh $D/sandbox/1_grand.sh
grep -l "$F" -r $SB/Combine $SB/Datacard $SB/Signal $SB/shellScripts $D/sandbox/1_grand.sh && { say "FAIL production path left in the sandbox"; exit 1; }
# ---- inputs (copies) and stand-ins for the fits and makeDatacard.py
for ch in ele mu; do mkdir -p $IN/sig/$ch $SB/Signal/outdir_$ch/signalFit/output; cp $F/Signal/outdir_$ch/signalFit/output/10_CMS-HGG_sigfit_*_${ch}_Hm125.root $IN/sig/$ch/; done
for s in "" _xsec; do sed "s#$F#$SB#g" $F/Datacard/output_Datacard_leptons_prenaming/10_pruned_datacard_leptons$s.txt > $IN/cards/10_pruned_datacard_leptons$s.txt; done
for s in 1_runjob_sig_fTest 2_runjob_sig_calcPhotonSyst 4_runjob_sig_RunPlotter 5_runjob_sig_plotEffSigma; do echo "echo stand-in $s" > $SB/shellScripts/sig_sys/$s.sh; done
echo "for ch in ele mu; do cp $IN/sig/\$ch/*.root $SB/Signal/outdir_\$ch/signalFit/output/; done" > $SB/shellScripts/sig_sys/3_runjob_sig_signalFit.sh
echo "echo stand-in makeYields" > $SB/Datacard/1_runjob_gen_datacard_makeYields.sh; echo "echo stand-in rsync" > $SB/Datacard/3_rysn_datacard.sh
echo "cp $IN/cards/*.txt $SB/Datacard/output_Datacard_leptons/" > $SB/Datacard/2_runjob_gen_datacard_makeDatacard.sh
# ---- run the sandbox 1_grand.sh with only the chosen stages
grand() { local log=$1 sig=$2 dc=$3 lim=$4
  env HZA_MAS=10 PROJECT_DIR=$D/sandbox RUN_HIGGSZA_PLOT=0 RUN_FLASHGG_ENV=0 RUN_FLASHGG_MVA_CUT=0 RUN_FLASHGG_TREE2WS=0 RUN_FLASHGG_BACKGROUND=0 \
    RUN_FLASHGG_SIGNAL=$sig RUN_FLASHGG_DATACARD=$dc RUN_FLASHGG_COMBINE_LIMITS=$lim RUN_FLASHGG_PLOT_LIMITS=0 RUN_FLASHGG_IMPACT=0 RUN_FLASHGG_BIAS=0 \
    RUN_FLASHGG_COLLECT_BKG=0 RUN_EXIT_CMSSW_ENV=0 RUN_UPDATE_AN=0 bash $D/sandbox/1_grand.sh > $L/$log 2>&1; }
med() { python3 -c "
import sys, ROOT
f = ROOT.TFile.Open(sys.argv[1]); print(' '.join('%.5f' % e.limit for e in f.limit))" $1; }
LX=$SB/Combine/output_combine_results_xsec/higgsCombine10.AsymptoticLimits.mH125.38.root; LW=${LX/_xsec/_wilson}
PX=$F/Combine/output_combine_results_xsec/higgsCombine10.AsymptoticLimits.mH125.38.root; PW=${PX/_xsec/_wilson}

say "== T1 normal run: signal, datacard, workspace, limit"
grand T1.log 1 1 1; rc=$?
res "1_grand.sh exit code 0 (got $rc)" $([ $rc = 0 ] && echo 1 || echo 0)
for s in "" _xsec; do
  diff <(sed "s#$F#$SB#g" $F/Datacard/output_Datacard_leptons/10_pruned_datacard_leptons$s.txt | tr -s ' ') <(tr -s ' ' < $SB/Datacard/output_Datacard_leptons/10_pruned_datacard_leptons$s.txt) > $L/T1_card$s.diff
  res "card 10$s = production card (apart from the base path)" $([ -s $L/T1_card$s.diff ] && echo 0 || echo 1); done
n=$(grep -l -- '-> PASS' $SB/Combine/t2w_jobs/10_*_validate.txt | wc -l); res "workspace check PASS for both cards ($n)" $([ $n = 2 ] && echo 1 || echo 0)
say "      xsec   limit (2.5/16/50/84/97.5%) sandbox: $(med $LX)"; say "                                        production: $(med $PX)"
say "      wilson limit (2.5/16/50/84/97.5%) sandbox: $(med $LW)"; say "                                        production: $(med $PW)"
res "both limits = production (5 quantiles)" $([ -n "$(med $LX)" ] && [ "$(med $LX)" = "$(med $PX)" ] && [ -n "$(med $LW)" ] && [ "$(med $LW)" = "$(med $PW)" ] && echo 1 || echo 0)
md5sum $LX $LW > $L/limits_T1.md5

say "== T2 signal files from before the muon fix (ele and mu objects with the same names)"
mkdir -p $IN/old $IN/good; for ch in ele mu; do mkdir -p $IN/old/$ch $IN/good/$ch; tar -C $IN/old/$ch -xf $OLD/output_named_$ch.tar --wildcards 'output_named/10_*'
  cp $SB/Signal/outdir_$ch/signalFit/output_named/*.root $IN/good/$ch/; cp $IN/old/$ch/output_named/10_*.root $SB/Signal/outdir_$ch/signalFit/output_named/; done
grand T2.log 0 0 1; rc=$?
res "1_grand.sh stops (exit code $rc)" $([ $rc != 0 ] && echo 1 || echo 0)
res "no limit step started" $(grep -q 'Processing for mA' $L/T2.log && echo 0 || echo 1)
res "both workspaces renamed to .INVALID" $([ $(ls $SB/Combine/root_t2w_*/10_Datacard_leptons.root.INVALID 2>/dev/null | wc -l) = 2 ] && [ $(ls $SB/Combine/root_t2w_*/10_Datacard_leptons.root 2>/dev/null | wc -l) = 0 ] && echo 1 || echo 0)
say "      $(grep -h '^\[ERROR\] 2_text2ws' $L/T2.log)"; say "      $(tail -1 $SB/Combine/t2w_jobs/10_xsec_validate.txt)"
( cd $SB/Combine && HZA_MAS=10 sh 1_makeLimits.sh ) > $L/T2b.log 2>&1; rc=$?
res "1_makeLimits.sh on its own refuses (exit code $rc), earlier limits untouched" $([ $rc != 0 ] && md5sum -c --quiet $L/limits_T1.md5 && echo 1 || echo 0)
say "      $(grep -m1 '^\[ERROR\]' $L/T2b.log)"

say "== T3 one signal fit missing"
for ch in ele mu; do cp $IN/good/$ch/*.root $SB/Signal/outdir_$ch/signalFit/output_named/; done
md5sum $SB/Signal/outdir_*/signalFit/output_named/*.root > $L/named.md5
mv $IN/sig/mu/10_CMS-HGG_sigfit_2024_mu_Hm125.root $IN/; rm -f $SB/Signal/outdir_mu/signalFit/output/10_CMS-HGG_sigfit_2024_mu_Hm125.root
grand T3.log 1 1 1; rc=$?
res "1_grand.sh stops at the signal step (exit code $rc), output_named unchanged" $([ $rc != 0 ] && ! grep -q '==== flashggFinalFit: datacard' $L/T3.log && md5sum -c --quiet $L/named.md5 && echo 1 || echo 0)
say "      $(grep -m1 '^\[ERROR\]' $L/T3.log)"; mv $IN/10_CMS-HGG_sigfit_2024_mu_Hm125.root $IN/sig/mu/

say "== T4 renaming run on cards that are renamed already"
md5sum $SB/Datacard/output_Datacard_leptons*/*.txt > $L/cards.md5
HZA_MAS=10 bash $SB/Datacard/2b_apply_naming.sh > $L/T4.log 2>&1; rc=$?
res "2b_apply_naming.sh refuses (exit code $rc), cards unchanged" $([ $rc != 0 ] && md5sum -c --quiet $L/cards.md5 && echo 1 || echo 0)
say "      $(grep -m1 '^\[ERROR\]' $L/T4.log)"

say "== T5 datacard rewritten after the workspace"
( cd $SB/Combine && HZA_MAS=10 sh 2_text2ws.sh ) > $L/T5a.log 2>&1; rc=$?; res "workspaces rebuilt from the good files (exit code $rc)" $([ $rc = 0 ] && echo 1 || echo 0)
sleep 2; touch $SB/Datacard/output_Datacard_leptons/10_pruned_datacard_leptons_xsec.txt
( cd $SB/Combine && HZA_MAS=10 sh 1_makeLimits.sh ) > $L/T5.log 2>&1; rc=$?
res "1_makeLimits.sh refuses (exit code $rc), earlier limits untouched" $([ $rc != 0 ] && md5sum -c --quiet $L/limits_T1.md5 && echo 1 || echo 0)
say "      $(grep -m1 '^\[ERROR\]' $L/T5.log)"

say "== T6 observed-limit script with a stand-in for combine (no observed number is computed)"
mkdir -p $D/sandbox/bin; printf '#!/bin/bash\necho "$@" >> %s\nwhile [ $# -gt 0 ]; do [ "$1" = -n ] && n=$2; shift; done; [ -n "${NOFILE:-}" ] && exit 1; touch higgsCombine$n.AsymptoticLimits.mH125.38.root\n' $L/T6_calls.txt > $D/sandbox/bin/combine; chmod 755 $D/sandbox/bin/combine; rm -f $L/T6_calls.txt
( cd $SB/Combine && PATH=$D/sandbox/bin:$PATH HZA_MAS=10 sh 1b_makeLimits_observed.sh ) > $L/T6a.log 2>&1; rc=$?
res "refuses with an out-of-date workspace (exit code $rc), combine not called" $([ $rc != 0 ] && [ ! -e $L/T6_calls.txt ] && echo 1 || echo 0)
( cd $SB/Combine && HZA_MAS=10 sh 2_text2ws.sh > /dev/null 2>&1; PATH=$D/sandbox/bin:$PATH HZA_MAS=10 sh 1b_makeLimits_observed.sh ) > $L/T6b.log 2>&1; rc=$?
res "runs with good workspaces (exit code $rc), both calls read root_t2w_*" $([ $rc = 0 ] && [ $(grep -c 'AsymptoticLimits root_t2w_' $L/T6_calls.txt) = 2 ] && echo 1 || echo 0)
( cd $SB/Combine && NOFILE=1 PATH=$D/sandbox/bin:$PATH HZA_MAS=10 sh 1b_makeLimits_observed.sh ) > $L/T6c.log 2>&1; rc=$?
res "a failed combine call gives an error (exit code $rc)" $([ $rc != 0 ] && echo 1 || echo 0)

say "== T7 production workspaces (read only)"
for k in xsec wilson; do ( cd $F/Combine && bash $F/Combine/check_ws_ready.sh $k $(seq 1 30) ) > $L/T7_$k.log 2>&1; rc=$?; res "$k: 30 production workspaces accepted" $([ $rc = 0 ] && echo 1 || echo 0); done
say "ALL $([ $FAILED = 0 ] && echo PASS || echo 'NOT PASSED')"
exit $FAILED
