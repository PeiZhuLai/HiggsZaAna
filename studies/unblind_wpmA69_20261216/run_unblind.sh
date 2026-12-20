#!/usr/bin/env bash
# Copy for studies/unblind_wpmA69_20261216 (built by build.py from studies/unblind_wpsb8_20261209); changes listed in build.py.
# Later change made here and not in build.py (do not run build.py again in this directory): every workspace is checked against its
# signal files (Combine/validate_ws.py), and the observed limits and significances read the checked workspaces, not the text cards.
# Full unblinding procedure (9 steps of flashggFinalFit/Plots/A_unblind_procedure.sh) on the CURRENT production
# datacards, with every output in new directories; production combine products are only read.
# Why not the production driver as is:
#   - its step 1 runs text2workspace into Combine/root_t2w, which is a symlink to root_t2w_xsec (the production
#     cross-section workspaces), and with the Wilson card -> it would overwrite production workspaces;
#   - its step 1 makes only the Wilson-card observed limits into output_combine_results_observed, the directory that by
#     the two-card convention (2026-10-15) holds the cross-section-card results;
#   - root_t2w_xsec of m_a = 1, 2, 3 is older than the current cards.
# Recipe here:
#   0  workspaces: text2workspace of the current cards, each checked with validate_ws.py; a rejected one is renamed *.INVALID
#      and the script stops. xsec -> Combine/root_t2w_$TAG (all steps use these), Wilson -> Combine/root_t2w_wilson_$TAG (step 1)
#   1  observed AsymptoticLimits, both cards (as studies/combine_review_20261105/observed_limits_update/run_observed.sh):
#      xsec -> Combine/output_combine_results_observed_$TAG, Wilson -> Combine/output_combine_results_observed_wilson_$TAG
#   2  limit plots (makeLimitsPlot.py xs/br/wilson/compare with observed; makeLimitsPlot_full.py with observed overlay)
#   3-9 copies of the production step scripts with only paths changed (workspaces, combine output dirs, EOS plot dirs;
#      step 6 reads the checked cross-section workspace instead of the Wilson card). Order as the production driver: 6 7 3 5 9 8 4.
# Outputs: EOS $EOSD/<N>_<step>; combine roots Combine/*_$TAG; logs here (logs/), markers logs/step<N>.DONE,
#          logs/unblind.DONE | unblind.FAILED. No observed number is written to the AN, PAS or twiki.
# Usage: run_unblind.sh            (dry run: builds the step copies, checks them, lists the plan)
#        run_unblind.sh --run      (runs everything; NPROC=4 mass workers, impacts 2 x PARALLEL 2)
set -uo pipefail
TAG=unblindwpmA6920261216
D=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/studies/unblind_wpmA69_20261216
FF=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
C=$FF/Combine; P=$FF/Plots; DC=$FF/Datacard/output_Datacard_leptons
EOSD=/eos/home-p/pelai/HZa/output_plots/unblind_wpmA69_20261216
T2W=$C/root_t2w_$TAG; T2WW=$C/root_t2w_wilson_$TAG
OBS=$C/output_combine_results_observed_$TAG; OBSW=$C/output_combine_results_observed_wilson_$TAG
L=$D/logs; S=$D/steps
RUN=0; [ "${1:-}" == "--run" ] && RUN=1
export NPROC=${NPROC:-4} PARALLEL=${PARALLEL:-2}
mkdir -p $L $S
hb() { echo "$(date '+%F %T') $*" | tee -a $L/heartbeat.txt; }
die() { hb "STOPPING: $*"; echo "$(date '+%F %T') $*" > $L/unblind.FAILED; exit 1; }

# ---------------------------------------------------------------- step copies (paths only), checked
rep() {   # rep <file> <old> <new> <expected count>
  local n; n=$(grep -cF -- "$2" "$1"); [ "$n" -eq "$4" ] || die "$(basename $1): expected $4 x '$2', found $n"
  python3 - "$1" "$2" "$3" <<'PY'
import sys; p, a, b = sys.argv[1:4]; s = open(p).read(); open(p, "w").write(s.replace(a, b))
PY
}
make_copies() {
  local s
  for s in 3_gof_unblind 4_impacts_observed 5_splusb_fit 6_significance_local 7_significance_global 8_rscan 9_splusb_modelplot; do
    cp $P/$s.sh $S/$s.sh
  done
  rep $S/3_gof_unblind.sh 'T2W=$FFIT/Combine/root_t2w' "T2W=$T2W" 1
  rep $S/3_gof_unblind.sh 'OUT=$FFIT/Plots/unblind_GOF/roots' "OUT=$FF/Plots/unblind_GOF_$TAG/roots" 1
  # background-only GOF as asked for in NPS unblinding step 1: r fixed to 0 when picking the envelope function and in
  # the observed and toy GOF fits
  rep $S/3_gof_unblind.sh '--setParameters MH=125.38 --freezeParameters MH \' '--setParameters MH=125.38,r=0 --freezeParameters MH,r \' 1
  rep $S/3_gof_unblind.sh '--rMin -3 --rMax 3 --cminDefaultMinimizerStrategy 0' '--cminDefaultMinimizerStrategy 0' 1
  rep $S/3_gof_unblind.sh 'combine -M GoodnessOfFit "$ws" --algo saturated -m 125.38 \' 'combine -M GoodnessOfFit "$ws" --algo saturated -m 125.38 --fixedSignalStrength 0 \' 2
  rep $S/3_gof_unblind.sh '(saturated, ${NTOYS} toys, pdfindex frozen)' '(saturated, r=0, ${NTOYS} toys, pdfindex frozen)' 1
  rep $S/3_gof_unblind.sh '# Freeze the RooMultiPdf envelope index' '# Background-only GOF (NPS unblinding step 1): r fixed to 0. Freeze the RooMultiPdf envelope index' 1
  # the plot runs in a clean shell with conda only: the conda ROOT clashes with the cmsenv loaded above (cling
  # "--optimize-regalloc option: may only occur zero or one times")
  rep $S/3_gof_unblind.sh 'source /eos/home-p/pelai/App/Anaconda/Anaconda/env_Anaconda.sh' '# conda is loaded in the clean shell below' 1
  rep $S/3_gof_unblind.sh 'conda activate higgs-alp-ana' ': clean shell for the plot' 1
  rep $S/3_gof_unblind.sh 'python3 plot_gof_unblind.py' 'env -i HOME=$HOME USER=${USER:-pelai} PATH=/usr/bin:/bin GOF_OUT=$GOF_OUT GOF_ROOTS=$GOF_ROOTS GOF_YTITLE="GOF p-value (saturated, r=0)" GOF_LUMI="172 fb^{-1} (13.6 TeV)" bash -c "source /eos/home-p/pelai/App/Anaconda/Anaconda/env_Anaconda.sh && conda activate higgs-alp-ana && python3 plot_gof_unblind.py"' 1
  rep $S/4_impacts_observed.sh 'T2W=$FFIT/Combine/root_t2w' "T2W=$T2W" 1
  rep $S/4_impacts_observed.sh 'OUT=$FFIT/Combine/output_impacts_observed' "OUT=$C/output_impacts_observed_$TAG" 1
  rep $S/4_impacts_observed.sh '/eos/home-p/pelai/HZa/output_plots/plot_limits/9_impacts' "$EOSD/9_impacts" 2
  rep $S/5_splusb_fit.sh 'T2W=$FFIT/Combine/root_t2w' "T2W=$T2W" 1
  rep $S/5_splusb_fit.sh 'OUT=$FFIT/Combine/output_splusb_fit_observed' "OUT=$C/output_splusb_fit_observed_$TAG" 1
  rep $S/5_splusb_fit.sh '/eos/home-p/pelai/HZa/output_plots/plot_limits/6_splusb_fit' "$EOSD/6_splusb_fit" 2
  rep $S/6_significance_local.sh '$DC/${mA}_pruned_datacard_leptons.txt' "$T2W/\${mA}_Datacard_leptons.root" 1
  rep $S/6_significance_local.sh 'output_significance' "output_significance_$TAG" 4
  rep $S/7_significance_global.sh 'SIGDIR="output_significance"' "SIGDIR=\"output_significance_$TAG\"" 1
  rep $S/7_significance_global.sh '/eos/home-p/pelai/HZa/output_plots/plot_limits/4_significance_global' "$EOSD/4_significance_global" 2
  rep $S/8_rscan.sh 'T2W=$FFIT/Combine/root_t2w' "T2W=$T2W" 1
  rep $S/8_rscan.sh 'OUT=$FFIT/Combine/output_rscan_observed' "OUT=$C/output_rscan_observed_$TAG" 1
  rep $S/8_rscan.sh '/eos/home-p/pelai/HZa/output_plots/plot_limits/8_rscan' "$EOSD/8_rscan" 2
  rep $S/8_rscan.sh 'OBSDIR=$FFIT/Combine/output_combine_results_observed' "OBSDIR=$OBS" 1
  rep $S/9_splusb_modelplot.sh 'SB=$FFIT/Combine/output_splusb_fit_observed' "SB=$C/output_splusb_fit_observed_$TAG" 1
  rep $S/9_splusb_modelplot.sh 'T2W=$FFIT/Combine/root_t2w' "T2W=$T2W" 1
  rep $S/9_splusb_modelplot.sh '/eos/home-p/pelai/HZa/output_plots/plot_limits/7_splusb_modelplot' "$EOSD/7_splusb_modelplot" 2
  # a mass whose S+B fit failed (no shapes_fit_s, e.g. r allowed negative and the total yield turning negative) is
  # skipped and listed in the deck, instead of stopping the whole step
  rep $S/9_splusb_modelplot.sh '    [ -f "$ws" ] || { echo "[skip] missing $ws (run 1_makeLimits_observed.sh first)"; continue; }' '    [ -f "$ws" ] || { echo "[skip] missing $ws (run 1_makeLimits_observed.sh first)"; continue; }
    python3 -c "import ROOT, sys; ROOT.gErrorIgnoreLevel = ROOT.kError; f = ROOT.TFile(sys.argv[1]); sys.exit(0 if f.Get(\"shapes_fit_s\") else 1)" "$fd" \
        || { echo "[skip] mA=${mA}: no S+B fit in $fd (fit failed)"; continue; }' 1
  # hand edit of 2026-12-10 in the wpsb8 step copy (work/7_significance_global.sh.bak_pcap_20261210), not in its make_copies:
  # the Gross-Vitells global p-value is an upper bound and can exceed 1; it is quoted capped at 1
  python3 - $S/7_significance_global.sh <<'PYP' || die "pcap patch of 7_significance_global.sh"
import sys
p = sys.argv[1]; s = open(p).read()
o1 = "zglob=ROOT.Math.normal_quantile_c(min(pglob,0.5),1.0)\n"
n1 = ("# the Gross-Vitells expression is an upper bound on the global p-value and can exceed 1: quoted capped at 1\n"
      "pcap=min(pglob,1.0)\n"
      "zglob=max(0.0, ROOT.Math.normal_quantile_c(min(pcap,0.5),1.0))\n"
      'pstr=(f"{pcap:.4f}" if pglob <= 1.0 else f"1 (Gross-Vitells bound {pglob:.2f} > 1)")\n')
o2 = "GLOBAL p = {pglob:.4f} -> Z_global"; n2 = "GLOBAL p = {pstr} -> Z_global"
assert s.count(o1) == 1 and s.count(o2) == 1, (s.count(o1), s.count(o2))
open(p, "w").write(s.replace(o1, n1).replace(o2, n2))
PYP
  # no step copy may still write to a production observed path or the old EOS plot dirs
  local hits
  hits=$(grep -nE 'plot_limits/|Combine/root_t2w($|[^_])|output_(impacts|rscan|splusb_fit)_observed($|[^_])|output_significance($|[^_])|_pruned_datacard_leptons\.txt' $S/*.sh \
         | grep -v '^\S*:[0-9]*:\s*#' || true)
  [ -z "$hits" ] || { echo "$hits"; die "a step copy still points at a production output"; }
}

make_copies
hb "step copies built in $S (checked)"
for m in $(seq 1 30); do for s in "" _xsec; do [ -s $DC/${m}_pruned_datacard_leptons$s.txt ] || die "missing card mA$m$s"; done; done
for d in $T2W $T2WW $OBS $OBSW $EOSD; do [ -e $d ] && [ $RUN -eq 1 ] && [ ! -e $L/step0.DONE ] && die "$d exists already"; done
if [ $RUN -eq 0 ]; then
  echo "DRY-RUN. Plan:"
  echo "  0  text2workspace + check, 30 x {xsec, wilson} cards -> $T2W , $T2WW"
  echo "  1  observed limits from these workspaces, 30 x {xsec, wilson} -> $OBS , $OBSW"
  echo "  2  limit plots -> $EOSD/2_limits"
  echo "  3-9 step copies in $S (order 6 7 3 5 9 8 4), EOS plots -> $EOSD/<N>_<step>, combine roots Combine/*_$TAG"
  echo "  NPROC=$NPROC PARALLEL=$PARALLEL; logs $L"
  exit 0
fi

rm -f $L/unblind.DONE $L/unblind.FAILED
set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $FF/.. && eval $(scramv1 runtime -sh); set -u
mkdir -p $EOSD

# BEGIN workspaces
wsdir() { [ $1 = xsec ] && echo $T2W || echo $T2WW; }
wscard() { [ $2 = xsec ] && echo $DC/${1}_pruned_datacard_leptons_xsec.txt || echo $DC/${1}_pruned_datacard_leptons.txt; }
# yields, nuisance response and shapes of the workspace against the signal files of its card
chk_one() { python3 $C/validate_ws.py $(wscard $1 $2) $(wsdir $2)/${1}_Datacard_leptons.root > $L/validate_$2_$1.txt 2>&1; }
t2w_one() { local ws=$(wsdir $2)/${1}_Datacard_leptons.root; rm -f $ws $ws.INVALID
  text2workspace.py $(wscard $1 $2) -m 125.38 -o $ws > $L/t2w_$2_$1.log 2>&1 && chk_one $1 $2 || { [ -e $ws ] && mv -f $ws $ws.INVALID; echo "$2/mA$1"; }; }
reuse_one() { chk_one $1 $2 || echo "$2/mA$1"; }
export -f wsdir wscard chk_one t2w_one reuse_one; export DC T2W T2WW L C
all_ws() { for m in $(seq 1 30); do printf '%s xsec\n%s wilson\n' $m $m; done | xargs -P$NPROC -L1 bash -c "$1 \$0 \$1" | sort -V | paste -sd' '; }
if [ ! -e $L/step0.DONE ]; then
  hb "[0] workspaces from the current cards, checked against the signal files"
  mkdir -p $T2W $T2WW
  badws=$(all_ws t2w_one)
  [ -z "$badws" ] || die "workspaces missing or rejected: $badws ($L/t2w_*.log, $L/validate_*.txt)"
  date > $L/step0.DONE
else
  # Left by an earlier run: not changed, only checked. If they do not match the current signal files, use a new TAG and directory.
  hb "[0] step0.DONE exists: checking the existing workspaces"
  badws=$(all_ws reuse_one)
  [ -z "$badws" ] || die "existing workspaces do not match the current signal files: $badws ($L/validate_*.txt)"
fi
for m in $(seq 1 30); do for k in xsec wilson; do [ -s $(wsdir $k)/${m}_Datacard_leptons.root ] || die "no workspace $k/mA$m"; done; done
# END workspaces

if [ ! -e $L/step1.DONE ]; then
  hb "[1] observed limits, both cards, from the checked workspaces"; rm -f $L/obs_*.ok
  mkdir -p $OBS $OBSW $D/work
  obs_one() {
    local m=$1 k=$2 out=$OBSW W
    [ $k = xsec ] && out=$OBS
    W=$D/work/obs_${k}_$m; rm -rf $W; mkdir -p $W; cd $W
    combine -M AsymptoticLimits $(wsdir $k)/${m}_Datacard_leptons.root --cminDefaultMinimizerStrategy 0 -m 125.38 \
      --setParameters MH=125.38 --freezeParameters MH --rMax 2 --rAbsAcc 1e-5 --rRelAcc 1e-5 -n $m > $L/obs_${k}_$m.log 2>&1 \
      && mv higgsCombine$m.AsymptoticLimits.mH125.38.root $out/ && touch $L/obs_${k}_$m.ok
  }
  export -f obs_one; export D OBS OBSW
  for m in $(seq 1 30); do printf '%s xsec\n%s wilson\n' $m $m; done | xargs -P$NPROC -L1 bash -c 'obs_one $0 $1'
  n=$(ls $L/obs_*.ok 2>/dev/null | wc -l); [ $n -eq 60 ] || die "observed limits: $n of 60 done (logs obs_*.log)"
  date > $L/step1.DONE
fi

if [ ! -e $L/step2.DONE ]; then
  hb "[2] limit plots"
  ( cd $P && python3 makeLimitsPlot.py --outdir $EOSD/2_limits --assume-xs 100 --higgs-xs 59703.914 --lumi 172 --formats pdf,png \
      --masses $(seq -s, 1 30) --only xs,br,wilson,compare --results-dir $OBS --results-dir-wilson $OBSW --tag-suffix _observed \
    && python3 makeLimitsPlot_full.py --outdir $EOSD/2_limits --assume-xs 100 --lumi 172 --formats pdf,png \
      --resolved-dir $OBS --draw-observed --tag full_0p1_30_observed ) > $L/step2_plots.log 2>&1 || die "limit plots (step2_plots.log)"
  date > $L/step2.DONE
fi

stepn() {   # stepn <N> <script> [env...]
  local n=$1 s=$2; shift 2
  [ -e $L/step$n.DONE ] && return 0
  hb "[$n] $s"
  # clean environment per step, as the production driver (each step sources cmsenv / conda itself; inheriting the
  # driver's cmsenv made the conda ROOT of the GOF plot clash: cling "--optimize-regalloc may only occur once")
  ( env -i HOME=$HOME USER=${USER:-pelai} PATH=/usr/bin:/bin KRB5CCNAME=${KRB5CCNAME:-} NPROC=$NPROC PARALLEL=$PARALLEL "$@" bash $S/$s.sh ) \
    > $L/step${n}_$s.log 2>&1 || die "$s failed (step${n}_$s.log)"
  date > $L/step$n.DONE
}
stepn 6 6_significance_local
stepn 7 7_significance_global
stepn 3 3_gof_unblind GOF_OUT=$EOSD/5_gof GOF_ROOTS=$FF/Plots/unblind_GOF_$TAG/roots
stepn 5 5_splusb_fit
stepn 9 9_splusb_modelplot
stepn 8 8_rscan
stepn 4 4_impacts_observed NPROC=2
date > $L/unblind.DONE
hb "UNBLIND DONE -> $EOSD"
