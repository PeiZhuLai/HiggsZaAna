#!/bin/bash
# Submit the merged bias study to CERN condor: NCHUNKS chunks of NTOYS_PER_CHUNK toys per m_a,
# each running runjob_bias_merged.sh on the t2w workspace WS_DIR/<m>/ws_<m>.root. The injected r
# is the blind median expected limit of that workspace (combine_default.log in the log dir of
# WS_DIR/<m>, see dev_paths.sh), read once here and written to LOG_ROOT/exp.txt, which
# monitor_bias_merged.sh hands to merge_bias_merged.sh.
# Fit files go to OUT_ROOT = EOS_DEV/bias/<BIAS_TAG> (xrdcp from the jobs); exp.txt, the .sub and
# the condor logs go to LOG_ROOT = LOG_DEV/bias/<BIAS_TAG> on AFS.
#   bash submit_bias_merged.sh               # dry-run: print the plan and the .sub
#   bash submit_bias_merged.sh --apply
# Env: MASSES ("0p1 ... 0p9"), NCHUNKS (20), NTOYS_PER_CHUNK (500), TOY_SPLIT (250), FLAVOUR
# (workday) / WALLMIN (480), WS_DIR (_envtest3/s2), BIAS_TAG (envtest3_s2),
# EXP_OVERRIDE ("0p6=0.1503 ..." for a point whose envelope AsymptoticLimits gave no median).
set -euo pipefail
HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/bias_merged
source $HERE/../dev_paths.sh
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
MASSES=${MASSES:-"0p1 0p2 0p3 0p4 0p5 0p6 0p7 0p8 0p9"}
NCHUNKS=${NCHUNKS:-20}; NTOYS_PER_CHUNK=${NTOYS_PER_CHUNK:-500}; TOY_SPLIT=${TOY_SPLIT:-250}
FLAVOUR=${FLAVOUR:-workday}; WALLMIN=${WALLMIN:-480}
WS_DIR=${WS_DIR:-$F/Combine/merged_limits_phosel/_envtest3/s2}
BIAS_TAG=${BIAS_TAG:-envtest3_s2}
OUT_ROOT=$EOS_DEV/bias/$BIAS_TAG
LOG_ROOT=$(dev_logdir "$OUT_ROOT")
LOGDIR=$LOG_ROOT/condor_logs
SUB=$LOG_ROOT/bias_merged.sub

exp_lines=""
for m in $MASSES; do
    ws=$WS_DIR/$m/ws_$m.root
    [[ -f $ws ]] || { echo "[ERROR] missing $ws"; exit 1; }
    e=$(grep "Expected 50" "$(dev_logdir "$WS_DIR/$m")/combine_default.log" | sed 's/.*< //' || true)
    for kv in ${EXP_OVERRIDE:-}; do [[ ${kv%%=*} == "$m" ]] && e=${kv#*=}; done
    [[ -n $e ]] || { echo "[ERROR] no median limit for $m (set EXP_OVERRIDE=\"$m=<r>\")"; exit 1; }
    exp_lines+="$m $e"$'\n'
done
njobs=$(( $(wc -w <<< "$MASSES") * NCHUNKS ))
echo "masses: $MASSES"
echo "jobs: $njobs ($NCHUNKS chunks x $NTOYS_PER_CHUNK toys per m_a, split $TOY_SPLIT), $FLAVOUR / ${WALLMIN} min"
echo "ws: $WS_DIR/<m>/ws_<m>.root"
echo "injected r (median expected):"; printf '%s' "$exp_lines" | sed 's/^/  /'
echo "out: $OUT_ROOT/mA_<m>/chunk<c>/BiasFits"
echo "logs: $LOGDIR   (.sub, exp.txt, monitor.txt in $LOG_ROOT)"

# Cluster 13078587 used getenv = True + transfer_executable = false: all 180 jobs ended in 1 s
# with exit 0 and an empty stdout. The executable is now transferred (runjob uses absolute
# paths) and only the variables runjob needs are passed.
body="universe              = vanilla
executable            = $HERE/runjob_bias_merged.sh
getenv                = False
request_memory        = 3000
request_cpus          = 1
+JobFlavour           = \"$FLAVOUR\"
+MaxWallTimeMins      = $WALLMIN
batch_name            = Bias_merged
environment           = \"NTOYS_PER_CHUNK=$NTOYS_PER_CHUNK TOY_SPLIT=$TOY_SPLIT\"
log                   = $LOGDIR/bias_merged.log
on_exit_hold          = (ExitBySignal == True) || (ExitCode != 0)
periodic_release      = (NumJobStarts < 3) && ((CurrentTime - EnteredCurrentStatus) > 600)
"
while read -r m e; do
    [[ -n $m ]] || continue
    for (( c=0; c<NCHUNKS; c++ )); do
        body+="
output                = $LOGDIR/m${m}_c${c}.out
error                 = $LOGDIR/m${m}_c${c}.err
arguments             = $m $c $e $WS_DIR/$m/ws_$m.root $OUT_ROOT
queue
"
    done
done <<< "$exp_lines"

if [[ "${1:-}" != "--apply" ]]; then
    printf '%s' "$body" | head -24; echo "  ..."; echo "dry-run; add --apply"; exit 0
fi
[[ -e $LOG_ROOT/exp.txt || -e $OUT_ROOT ]] && { echo "[ERROR] $LOG_ROOT/exp.txt or $OUT_ROOT exists (earlier submission?)"; exit 1; }
mkdir -p "$LOGDIR" "$OUT_ROOT"
printf '%s' "$exp_lines" > "$LOG_ROOT/exp.txt"
printf '%s' "$body" > "$SUB"
condor_submit "$SUB"
