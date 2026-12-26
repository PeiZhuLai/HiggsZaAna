#!/bin/bash
# Watch a merged bias cluster every INTERVAL s (default 1800): append chunk/queue status to
# LOG_ROOT/monitor.txt, release held jobs (memory holds get RequestMemory doubled, up to 16 GB),
# and once every chunk has its split files run merge_bias_merged.sh for each m_a into
# OUT_ROOT/bias_summary.txt and exit; if the cluster leaves the queue first, report INCOMPLETE.
# LOG_ROOT is the AFS log dir of OUT_ROOT (dev_paths.sh): exp.txt, the .sub and condor logs.
#   bash monitor_bias_merged.sh <cluster> <OUT_ROOT>
cluster=${1:?cluster}; OUT_ROOT=${2:?OUT_ROOT}
HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/bias_merged
source $HERE/../dev_paths.sh
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
WS_DIR=${WS_DIR:-$F/Combine/merged_limits_phosel/_envtest3/s2}
INTERVAL=${INTERVAL:-1800}
LOG_ROOT=$(dev_logdir "$OUT_ROOT")
MON=$LOG_ROOT/monitor.txt
masses=$(awk '{print $1}' "$LOG_ROOT/exp.txt")
nexp=$(grep -c '^queue' "$LOG_ROOT/bias_merged.sub")

while true; do
    # every envelope has 4 pdfs -> 4 truth functions x 2 splits per chunk
    done_n=$(for d in "$OUT_ROOT"/mA_*/chunk*/BiasFits; do
                 [[ $(ls "$d" 2>/dev/null | grep -c '_split[0-9]*_fits\.root$') -ge 8 ]] && echo x
             done | wc -l)
    q=$(condor_q "$cluster" -af JobStatus 2>/dev/null | sort | uniq -c | awk '{printf "%s:%s ", $2, $1}')
    wall=$(grep -c 'wall time exceeded' "$LOG_ROOT/condor_logs/bias_merged.log" 2>/dev/null || true)
    held=$(condor_q "$cluster" -constraint 'JobStatus==5' -af ProcId RequestMemory HoldReason 2>/dev/null)
    if [[ -n $held ]]; then
        while read -r pid mem reason; do
            [[ -n $pid ]] || continue
            if [[ $reason == *emory* ]]; then
                new=$(( mem * 2 )); (( new > 16000 )) && { echo "$(date '+%F %T') held $cluster.$pid at $mem MB, not raising: $reason" >> "$MON"; continue; }
                condor_qedit "$cluster.$pid" RequestMemory $new >/dev/null
                echo "$(date '+%F %T') $cluster.$pid memory $mem -> $new MB" >> "$MON"
            fi
            condor_release "$cluster.$pid" >/dev/null && echo "$(date '+%F %T') released $cluster.$pid: $reason" >> "$MON"
        done <<< "$held"
    fi
    echo "$(date '+%F %T') chunks done $done_n/$nexp | queue (1=idle 2=run 5=held) ${q:-empty} | walltime-removed $wall" >> "$MON"
    if [[ $done_n -lt $nexp && -z $q ]]; then
        # Cluster 13078587 left the queue with every job "done" (exit 0) and no output at all.
        echo "$(date '+%F %T') INCOMPLETE: queue empty but only $done_n/$nexp chunks have their split files" >> "$MON"
        exit 1
    fi
    if [[ $done_n -ge $nexp ]]; then
        {
            echo "== $(date '+%F %T') cluster $cluster: chunks done $done_n/$nexp, queue ${q:-empty}"
            for m in $masses; do
                bash "$HERE/merge_bias_merged.sh" "$OUT_ROOT" "$m" "$WS_DIR/$m/ws_$m.root" \
                    "$(awk -v m="$m" '$1==m{print $2}' "$LOG_ROOT/exp.txt")" 2>&1 | grep -v '^hadd'
            done
        } > "$OUT_ROOT/bias_summary.txt" 2>&1
        echo "$(date '+%F %T') MERGED -> $OUT_ROOT/bias_summary.txt" >> "$MON"
        exit 0
    fi
    sleep "$INTERVAL"
done
