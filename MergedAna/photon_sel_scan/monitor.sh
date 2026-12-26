#!/bin/bash
# Wait for the variant chain condor job; exit 0 when it has left the queue,
# 3 if it goes on hold. Prints a heartbeat line every check.
C=$1; L=$2
while :; do
    st=$(condor_q "$C" -af JobStatus 2>/dev/null)
    echo "$(date '+%F %T') JobStatus=${st:-gone} :: $(tail -1 "$L/status.txt" 2>/dev/null)"
    [ -z "$st" ] && exit 0
    [ "$st" = "5" ] && { condor_q "$C" -af HoldReason; exit 3; }
    sleep 600
done
