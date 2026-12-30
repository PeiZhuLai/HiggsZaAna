#!/usr/bin/env bash
# HiggsDNA managers retry a job summary forever when it cannot be parsed. On EOS FUSE a file read while it is being
# written can stay cached as NUL bytes on this node, although the server copy is good. For each manager PID given, find
# the summary it keeps opening and, only if the server copy is valid JSON and the local view is not, put the same content
# back as a new file so that the cache is dropped. Usage: fix_stale_summary.sh LOG PID [PID ...]  (ends with the PIDs)
LOG=$1; shift
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
valid(){ python3 -c 'import json,sys; assert json.load(open(sys.argv[1]))["successful"]' "$1" 2>/dev/null; }
while :; do
  alive=0
  for p in "$@"; do
    [ -r /proc/$p/cmdline ] && tr '\0' ' ' < /proc/$p/cmdline | grep -q run_analysis.py || continue
    alive=1
    ps --ppid $p -o args= | grep -q "sleep 0.1s" || continue
    f=$(timeout 6 strace -f -p $p -e trace=openat -s 300 2>&1 | grep -oE '/eos/cms/[^"]*_summary_job[0-9]+\.json' | sort | uniq -c | sort -rn | awk '$1>=10{print $2; exit}')
    [ -n "$f" ] || continue
    valid "$f" && continue
    n=$TMP/s.json
    if timeout 60 xrdcp -f -s "root://eoscms.cern.ch/$f" "$n" && valid "$n" && cp "$n" "$f.tmp" && cmp -s "$n" "$f.tmp" && mv -f "$f.tmp" "$f"; then
      echo "$(date '+%F %T') pid $p refreshed $f readable=$(valid "$f" && echo yes || echo no)" >> "$LOG"
    else
      echo "$(date '+%F %T') pid $p NOT fixed, server copy unreadable: $f" >> "$LOG"
    fi
  done
  [ $alive -eq 1 ] || { echo "$(date '+%F %T') all managers ended" >> "$LOG"; exit 0; }
  sleep 60
done
