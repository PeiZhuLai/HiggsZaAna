#!/usr/bin/env bash
# Memory handling and status of the condor jobs of submit_resolved_2224.sh (only jobs whose executable is in this worktree's eos_logs).
# Jobs are submitted with 3000 MB because the CERN schedd turns a larger request into more cores; RequestMemory is raised afterwards:
#   signal jobs (read completely) that are idle -> 7000 MB; jobs held for memory -> 7000, then 12000 MB, then left held;
#   jobs held for another reason are released up to 3 times (NumJobStarts), then left held.
# Usage: watch_resolved_2224.sh [--go] [--loop]      (default: one pass, dry run; --loop: every 10 min, at most 6 days, ends when no driver runs)
# Log: HiggsDNA/signal_rerun_logs/resolved_2224/watch.log
set -uo pipefail
GO=0; LOOP=0; for a in "$@"; do case "$a" in --go) GO=1 ;; --loop) LOOP=1 ;; *) echo "unknown $a"; exit 1 ;; esac; done
H=$(cd "$(dirname "$0")/.." && pwd); LOG=$H/signal_rerun_logs/resolved_2224/watch.log; mkdir -p "$(dirname "$LOG")"
MINE="regexp(\"HiggsZaAna_fullrun2run3/HiggsDNA/eos_logs/\", Cmd)"; MEM="regexp(\"memory\", HoldReason, \"i\")"
run() { if [ $GO -eq 1 ]; then "$@" >/dev/null 2>&1 || echo "  FAILED: $*"; else echo "  dry: $*"; fi; }
n() { condor_q -const "$MINE && ($1)" -af ClusterId 2>/dev/null | wc -l; }
pass() {
  local q; q=$(condor_q -const "$MINE" -af JobStatus RequestCpus 2>/dev/null) || { echo "$(date '+%F %T') condor_q failed"; return 1; }
  echo "$(date '+%F %T') idle $(grep -c '^1' <<<"$q") running $(grep -c '^2' <<<"$q") held $(grep -c '^5' <<<"$q") multicore $(awk '$2>1' <<<"$q" | wc -l)"
  local c
  c='JobStatus==1 && RequestMemory<7000 && regexp("eos_logs/Sig_MC/", Cmd)'; [ "$(n "$c")" -gt 0 ] && run condor_qedit -const "$MINE && $c" RequestMemory 7000
  c="JobStatus==5 && $MEM && RequestMemory>=7000 && RequestMemory<12000"
  [ "$(n "$c")" -gt 0 ] && { echo "  held for memory at 7000: $(n "$c") -> 12000"; run condor_qedit -const "$MINE && $c" RequestMemory 12000; run condor_release -const "$MINE && JobStatus==5 && RequestMemory==12000 && NumJobStarts<4"; }
  c="JobStatus==5 && $MEM && RequestMemory<7000"
  [ "$(n "$c")" -gt 0 ] && { echo "  held for memory at 3000: $(n "$c") -> 7000"; run condor_qedit -const "$MINE && $c" RequestMemory 7000; run condor_release -const "$MINE && JobStatus==5 && RequestMemory==7000 && NumJobStarts<4"; }
  c="JobStatus==5 && !($MEM)"
  [ "$(n "$c")" -gt 0 ] && { condor_q -const "$MINE && $c" -af HoldReason | cut -c1-120 | sort | uniq -c | sort -rn | head -3; run condor_release -const "$MINE && $c && NumJobStarts<3"; }
  return 0
}
[ $LOOP -eq 0 ] && { pass; exit; }
{ for _ in $(seq 1 864); do pass; sleep 600; systemctl --user list-units 'hza-r2224-*' --no-legend --state=active | grep -vq 'hza-r2224-watch' || { echo "$(date '+%F %T') WATCH END: no driver running"; break; }; done; } >> "$LOG" 2>&1
