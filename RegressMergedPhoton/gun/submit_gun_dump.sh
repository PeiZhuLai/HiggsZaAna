#!/bin/bash
# Submit run_gun_dump.sh for a finished gun production. Dry-run unless APPLY=1.
#   TAG=full1 NFILES=2500 PER=10 [LIST="1 2"] [APPLY=1] bash submit_gun_dump.sh
# LIST = only these chunks (canary or resubmission); default all.
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/<TAG>_npz/ev_<chunk>.npz
# Logs  : RegressMergedPhoton/gun/stage/<TAG>_dump/
set -euo pipefail
TAG=${TAG:?}; NFILES=${NFILES:?}; PER=${PER:-10}
G=$(dirname "$(readlink -f "$0")"); S=$G/stage/${TAG}_dump
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged/gun
PROXY=/afs/cern.ch/user/p/pelai/.x509up_pelai
L=${LIST:-$(seq 1 $(( NFILES / PER )))}
echo "$(echo $L | wc -w) jobs x $PER files, 3000 MB -> $E/${TAG}_npz ; logs $S"
[ "${APPLY:-0}" = 1 ] || { echo "(dry-run; APPLY=1 to submit)"; exit 0; }
mkdir -p "$S" "$E/${TAG}_npz"
printf '%s\n' $L > "$S/jobs.txt"
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $G/run_gun_dump.sh
Arguments             = \$(c) $PER root://eoscms.cern.ch/$E/$TAG root://eoscms.cern.ch/$E/${TAG}_npz
should_transfer_files = YES
transfer_output_files = ""
x509userproxy         = $PROXY
use_x509userproxy     = true
Log                   = $S/condor.log
Output                = $S/\$(c).out
Error                 = $S/\$(c).err
JobBatchName          = "MLPhotonGunDump_$TAG"
request_CPUs          = 1
RequestMemory         = 3000
+JobFlavour           = "workday"
Priority              = 10
MY.WantOS             = "el9"
Queue c from $S/jobs.txt
J
condor_submit "$S/job.jdl"
