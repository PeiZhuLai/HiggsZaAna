#!/bin/bash
# Submit the merged-photon gun production to CERN condor. Dry-run unless APPLY=1.
#   TAG=test1 NJOBS=40 NEV=250 [KEEP=4] [MEM=3000] bash submit_gun.sh
# KEEP = number of jobs that also store the RECO file (full barrel rechits).
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/<TAG>/{mini,time,reco}_<job>
# Logs  : RegressMergedPhoton/gun/stage/<TAG>/
set -euo pipefail
TAG=${TAG:?}; NJOBS=${NJOBS:?}; NEV=${NEV:?}; KEEP=${KEEP:-0}; MEM=${MEM:-3000}
G=$(dirname "$(readlink -f "$0")"); S=$G/stage/$TAG
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/$TAG
PROXY=/afs/cern.ch/user/p/pelai/.x509up_pelai
[ -e "$S" ] && { echo "!! $S exists"; exit 1; }
[ "$(voms-proxy-info -file $PROXY -timeleft)" -gt 86400 ] || { echo "!! proxy < 24 h"; exit 1; }
echo "$NJOBS jobs x $NEV events, $KEEP with RECO, $MEM MB -> $E ; logs $S"
[ "${APPLY:-0}" = 1 ] || { echo "(dry-run; APPLY=1 to submit)"; exit 0; }
mkdir -p "$S" "$E"
tar czf "$S/plugins.tgz" -C "$G" plugins
cp "$G/AToGG_MassPtGun_cff.py" "$G/run_gun_job.sh" "$S/"
shuf -n 3000 /afs/cern.ch/work/p/pelai/HZgamma/scripts_DYmix/premix_lists/premix_ondisk_2024.txt > "$S/premix.txt"
for j in $(seq 1 "$NJOBS"); do echo "$j $(( j <= KEEP ))"; done > "$S/jobs.txt"
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $S/run_gun_job.sh
Arguments             = \$(job) $NEV root://eoscms.cern.ch/$E \$(keep)
transfer_input_files  = $S/AToGG_MassPtGun_cff.py,$S/plugins.tgz,$S/premix.txt
should_transfer_files = YES
transfer_output_files = ""
x509userproxy         = $PROXY
use_x509userproxy     = true
Log                   = $S/condor.log
Output                = $S/\$(job).out
Error                 = $S/\$(job).err
JobBatchName          = "MLPhotonGun_$TAG"
request_CPUs          = 1
RequestMemory         = $MEM
RequestDisk           = 15000000
+JobFlavour           = "workday"
MY.WantOS             = "el9"
Queue job, keep from $S/jobs.txt
J
condor_submit "$S/job.jdl"
