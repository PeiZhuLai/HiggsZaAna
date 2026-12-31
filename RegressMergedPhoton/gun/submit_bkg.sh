#!/bin/bash
# Submit the DY add-back jobs listed by make_bkg_lists.py. Dry-run unless APPLY=1.
#   [LIST=jobs.txt] [APPLY=1] bash submit_bkg.sh
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/bkg_addback/bkg_<name>.npz
# Logs  : RegressMergedPhoton/gun/stage/bkg_addback/
set -euo pipefail
G=$(dirname "$(readlink -f "$0")"); S=$G/stage/bkg_addback
E=/eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/bkg_addback
PROXY=/afs/cern.ch/user/p/pelai/.x509up_pelai
L=$S/${LIST:-jobs.txt}
echo "$(wc -l < "$L") jobs, 3000 MB -> $E ; logs $S"
[ "${APPLY:-0}" = 1 ] || { echo "(dry-run; APPLY=1 to submit)"; exit 0; }
mkdir -p "$E"
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $G/run_bkg_job.sh
Arguments             = \$(n) root://eoscms.cern.ch/$E
transfer_input_files  = $S/\$(n).files,$S/\$(n).events,$S/\$(n).npz
should_transfer_files = YES
transfer_output_files = ""
x509userproxy         = $PROXY
use_x509userproxy     = true
Log                   = $S/condor.log
Output                = $S/\$(n).out
Error                 = $S/\$(n).err
JobBatchName          = "MLPhotonAddbackDY"
request_CPUs          = 1
RequestMemory         = 3000
RequestDisk           = 20000000
+JobFlavour           = "workday"
MY.WantOS             = "el9"
Queue n from $L
J
condor_submit "$S/job.jdl"
