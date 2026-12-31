#!/bin/bash
# Small MLNanoAOD test of the v8b regressor and the eta fix: 2 files of the 0.2 GeV signal,
# 3 x 10 gun files (a -> gg, 0-1.5 GeV), 2 files each of DYto2E, DYto2Mu, DYG. The DY files are ones already used by gun/submit_bkg.sh,
# so the result can be compared cluster by cluster with the offline prediction.
# Dry-run unless APPLY=1.
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b_test/<sample>/
# Logs  : condor/stage/v8b_test/logs/
set -euo pipefail
H=$(dirname "$(readlink -f "$0")"); S=$H/stage/v8b_test; B=$H/../gun/stage/bkg_addback
O=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b_test
[ -e "$S/submitted" ] && { echo "!! already submitted: $S"; exit 1; }
mkdir -p "$S/inputs" "$S/logs"; : > "$S/args.txt"
add () { echo "root://cms-xrd-global.cern.ch/$2" > "$S/inputs/$1.txt"; echo "$S/inputs/$1.txt $1.root $O/${1%_*}" >> "$S/args.txt"; }
# Signal MiniAOD of the other masses is only on tape; M0p2 is on disk. The gun covers 0-1.5 GeV:
# files of its test chunks 5, 15, 25 (chunk c holds mini_{10(c-1)+1..10c}), not used in the training.
DS=/HZa-Zto2L-ato2G_Par-M-0p2_TuneCP5_13p6TeV_madgraph-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM
n=0; for f in $(dasgoclient -query "file dataset=$DS" | sed -n 2,3p); do add "M0p2_$n" "$f"; n=$((n+1)); done
[ $n = 2 ] || { echo "!! DAS gave no M0p2 files"; exit 1; }
for c in 5 15 25; do
    for j in $(seq $((10*(c-1)+1)) $((10*c))); do echo "root://eoscms.cern.ch//eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/full1/mini_$j.root"; done > "$S/inputs/gun_$c.txt"
    echo "$S/inputs/gun_$c.txt gun_$c.root $O/gun" >> "$S/args.txt"
done
for s in DYJetsTo2E DYJetsTo2Mu DYGto2LG_10to100; do
    n=0; while read -r f; do add "${s}_$n" "$f"; n=$((n+1)); done < <(cat "$B/${s}"_[0-9]*.files | head -2)
done
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $H/run_one_file.sh
Arguments             = \$(inp) \$(out) \$(dir) mc 2024
should_transfer_files = NO
use_x509userproxy     = true
x509userproxy         = /afs/cern.ch/user/p/pelai/.x509up_pelai
JobBatchName          = "MLPhoton_v8b_test"
Log                   = $S/logs/all_jobs.log
Output                = $S/logs/job_\$(Process).out
Error                 = $S/logs/job_\$(Process).err
+JobFlavour           = "workday"
Priority              = 10
RequestCpus           = 1
RequestMemory         = 3000
RequestDisk           = 4000000
Queue inp,out,dir from $S/args.txt
J
wc -l < "$S/args.txt"; cat "$S"/inputs/*.txt
[ "${APPLY:-0}" = 1 ] || { echo "dry-run; APPLY=1 to submit"; exit 0; }
condor_submit "$S/job.jdl" && touch "$S/submitted"
