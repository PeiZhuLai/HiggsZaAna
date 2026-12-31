#!/bin/bash
# 2024 MLNanoAOD with the v8b regressor, the corrected eta and the PF add-back columns.
#   bash submit_v8b_2024.sh signal|dy        # dry-run: file lists and number of jobs
#   APPLY=1 bash submit_v8b_2024.sh signal|dy
# Signal: MiniAODv6 where it is on disk (0.2 and 1 GeV), the 140X MiniAOD of the same AOD events
# otherwise (v6 is only on tape). Both give the same clusters and classifier scores (2000 events at 0.2 GeV).
# The 140X file names differ from v6, so the pairing with NanoAODv15 must go by event, not by file.
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b/<sample>/
# Logs  : condor/stage/v8b_2024_<signal|dy>/logs/
set -euo pipefail
W=${1:?signal|dy}; H=$(dirname "$(readlink -f "$0")"); S=$H/stage/v8b_2024_$W
O=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b
[ -e "$S/submitted" ] && { echo "!! already submitted: $S"; exit 1; }
mkdir -p "$S/files" "$S/inputs" "$S/logs"; : > "$S/args.txt"
add () {   # sample, dataset, expected number of files, files per job
    local L=$S/files/$1.txt
    [ -s "$L" ] || dasgoclient -query "file dataset=$2" > "$L"
    local n; n=$(wc -l < "$L")
    [ "$n" = "$3" ] || { echo "!! $1: DAS gave $n files, expected $3"; exit 1; }
    rm -f "$S/inputs/$1".*
    sed 's#^#root://cms-xrd-global.cern.ch/#' "$L" | split -l "$4" -d -a 4 - "$S/inputs/$1."
    local k=0 g; for g in "$S/inputs/$1".*; do echo "$g $1_${g##*.}.root $O/$1" >> "$S/args.txt"; k=$((k+1)); done
    echo "$1 files $n jobs $k"
}
T=TuneCP5_13p6TeV; V6=RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2; V5=RunIII2024Summer24MiniAOD-140X_mcRun3_2024_realistic_v26-v2
case $W in
signal)
    for x in 0p1:26 0p2:35 0p3:28 0p4:33 0p5:21 0p6:17 0p7:37 0p8:20 0p9:36 1:19; do
        m=${x%:*}; v=$V5; case $m in 0p2|1) v=$V6-v2;; esac
        add "mA_M$m" "/HZa-Zto2L-ato2G_Par-M-${m}_${T}_madgraph-pythia8/$v/MINIAODSIM" "${x#*:}" 4
    done; F=workday;;
dy)
    add Bkg_DYGto2LG_10to100_2024 "/DYGto2LG-1Jets_Bin-MLL-50_${T}_amcatnloFXFX-pythia8/$V6-v2/MINIAODSIM" 7529 8
    add Bkg_DYJetsTo2E_2024 "/DYto2E-2Jets_Bin-MLL-50_${T}_amcatnloFXFX-pythia8/$V6-v4/MINIAODSIM" 13241 8
    add Bkg_DYJetsTo2Mu_2024 "/DYto2Mu-2Jets_Bin-MLL-50_${T}_amcatnloFXFX-pythia8/$V6-v6/MINIAODSIM" 13462 8
    add Bkg_DYJetsTo2Tau_2024 "/DYto2Tau-2Jets_Bin-MLL-50_${T}_amcatnloFXFX-pythia8/$V6-v7/MINIAODSIM" 8334 8
    F=tomorrow;;
*) echo "signal|dy"; exit 1;;
esac
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $H/run_one_file.sh
Arguments             = \$(inp) \$(out) \$(dir) mc 2024
should_transfer_files = NO
use_x509userproxy     = true
x509userproxy         = /afs/cern.ch/user/p/pelai/.x509up_pelai
JobBatchName          = "MLPhoton_v8b_2024_$W"
Log                   = $S/logs/all_jobs.log
Output                = $S/logs/job_\$(Process).out
Error                 = $S/logs/job_\$(Process).err
+JobFlavour           = "$F"
RequestCpus           = 1
RequestMemory         = 3000
RequestDisk           = 4000000
Queue inp,out,dir from $S/args.txt
J
echo "total jobs $(wc -l < "$S/args.txt") -> $O ; logs $S/logs"
[ "${APPLY:-0}" = 1 ] || { echo "dry-run; APPLY=1 to submit"; exit 0; }
condor_submit "$S/job.jdl" && touch "$S/submitted"
