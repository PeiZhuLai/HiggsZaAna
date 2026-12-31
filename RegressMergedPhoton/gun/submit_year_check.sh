#!/bin/bash
# Does the v8b regressor, trained on 2024 simulation, also work in the other years?
# Signal at 0.2, 0.5 and 0.9 GeV, 2 files (up to 20000 events) per year and mass; 2024 is the control.
#   bash submit_year_check.sh            # dry-run
#   APPLY=1 bash submit_year_check.sh    # submit
# Evaluate each year with: eval_gun.py '<out>/<year>_*.npz' v8b=linear:<weights>
set -euo pipefail
H=$(dirname "$(readlink -f "$0")"); S=$H/stage/year_check
O=/eos/cms/store/group/phys_susy/pelai/HZa_merged/gun/year_check
[ -e "$S/submitted" ] && { echo "!! already submitted: $S"; exit 1; }
mkdir -p "$S/logs" "$O"; : > "$S/args.txt"
R3=TuneCP5_13p6TeV_madgraph-pythia8
add () {   # year, dataset name with @ for the mass, campaign, global tag
    local m d f
    for m in 0p2 0p5 0p9; do
        d="/${2/@/$m}/$3/MINIAODSIM"
        case $d in *\**) d=$(dasgoclient -query "dataset=$d" | head -1);; esac
        f=$(dasgoclient -query "file dataset=$d" | sort | sed -n 1,2p | paste -sd,)
        [ -n "$f" ] || { echo "!! no files: $d"; exit 1; }
        echo "$1_$m $4 20000 $O ${f/,/+}" >> "$S/args.txt"
    done
}
r2 () { add "$1" "HZaTo2l2g_M-@_TuneCP5_PSWeights_13TeV-madgraph-pythia8" "$2" "$3"; }
r3 () { add "$1" "HZa_Zto2L_ato2G_M-@_$R3" "$2" "$3"; }
r2 2016preVFP  RunIISummer20UL16MiniAODAPVv2-106X_mcRun2_asymptotic_preVFP_v11-v2 106X_mcRun2_asymptotic_preVFP_v11
r2 2016postVFP RunIISummer20UL16MiniAODv2-106X_mcRun2_asymptotic_v17-v2 106X_mcRun2_asymptotic_v17
r2 2017 RunIISummer20UL17MiniAODv2-106X_mc2017_realistic_v9-v2 106X_mc2017_realistic_v9
r2 2018 'RunIISummer20UL18MiniAODv2-106X_upgrade2018_realistic_v16_L1v1-v*' 106X_upgrade2018_realistic_v16_L1v1
r3 2022preEE  Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v2 130X_mcRun3_2022_realistic_v5
r3 2022postEE Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-v2 130X_mcRun3_2022_realistic_postEE_v6
r3 2023preBPix  'Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v15-v*' 130X_mcRun3_2023_realistic_v15
r3 2023postBPix 'Run3Summer23BPixMiniAODv4-130X_mcRun3_2023_realistic_postBPix_v6-v*' 130X_mcRun3_2023_realistic_postBPix_v6
add 2024 "HZa-Zto2L-ato2G_Par-M-@_$R3" RunIII2024Summer24MiniAOD-140X_mcRun3_2024_realistic_v26-v2 150X_mcRun3_2024_realistic_v2
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $H/run_year_job.sh
Arguments             = \$(n) \$(gt) \$(nev) \$(o) \$(f)
should_transfer_files = NO
use_x509userproxy     = true
x509userproxy         = /afs/cern.ch/user/p/pelai/.x509up_pelai
JobBatchName          = "MLPhoton_v8b_years"
Log                   = $S/logs/all_jobs.log
Output                = $S/logs/\$(n).out
Error                 = $S/logs/\$(n).err
+JobFlavour           = "workday"
Priority              = 10
RequestCpus           = 1
RequestMemory         = 3000
RequestDisk           = 4000000
Queue n,gt,nev,o,f from $S/args.txt
J
cut -c1-230 "$S/args.txt"; echo "jobs $(wc -l < "$S/args.txt") -> $O"
[ "${APPLY:-0}" = 1 ] || { echo "dry-run; APPLY=1 to submit"; exit 0; }
condor_submit "$S/job.jdl" && touch "$S/submitted"
