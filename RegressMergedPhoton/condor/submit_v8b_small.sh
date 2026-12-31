#!/bin/bash
# Small v8b MLNanoAOD productions before the full Run 2 + Run 3 one.
#   bash submit_v8b_small.sh sig2223|run2test|data2024|skimtest|sigrun2        # dry-run: file lists and number of jobs
#   APPLY=1 bash submit_v8b_small.sh sig2223|run2test|data2024|skimtest|sigrun2
# sig2223 : 0.1-1.0 GeV signal, 2022preEE/2022postEE/2023preBPix/2023postBPix, all files, 4 files per job
# run2test: 1 GeV signal of 2017, all files, 4 files per job; checks the Run 2 configuration
# data2024: 20 jobs of 8 files, 4 primary datasets x run eras C, E, F, G, I, spread over each dataset;
#           measures the time and the output size per event for the full data estimate
# skimtest: the skimmed production (run_mlnano_skim_job.sh) on files that the jobs above and v8b_2024_signal
#           process without the skim: 0.5 GeV 2024, 1 GeV 2017, four of the data jobs; output MLNanoAOD_v8b_skimtest/
# sigrun2 : 0.1-0.9 GeV signal of 2016preVFP/2016postVFP/2017/2018, all files, 4 files per job, with the skim
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b/<sample>_<year>/ (the same place as the full production)
# Logs  : condor/stage/v8b_<name>/logs/
set -euo pipefail
W=${1:?sig2223|run2test|data2024|skimtest|sigrun2}; H=$(dirname "$(readlink -f "$0")"); S=$H/stage/v8b_$W
O=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b
EXE=run_mlnano_job.sh
[ "$W" = sigrun2 ] && EXE=run_mlnano_skim_job.sh
[ "$W" = skimtest ] && { O=${O}_skimtest; EXE=run_mlnano_skim_job.sh; }
export PATH=$PATH:/cvmfs/cms.cern.ch/common
[ -e "$S/submitted" ] && { echo "!! already submitted: $S"; exit 1; }
mkdir -p "$S/files" "$S/inputs" "$S/logs"; : > "$S/args.txt"
das () { [ -s "$S/files/$1.txt" ] || dasgoclient -query "file dataset=$2" | sort > "$S/files/$1.txt"; [ -s "$S/files/$1.txt" ] || { echo "!! no files: $1 $2"; exit 1; }; }
jobs () {   # sample, mode, year, files per job; the file list is stdin
    rm -f "$S/inputs/$1".*; sed "s#^#root://${X:-cms-xrd-global.cern.ch}/#" | split -l "$4" -d -a 4 - "$S/inputs/$1."
    local g; for g in "$S/inputs/$1".*; do echo "$g $1_${g##*.}.root $O/$1 $2 $3" >> "$S/args.txt"; done
}
case $W in
sig2223)
    for e in 2022preEE:Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5 2022postEE:Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6 \
             2023preBPix:Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v15 2023postBPix:Run3Summer23BPixMiniAODv4-130X_mcRun3_2023_realistic_postBPix_v6; do
        y=${e%%:*}
        for m in 0p1 0p2 0p3 0p4 0p5 0p6 0p7 0p8 0p9 1; do
            n=mA_M${m}_$y
            if [ ! -s "$S/files/$n.txt" ]; then
                d=$(dasgoclient -query "dataset dataset=/HZa_Zto2L_ato2G_M-${m}_TuneCP5_13p6TeV_madgraph-pythia8/${e#*:}-v*/MINIAODSIM")
                [ "$(echo "$d" | grep -c MINIAODSIM)" = 1 ] || { echo "!! $n: expected one dataset, got: $d"; exit 1; }
                echo "$n $d" >> "$S/datasets.txt"; das "$n" "$d"
            fi
            jobs "$n" mc "$y" 4 < "$S/files/$n.txt"
        done
    done; F=workday;;
run2test)
    X=dcache-cms-xrootd.desy.de:1094   # the only disk copy is at DESY, and no redirector finds it
    das mA_M1_2017 "$(dasgoclient -query 'parent dataset=/HZaTo2l2g_M1_TuneCP5_PSWeights_13TeV-madgraph_pythia8/RunIISummer20UL17NanoAODv9-106X_mc2017_realistic_v9-v1/NANOAODSIM')"
    jobs mA_M1_2017 mc 2017 4 < "$S/files/mA_M1_2017.txt"; F=workday;;
data2024)
    for p in EGamma0 EGamma1 Muon0 Muon1; do for r in C E F G I; do
        n=Data_${p}_Run${r}_2024
        if [ ! -s "$S/files/$n.txt" ]; then
            q=$(python3 -c "
import json; d=json.load(open('/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna_merged_v8b/HiggsDNA/metadata/samples/hza_fullrun2run3.json'))
print([x for x in d['Data']['files']['2024'] if x.startswith('/$p/Run2024$r-')][0])")
            d=${q/%NANOAOD/MINIAOD}   # same processing as the NanoAOD; DAS gives RAW as the parent of 2024CDEReprocessing
            echo "$n $d" >> "$S/datasets.txt"; das "$n" "$d"
        fi
        awk -v n="$(wc -l < "$S/files/$n.txt")" 'BEGIN{s=int(n/8); if(s<1)s=1} NR%s==1||s==1{if(k<8)print; k++}' "$S/files/$n.txt" | jobs "$n" data 2024 8
    done; done; F=tomorrow;;
sigrun2)   # the MiniAOD is the DAS parent of the NanoAOD in the sample list
    while read -r n nano; do
        if [ ! -s "$S/files/$n.txt" ]; then
            d=$(dasgoclient -query "parent dataset=$nano" | grep MINIAODSIM)
            [ "$(echo "$d" | wc -l)" = 1 ] || { echo "!! $n: expected one parent, got: $d"; exit 1; }
            echo "$n $d" >> "$S/datasets.txt"; das "$n" "$d"
        fi
        jobs "$n" mc "${n##*_}" 4 < "$S/files/$n.txt"
    done < <(python3 -c "
import json; d=json.load(open('/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna_merged_v8b/HiggsDNA/metadata/samples/hza_fullrun2run3.json'))
for y in ('2016preVFP','2016postVFP','2017','2018'):
    for i in range(1,10):
        x,=d['mA_M0p%d'%i]['files'][y]; print('mA_M0p%d_%s'%(i,y),x)"); F=workday;;
skimtest)
    add () { echo "$1 $2_${1##*.}.root $O/$2 $3 $4" >> "$S/args.txt"; cp "$1" "$S/inputs/"; }
    for g in "$H"/stage/v8b_2024_signal/inputs/mA_M0p5.*; do add "$g" mA_M0p5 mc 2024; done
    for g in "$H"/stage/v8b_run2test/inputs/mA_M1_2017.*; do add "$g" mA_M1_2017 mc 2017; done
    for n in Data_EGamma0_RunC_2024 Data_EGamma0_RunG_2024 Data_Muon0_RunC_2024 Data_Muon0_RunG_2024; do add "$H/stage/v8b_data2024/inputs/$n.0000" $n data 2024; done
    F=workday;;
*) echo "sig2223|run2test|data2024|skimtest|sigrun2"; exit 1;;
esac
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $H/$EXE
Arguments             = \$(inp) \$(out) \$(dir) \$(mode) \$(year)
should_transfer_files = NO
use_x509userproxy     = true
x509userproxy         = /afs/cern.ch/user/p/pelai/.x509up_pelai
JobBatchName          = "MLPhoton_v8b_$W"
Log                   = $S/logs/all_jobs.log
Output                = $S/logs/job_\$(Process).out
Error                 = $S/logs/job_\$(Process).err
+JobFlavour           = "$F"
RequestCpus           = 1
RequestMemory         = 3000
RequestDisk           = 4000000
Queue inp,out,dir,mode,year from $S/args.txt
J
echo "$W: samples $(ls "$S/files" | wc -l), input files $(cat "$S"/inputs/* | wc -l), jobs $(wc -l < "$S/args.txt") -> $O ; logs $S/logs"
[ "${APPLY:-0}" = 1 ] || { echo "dry-run; APPLY=1 to submit"; exit 0; }
condor_submit "$S/job.jdl" && touch "$S/submitted"
