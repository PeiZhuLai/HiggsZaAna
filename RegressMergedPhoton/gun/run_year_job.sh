#!/bin/bash
# Signal MiniAOD of one data-taking year -> evaluation rows (make_gun_eval.py): one row per a -> gg.
#   run_year_job.sh <name> <global tag> <events> <outdir> <file[+file]>
set -o pipefail
N=$1; GT=$2; NEV=$3; OUT=$4; IN=$5; TOP=$PWD
R=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna; G=$R/RegressMergedPhoton/gun
source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el9_amd64_gcc12
cd $R/CMSSW_15_0_14/src && eval $(scram runtime -sh); cd $TOP
for t in 1 2 3; do   # alternate the redirector: some files are only found through the European one
    H=cms-xrd-global.cern.ch; [ $t = 2 ] && H=xrootd-cms.infn.it
    U=""; for f in ${IN//+/ }; do U="$U root://$H/$f"; done
    cmsRun $R/CMSSW_15_0_14/src/RegressMergedPhoton/RecHitDumper/test/closure_cfg.py inputFiles=$(echo $U | tr ' ' ,) \
        globalTag=$GT outFile=ntuple.root maxEvents=$NEV > dump.log 2>&1 && break
    tail -15 dump.log; [ $t = 3 ] && exit 5; sleep 60
done
python3 $G/dump_pf_photons.py pf.npz $NEV $U || exit 6
env OMP_NUM_THREADS=1 python3 $G/make_gun_eval.py ntuple.root pf.npz year_0.npz || exit 7
if [[ $OUT == /eos/* ]]; then xrdcp -f -s year_0.npz root://eoscms.cern.ch/$OUT/$N.npz || exit 9; else cp year_0.npz $OUT/$N.npz; fi
echo YEAR_JOB_DONE
