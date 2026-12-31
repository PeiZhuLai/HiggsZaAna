#!/bin/bash
# One DY add-back job: pick the preselected events from MiniAOD, dump rechits + PF photons,
# keep the leading MLPhoton cluster.   run_bkg_job.sh <name> <outdir> [events per file, default all]
# Needs <name>.{files,events,npz} from make_bkg_lists.py in the current directory.
set -o pipefail
N=$1; OUT=$2; TOP=$PWD
R=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna
G=$R/RegressMergedPhoton/gun
source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el9_amd64_gcc12
cd $R/CMSSW_15_0_14/src && eval $(scram runtime -sh); cd $TOP
i=0; L=""
while read f; do
    ok=0
    for p in root://cms-xrd-global.cern.ch/ root://cmsxrootd.fnal.gov/ root://xrootd-cms.infn.it/; do
        # copy first: streaming a big file from a remote site can take hours
        rm -f in.root; timeout 7200 xrdcp -f -s $p$f in.root && src=file:in.root || src=$p$f
        timeout 7200 edmCopyPickMerge inputFiles=$src outputFile=skim_$i.root eventsToProcess_load=$N.events > pick_$i.log 2>&1 && { ok=1; break; }
        rm -f skim_$i*.root
    done
    [ $ok = 1 ] || { tail -20 pick_$i.log; echo "FAILED $f"; exit 4; }
    rm -f in.root; L="$L file:$(ls skim_$i*.root)"; i=$((i+1))
done < $N.files
echo "skims:$L"
cmsRun $R/CMSSW_15_0_14/src/RegressMergedPhoton/RecHitDumper/test/closure_cfg.py \
    $(for f in $L; do echo inputFiles=$f; done) outFile=ntuple.root maxEvents=-1 > dump.log 2>&1 || { tail -30 dump.log; exit 5; }
python3 $G/dump_pf_photons.py pf.npz 1000000 $L || exit 6
env -i HOME=$HOME PATH=/usr/bin:/bin PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 \
    /eos/home-p/pelai/App/Conda/.conda/envs/hzgdna/bin/python $G/make_bkg_eval.py ntuple.root pf.npz $N.npz bkg_$N.npz || exit 7
if [[ $OUT == root://* ]]; then xrdcp -f bkg_$N.npz $OUT/bkg_$N.npz; else cp bkg_$N.npz $OUT/; fi || exit 8
echo BKG_JOB_DONE
