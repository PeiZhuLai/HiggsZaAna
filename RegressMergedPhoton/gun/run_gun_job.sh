#!/bin/bash
# One gun job: GEN-SIM -> DIGI(premix)+HLT -> RECO -> MiniAODv6, 2024 conditions.
#   run_gun_job.sh <job> <nevents> <outdir> [keep_reco=0]
# Same steps, releases and global tags as the central Summer24 signal chain
# (14_0_21/140X v26, 15_0_4/150X v2). Needs AToGG_MassPtGun_cff.py, plugins.tgz and
# premix.txt next to it. Works in the current directory; copies the MiniAOD
# and a timing file to <outdir>. keep_reco=1 also copies the RECO file, which then holds
# the full (unreduced) barrel rechits, to test what MiniAOD drops.
set -o pipefail
JOB=$1; N=$2; OUT=$3; KEEP=${4:-0}; NT=${NTHREADS:-1}
[ -n "$OUT" ] || { echo "usage: $0 job nevents outdir [keep_reco]"; exit 2; }
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
TOP=$PWD; T=$TOP/time_$JOB.txt; : > $T
rel () { cd $TOP; [ -d $1 ] || scram p CMSSW $1 >/dev/null || exit 3; cd $1/src; eval $(scram runtime -sh); cd $TOP; }
step () {   # name, output file: run <name>_cfg.py, require rc=0 and the output
    local t0=$(date +%s)
    /usr/bin/time -f "%M" -o rss.txt cmsRun $1_cfg.py > $1.log 2>&1; local rc=$?
    echo "$1 rc=$rc sec=$(( $(date +%s) - t0 )) rssMB=$(( $(tail -1 rss.txt) / 1024 )) bytes=$(stat -c %s $2 2>/dev/null || echo 0)" | tee -a $T
    [ $rc -eq 0 ] && [ -s $2 ] || { tail -40 $1.log; exit 4; }
}
SEED="from IOMC.RandomEngine.RandomServiceHelper import RandomNumberServiceHelper ; RandomNumberServiceHelper(process.RandomNumberGeneratorService).populate()"
COMMON="--mc --no_exec --era Run3_2024 --geometry DB:Extended --nThreads $NT"
GT=140X_mcRun3_2024_realistic_v26

rel CMSSW_14_0_21
P=$CMSSW_BASE/src
if [ ! -d $P/HZaMerged ]; then
    mkdir -p $P/HZaMerged/MassPtGun $P/Configuration/GenProduction/python
    tar xzf plugins.tgz -C $P/HZaMerged/MassPtGun
    cp AToGG_MassPtGun_cff.py $P/Configuration/GenProduction/python/
    (cd $P && scram b -j 2 > $TOP/build.log 2>&1) || { tail -30 build.log; exit 3; }
fi
cmsDriver.py Configuration/GenProduction/python/AToGG_MassPtGun_cff.py --python_filename gs_cfg.py \
    --eventcontent RAWSIM --datatier GEN-SIM --step GEN,SIM --fileout file:gs.root --conditions $GT \
    --beamspot DBrealistic $COMMON -n $N \
    --customise_commands "$SEED ; process.source.firstLuminosityBlock = cms.untracked.uint32($JOB)" || exit 5
step gs gs.root

shuf -n 20 premix.txt > premix_job.txt
cmsDriver.py --python_filename digi_cfg.py --eventcontent PREMIXRAW --datatier GEN-SIM-RAW \
    --step DIGI,DATAMIX,L1,DIGI2RAW,HLT:2024v14 --procModifiers premix_stage2 --datamix PreMix \
    --pileup_input filelist:premix_job.txt --filein file:gs.root --fileout file:digi.root \
    --conditions $GT $COMMON -n -1 --customise_commands "$SEED" || exit 5
step digi digi.root; rm -f gs.root

cmsDriver.py --python_filename reco_cfg.py --eventcontent AODSIM --datatier AODSIM \
    --step RAW2DIGI,L1Reco,RECO,RECOSIM --filein file:digi.root --fileout file:reco.root \
    --conditions $GT $COMMON -n -1 \
    --customise_commands "process.AODSIMoutput.outputCommands.append('keep *_ecalRecHit_EcalRecHitsEB_*')" || exit 5
step reco reco.root; rm -f digi.root

rel CMSSW_15_0_4
cmsDriver.py --python_filename mini_cfg.py --eventcontent MINIAODSIM --datatier MINIAODSIM --step PAT \
    --filein file:reco.root --fileout file:mini.root --conditions 150X_mcRun3_2024_realistic_v2 $COMMON -n -1 \
    --customise_commands "process.prunedGenParticles.select.append('keep++ abs(pdgId) == 9000005') ; process.prunedGenParticles.select.append('keep pdgId == 22 && status == 1 && pt > 0.5')" || exit 5
step mini mini.root

NEV=$(edmFileUtil file:mini.root | grep -oE "[0-9]+ events" | head -1 | cut -d' ' -f1)
echo "events=$NEV host=$(hostname) cpu=$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)" | tee -a $T
[ "$NEV" = "$N" ] || { echo "expected $N events, got $NEV"; exit 6; }
put () { if [[ $OUT == root://* ]]; then xrdcp -f $1 $OUT/$2; else mkdir -p $OUT && cp $1 $OUT/$2; fi; }
put mini.root mini_$JOB.root || exit 7
[ "$KEEP" = 1 ] && { put reco.root reco_$JOB.root || exit 7; }
put $T time_$JOB.txt || exit 7
echo GUN_JOB_DONE
