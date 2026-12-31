#!/bin/bash
# lost_photon_check.py on 4 files of the 2024 0.9 GeV signal, 4 processes.   run_lost_photon_check.sh <out dir> [events per file]
R=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna; O=$1; N=${2:-4000}; mkdir -p "$O"
source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el9_amd64_gcc12 X509_USER_PROXY=/afs/cern.ch/user/p/pelai/x509up_u175325 PYTHONDONTWRITEBYTECODE=1
cd $R/CMSSW_15_0_14/src && eval $(scram runtime -sh); k=0
for u in f99dbe77-9c39-4a1f-a69f-ff3022e1f3f9 fb1d9aec-1142-4e55-b602-23e401632eff 5b96b8d5-1cd9-471c-82da-5c2cf213fd58 56da32c7-d569-4793-a4a6-a4bc92c1a010; do
    k=$((k+1)); f=$(grep $u $R/RegressMergedPhoton/condor/stage/v8b_2024_signal/files/mA_M0p9.txt)
    timeout 1500 python3 $R/RegressMergedPhoton/gun/lost_photon_check.py "$O/o$k.npz" $N root://cms-xrd-global.cern.ch/$f \
        /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b/mA_M0p9/mA_M0p9_$u.root > "$O/log$k.txt" 2>&1 &
done; wait; tail -qn 1 "$O"/log?.txt
