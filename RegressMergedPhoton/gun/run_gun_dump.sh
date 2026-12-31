#!/bin/bash
# Dump gun MiniAOD files to training/evaluation rows (make_gun_eval.py), one npz per chunk.
#   run_gun_dump.sh <chunk> <files per chunk> <indir> <outdir>
# Chunk c holds mini_{(c-1)*n+1 .. c*n}.root. Each file is processed on its own because the
# event numbers are only unique inside a file.
set -o pipefail
C=$1; N=$2; IN=$3; OUT=$4; TOP=$PWD
R=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna
G=$R/RegressMergedPhoton/gun
PY="env OMP_NUM_THREADS=1 python3"   # CMSSW python (cvmfs): hundreds of jobs loading the EOS conda env fail with I/O errors
source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el9_amd64_gcc12
cd $R/CMSSW_15_0_14/src && eval $(scram runtime -sh); cd $TOP
for j in $(seq $(( (C-1)*N+1 )) $(( C*N ))); do
    xrdcp -f -s $IN/mini_$j.root mini.root || { echo "FAILED copy $j"; exit 4; }
    cmsRun $R/CMSSW_15_0_14/src/RegressMergedPhoton/RecHitDumper/test/closure_cfg.py \
        inputFiles=file:mini.root outFile=ntuple.root maxEvents=-1 > dump.log 2>&1 || { tail -30 dump.log; exit 5; }
    python3 $G/dump_pf_photons.py pf.npz 1000000 file:mini.root || exit 6
    $PY $G/make_gun_eval.py $(ls ntuple*.root) pf.npz one_$j.npz || exit 7
    rm -f mini.root ntuple*.root pf.npz
done
$PY - $C <<'P' || exit 8
import glob, sys, numpy as np
Z = [np.load(f) for f in sorted(glob.glob("one_*.npz"))]
D = {k: np.concatenate([z[k] for z in Z]) for k in Z[0].files}
np.savez_compressed(f"ev_{sys.argv[1]}.npz", **D)
print("chunk", sys.argv[1], "files", len(Z), "rows", len(D["isa"]))
P
xrdcp -f -s ev_$C.npz $OUT/ev_$C.npz || exit 9
echo GUN_DUMP_DONE
