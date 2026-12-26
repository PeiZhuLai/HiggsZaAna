#!/bin/bash
# One chunk of the merged (sub-GeV m_a) background bias study. Same recipe as the resolved
# shellScripts/bias/Condor/runjob_bias_highstat.sh: RunBiasStudy_merged.py (a copy of Combine/Checks/Bias_nominal/RunBiasStudy.py)
# generates toys from each envelope pdf in turn (pdfindex frozen) with r = EXP injected, fits
# them with the full envelope, and the per-split fit files are copied to OUT_ROOT/mA_<m>/chunk<c>.
# A ws / OUT_ROOT under EOS_DEV (dev_paths.sh) goes through xrootd: the workspace is copied into the
# job's scratch dir and the fit files are xrdcp'd out (with retries and a size check) instead of
# being read and written through FUSE by every job.
# Differences from the resolved script:
#  - m_a is a string (0p1 ... 0p9); RunBiasStudy_merged.py gets --mA 0 and the injected r explicitly
#    (--expectFrom arg -e EXP), fixed at submission so a later limit change cannot shift it.
#  - The parameter ranges come from the merged workspace (fTest --mass_ALP 0: width >= 1 GeV,
#    smearing fixed). The resolved --setParameterRanges (width >= 0.1, sigma >= 0.05) are not used.
#  - Seed 200000 + 100*(10*m_a) + chunk, clear of the resolved 100000 + 100*m_a + chunk.
# Usage: runjob_bias_merged.sh <m> <chunk> <EXP> <ws.root> <OUT_ROOT>
#   NTOYS_PER_CHUNK (default 1000), TOY_SPLIT (default 500), SELECT_FUNCTION (optional)
set -eo pipefail
m=${1:?m}; chunk=${2:?chunk}; exp=${3:?EXP}; ws=${4:?ws}; out_root=${5:?OUT_ROOT}
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
BIAS=$F/Combine/Checks/Bias_nominal
HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/bias_merged
source $HERE/../dev_paths.sh
ntoys=${NTOYS_PER_CHUNK:-1000}; split=${TOY_SPLIT:-500}
# RunBiasStudy_merged.py writes per-split files (the only ones copied back) only when ntoys > split.
(( ntoys > split && ntoys % split == 0 )) || { echo "[ERROR] need ntoys > split, divisible ($ntoys, $split)"; exit 1; }
idx=$(( 10#${m/p/} ))
seed=$(( 200000 + 100 * idx + chunk ))
opts="--cminDefaultMinimizerType Minuit2 --cminDefaultMinimizerStrategy 0 --cminDefaultMinimizerTolerance 0.01 --cminPreScan --cminFallbackAlgo Minuit2,0:0.1 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2 --freezeParameters MH --rMin -5 --rMax 5 --setParameterRanges r=-5,5"
extra=(); [[ -n "${SELECT_FUNCTION:-}" ]] && extra+=( --selectFunction "${SELECT_FUNCTION}" )
echo ">>> merged bias m=$m chunk=$chunk exp=$exp ntoys=$ntoys split=$split seed=$seed"
echo "    ws=$ws  out=$out_root/mA_$m/chunk$chunk"
ulimit -s unlimited
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $F/.. && eval "$(scramv1 runtime -sh)"
export PYTHONPATH="${PYTHONPATH}:${F}/tools:${F}/Signal/tools:${BIAS}"
work="${_CONDOR_SCRATCH_DIR:-$F/Combine/Checks/Bias_merged_phosel/work}/mA_${m}_c${chunk}_$(date +%Y%m%d_%H%M%S)_$RANDOM"
dest=$out_root/mA_$m/chunk$chunk/BiasFits
dest_xrd=$(dev_xrd "$dest" || true)
mkdir -p "$work"
[[ -n $dest_xrd ]] || mkdir -p "$dest"
cd "$work"
if ws_xrd=$(dev_xrd "$ws"); then
    xrdcp -f -s "$ws_xrd" "$work/ws_$m.root" || { echo "[ERROR] cannot fetch $ws_xrd"; exit 1; }
    ws=$work/ws_$m.root
fi
[[ -f "$ws" ]] || { echo "[ERROR] missing $ws"; exit 1; }
t0=$(date +%s)
python3 $HERE/RunBiasStudy_merged.py -d "$ws" --mA 0 --expectFrom arg -e "$exp" -t -n $ntoys --split $split -s $seed "${extra[@]}"
compgen -G "BiasToys/biasStudy_*_toys.root" >/dev/null || { echo "[ERROR] no toys"; exit 1; }
t1=$(date +%s)
python3 $HERE/RunBiasStudy_merged.py -d "$ws" --mA 0 --expectFrom arg -e "$exp" -f -n $ntoys --split $split -s $seed -c "$opts" "${extra[@]}"
t2=$(date +%s)
n=0
for f in BiasFits/biasStudy_*_split*_fits.root; do
    [[ -f "$f" ]] || continue
    if [[ -z $dest_xrd ]]; then
        cp -p "$f" "$dest/"
    else
        size=$(stat -c %s "$f"); ok=0
        for try in 1 2 3 4 5; do
            if xrdcp -f -p -s "$f" "$dest_xrd/$(basename "$f")" &&
               [[ $(xrdfs root://eosuser.cern.ch stat "${dest_xrd#root://eosuser.cern.ch/}/$(basename "$f")" | awk '/^Size:/{print $2}') == "$size" ]]; then
                ok=1; break
            fi
            sleep $(( try * 20 ))
        done
        (( ok )) || { echo "[ERROR] stage-out failed: $f -> $dest_xrd"; exit 1; }
    fi
    n=$((n+1))
done
[[ $n -gt 0 ]] || { echo "[ERROR] no split fit files"; exit 1; }
echo "[OK] m=$m chunk=$chunk: $n split fit files -> ${dest_xrd:-$dest}; toys $((t1-t0)) s, fits $((t2-t1)) s"
[[ -n "${_CONDOR_SCRATCH_DIR:-}" ]] || rm -rf "$work"
