#!/bin/bash
# Merge the chunks of the merged bias study for one m_a and fit the pulls. For every truth pdf the
# split fit files of all chunks are hadded into OUT_ROOT/mA_<m>/merged/BiasFits, the number of
# fitted toys is compared with the number generated (RunBiasStudy.py drops failed fits silently),
# and RunBiasStudy.py -p --gaussianFit writes BiasJson/0_gaussfit.json and the pull plots there.
# EXP must be the r injected at submission (submit_bias_merged.sh writes it to exp.txt in the log
# dir of OUT_ROOT, see dev_paths.sh). The RunBiasStudy plots.log goes to that log dir as well.
# Usage: merge_bias_merged.sh <OUT_ROOT> <m> <ws.root> [EXP]
set -eo pipefail
out_root=${1:?OUT_ROOT}; m=${2:?m}; ws=${3:?ws}
source /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/dev_paths.sh
log_root=$(dev_logdir "$out_root")
exp=${4:-$(awk -v m="$m" '$1==m{print $2}' "$log_root/exp.txt")}
[[ -n "$exp" ]] || { echo "[ERROR] no EXP for $m"; exit 1; }
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
BIAS=$F/Combine/Checks/Bias_nominal
HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/bias_merged
d=$out_root/mA_$m
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
cd $F/.. && eval "$(scramv1 runtime -sh)"
export PYTHONPATH="${PYTHONPATH}:${F}/tools:${F}/Signal/tools:${BIAS}"
mkdir -p "$d/merged/BiasFits" "$log_root/mA_$m"
plog=$log_root/mA_$m/plots.log
names=$(ls "$d"/chunk*/BiasFits/ | sed -n 's/^biasStudy_\(.*\)_split[0-9]*_fits\.root$/\1/p' | sort -u)
[[ -n "$names" ]] || { echo "[ERROR] no split files under $d"; exit 1; }
ntot=0
for n in $names; do
    files=( "$d"/chunk*/BiasFits/biasStudy_${n}_split*_fits.root )
    hadd -f "$d/merged/BiasFits/biasStudy_${n}_fits.root" "${files[@]}" > /dev/null
    read -r gen fit <<< "$(python3 - "$d/merged/BiasFits/biasStudy_${n}_fits.root" "${files[@]}" <<'EOF'
import sys, ROOT
f = ROOT.TFile.Open(sys.argv[1]); t = f.Get("limit")
# 3 entries per fitted toy (best fit, -1 sigma, +1 sigma); generated = toys per split x splits
gen = 0
for p in sys.argv[2:]:
    g = ROOT.TFile.Open(p).Get("limit")
    gen += len(set(int(e.iToy) for e in g)) if g else 0
print(gen, t.GetEntries() // 3 if t else 0)
EOF
)"
    echo "  M$m truth $n: ${#files[@]} split files, fitted toys $fit"
    [[ $fit -gt $ntot ]] && ntot=$fit
done
cd "$d/merged"
python3 $HERE/RunBiasStudy_merged.py -d "$ws" --mA 0 --expectFrom arg -e "$exp" -p --gaussianFit -n $ntot > "$plog" 2>&1
echo "  wrong-quantile entries skipped: $(grep -c "some fits have failed" "$plog" || true)"
python3 -c "
import json; j=json.load(open('BiasJson/0_gaussfit.json'))
print('  M$m exp=%s ' % j['exp'] + '  '.join('%s %+.3f+-%.3f' % (k, v['mean'], v['mean_err']) for k, v in sorted(j['fit_results'].items())))"
