#!/bin/bash
# Expected limits (--run blind) from the text card and from the checked workspace against the production limits.
# Production is only read. opt: def = default precision of combine, acc = --rAbsAcc 1e-5 --rRelAcc 1e-5 as in 1_makeLimits.sh.
# "ws acc-prod" has to be 0. 4 processes.   Usage: compare_limits.sh [mA ...]   (default 1 5 10 20 30)
# Output: $TEST_OUT (default studies/pipeline_test)/limits, table limits/limit_compare.txt
R=$(cd "$(dirname "$0")/../.." && pwd); export D=${TEST_OUT:-$R/studies/pipeline_test}/limits; mkdir -p $D
export MASSES="${*:-1 5 10 20 30}"
CM=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src; export F=$CM/flashggFinalFit
source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $CM && eval "$(scramv1 runtime -sh)"
one() { m=$1; k=$2; src=$3; o=$4; s=""; [ $k = xsec ] && s=_xsec; W=$D/${k}_${m}_${src}_$o; rm -rf $W; mkdir -p $W; cd $W
  x=$F/Combine/root_t2w_$k/${m}_Datacard_leptons.root; [ $src = txt ] && x=$F/Datacard/output_Datacard_leptons/${m}_pruned_datacard_leptons$s.txt
  a=""; [ $o = acc ] && a="--rAbsAcc 1e-5 --rRelAcc 1e-5"
  combine -M AsymptoticLimits $x --cminDefaultMinimizerStrategy 0 -m 125.38 --run blind --setParameters MH=125.38 --freezeParameters MH --rMax 2 $a -n $m > log.txt 2>&1; }
export -f one
for m in $MASSES; do for k in xsec wilson; do for c in "txt def" "ws def" "ws acc"; do echo $m $k $c; done; done; done | xargs -P4 -L1 bash -c 'one $0 $1 $2 $3'
python3 - <<'PY' | tee $D/limit_compare.txt
import os, ROOT
D, F = os.environ["D"], os.environ["F"]
def q(p):
    f = ROOT.TFile.Open(p); return [e.limit for e in f.limit] if f and not f.IsZombie() else []
print("# production = file in output_combine_results_*; largest relative difference over the 5 quantiles, %")
print("%-7s %3s %9s | %12s %12s %12s %12s" % ("card", "mA", "prod 50%", "ws-txt def", "txt def-prod", "ws def-prod", "ws acc-prod"))
for k in ("xsec", "wilson"):
    for m in map(int, os.environ["MASSES"].split()):
        n = "higgsCombine%d.AsymptoticLimits.mH125.38.root" % m
        p = q("%s/Combine/output_combine_results_%s/%s" % (F, k, n)); g = lambda s, o: q("%s/%s_%d_%s_%s/%s" % (D, k, m, s, o, n))
        t, w, a = g("txt", "def"), g("ws", "def"), g("ws", "acc")
        d = lambda x, y: "%+.3f" % max((100 * (i / j - 1) for i, j in zip(x, y)), key=abs) if len(x) == len(y) == 5 else "MISSING"
        print("%-7s %3d %9.5f | %12s %12s %12s %12s" % (k, m, p[2], d(w, t), d(t, p), d(w, p), d(a, p)))
PY
