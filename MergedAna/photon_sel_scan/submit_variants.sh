#!/bin/bash
# Submit run_variants.sh as ONE condor job (the variants share fixed-path chain
# outputs, so they must run one after another). 4 cores / 12000 MB as the
# production chain (submit_grand_merged.sh); "tomorrow" because each variant
# takes ~1.5 h.
#   VARIANTS="abs30:0:0:30 ..." bash submit_variants.sh
#   BKG_BINDIR / BKG_MASS_ALP are forwarded to the chain when set.
set -e
H=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan
TS=$(date +%Y%m%d_%H%M%S)
LOGD=$H/logs/$TS; mkdir -p "$LOGD"
envs="VAR_LOGDIR=$LOGD"
[ -n "${VARIANTS+x}" ] && envs="$envs VARIANTS='$VARIANTS'"
for v in BKG_BINDIR BKG_MASS_ALP; do [ -n "${!v:-}" ] && envs="$envs $v=${!v}"; done
cat > "$LOGD/job.sub" <<SUB
universe       = vanilla
executable     = $H/run_variants.sh
environment    = "$envs"
getenv         = false
output         = $LOGD/job.out
error          = $LOGD/job.err
log            = $LOGD/job.log
request_cpus   = 4
request_memory = 12000
+JobFlavour    = "tomorrow"
JobBatchName   = "HZa_merged_phosel_$TS"
queue 1
SUB
condor_submit "$LOGD/job.sub"
echo "status: $LOGD/status.txt"
