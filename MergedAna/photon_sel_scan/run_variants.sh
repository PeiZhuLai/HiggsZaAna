#!/bin/bash
# condor payload: the blind merged limit chain (1_grand_merged.sh) once per
# photon-selection variant, one after another.
#
# Why sequential: the chain writes signal models (Signal/outdir_<lep>/) and
# datacards (Datacard/output_Datacard_leptons/, yields_leptons/) to fixed paths.
# Each variant gets its own ROOT_MVACUT / BKG_WSDIR / LIMDIR / PLOTDIR; after a
# variant the fixed-path files are archived into its LIMDIR, and at the end the
# production files are restored from production_backup_20261017.tgz and checked
# against production_files.md5.
#
# A variant is name:pfIso_min:pt_min:absiso_max (0 = no cut), see
# MergedAna/merged_p2root.py MERGED_PHO_*.
set -o pipefail
LOGD="${VAR_LOGDIR:?VAR_LOGDIR not set}"
VARIANTS="${VARIANTS:-abs30:0:0:30 abs20:0:0:20 rel0p6:0.6:0:0}"
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
ARCH=$F/Combine/merged_limits_phosel
FIXED="Signal/outdir_ele Signal/outdir_mu Datacard/output_Datacard_leptons Datacard/yields_leptons"
# AFS publishes a write to other clients only on close: append line by line.
logl() { while IFS= read -r l; do printf '%s\n' "$l" >> "$1"; done; }
say() { echo "$(date '+%F %T') $*" >> "$LOGD/status.txt"; }

say "host=$(hostname) variants: $VARIANTS"
rc_all=0
for spec in $VARIANTS; do
    IFS=: read -r name iso pt absiso <<< "$spec"
    log="$LOGD/$name.log"
    mkdir -p "$ARCH/$name" "$F/Plots/plot_limits_phosel/$name"
    say "START $name iso>$iso pt>$pt absiso<$absiso"
    ( cd /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna && \
      env MERGED_PROD=lepclean MERGED_PHO_ISO_MIN="$iso" MERGED_PHO_PT_MIN="$pt" \
          MERGED_PHO_ABSISO_MAX="$absiso" \
          ROOT_MVACUT=/eos/cms/store/group/phys_susy/pelai/HZa_merged/root_MVAcut_phosel/$name \
          BKG_WSDIR=$F/Background/ALP_BkgModel_merged_phosel/$name \
          LIMDIR=$ARCH/$name PLOTDIR=$F/Plots/plot_limits_phosel/$name RESULT_TAG=$name \
          bash 1_grand_merged.sh ) 2>&1 | logl "$log"
    rc=${PIPESTATUS[0]}
    ( cd "$F" && find $FIXED -name "*0p[1-9]*" -type f | tar czf "$ARCH/$name/sigmodel_datacards.tgz" -T - )
    say "END $name rc=$rc :: $(grep 'median expected' "$log" | tr -s ' ' | tr '\n' ';')"
    [ "$rc" -ne 0 ] && rc_all=$rc
done

( cd "$F" && tar xzf "$ARCH/production_backup_20261017.tgz" && md5sum -c --quiet "$ARCH/production_files.md5" ) \
    >> "$LOGD/status.txt" 2>&1
rrc=$?
say "RESTORE production files rc=$rrc"
[ "$rrc" -ne 0 ] && rc_all=9
say "ALL_DONE rc=$rc_all"
exit "$rc_all"
