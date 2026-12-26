#!/bin/bash
# Install the Background build with the merged mass_ALP=0 mode (Background_build_merged0)
# into flashggFinalFit/Background, and switch 1_grand_merged.sh to --mass_ALP 0.
#
# Why not "make" in Background: other sessions run Background/bin/fTest_ALP_turnOn while
# this is installed, and make rewrites the .so and binaries in place (same inode), which
# can crash a process that has them mapped. Here every file is copied to <name>.new and
# renamed over the old one, so running processes keep the old inode and new launches get
# the new file. The binaries are re-pointed (rpath) from the build copy's lib/ to
# Background/lib/.
#
# The only source difference to the installed build is the massALP == 0 branch, so
# mass_ALP >= 1 (resolved) behaves exactly as before.
#
#   bash install_bkg_merged0.sh            # dry-run: print what would be done
#   bash install_bkg_merged0.sh --apply
set -euo pipefail
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
B=$F/Background_build_merged0
D=$F/Background
CHAIN=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/1_grand_merged.sh
PATCHELF=/eos/home-p/pelai/App/Anaconda/Anaconda/Install/anaconda3/bin/patchelf
TAG=bak_preMerged0_20261018
APPLY=0; [ "${1:-}" = "--apply" ] && APPLY=1
run() { echo "+ $*"; [ $APPLY = 1 ] && "$@"; return 0; }

LIB=lib/libBackgroundProfileFitting.so
BINS="bin/fTest_ALP_turnOn bin/makeBkgPlots_ALP"
for f in $LIB $BINS; do
    [ -f "$B/$f" ] || { echo "missing $B/$f"; exit 1; }
    [ -f "$D/$f.$TAG" ] || run cp -p "$D/$f" "$D/$f.$TAG"
done
run cp -p "$B/$LIB" "$D/$LIB.new"
run mv -f "$D/$LIB.new" "$D/$LIB"
for f in $BINS; do
    run cp -p "$B/$f" "$D/$f.new"
    run "$PATCHELF" --set-rpath "$D/lib" "$D/$f.new"
    run mv -f "$D/$f.new" "$D/$f"
done

grep -q -- "--mass_ALP 1 -c 1" "$CHAIN" || { echo "chain: --mass_ALP 1 not found (already switched?)"; exit 0; }
[ -f "$CHAIN.$TAG" ] || run cp -p "$CHAIN" "$CHAIN.$TAG"
run sed -i 's/--mass_ALP 1 -c 1/--mass_ALP 0 -c 1/' "$CHAIN"
if [ $APPLY = 1 ]; then
    grep -n -- "--mass_ALP" "$CHAIN"
    for f in $BINS; do "$PATCHELF" --print-rpath "$D/$f"; done
    md5sum "$B/$LIB" "$D/$LIB"
fi
