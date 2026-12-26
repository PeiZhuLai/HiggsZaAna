#!/bin/bash
# Local test of the merged mass_ALP=0 background fit (Background_build_merged0) on the
# abs20_m100 data WS; one m_a per call. Writes EOS_DEV/bkg_model/_fixtest_m0/<m>/ (multipdf, fTest
# and bkg plots) and its ftest.log / bkgplot.log to LOG_DEV/bkg_model/_fixtest_m0/<m>/ (dev_paths.sh).
#   bash fixtest_m0.sh 0p5 [gtoys]      # OUTSUB=<dir> picks another output dir
m=$1; G=${2:-200}
HERE=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan
source $HERE/dev_paths.sh
F=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
B=$F/Background_build_merged0
ws=/eos/cms/store/group/phys_susy/pelai/HZa_merged/root_MVAcut_phosel/abs20_m100/data/mA_M${m}/ws/run3.root
out=$EOS_DEV/bkg_model/${OUTSUB:-_fixtest_m0}/$m
log=$(dev_logdir "$out")
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $F/.. && eval $(scram runtime -sh) && cd $F/Background || exit 1
mkdir -p $out/HZAmassInde_fTest $out/AllFitResults $log
$B/bin/fTest_ALP_turnOn -i $ws --saveMultiPdf $out/CMS-HGG_mva_13p6TeV_multipdf.root \
    -D $out/HZAmassInde_fTest --mass_ALP 0 -c 1 --isFlashgg 0 --isData 0 -f data, \
    --mhLow 100 --mhHigh 180 --mhLowBlind 115 --mhHighBlind 135 --gtoys $G > $log/ftest.log 2>&1
echo "fTest rc=$?"
$B/bin/makeBkgPlots_ALP -b $out/CMS-HGG_mva_13p6TeV_multipdf.root -d $out/BkgPlots \
    --total_OutDir $out/AllFitResults -o $out/BkgPlots.root --sqrts 13p6TeV --isMultiPdf \
    --useBinnedData --massStep 2.5 --mhVal 125.0 --maVal "${m//p/.}" \
    --mhLow 100 --mhHigh 180 --mhLowBlind 115 --mhHighBlind 135 --intLumi 172.13 -c 0 \
    --isFlashgg 0 --doBands > $log/bkgplot.log 2>&1
echo "plot rc=$?"
