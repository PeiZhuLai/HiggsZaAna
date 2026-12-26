# Output locations of the merged envelope-development studies (sourced by fixtest_m0.sh,
# combine_test_bkg.sh, sigma_scan.sh and bias_merged/*.sh). Results go to EOS home, logs stay on
# AFS (AFS work is one 100 GB quota shared by every session):
#   EOS_DEV/{bkg_model,limits,bias}/<tag>/...   multipdf, workspaces, combine and bias ROOT, plots
#   LOG_DEV/{bkg_model,limits,bias}/<tag>/...   ftest/combine logs, condor logs, .sub, monitor.txt
# Condor jobs cannot use the /eos/home-p FUSE alias: they stage out with xrdcp to EOS_DEV_XRD,
# the same tree under its real namespace /eos/user/p/pelai.
EOS_DEV=${EOS_DEV:-/eos/home-p/pelai/HZa_merged/envelope_dev}
EOS_DEV_XRD=${EOS_DEV_XRD:-root://eosuser.cern.ch//eos/user/p/pelai/HZa_merged/envelope_dev}
LOG_DEV=${LOG_DEV:-/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/MergedAna/photon_sel_scan/logs/envelope_dev}

# Log dir that mirrors a result dir: EOS_DEV/<rel> -> LOG_DEV/<rel>; any other dir (older AFS
# outputs) keeps its logs next to the results, as before.
dev_logdir() {
    case "$1" in
        "$EOS_DEV"/*) echo "$LOG_DEV/${1#"$EOS_DEV"/}" ;;
        *) echo "$1" ;;
    esac
}

# xrootd URL of a path under EOS_DEV (for condor stage-out).
dev_xrd() {
    case "$1" in
        "$EOS_DEV"/*) echo "$EOS_DEV_XRD/${1#"$EOS_DEV"/}" ;;
        *) return 1 ;;
    esac
}
