#!/usr/bin/env bash
# HiggsDNA production of the resolved analysis, 2022-2024, shared by NPS-25-014 and the full Run 2 + Run 3 analysis:
# m_llyy 90-200 GeV, complete 2024 MC (the split for 2025/2026 and the Z refit are p2root steps).
# Everything goes to new directories; the current production is not touched.
# Usage: submit_resolved_2224.sh <sig|bkg|dyg|bkg24x|data> <smoke|full> [--go]     (default: dry run)
# Output: /eos/cms/store/group/phys_susy/pelai/HZa/parquet_DNA_resolved_2224[_smoke]/<Sig_MC|Bkg_MC|Bkg_MC_DYG|Bkg_MC_extra2024|Data>
# Driver log: HiggsDNA/signal_rerun_logs/resolved_2224/<unit>_<mode>_driver.log ; condor logs: HiggsDNA/eos_logs
set -eo pipefail
U=$1; MODE=$2; GO=0; [ "${3:-}" = --go ] && GO=1
H=$(cd "$(dirname "$0")/.." && pwd); [[ "$H" == */HiggsZaAna_fullrun2run3/HiggsDNA ]] || { echo "wrong worktree $H"; exit 1; }
B=/eos/cms/store/group/phys_susy/pelai/HZa/parquet_DNA_resolved_2224
ALL=2022preEE,2022postEE,2023preBPix,2023postBPix,2024
case "$U" in
  sig)    S=run_ana_signal.sh; L=$(printf 'mA_M%s,' 1 2 3 4 5 6 7 8 9 10 15 20 25 30); L=${L%,}; Y=$ALL; D=Sig_MC ;;
  bkg)    S=run_ana_bkgmc.sh;  L=DYJetsToLL,DYJetsTo2E,DYJetsTo2Mu,DYJetsTo2Tau; Y=$ALL; D=Bkg_MC ;;
  dyg)    S=run_ana_bkgmc.sh;  L=DYGto2LG_MLL50; Y=$ALL; D=Bkg_MC_DYG ;;   # MLL-4to50 is not produced: the analysis requires m_ll > 50 GeV
  bkg24x) S=run_ana_bkgmc.sh;  L=TTG,TTGG_Run3,TTto2L2Nu,ZGG; Y=2024; D=Bkg_MC_extra2024 ;;
  data)   S=run_ana_data.sh;   L=Data; Y=$ALL; D=Data ;;
  *) echo "unit: sig|bkg|dyg|bkg24x|data"; exit 1 ;;
esac
# The smoke test takes one job per sample and era of a few samples (two mass points for the signal)
[[ "$MODE" == smoke* ]] && [ "$U" = sig ] && L=mA_M1,mA_M30
# DYJetsToLL with its 2022 ext1 samples is only in the catalog hza_fullrun2run3.json
CFG=""
# The signal is read completely (all steps of the signal cutflow and its efficiencies refer to all events); data and backgrounds are skimmed
SKIM=1; [ "$U" = sig ] && SKIM=0
case "$MODE" in smoke*) SHORT=1; B=${B}_$MODE ;; full) SHORT=0 ;; *) echo "mode: smoke*|full"; exit 1 ;; esac
P=/afs/cern.ch/user/p/pelai/x509up_u$(id -u); left=$(voms-proxy-info -file "$P" -timeleft)
[ "$left" -gt 172800 ] || { echo "proxy has ${left}s left (< 2 days)"; exit 2; }
N=hza-r2224-$U-$MODE; LOG=$H/signal_rerun_logs/resolved_2224; OUT=$B/$D
echo "unit $N | $S | $L | $Y | out $OUT | FPO=1, 3000 MB, SKIM=$SKIM, SHORT=$SHORT | log $LOG/${U}_${MODE}_driver.log | proxy ${left}s"
[ "$GO" -eq 1 ] || { echo "DRY-RUN"; exit 0; }
systemctl --user is-active "$N" >/dev/null 2>&1 && { echo "$N already running"; exit 3; }
[ -e "$OUT/analysis_manager.pkl" ] && { echo "$OUT already has a production; not touching it"; exit 4; }
mkdir -p "$LOG" "$OUT"
if [ "$U" = bkg ]; then
  CFG=signal_rerun_logs/resolved_2224/za_bkgmc_run3_ext1.json   # relative to HiggsDNA, as run_analysis.py expects
  sed 's#metadata/samples/zgamma_tutorial.json#metadata/samples/hza_fullrun2run3.json#' "$H/metadata/za_bkgmc_run3.json" > "$H/$CFG"
  grep -q hza_fullrun2run3.json "$H/$CFG" || { echo "catalog not replaced"; exit 5; }
fi; cp "$P" "$H/x509up_u$(id -u)"; chmod 600 "$H/x509up_u$(id -u)"
R=$LOG/${U}_${MODE}_runner.sh
cat > "$R" <<EOF
source /eos/home-p/pelai/App/Anaconda/Miniconda/Install/miniconda3/etc/profile.d/conda.sh
conda activate /eos/home-p/pelai/App/Conda/.conda/envs/hza_ana
cd $H
export PYTHONPATH=$H X509_USER_PROXY=$H/x509up_u$(id -u) HZA_STAGE_INPUTS=1 HIGGSDNA_CONDOR_REQ_MEMORY=3000
export HZA_SKIM_RESOLVED=$SKIM   # 1: read only events with at least two electrons or two muons; same events and cutflow (higgs_dna/analysis.py)
export HZA_BMODE_PACK=root://eoscms.cern.ch//eos/cms/store/group/phys_susy/pelai/App/hza_ana_pack.tar.gz
${CFG:+CONFIG=$CFG} OUTDIR=$OUT SAMPLE_LIST=$L YEARS=$Y FPO=1 CONDOR_REQ_MEMORY=3000 SHORT=$SHORT CLEAN_ANALYSIS_STATE=1 UNRETIRE_JOBS=1 \\
  MERGE_OUTPUTS=1 RECONFIGURE_JOBS=0 CONDOR_SUBMIT_CHUNK_SIZE=500 N_CORES=4 bash scripts/$S
rc=\$?; echo "[\$(date '+%F %T')] driver exit=\$rc"
EOF
systemd-run --user --unit="$N" --collect /bin/bash -c "exec /bin/bash $R >> $LOG/${U}_${MODE}_driver.log 2>&1"
sleep 2; systemctl --user is-active "$N"
