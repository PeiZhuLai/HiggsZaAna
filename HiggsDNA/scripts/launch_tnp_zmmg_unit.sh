#!/usr/bin/env bash
# Runs run_tnp_zmmg_fullrun2run3.sh inside a systemd user unit (survives logout) and keeps the Kerberos/AFS
# credentials alive. Usage: systemd-run --user --collect --unit=NAME bash launch_tnp_zmmg_unit.sh <data|mc> <run2|run3>
T=$1; R=$2
D=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna_fullrun2run3/HiggsDNA
L=$D/scripts/logs_tnp_zmmg_20261226
export PATH=/eos/home-p/pelai/App/Conda/.conda/envs/hza_ana/bin:/usr/bin:/bin:/usr/sbin
export X509_USER_PROXY=/afs/cern.ch/user/p/pelai/x509up_u175325
( while sleep 14400; do kinit -R && aklog; echo "$(date) renew rc=$?" >> "$L/renew_${T}_$R.log"; done ) &
RENEW=$!
bash "$D/scripts/run_tnp_zmmg_fullrun2run3.sh" "$T" "$R" full --go > "$L/full_${T}_$R.log" 2>&1
echo "EXIT $?" >> "$L/full_${T}_$R.log"
kill $RENEW
