"""run_mlnano_full_job.sh = run_mlnano_skim_job.sh without AFS: CMSSW area, scripts and file lists come from EOS (16 copies of the pack).
Input argument: <year>_<type>/<sample>.txt:<first line>:<number of lines>. One short log file per job."""
import os
H = os.path.dirname(os.path.abspath(__file__)); s = open(H + "/run_mlnano_skim_job.sh").read()
R = [('set -e\n', 'set -e\nexec 2>&1   # one log file per job; the jdl drops stderr\n'),
     ('INPUT_ARG="$1"\n', r'''export HOME=$PWD
PACK=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b_pack
fetch () { local i; for i in 1 2 3 4 5; do xrdcp -f -s "root://eoscms.cern.ch/$1" "$2" && return 0; sleep $((i * 20)); done; echo "ERROR: cannot fetch $1"; return 1; }
fetch "$PACK/v2/cmssw_$((RANDOM % 16)).tar.gz" "$PWD/cmssw.tar.gz"
# $1 is <list on EOS>:<first line>:<number of lines>
IFS=: read -r LIST FIRST NUM <<< "$1"
fetch "$PACK/lists/$LIST" "$PWD/list.txt"
INPUT_ARG=$PWD/input_files.txt
sed -n "${FIRST},$((FIRST+NUM-1))p" "$PWD/list.txt" | sed "s#^/store#root://cms-xrd-global.cern.ch//store#" > "$INPUT_ARG"
[ -s "$INPUT_ARG" ] || { echo "ERROR: no input files from $1"; exit 1; }
'''),
     ('cd /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/CMSSW_15_0_14/src\n', r'''TOP=$PWD
scram project CMSSW CMSSW_15_0_14 > /dev/null
tar xzf cmssw.tar.gz -C CMSSW_15_0_14
(cd CMSSW_15_0_14 && md5sum -c --quiet pack.md5) || { echo "ERROR: bad CMSSW pack"; exit 1; }
cd CMSSW_15_0_14/src
'''),
     ('COUNTS=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/RegressMergedPhoton/condor/add_skim_counts.py\n', 'COUNTS=${CMSSW_BASE}/add_skim_counts.py\n'),
     ('WORKDIR="${TMPDIR:-/tmp/$USER}/mlnano_$$"', 'WORKDIR="$TOP/mlnano_$$"; trap \'cd "$TOP"; rm -rf "$WORKDIR" CMSSW_15_0_14 cmssw.tar.gz list.txt input_files.txt .cmsenv* .subversion\' EXIT'),
     ('            year="${YEAR}" && python3', '            year="${YEAR}" > cmsrun.log 2>&1 && python3'),
     ('        echo "WARN: cmsRun attempt', '        grep -v "Begin processing" cmsrun.log | grep -vE "^\\s*$|^#" | tail -25 | cut -c1-300\n        echo "WARN: cmsRun attempt')]
# Copy every output as soon as it is ready, and skip files that an earlier try of the job has stored: a job that is stopped keeps its finished files
i = s.index("# Copy each per-URL output to EOS"); j = s.index("cd /\nrm -rf"); s = s[:i] + 'echo "==== done all UUID outputs to ${OUTPUT_DIR}/ ===="\n\n' + s[j:]
R += [('i=0; nok=0; nfail=0; FAILED_URLS=""\n', r'''EOS=root://eoscms.cern.ch
store () {   # copy under a temporary name, then rename, so that a partial file never has the final name
    local n; for n in 1 2 3 4; do
        xrdcp -f -s "$1" "$EOS/${OUTPUT_DIR}/.part_$1" && xrdfs "$EOS" mv "${OUTPUT_DIR}/.part_$1" "${OUTPUT_DIR}/$1" && { echo "copied: ${OUTPUT_DIR}/$1 ($(stat -c%s "$1") bytes)"; rm -f "$1"; return 0; }
        xrdfs "$EOS" rm "${OUTPUT_DIR}/$1" 2>/dev/null; sleep $((n * 30))
    done; echo "ERROR: copy failed: $1"; return 1; }
xrdfs "$EOS" mkdir -p "${OUTPUT_DIR}"
i=0; nok=0; nfail=0; FAILED_URLS=""
'''),
      ('    echo "---- cmsRun $i: ${url} -> ${sub_out}"\n', '''    if [ -z "${MAXEVENTS}" ] && xrdfs "$EOS" stat "${OUTPUT_DIR}/${sub_out}" > /dev/null 2>&1; then echo "---- $i: stored before: ${sub_out}"; nok=$((nok+1)); continue; fi
    echo "---- cmsRun $i: ${url} -> ${sub_out}"
'''),
      ('            ok=1; break\n', '            store "$(ls ${sub_out%.root}*.root)" && ok=1; break\n')]
for a, b in R:
    assert s.count(a) == 1, a; s = s.replace(a, b)
assert "/afs/" not in s, [l for l in s.splitlines() if "/afs/" in l]
open(H + "/run_mlnano_full_job.sh", "w").write(s); os.chmod(H + "/run_mlnano_full_job.sh", 0o755)
