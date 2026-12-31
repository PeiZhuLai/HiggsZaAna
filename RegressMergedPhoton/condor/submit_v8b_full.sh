#!/bin/bash
# Full skimmed v8b MLNanoAOD production, one year and type per call. File lists: build_full_list.py.
#   bash submit_v8b_full.sh <year> data|mc|higgs [test]     # dry-run; higgs: H -> Zgamma and H -> mumu (build_full_list.py higgs), without the files on tape only
#   APPLY=1 bash submit_v8b_full.sh <year> data|mc [test]
# test: one job of 2 files per sample family (first sample of every primary dataset); the full submission leaves these files out
# 2024 data: the 160 files of submit_v8b_small.sh data2024 are left out (unskimmed, same output directories)
# packtest: the files of `test` again, output in MLNanoAOD_v8b_skimtest/, to compare the EOS pack with the AFS area
# Nothing is read from AFS by the jobs: CMSSW pack and file lists are on EOS (make_full_script.py)
# Output: /eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b/<sample>/ ; logs: condor/stage/v8b_full/<year>_<type>[_test]/logs/
set -euo pipefail
Y=$1; M=$2; T=${3:-}; H=$(dirname "$(readlink -f "$0")"); F=$H/stage/v8b_full; L=/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b_pack/lists; S=$F/${Y}_$M${T:+_$T}
[ -e "$S/submitted" ] && { echo "!! already submitted: $S"; exit 1; }
rm -rf "$S"; mkdir -p "$S/logs" "$S/files"
python3 - "$F" "$S" "$Y" "$M" "$T" <<'P'
import glob, os, sys
F, S, Y, M, T = sys.argv[1:]; O = "/eos/cms/store/group/phys_susy/pelai/HZa_merged/MLNanoAOD_v8b" + "_skimtest" * (T == "packtest"); b = os.path.basename
names = sorted({l.split("\t")[0] for l in open(F + "/datasets" + "_higgs" * (M == "higgs") + ".tsv") if l.split("\t")[1:3] == [Y, M]}); assert names
done = set()
for p in glob.glob(f"{F}/{Y}_{M}_test/files/*") * (not T) + glob.glob(f"{F}/../v8b_data2024/inputs/*") * ((Y, M) == ("2024", "data")): done |= {b(x.strip()) for x in open(p)}
if M == "higgs": done |= {b(x.strip()) for x in open(F + "/higgs_tape_only.txt")}
cfg = "2024" if Y in ("2025", "2026") else Y   # same era and auto:run3_data in the configuration
seen, args, nf = set(), [], 0
for n in names:
    f = open(f"{F}/files/{n}.txt").read().split()
    if T:
        if M == "higgs": f = [x for x in f if b(x) not in done]
        if not f: continue
        fam = n.split("_")[1].rstrip("0123456789") if M == "data" else n
        if fam in seen: continue
        seen.add(fam); f = [f[len(f) // 3], f[2 * len(f) // 3]]
    f = [x for x in f if b(x) not in done]; nf += len(f); k = 2 if T else 8
    open(f"{S}/files/{n}.txt", "w").write("\n".join(f) + "\n")
    args += [f"{b(S)}/{n}.txt:{i + 1}:{k} {n}_{i // k:05d}.root {O}/{n} {M.replace('higgs', 'mc')} {cfg}" for i in range(0, len(f), k)]
open(S + "/args.txt", "w").write("\n".join(args) + "\n")
print(Y, M, T, "samples", len(seen) or len(names), "files", nf, "left out", len(done), "jobs", len(args))
P
X=run_mlnano_full_job.sh; [ "$Y" = 2026 ] && X=run_mlnano_full_job_16.sh   # 2026 files are written with CMSSW_16_0_X
cp -p "$H/$X" "$S/job.sh"   # own copy: jobs read it when they start
cat > "$S/job.jdl" <<J
Universe              = vanilla
Executable            = $S/job.sh
Arguments             = \$(inp) \$(out) \$(dir) \$(mode) \$(year)
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
use_x509userproxy     = true
x509userproxy         = /afs/cern.ch/user/p/pelai/.x509up_pelai
JobBatchName          = "MLPhoton_v8b_${Y}_$M${T:+_$T}"
Log                   = $S/logs/all_jobs.log
Output                = $S/logs/job_\$(Process).out
Error                 = /dev/null
+JobFlavour           = "${FLAVOUR:-tomorrow}"
RequestCpus           = 1
priority              = $([ -n "$T" ] && echo 10 || echo ${PRIO:-1})
RequestMemory         = 3000
RequestDisk           = 4000000
Queue inp,out,dir,mode,year from $S/args.txt
J
[ "${APPLY:-0}" = 1 ] || { echo "dry-run; APPLY=1 to submit"; exit 0; }
rm -rf "$L/$(basename "$S")"; mkdir -p "$L"; cp -r "$S/files" "$L/$(basename "$S")"; diff -r "$S/files" "$L/$(basename "$S")"
# condor takes at most 20000 jobs per submission
split -l 15000 -d -a 1 "$S/args.txt" "$S/args_part"
for p in "$S"/args_part*; do
    sed "s#^Queue .*#Queue inp,out,dir,mode,year from $p#; s#job_\$(Process).out#job_${p: -1}_\$(Process).out#" "$S/job.jdl" > "$S/job${p: -1}.jdl"
    condor_submit "$S/job${p: -1}.jdl" | tail -1; touch "$S/submitted"
done
