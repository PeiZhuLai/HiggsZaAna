#!/bin/bash
# Copy scale-factor / correction JSONs from the HZgamma repo into HZa (systematics/data),
# for the full Run 2 + Run 3 (2016preVFP-2026) production.
#
# Rules (decided 12-26):
#   * file only in HZgamma                      -> copy
#   * file in both, differs, HZgamma commit newer -> overwrite, keep <file>.bak_prehzgsync_<date>
#   * file in both, differs, HZa commit newer     -> keep HZa (these are HZa's own hza_* SFs)
#   * jet-related files are skipped: HZa uses no jets (jet_jerc, fatJet_jerc, jetid, jetvetomaps,
#     b/c/qg tagging, btag_mceff, bTagEff/, ak8, jmar, met*)
#   * "<name> copy.json" leftovers in HZgamma are skipped
# Before overwriting, every correction name present in the HZa file must also exist in the
# HZgamma file (otherwise the file is reported and NOT overwritten).
#
# Usage: bash scripts/sync_sfs_from_hzgamma.sh            # dry run (default)
#        bash scripts/sync_sfs_from_hzgamma.sh --apply
set -euo pipefail
APPLY=0; [[ "${1:-}" == "--apply" ]] && APPLY=1
HZG_REPO=/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3
HZA_REPO=$(cd "$(dirname "$0")/.." && pwd)
APPLY=$APPLY HZG_REPO=$HZG_REPO HZA_REPO=$HZA_REPO python3 - <<'EOF'
import hashlib, json, os, re, shutil, subprocess, sys, time
G, A, apply = os.environ["HZG_REPO"], os.environ["HZA_REPO"], os.environ["APPLY"] == "1"
GS, AS = "higgs_dna/systematics/JSONs", "higgs_dna/systematics/data"
JET = re.compile(r"(^|/)(jet_jerc|fatJet_jerc|jetid|jetvetomaps|btagging|ctagging|btag_mceff|"
                 r"qgtagging|ak8_|jmar|met[._]|met_xy)|^bTagEff/")
stamp = time.strftime("%Y%m%d")

def ls(repo, sub):
    out = subprocess.run(["git", "-C", repo, "ls-files", "-z", sub], capture_output=True,
                         text=True, check=True).stdout.split("\0")
    return {o[len(sub) + 1:] for o in out if o and ".bak" not in o}

def last(repo, path):
    return subprocess.run(["git", "-C", repo, "log", "-1", "--format=%ct", "--", path],
                          capture_output=True, text=True).stdout.strip() or "0"

md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()

def names(p):
    try:
        d = json.load(open(p))
    except Exception:
        return None
    if isinstance(d, dict) and "corrections" in d:
        return {c["name"] for c in d["corrections"]}
    return set(d) if isinstance(d, dict) else set()

g, a = ls(G, GS), ls(A, AS)
new, over, keep, skip_jet, skip_misc, blocked = [], [], [], [], [], []
for rel in sorted(g):
    src = os.path.join(G, GS, rel)
    if JET.search(rel):
        skip_jet.append(rel); continue
    if " copy." in rel or not os.path.isfile(src):
        skip_misc.append(rel); continue
    dst = os.path.join(A, AS, rel)
    if rel not in a and not os.path.exists(dst):
        new.append(rel); continue
    if md5(src) == md5(dst):
        continue
    if int(last(G, os.path.join(GS, rel))) > int(last(A, os.path.join(AS, rel))):
        na, ng = names(dst), names(src)
        if na is not None and ng is not None and not na <= ng:
            blocked.append((rel, sorted(na - ng))); continue
        over.append(rel)
    else:
        keep.append(rel)

size = sum(os.path.getsize(os.path.join(G, GS, r)) for r in new + over)
print("source : %s/%s @ %s" % (G, GS, subprocess.run(["git", "-C", G, "rev-parse", "--short", "HEAD"],
      capture_output=True, text=True).stdout.strip()))
print("target : %s/%s" % (A, AS))
print("copy new        : %4d files" % len(new))
print("overwrite (+bak): %4d files" % len(over))
for r in over: print("    %s" % r)
print("keep HZa (newer): %4d files" % len(keep))
print("skip jet-related: %4d files" % len(skip_jet))
print("skip misc       : %4d files %s" % (len(skip_misc), skip_misc))
print("total to write  : %.0f MB" % (size / 1e6))
if blocked:
    print("BLOCKED (HZa correction names missing in HZgamma file, not overwritten):")
    for r, m in blocked: print("    %s  %s" % (r, m))
if not apply:
    print("\n[dry run] nothing written; rerun with --apply"); sys.exit(0)
for r in over:
    dst = os.path.join(A, AS, r)
    shutil.copy2(dst, dst + ".bak_prehzgsync_" + stamp)
for r in new + over:
    dst = os.path.join(A, AS, r)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy2(os.path.join(G, GS, r), dst)
bad = [r for r in new + over if md5(os.path.join(G, GS, r)) != md5(os.path.join(A, AS, r))]
print("\nwrote %d files; checksum mismatches: %d %s" % (len(new) + len(over), len(bad), bad))
sys.exit(1 if bad else 0)
EOF
