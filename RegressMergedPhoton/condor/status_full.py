#!/usr/bin/env python3
"""Progress of the full v8b MLNanoAOD production: python3 status_full.py
Jobs and files from the job logs, queue state and jobs that run but use no CPU (> 1 h, < 5%) from condor."""
import collections, glob, os, re, subprocess, time
H = os.path.dirname(os.path.abspath(__file__)) + "/stage/"
q = collections.defaultdict(collections.Counter); hung = []
r = subprocess.run(["condor_q", "-af:j", "JobBatchName", "JobStatus", "JobCurrentStartDate", "RemoteUserCpu", "RemoteSysCpu"], capture_output=True, text=True)
assert r.returncode == 0, r.stderr
for l in r.stdout.splitlines():
    j, b, s, t, u, y = l.split()
    if not b.startswith("MLPhoton_v8b_"): continue
    q[b[13:]][s] += 1
    if s == "2" and t.isdigit():
        w = time.time() - int(t); c = sum(float(x) for x in (u, y) if x != "undefined")
        if w > 3600 and c < .05 * w: hung.append((j, b[13:], round(w / 3600, 1), round(c)))
print(time.strftime("%H:%M"), "%-24s %7s %7s %7s %6s %6s %5s %6s %6s" % ("batch", "jobs", "done", "files", "failed", "idle", "run", "held", "nolog"))
T = collections.Counter()
for d in sorted(glob.glob(H + "v8b_full/20*") + [H + x for x in ("v8b_2024_dy", "v8b_sigrun2", "v8b_sig2223", "v8b_data2024")]):
    if not os.path.exists(d + "/submitted"): continue
    n = sum(1 for _ in open(d + "/args.txt")); k = os.path.basename(d); k = k[4:] if k.startswith("v8b_") else k; ok = bad = done = 0
    for f in glob.glob(d + "/logs/*.out"):
        with open(f, "rb") as h:
            h.seek(max(0, os.path.getsize(f) - 6000)); m = re.findall(rb"cmsRun summary: ok=(\d+) fail=(\d+)", h.read())
        if m: done += 1; ok += int(m[-1][0]); bad += int(m[-1][1])
    c = q.get(k, {}); lost = n - done - sum(c.values()) if c or done else n
    print("      %-24s %7d %7d %7d %6d %6d %5d %6d %6d" % (k, n, done, ok, bad, c.get("1", 0), c.get("2", 0), c.get("5", 0), lost)); T.update(jobs=n, done=done, ok=ok, bad=bad, run=c.get("2", 0), held=c.get("5", 0))
print("total", dict(T)); print("running without CPU:", len(hung), hung[:15])
