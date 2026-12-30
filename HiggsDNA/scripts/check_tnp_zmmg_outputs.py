"""Reconcile the Zmmg production: every catalog sample x year present, every job successful, chunk rows == summary ==
merged rows, merged newer than all chunks, no duplicated events in data. Usage: check_tnp_zmmg_outputs.py {data,mc} {run2,run3}"""
import glob, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import pyarrow.parquet as pq

kind, run = sys.argv[1:3]
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
base = "/eos/cms/store/group/phys_susy/pelai/HZa/parquet_tnp_zmmg_fullrun2run3/%s/%s/" % (kind, run)
cfg = json.load(open("%s/metadata/za_%s_tnp_zmmg_fullrun2run3_%s.json" % (here, kind, run)))["samples"]
catalog = json.load(open(os.path.join(here, cfg["catalog"])))
bad = 0
for s in cfg["sample_list"]:
    for y in cfg["years"]:
        if y not in catalog[s]["files"]:
            print("%-28s %-12s not in the catalog" % (s, y)); continue
        d = "%s%s_%s/" % (base, s, y)
        jobs = glob.glob(d + "job_*/")
        chunks = glob.glob(d + "job_*/*_nominal.parquet")
        merged = d + "merged_nominal.parquet"
        with ThreadPoolExecutor(6) as ex:
            summ = [x for x in ex.map(lambda j: next((json.load(open(f)) for f in glob.glob(j + "*summary*.json")), None), jobs) if x]
            rows = sum(ex.map(lambda f: pq.ParquetFile(f).metadata.num_rows, chunks))
            late = max(ex.map(os.path.getmtime, chunks), default = 0)
        n_sel = sum(x["n_events_selected"].get("nominal", 0) for x in summ)
        ok, n_mrg, dup = os.path.exists(merged), None, 0
        if ok:
            n_mrg = pq.ParquetFile(merged).metadata.num_rows
            if kind == "data":
                dup = int(pq.read_table(merged, columns = ["run", "luminosityBlock", "event"]).to_pandas().duplicated().sum())
            ok = rows == n_sel == n_mrg and rows > 0 and dup == 0 and os.path.getmtime(merged) >= late
        ok = ok and len(jobs) > 0 and len(summ) == len(jobs) and all(x["successful"] for x in summ)
        bad += not ok
        print("%-28s %-12s jobs %d/%d chunks %d summary %d merged %s dup %d %s" % (s, y, len(summ), len(jobs), rows, n_sel, n_mrg, dup, "OK" if ok else "FAIL"), flush = True)
print("ALL_OK" if bad == 0 else "FAILED %d" % bad)
