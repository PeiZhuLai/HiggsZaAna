#!/usr/bin/env python3
"""Run one Zmmg tag-and-probe job with the current and with the reduced input branches (no Electron_*, HLT_Ele*, MET_*) on the same input file
and compare every output column.  Usage: test_tnp_zmmg_slim.py <job config json> <work dir> [input file index]   (nothing outside <work dir> is written)"""
import json, os, sys, time, subprocess, glob, re
import numpy as np, pyarrow.parquet as pq
cfg, W = sys.argv[1], os.path.abspath(sys.argv[2]); R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.makedirs(W, exist_ok=True)
drop = re.compile(r'^(Electron_|HLT_Ele|MET_|PuppiMET_|PFMET_)'); out = {}
c0 = json.load(open(cfg)); lfn = '/store' + c0['files'][int(sys.argv[3]) if len(sys.argv) > 3 else 0].split('/store', 1)[1]; loc = W + '/in.root'
for s in ('cmsxrootd-site.fnal.gov:1094/', 'eoscms.cern.ch//eos/cms', 'ingrid-se08.cism.ucl.ac.be:1094/', 'xrootd-vanderbilt.sites.opensciencegrid.org:1094/', 'cms-xrd-global.cern.ch/'):
    if os.path.exists(loc): break
    if subprocess.call(['timeout', '900', 'xrdcp', '-s', '-f', 'root://%s%s' % (s, lfn), loc]) and os.path.exists(loc): os.remove(loc)
assert os.path.exists(loc), 'input copy failed'
for v in ('full', 'slim'):
    c = json.loads(json.dumps(c0)); d = W + '/' + v; os.makedirs(d, exist_ok=True)
    c.update(files=[loc], dir=d, output_dir=d, output_name='out', summary_file=d + '/summary.json')
    if v == 'slim':
        c['branches'] = [b for b in c['branches'] if not drop.match(b)]
        if c.get('branch_map'): c['branch_map'] = {k: [x for x in m if x[0][0] != 'Electron'] for k, m in c['branch_map'].items()}
    json.dump(c, open(d + '/cfg.json', 'w')); t = time.time()
    rc = subprocess.call([sys.executable, '-s', '-c', "import json;from higgs_dna.utils.logger_utils import setup_logger;setup_logger('INFO',None);from higgs_dna.analysis import run_analysis;run_analysis(json.load(open('cfg.json')))"], cwd=d, stdout=open(d + '/log', 'w'), stderr=subprocess.STDOUT)
    f = glob.glob(d + '/**/*nominal*.parquet', recursive=True); print(v, 'rc', rc, 'branches', len(c['branches']), 'time %.0f s' % (time.time() - t), f, flush=True)
    if rc or not f: print(open(d + '/log').read()[-1500:]); sys.exit(3)
    out[v] = {x: pq.ParquetFile(x).read() for x in f}
a, b = [list(out[v].values())[0] for v in ('full', 'slim')]
bad = [n for n in a.column_names if n not in b.column_names or not a[n].combine_chunks().equals(b[n].combine_chunks()) and not (str(a[n].type) in ('float', 'double') and np.array_equal(a[n].to_numpy(), b[n].to_numpy(), equal_nan=True))]
sa, sb = [json.load(open(W + '/%s/summary.json' % v)) for v in ('full', 'slim')]
print('input size %.2f GB' % (os.path.getsize(loc) / 1e9), 'rows', a.num_rows, b.num_rows, 'columns', len(a.column_names), len(b.column_names), 'differ', bad, 'sum of weights equal', sa.get('sum_weights') == sb.get('sum_weights'), 'n_events', sa.get('n_events_in') or sa.get('n_events'))
print('RESULT', 'IDENTICAL' if a.num_rows and a.num_rows == b.num_rows and a.column_names == b.column_names and not bad else 'DIFFERENT')
