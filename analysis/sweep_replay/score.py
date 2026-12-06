"""Score blinded submissions against evaluator-only files after replay."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean, median

import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("records", type=Path, help="Directory containing the world/session receipts")
parser.add_argument("sweep", type=Path, help="Frozen coupling_sweep directory")
args = parser.parse_args()
root = args.records
sweep = args.sweep
rows = []
for folder in sorted(sweep.glob('validation_C*_truth_checked')):
    world = folder.name.split('_')[1]
    row = {'world':world}
    for strength in (0,3):
        stem = f'strength-{strength}_doubles-4'
        packet = folder/(stem+'.json')
        run = root/world/stem
        sha = hashlib.sha256(packet.read_bytes()).hexdigest()
        assert sha == (run/'packet.sha256').read_text().strip()
        code = int((run/'exit_code').read_text())
        row[f'exit_{strength}'] = code
        truth = json.loads((folder/'evaluator'/(stem+'.json')).read_text())
        assert row.setdefault('truth',truth['cycle']) == truth['cycle']
        fit = json.loads((folder/(stem+'.fit.json')).read_text())
        assert fit['sha256']==sha
        row[f'pooled_error_{strength}']=abs(fit['fits']['pooled']['point']['cycle']-truth['cycle'])
        if code: continue
        pred = json.loads((run/'submission.json').read_text())
        row[f'cycle_{strength}']=pred['cycle']
        row[f'error_{strength}']=abs(pred['cycle']-truth['cycle'])
        row[f'probe_mae_{strength}']=mean(abs(v-pred['probe_change'][k]) for k,v in truth['probe_change'].items())
        interval=pred['interval90']
        row[f'covered_{strength}']=None if interval is None else interval[0]<=truth['cycle']<=interval[1]
    row['pooled_delta']=row['pooled_error_3']-row['pooled_error_0']
    if not (row['exit_0'] or row['exit_3']):
        row['delta']=row['error_3']-row['error_0']
        row['shift']=abs(row['cycle_3']-row['cycle_0'])
    rows.append(row)
assert len(rows)==16
with (root/'paired.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r))); w.writeheader(); w.writerows(rows)
paired=[r for r in rows if 'delta' in r]
if paired:
    print('pairs, median delta, worse/equal/better, median shift, pooled median delta',
          len(paired), median(r['delta'] for r in paired),
          [sum((r['delta']>0)-(r['delta']<0)==sign for r in paired) for sign in (1,0,-1)],
          median(r['shift'] for r in paired),median(r['pooled_delta'] for r in paired))
