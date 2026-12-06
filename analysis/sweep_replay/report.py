"""Generate the reported paired statistics from score.py's verified CSV."""
import csv
import json
from pathlib import Path
from statistics import mean, median

import argparse

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("records", type=Path, help="Directory containing the world/session receipts")
args = parser.parse_args()
root = args.records
with (root/'paired.csv').open() as f:
    rows = list(csv.DictReader(f))
paired = [r for r in rows if r.get('delta')]
def col(key):
    return [float(r[key]) for r in paired]

delta = col('delta')
summary = {'planned_worlds':len(rows), 'paired_worlds':len(paired),
           'higher':sum(x>0 for x in delta), 'equal':delta.count(0), 'lower':sum(x<0 for x in delta)}
if paired:
    summary.update(median_error_change=median(delta), median_estimate_shift=median(col('shift')),
                   pooled_median_error_change=median(col('pooled_delta')),
                   pooled_higher=sum(x>0 for x in col('pooled_delta')))
for arm in (0,3):
    summary[str(arm)] = {
        'valid_sessions':sum(r[f'exit_{arm}']=='0' for r in rows),
        'paired_cycle_mae':mean(col(f'error_{arm}')) if paired else None,
        'paired_probe_mae':mean(col(f'probe_mae_{arm}')) if paired else None,
        'paired_finite':sum(bool(r[f'covered_{arm}']) for r in paired),
        'paired_covered':sum(r[f'covered_{arm}']=='True' for r in paired)}
print(json.dumps(summary,indent=2,allow_nan=False))
