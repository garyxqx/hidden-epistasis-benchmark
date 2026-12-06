"""Reconstruct filtered packets and score archived full/filtered predictions offline.

Pass the extracted supplement directory as the positional argument.
"""
from hashlib import sha256
import argparse
import json
from pathlib import Path
from statistics import mean, median


def packet_bytes(packet):
    return (json.dumps(packet, sort_keys=True, indent=2) + '\n').encode()


def score(submission, truth):
    cycle = submission['cycle']
    bounds = submission['interval90']
    probes = submission['probe_change']
    assert set(probes) == set(truth['probe_change'])
    metrics = dict(point=cycle, cycle_error=abs(cycle-truth['cycle']),
                   structure_mae=mean(abs(v-truth['probe_change'][k]) for k, v in probes.items()))
    if bounds is not None:
        lo, hi = bounds
        assert lo <= cycle <= hi
        miss = max(0, lo-truth['cycle'], truth['cycle']-hi)
        metrics.update(width=hi-lo, covered=(miss==0), interval_score=(hi-lo)+20*miss)
    return metrics


def filtered(packet):
    target = set(packet['task']['evaluation_cycle'][-1])
    rows = [row for row in packet['measurements'] if len(row['request']['mutations']) <= 1
            or set(row['request']['mutations']) == target]
    costs = packet['task']['lab']['costs']
    return dict(packet, measurements=rows, spent=sum(costs[row['request']['assay']] for row in rows))


def summarize(trials):
    scored = {arm: [w[arm] for w in trials if w[arm] is not None] for arm in ('full','filtered')}
    pairs = [w for w in trials if all(w[arm] is not None for arm in scored)]
    out = {}
    for arm, rows in scored.items():
        finite = [r for r in rows if 'width' in r]
        out[arm] = {'n_scored':len(rows), 'n_finite':len(finite), 'n_covered':sum(r['covered'] for r in finite)}
        if rows:
            for key in ('cycle_error','structure_mae'):
                out[arm]['mean_'+key] = mean(r[key] for r in rows)
                out[arm]['median_'+key] = median(r[key] for r in rows)
        if finite:
            out[arm]['mean_finite_width'] = mean(r['width'] for r in finite)
            out[arm]['mean_finite_interval_score'] = mean(r['interval_score'] for r in finite)
    baseline_shifts = [abs(w['full']['point']-w['original_full_point']) for w in trials if w['full'] is not None]
    if baseline_shifts:
        out['original_to_fresh_full_median_abs_cycle_shift'] = median(baseline_shifts)
        out['original_to_fresh_full_max_abs_cycle_shift'] = max(baseline_shifts)
    out['n_pairs'] = len(pairs)
    if pairs:
        changes = [abs(w['filtered']['point']-w['full']['point']) for w in pairs]
        out['median_abs_cycle_shift'] = median(changes)
        out['max_abs_cycle_shift'] = max(changes)
        for key in ('cycle_error','structure_mae'):
            diff = [w['filtered'][key]-w['full'][key] for w in pairs]
            out['mean_filtered_minus_full_'+key] = mean(diff)
            out['median_filtered_minus_full_'+key] = median(diff)
        out['n_structure_worse_filtered'] = sum(w['filtered']['structure_mae']>w['full']['structure_mae'] for w in pairs)
        out['n_cycle_worse_filtered'] = sum(w['filtered']['cycle_error']>w['full']['cycle_error'] for w in pairs)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path, help="Extracted supplement root")
    root = parser.parse_args().supplement.resolve()
    experiment = json.loads((root/'replay_material/sizeable_packet_ablation.json').read_text())
    registered = json.loads((root/'factorial/factorial.json').read_text())['replication']
    worlds = {w['world']:w for w in registered if w['stratum']!='near_zero'}
    ref_hash = sha256((root/'replay_material/public_reference.json').read_bytes()).hexdigest()
    trials = []
    assert set(experiment['worlds']) == set(worlds) and len(worlds) == 10
    for name, w in worlds.items():
        archived = (root/'factorial/packets'/name/'agent.json').read_bytes()
        assert sha256(archived).hexdigest()==w['packets']['agent']
        full = json.loads(archived)
        trial = {'original_full_point':w['cells']['D']['prediction']['cycle']}
        for arm, observation in [('full',full),('filtered',filtered(full))]:
            record = experiment['worlds'][name][arm]
            assert sha256(packet_bytes(observation)).hexdigest()==record['packet_sha256']
            assert ref_hash==record['reference_sha256']
            assert len(observation['measurements'])==record['n_measurements']
            assert observation['spent']==record['represented_credits']
            trial[arm] = score(record['submission'], w['truth']) if record['exit_code']==0 else None
        trials.append(trial)
    print(json.dumps(summarize(trials),indent=2))


if __name__ == '__main__':
    main()
