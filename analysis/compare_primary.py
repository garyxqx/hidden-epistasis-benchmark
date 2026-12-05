"""Compare the archived and refitted values of the prespecified primary contrast."""
import argparse
import json
from pathlib import Path
from statistics import mean, median


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refits", type=Path)
    args = parser.parse_args()
    reports = [json.loads(line) for line in args.refits.read_text().splitlines()]
    assert len(reports) == len({row["packet"] for row in reports}) == 208
    contrasts = {"archive": {}, "refit": {}}
    targets = {}
    for row in reports:
        packet = Path(row["packet"])
        if packet.name not in {"strength-3_doubles-4.json","strength-0_doubles-4.json"}:
            continue
        truth = json.loads((packet.parent/"evaluator"/packet.name).read_text())["cycle"]
        task = json.loads(packet.with_suffix(".fit.json").read_text())
        world = task["world"]
        targets[world] = truth
        for label,fit in (("archive",task["fits"]),("refit",row["fits"])):
            value = fit["pooled"]["point"]["cycle"]
            contrasts[label].setdefault(world,{})[packet.name] = abs(value-truth)
    report = {}
    for label, cohort in contrasts.items():
        assert len(cohort) == 16
        differences = {world: values["strength-3_doubles-4.json"] - values["strength-0_doubles-4.json"]
                       for world,values in sorted(cohort.items())}
        report[label] = {"mean":mean(differences.values()),"median":median(differences.values()),
                         "n_positive":sum(v>0 for v in differences.values()),
                         "leave_one_pair_out": {
                             prefix: median(v for w,v in differences.items() if w.split("-")[0]!=prefix)
                             for prefix in sorted({w.split("-")[0] for w in differences})},
                         "worlds":differences}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
