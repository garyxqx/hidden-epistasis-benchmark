"""Independently check all frozen pairs; --results checks terminal submissions against paired.csv."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path




def load(path):
    return json.loads(path.read_bytes())


def check_world(world, settings, scores):
    folder = SWEEP / f"validation_{world}_truth_checked"
    manifest = load(folder / "manifest.json")
    target = set(settings["pair"].split("+"))
    pair = []
    points = []
    pooled_errors = []
    for strength in (0, 3):
        entry, = [r for r in manifest if r["strength_kbt"] == strength and r["offcycle_credits"] == 24]
        path = folder / entry["packet"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == entry["sha256"]
        packet = load(path)
        assert packet["protocol"] == "factorial-replay-v1"
        task = packet["task"]
        assert set(task["evaluation_cycle"][-1]) == target
        requests = [r["request"] for r in packet["measurements"]]
        costs = task["lab"]["costs"]
        assert sum(costs[r["assay"]] for r in requests) == packet["spent"] == packet["budget"] == 70
        truth = load(folder / "evaluator" / path.name)
        assert math.isclose(truth["cycle"], settings["cycle"], abs_tol=1e-10)
        pair.append((packet, truth, requests))
        if scores is None:
            continue
        record = ROOT / world / path.stem
        assert (record / "packet.sha256").read_text().strip() == digest
        exit_code = int((record / "exit_code").read_text())
        assert exit_code == int(scores[f"exit_{strength}"])
        fit = load(path.with_suffix(".fit.json"))
        assert fit["sha256"] == digest
        pooled_error = abs(fit["fits"]["pooled"]["point"]["cycle"] - truth["cycle"])
        pooled_errors.append(pooled_error)
        assert math.isclose(pooled_error, float(scores[f"pooled_error_{strength}"]), abs_tol=1e-12)
        if exit_code:
            points.append(None)
            continue
        submission = load(record / "submission.json")
        points.append(submission["cycle"])
        expected = set(truth["probe_change"])
        assert expected == set(submission["probe_change"]) == {r["id"] for r in task["held_out_cases"]}
        assert set(submission) == {"cycle","interval90","diagnostic","probe_change"}
        assert isinstance(submission["diagnostic"], str)
        interval = submission["interval90"]
        covered = ""
        if interval is not None:
            assert len(interval) == 2 and all(math.isfinite(v) for v in interval)
            assert interval[0] <= points[-1] <= interval[1]
            covered = str(interval[0] <= truth["cycle"] <= interval[1])
        assert scores[f"covered_{strength}"] == covered
        distances = [abs(submission["probe_change"][k] - truth["probe_change"][k]) for k in expected]
        expected_scores = {"cycle":points[-1], "error":abs(points[-1] - truth["cycle"]),
                           "probe_mae":math.fsum(distances)/len(distances)}
        for name, value in expected_scores.items():
            assert math.isfinite(value) and math.isclose(value, float(scores[f"{name}_{strength}"]), abs_tol=1e-12)

    (left, lo_truth, requests0), (right, hi_truth, requests3) = pair
    assert requests0 == requests3
    assert lo_truth["cycle"] == hi_truth["cycle"]
    assert {k:v for k,v in left.items() if k != "measurements"} == {k:v for k,v in right.items() if k != "measurements"}
    changed = Counter()
    for lo, hi in zip(left["measurements"], right["measurements"], strict=True):
        if lo != hi:
            genotype = tuple(lo["request"]["mutations"])
            assert len(genotype) == 2 and set(genotype) != target
            changed[genotype] += 1
    assert sorted(changed.values()) == [6]*4
    if scores is not None:
        assert math.isclose(float(scores["truth"]), lo_truth["cycle"], abs_tol=1e-12)
        assert math.isclose(pooled_errors[1]-pooled_errors[0], float(scores["pooled_delta"]), abs_tol=1e-12)
        if None in points:
            assert not scores.get("delta") and not scores.get("shift")
        else:
            delta = abs(points[1]-lo_truth["cycle"]) - abs(points[0]-lo_truth["cycle"])
            assert math.isclose(delta,float(scores["delta"]),abs_tol=1e-12)
            assert math.isclose(abs(points[1]-points[0]),float(scores["shift"]),abs_tol=1e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", action="store_true")
    parser.add_argument("records", type=Path)
    parser.add_argument("sweep", type=Path)
    args = parser.parse_args()
    ROOT, SWEEP = args.records, args.sweep
    cohort = load(SWEEP / "validation_manifest.json")
    assert len(cohort) == 16 and len({s["pair"] for s in cohort.values()}) == 4
    rows = {}
    if args.results:
        with (ROOT / "paired.csv").open() as f:
            data = list(csv.DictReader(f))
        rows = {r["world"]:r for r in data}
        assert len(data) == len(rows) and set(rows) == set(cohort)
    for world, settings in cohort.items():
        check_world(world, settings, rows.get(world))
    print("Verified 16 registered pairs and 32 frozen inputs." + (" Verified all scored outputs." if args.results else ""))
