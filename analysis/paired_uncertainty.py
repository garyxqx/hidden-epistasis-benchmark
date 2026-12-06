"""Recompute descriptive paired intervals and leave-one-pair-out checks from the extracted supplement."""
from collections import defaultdict
from itertools import chain, product
import argparse
import json
from pathlib import Path
from statistics import mean, median, quantiles




def read(path):
    return json.loads((ROOT / path).read_bytes())


def interval_score(bounds, truth):
    lower, upper = bounds
    assert lower <= upper
    return upper - lower + 20 * max(lower - truth, truth - upper, 0)


def summarize(blocks, statistic):
    """Enumerate ordered bootstrap resamples of whole pairs, each with its original worlds."""
    values = list(blocks.values())
    draws = (statistic(chain.from_iterable(draw))
             for draw in product(values, repeat=len(values)))
    percentiles = quantiles(draws, n=1000, method="inclusive")
    return {
        "estimate": statistic(chain.from_iterable(values)),
        "bootstrap_95_percent": [percentiles[24], percentiles[974]],
        "leave_one_pair_out": {
            pair: statistic(chain.from_iterable(values for key, values in blocks.items() if key != pair))
            for pair in blocks
        },
    }


def crossed_scores():
    contrasts = {name: defaultdict(list) for name in ("fixed", "agent", "interaction")}
    for row in read("factorial/factorial.json")["replication"]:
        if row["stratum"] != "sizeable":
            continue
        scores = {cell: interval_score(result["prediction"]["interval90"], row["truth"]["cycle"])
                  for cell, result in row["cells"].items()}
        fixed = scores["B"] - scores["A"]
        agent = scores["D"] - scores["C"]
        pair = row["pair"]
        for name, difference in (("fixed", fixed), ("agent", agent), ("interaction", agent - fixed)):
            contrasts[name][pair].append(difference)
    assert [len(block) for block in contrasts["fixed"].values()] == [2] * 5
    return {name: summarize(groups, mean) for name, groups in contrasts.items()}


def composition_scores():
    groups = defaultdict(list)
    for row in read("composition_stress/scoring_inputs.json").values():
        fits = row["arms"]["offcycle"]["fits"]
        if fits["independent"]["finite"] and fits["pooled"]["finite"]:
            offsets = interval_score(fits["independent"]["bounds"], row["cycle"])
            pooled = interval_score(fits["pooled"]["bounds"], row["cycle"])
            groups[row["pair_index"]].append(offsets - pooled)
    assert len(groups) == 4 and sum(map(len, groups.values())) == 12
    return summarize(groups, mean)["leave_one_pair_out"]


def sweep_primary():
    groups = defaultdict(list)
    directory = ROOT / "research_workflow/factorial/coupling_sweep"
    for world in sorted(directory.glob("validation_*_truth_checked")):
        errors = {}
        truths = []
        for strength in (0, 3):
            stem = f"strength-{strength}_doubles-4"
            truth = read(world / "evaluator" / (stem + ".json"))["cycle"]
            fit = read(world / (stem + ".fit.json"))
            truths.append(truth)
            errors[strength] = abs(fit["fits"]["pooled"]["point"]["cycle"] - truth)
        assert abs(truths[0] - truths[1]) < 1e-9
        groups[fit["world"].split("-")[0]].append(errors[3] - errors[0])
    assert [len(block) for block in groups.values()] == [4] * 4
    report = summarize(groups, median)
    report["positive_worlds"] = sum(delta > 0 for block in groups.values() for delta in block)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path, help="Extracted supplement root")
    ROOT = parser.parse_args().supplement.resolve()
    print(json.dumps({"crossed_interval_score": crossed_scores(),
                      "scripted_offsets_minus_pooled_leave_one_pair_out": composition_scores(),
                      "sweep_primary_median": sweep_primary()}, indent=2))
