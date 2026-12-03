"""Recompute manuscript contrasts from the extracted anonymous supplement."""
import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def read(directory, name):
    with (directory / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def replication_effects(rows):
    """Compute finite-window structural contrasts using whole trajectories."""
    effects = {}
    genotypes = ("M53A_V132A", "M53A", "V132A", "WT")
    signs = np.array([1, -1, -1, 1])
    by_id = {(r["batch"], r["start"], r["genotype"], int(r["replica"])): r for r in rows}
    if len(rows) != len(by_id) or len(rows) != 40:
        raise ValueError("Expected 16 discovery and 24 independent replication trajectories")
    for batch, count in (("discovery", 2), ("replication", 3)):
        for start in ("open", "closed"):
            groups = [[by_id[batch, start, g, n] for n in range(1, count + 1)] for g in genotypes]
            distances = np.array([[float(r["distance_A"]) for r in group] for group in groups])
            occupancy = np.array([[float(r["fraction_closer_closed"]) for r in group] for group in groups])
            if (not np.isfinite(distances).all() or not (distances > 0).all()
                    or not ((occupancy >= 0) & (occupancy <= 1)).all()):
                raise ValueError("Invalid trajectory mean distance or reference occupancy")
            averages = distances.mean(axis=1)
            contrast = signs @ averages
            loo = []
            for group, replicates in enumerate(distances):
                for idx in range(count):
                    changed_mean = np.delete(replicates, idx).mean()
                    loo.append(contrast + signs[group] * (changed_mean - averages[group]))
            effects[batch, start] = (contrast, min(loo), max(loo))
    return effects


def report(directory):
    v2 = {(int(r["world"]), r["method"]): float(r["absolute_error"])
          for r in read(directory, "v2_validation_metrics.csv")}
    assert len(v2) == 120
    rng = np.random.default_rng(62040)
    for method in ("probe", "weighted", "unit"):
        diffs = np.array([v2[i, method] - v2[i, "probe"] for i in range(40)])
        draws = rng.choice(diffs, size=(5000, 40))
        lo, hi = np.quantile(np.median(draws, axis=1), [.025, .975])
        if method != "probe":
            print(f"V2 {method} minus probe: {np.median(diffs):+.4f} [{lo:+.4f}, {hi:+.4f}]")

    v3 = {(int(r["exchange_block"]), int(r["member"]), r["policy"]): float(r["absolute_error"])
          for r in read(directory, "v3_validation_metrics.csv")}
    assert len(v3) == 160
    indices = np.random.default_rng(81040).integers(20, size=(10000, 20))
    for policy in ("cheap", "replay"):
        diffs = np.array([
            np.mean([v3[i, j, "adaptive"] - v3[i, j, policy] for j in range(2)])
            for i in range(20)
        ])
        lo, hi = np.quantile(diffs[indices].mean(axis=1), [.025, .975])
        print(f"V3 adaptive minus {policy}: {diffs.mean():+.3f} [{lo:+.3f}, {hi:+.3f}]")

    joint = read(directory, "formal_agent_metrics.csv")
    assert len(joint) == 36
    metrics = ("probe_mae", "cycle_abs_error", "cycle_interval_width", "cycle_interval_score")
    for stratum in ("sizeable", "near_zero"):
        scores = {}
        for policy in ("agent", "numerical"):
            rows = [r for r in joint if (r["stratum"], r["policy"]) == (stratum, policy)]
            rows.sort(key=lambda r: int(r["world_index"]))
            assert [int(row["world_index"]) for row in rows] == list(range(1, 10))
            scores[policy] = np.array([[float(row[field]) for field in metrics] for row in rows])
            coverage = sum(float(row["cycle_covered"]) for row in rows)
            print(f"Joint {stratum} {policy}: {np.round(scores[policy].mean(axis=0), 3)}; "
                  f"coverage {coverage:g}/9")
        delta = scores["agent"] - scores["numerical"]
        draws = np.random.default_rng(91000).integers(9, size=(10000, 9))
        intervals = np.quantile(delta[draws].mean(axis=1), [.025, .975], axis=0)
        for index, metric in enumerate(metrics):
            lo, hi = intervals[:, index]
            print(f"Joint {stratum} {metric} agent minus numerical: "
                  f"{delta[:, index].mean():+.3f} [{lo:+.3f}, {hi:+.3f}]")

    budget = read(directory, "budget_sensitivity_metrics.csv")
    by_world = {(row["world_index"], row["stratum"], row["credit_cap"]): row for row in budget}
    worlds = sorted({key[:2] for key in by_world})
    assert len(budget) == len(by_world) == 16 and len(worlds) == 8
    fields = ("spent", *metrics, "cycle_covered")
    for metric in fields:
        delta = np.array([float(by_world[index, stratum, "70"][metric]) -
                          float(by_world[index, stratum, "35"][metric])
                          for index, stratum in worlds])
        print(f"Budget 70 minus 35 {metric}: {delta.mean():+.3f}; lower in {(delta < 0).sum()}/8")

    discovery = read(directory, "extended_discovery_metrics.csv")
    assert len(discovery) == 12
    linear, rule, crystal = np.array([[float(row[key]) for row in discovery]
                                      for key in ("additive_probe_mae", "probe_mae",
                                                  "crystal_span_probe_mae")])
    print(f"Discovery mean MAE (linear/rule/crystal): "
          f"{linear.mean():.3f}/{rule.mean():.3f}/{crystal.mean():.3f}")
    print(f"Discovery rule wins (linear/crystal): {(rule < linear).sum()}/{(rule < crystal).sum()}")

    nmp = read(directory, "nmp_replication_metrics.csv")
    triggered = [row for row in nmp if row["triggered"] == "1"]
    rule_error, zero_error = [np.mean([float(row[key]) for row in triggered])
                              for key in ("rule_absolute_error", "zero_absolute_error")]
    print(f"NMP triggers: {len(triggered)}/{len(nmp)}; rule/zero MAE "
          f"{rule_error:.3f}/{zero_error:.3f}")

    md = read(directory, "md_probe_windows.csv")
    values = {(r["genotype"], r["start"], r["replica"], r["window"]): float(r["lid_nmp_mean"])
              for r in md}
    assert len(values) == len(md) == 112
    weights = np.array([1, -1, -1, 1])
    for a, b in (("D51A", "I52A"), ("M53A", "V132A")):
        for start in ("open", "closed"):
            effects = []
            for window in ("first_half", "third_quarter", "fourth_quarter", "final_half"):
                replicates = np.array([[values[g, start, r, window] for r in ("r1", "r2")]
                                       for g in (f"{a}_{b}", a, b, "WT")])
                effects.append(weights @ replicates.mean(axis=1))
            sensitivity = [weights @ replicates[np.arange(4), choice]
                           for choice in product(range(2), repeat=4)]
            print(f"MD {a}+{b} {start}: {np.round(effects, 2)}; "
                  f"replica range [{min(sensitivity):+.2f}, {max(sensitivity):+.2f}]")

    trajectory_file = directory / "md_replication_trajectories.csv"
    if trajectory_file.exists():
        effects = replication_effects(read(directory, trajectory_file.name))
        aggregates = read(directory, "md_replication_contrasts.csv")
        assert len(aggregates) == 4 and {(r["batch"], r["start"]) for r in aggregates} == set(effects)
        for row in aggregates:
            effect = effects[row["batch"], row["start"]]
            np.testing.assert_allclose(effect, [float(row[k]) for k in
                                       ("contrast_A", "loo_min_A", "loo_max_A")], atol=1e-6, rtol=0)
            print(f"MD {row['batch']} {row['start']}: {effect[0]:+.2f} Å, "
                  f"leave-one-trajectory-out range [{effect[1]:+.2f}, {effect[2]:+.2f}] Å")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=ROOT)
    report(parser.parse_args().directory)
