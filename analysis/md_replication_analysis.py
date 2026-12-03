"""Compare the locked 25 ns AdK discovery and independent replication panels."""
import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analyze_discovery_md import FRAMES, STATES, extract

WEIGHTS = {"WT": 1, "M53A": -1, "V132A": -1, "M53A_V132A": 1}
BATCHES = {"discovery": 2, "replication": 3}
TIMES = np.arange(1, FRAMES + 1) * 25.0 / FRAMES


def write_table(path, rows):
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_batch(runs, panel, refs, cpptraj, batch, seen):
    traces = {}
    for start in STATES:
        for genotype in WEIGHTS:
            system = f"{genotype}_{start}"
            for replica in range(1, BATCHES[batch] + 1):
                run = runs / f"{system}_r{replica}"
                trajectory = run / "prod01.nc"
                if ("Final Performance Info" not in (run / "prod01.out").read_text()
                        or not (run / "prod01.rst7").stat().st_size):
                    raise ValueError(f"Incomplete production run: {run}")
                stat = trajectory.stat()
                identity = stat.st_dev, stat.st_ino
                if identity in seen:
                    raise ValueError(f"Trajectory reused: {trajectory}")
                seen.add(identity)
                with TemporaryDirectory() as tmp:
                    distances, rmsd, _ = extract(
                        cpptraj, panel / "build" / f"{system}.hmr.prmtop",
                        trajectory, refs, [], Path(tmp))
                traces[batch, start, genotype, replica] = np.column_stack(
                    [distances[:, 0], rmsd])
    return traces


def summarize(traces):
    trajectories, genotypes, contrasts, omissions = [], [], [], []
    for batch, n in BATCHES.items():
        for start in STATES:
            means = {}
            for genotype in WEIGHTS:
                rows = []
                for replica in range(1, n + 1):
                    tail = traces[batch, start, genotype, replica][FRAMES // 2:]
                    row = dict(batch=batch, genotype=genotype, start=start, replica=replica,
                               distance_A=float(tail[:, 0].mean()),
                               fraction_closer_closed=float((tail[:, 2] < tail[:, 1]).mean()))
                    trajectories.append(row)
                    rows.append(row)
                means[genotype] = np.array([r["distance_A"] for r in rows])
                genotypes.append(dict(batch=batch, start=start, genotype=genotype,
                                      distance_A=means[genotype].mean(),
                                      fraction_closer_closed=np.mean(
                                          [r["fraction_closer_closed"] for r in rows])))
            contrast = sum(sign * means[g].mean() for g, sign in WEIGHTS.items())
            loo = []
            for genotype, sign in WEIGHTS.items():
                values = means[genotype]
                for i in range(n):
                    estimate = contrast + sign * (np.delete(values, i).mean() - values.mean())
                    loo.append(estimate)
                    omissions.append(dict(batch=batch, start=start, omitted_genotype=genotype,
                                          omitted_replica=i + 1, contrast_A=estimate))
            contrasts.append(dict(batch=batch, start=start, contrast_A=contrast,
                                  loo_min_A=min(loo), loo_max_A=max(loo)))
    return trajectories, genotypes, contrasts, omissions


def plots(traces, trajectories, contrasts, omissions, out):
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8,
                         "axes.spines.top": False, "axes.spines.right": False})
    colors = ["#0072B2", "#D55E00", "#009E73"]
    for batch, n in BATCHES.items():
        fig, axes = plt.subplots(4, 2, figsize=(7.2, 7), sharex=True, sharey=True,
                                 layout="constrained")
        for row, genotype in enumerate(WEIGHTS):
            for col, start in enumerate(STATES):
                ax = axes[row, col]
                ax.axvspan(12.5, 25, color="#f1f1f1")
                for rep in range(1, n + 1):
                    ax.plot(TIMES, traces[batch, start, genotype, rep][:, 0],
                            color=colors[rep - 1], lw=.6, alpha=.85, label=f"r{rep}")
                ax.set_title(f"{genotype.replace('_', '+')} · {start} start")
                if col == 0:
                    ax.set_ylabel("LID–NMP (Å)")
                if row == 3:
                    ax.set_xlabel("Production time (ns)")
        axes[0, 0].legend(ncol=n, frameon=False, fontsize=7)
        fig.savefig(out / f"{batch}_time_series.pdf")
        plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(9, 3.2), layout="constrained")
    for col, start in enumerate(STATES):
        ax = axes[col]
        for i, genotype in enumerate(WEIGHTS):
            for k, (batch, n) in enumerate(BATCHES.items()):
                x = i + (k - .5) * .32
                values = [r["distance_A"] for r in trajectories if
                          (r["batch"], r["start"], r["genotype"]) == (batch, start, genotype)]
                ax.scatter(x + np.linspace(-.045, .045, n), values, s=13, c=colors[k],
                           marker=("o", "^")[k], label=batch if i == 0 else None)
                ax.plot([x - .1, x + .1], [np.mean(values)] * 2, color=colors[k], lw=1)
        ax.set_title(f"{start.capitalize()} start")
        ax.set_ylabel("Final-half LID–NMP (Å)")
        ax.set_xticks(range(4), [g.replace("_", "+") for g in WEIGHTS], rotation=35, ha="right")
    axes[0].legend(frameon=False, fontsize=7)
    ax = axes[2]
    for i, row in enumerate(contrasts):
        estimates = [r["contrast_A"] for r in omissions if
                     (r["batch"], r["start"]) == (row["batch"], row["start"])]
        ax.scatter(i + np.linspace(-.12, .12, len(estimates)), estimates,
                   facecolors="none", edgecolors="0.45", s=12)
        ax.scatter(i, row["contrast_A"], marker="D", c="black", s=19)
    ax.axhline(0, color="0.65", lw=.8)
    ax.set_xticks(range(4), [f"{r['batch']}\n{r['start']}" for r in contrasts], rotation=30)
    ax.set_title("Full (◆) and leave-one-out (○)")
    ax.set_ylabel("Four-genotype contrast (Å)")
    fig.savefig(out / "replication_contrasts.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("runs", "panel", "reference", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--cpptraj", type=Path, default=Path.home() / "ambertools25/bin/cpptraj")
    args = parser.parse_args()
    panel, reference, out = args.panel.resolve(), args.reference.resolve(), args.out.resolve()
    refs = [reference / f"WT_{start}_a.pdb" for start in STATES]
    traces, seen = {}, set()
    for batch, runs in (("discovery", panel / "runs"), ("replication", args.runs.resolve())):
        traces.update(read_batch(runs, panel, refs, args.cpptraj.resolve(), batch, seen))
    trajectories, genotypes, contrasts, omissions = summarize(traces)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as temp:
        stage = Path(temp)
        for name, rows in (("trajectory_means", trajectories), ("genotype_means", genotypes),
                           ("contrasts", contrasts), ("leave_one_out", omissions)):
            write_table(stage / f"{name}.csv", rows)
        with (stage / "time_series.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["batch", "start", "genotype", "replica", "production_ns",
                             "distance_A", "rmsd_open_A", "rmsd_closed_A"])
            for key, series in traces.items():
                for time, frame in zip(TIMES, series, strict=True):
                    writer.writerow((*key, round(time, 2), *frame))
        plots(traces, trajectories, contrasts, omissions, stage)
        for path in stage.iterdir():
            path.replace(out / path.name)
    for row in contrasts:
        print(row)


if __name__ == "__main__":
    main()
