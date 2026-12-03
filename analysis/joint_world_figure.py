"""Plot matched post-pilot errors and coverage from the anonymous review data."""
import argparse
import csv
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent


def plot(archive_path):
    with ZipFile(archive_path) as archive:
        with archive.open("formal_agent_metrics.csv") as raw:
            rows = list(csv.DictReader(TextIOWrapper(raw)))
    policies = ("agent", "numerical")
    strata = ("sizeable", "near_zero")
    worlds = range(1, 10)
    data = {(r["stratum"], int(r["world_index"]), r["policy"]): r for r in rows}
    expected = {(s, w, p) for s in strata for w in worlds for p in policies}
    if set(data) != expected or len(rows) != len(expected):
        raise ValueError("Expected two policies per world in both nine-world strata")

    plt.rcParams.update({"font.size": 8.5, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False})
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 4.0), sharey=True,
                             width_ratios=(1, 1.2, .9), layout="constrained")
    colors = ("#0072b2", "#b14b00")
    ys = [*worlds, *(w + 10 for w in worlds)]
    for ax in axes:
        ax.axhspan(10.5, 19.5, color="#f2f3f4", zorder=-5)
        ax.set_ylim(19.7, .3)
        ax.set_yticks(ys, labels=[*worlds, *worlds])
        ax.tick_params(axis="y", length=0)
    axes[0].set_ylabel("World within cycle stratum")
    for ax, key, title, unit in zip(axes[:2], ("probe_mae", "cycle_abs_error"),
                                    ("Probe MAE", "Absolute cycle error"), ("Å", "$k_BT$")):
        ax.axvline(0, color="#525252", linewidth=.8)
        for (s, w), y in zip(((s, w) for s in strata for w in worlds), ys):
            agent, numerical = (float(data[s, w, p][key]) for p in policies)
            delta = agent - numerical
            ax.plot([0, delta], [y, y], color="#89929b", linewidth=1)
            ax.scatter(delta, y, color="#273d52", s=17, zorder=2)
        ax.set(title=title, xlabel=f"Agent − numerical ({unit})")
    ax = axes[2]
    for (s, w), y in zip(((s, w) for s in strata for w in worlds), ys):
        for x, p in enumerate(policies):
            covered = int(data[s, w, p]["cycle_covered"])
            ax.scatter(x, y, color=colors[0 if covered else 1], marker="o" if covered else "x",
                       s=19 if covered else 30)
    ax.set(xlim=(-.5, 1.55), xticks=[0, 1], xticklabels=["Agent", "Numerical"],
           title="90% cycle interval")
    handles = [Line2D([], [], color=c, marker=m, ls="", markersize=5, label=t)
               for c, m, t in zip(colors, ("o", "x"), ("Covered", "Missed"))]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, -.08), ncol=2,
              frameon=False, columnspacing=.65, handlelength=.8, fontsize=8)
    fig.savefig(HERE / "joint_worlds.pdf", metadata={"CreationDate": None})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    plot(parser.parse_args().archive)
