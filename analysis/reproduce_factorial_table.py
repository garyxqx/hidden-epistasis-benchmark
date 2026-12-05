"""Recompute the primary sizeable-cycle table from the review supplement."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as work, ZipFile(args.supplement) as archive:
        for item in archive.infolist():
            if item.filename.startswith("factorial/"):
                archive.extract(item, work)
        report = subprocess.run([sys.executable, "recompute.py"], cwd=Path(work) / "factorial",
                                check=True, capture_output=True, text=True)
    rows = json.loads(report.stdout)["replication"]["partitions"]["sizeable"]["cells"]
    print("| Acquisition | Inference | Probe MAE | Cycle MAE | Covered | Width | Score |")
    print("|---|---|---:|---:|---:|---:|---:|")
    for cell, policy, inferer in [('A', 'Fixed', 'Numerical'), ('B', 'Fixed', 'Agent'),
                                  ('C', 'Agent', 'Numerical'), ('D', 'Agent', 'Agent')]:
        row = rows[cell]
        print(f"| {policy} | {inferer} | {row['probe_mae']:.3f} | {row['cycle_mae']:.3f} | "
              f"{row['covered']}/{row['intervals']} | {row['interval_width']:.3f} | "
              f"{row['interval_score']:.3f} |")


if __name__ == "__main__":
    main()
