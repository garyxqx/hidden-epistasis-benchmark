"""Reconstruct the sweep fittings from the merged supplement's frozen packets."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def read(path):
    return json.loads(path.read_text())


def compare(new, old):
    if type(new) is not type(old):
        return False
    if isinstance(new, dict):
        return new.keys() == old.keys() and all(compare(v, old[k]) for k,v in new.items())
    if isinstance(new, list):
        return len(new) == len(old) and all(compare(x,y) for x,y in zip(new,old))
    if isinstance(new, float):
        return bool(np.isclose(new, old, atol=1e-7, rtol=1e-7))
    return new == old


def reconstruct(task):
    packet, credits, digest = task
    from fit import fit_arm
    assert hashlib.sha256(packet.read_bytes()).hexdigest() == digest
    result = fit_arm(read(packet), fixed=credits == 0)
    archive = read(packet.with_suffix(".fit.json"))
    assert archive["sha256"] == digest
    return {"packet": str(packet), "matches_archived": compare(result, archive["fits"]),
            "fits": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("extracted", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--world")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    sys.path.insert(0, str((args.extracted/"cpu_refit").resolve()))
    grid = args.extracted/"research_workflow/factorial/coupling_sweep"
    worlds = sorted(read(grid/"validation_manifest.json"))
    if args.world:
        if args.world not in worlds:
            parser.error("unknown validation world")
        worlds = [args.world]
    tasks = []
    for world in worlds:
        folder = grid/f"validation_{world}_truth_checked"
        for row in read(folder/"manifest.json"):
            credits = row["offcycle_credits"]
            if credits or not row["strength_kbt"]:
                tasks.append((folder/row["packet"], credits, row["sha256"]))
    assert len(tasks) == len(worlds)*13
    completed = {}
    if args.output.exists():
        for line in args.output.read_text().splitlines():
            row = json.loads(line)
            completed[row["packet"]] = row
    tasks_left = [task for task in tasks if str(task[0]) not in completed]
    mismatches = sum(not completed[str(task[0])]["matches_archived"]
                     for task in tasks if str(task[0]) in completed)
    with ProcessPoolExecutor(max_workers=args.workers) as pool, args.output.open("a") as out:
        for result in pool.map(reconstruct, tasks_left):
            out.write(json.dumps(result, allow_nan=False)+"\n")
            out.flush()
            mismatches += not result["matches_archived"]
    print(f"{len(tasks)-mismatches}/{len(tasks)} refits match archived results")
    if mismatches:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
