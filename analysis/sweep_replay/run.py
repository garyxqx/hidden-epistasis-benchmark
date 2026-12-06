"""Run the registered 0 versus 3 kBT, 24-credit comparison with local Codex."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("supplement", type=Path, help="Extracted supplement root")
    parser.add_argument("output", type=Path, help="New output directory")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    sweep = args.supplement / "research_workflow/factorial/coupling_sweep"
    cohort = json.loads((sweep / "validation_manifest.json").read_text())
    jobs = []
    for world in sorted(cohort):
        folder = sweep / f"validation_{world}_truth_checked"
        manifest = json.loads((folder / "manifest.json").read_text())
        for strength in (0, 3):
            row, = [r for r in manifest if r["offcycle_credits"] == 24 and r["strength_kbt"] == strength]
            packet = folder / row["packet"]
            if hashlib.sha256(packet.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(f"Packet hash mismatch for {packet.name}")
            jobs.append((packet, args.output / world / packet.stem))
    if len(jobs) != 32:
        raise ValueError(f"Expected 32 packets, found {len(jobs)}")
    random.Random(1205).shuffle(jobs)
    if args.check_only:
        print("Verified 32 frozen packets.")
        return
    args.output.mkdir(parents=True, exist_ok=False)
    def run(job):
        packet, output = job
        return subprocess.run([sys.executable, str(Path(__file__).with_name("session.py")),
                               packet, output, args.supplement / "replay_material"]).returncode
    if run(jobs[0]):
        raise SystemExit("First session failed. Inspect its receipt before launching further calls.")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        codes = list(pool.map(run, jobs[1:]))
    if any(codes):
        raise SystemExit("Some sessions failed. Consult their recorded exit codes.")

if __name__ == "__main__":
    main()
