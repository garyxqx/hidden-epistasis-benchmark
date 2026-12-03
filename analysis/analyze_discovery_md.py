"""Extract first-segment measurements for the matched AdK MD panel."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from build_discovery_md import SYSTEMS

CORE = ":1-29,60-121,160-214@CA"
STATES = ("open", "closed")
PROBES = ((55, 169), (127, 194), (40, 100))
SITE_IDS = (51, 52, 53, 132)
CYCLES = (("D51A", "I52A"), ("M53A", "V132A"))
FRAMES = 500


def alpha_positions(path):
    positions = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            positions[int(line[22:26])] = np.array(
                [float(line[start:start + 8]) for start in (30, 38, 46)])
    if set(positions) != set(range(1, 215)):
        raise ValueError(f"Expected one C-alpha position per residue in {path}")
    return positions


def contact_pairs(references):
    positions = [alpha_positions(path) for path in references]
    return sorted({tuple(sorted((site, neighbor))) for site in SITE_IDS
                   for neighbor in positions[0]
                   if abs(site - neighbor) > 2 and
                   min(np.linalg.norm(state[site] - state[neighbor]) for state in positions) <= 8})


def extract(cpptraj, top, trajectory, references, contacts, destination):
    destination.mkdir(parents=True, exist_ok=True)
    lines = [f"parm {top}", f"trajin {trajectory}"]
    for i, (a, b) in enumerate((*PROBES, *contacts)):
        lines.append(f"distance d{i} :{a}@CA :{b}@CA out distance.dat")
    for state, path in zip(STATES, references, strict=True):
        lines.extend([f"parm {path} [top_{state}]",
                      f"reference {path} parm [top_{state}] [{state}]",
                      f"rmsd fit_{state} ref [{state}] {CORE}",
                      f"rmsd all_{state} ref [{state}] @CA nofit out rmsd.dat"])
    lines.extend(["run", "clear trajin", f"trajin {trajectory} {FRAMES // 2 + 1} last",
                  f"rmsd fit_tail first {CORE}", "atomicfluct out rmsf.dat @CA byres", "run"])
    script = destination / "cpptraj.in"
    script.write_text("\n".join(lines) + "\n")
    with (destination / "cpptraj.log").open("w") as log:
        subprocess.run([cpptraj, "-i", script.name], cwd=destination, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    distance = np.loadtxt(destination / "distance.dat")
    rmsd = np.loadtxt(destination / "rmsd.dat")
    rmsf = np.loadtxt(destination / "rmsf.dat")
    frames = np.arange(1, FRAMES + 1)
    if (distance.shape != (FRAMES, 1 + len(PROBES) + len(contacts))
            or rmsd.shape != (FRAMES, 3) or rmsf.shape != (214, 2)
            or not np.array_equal(distance[:, 0], frames)
            or not np.array_equal(rmsd[:, 0], frames)
            or not np.array_equal(rmsf[:, 0], np.arange(1, 215))
            or not all(np.isfinite(data).all() for data in (distance, rmsd, rmsf))):
        raise ValueError(f"Unexpected frame or residue table in {destination}")
    return distance[:, 1:], rmsd[:, 1:], rmsf[:, 1]


def summarize(distance, rmsd, rmsf, contacts):
    tail = distance[FRAMES // 2:]
    first, second = np.array_split(tail[:, :len(PROBES)], 2)
    alignment = rmsd[:, 0] - rmsd[:, 1]
    return {
        "probe_mean": tail[:, :len(PROBES)].mean(axis=0).tolist(),
        "probe_tail_half_difference": (second.mean(axis=0) - first.mean(axis=0)).tolist(),
        "closer_closed_full": float((alignment > 0).mean()),
        "closer_closed_tail": float((alignment[FRAMES // 2:] > 0).mean()),
        "rmsd_tail_means": rmsd[FRAMES // 2:].mean(axis=0).tolist(),
        "contact_fraction": {f"{a}-{b}": float((tail[:, len(PROBES) + i] <= 8).mean())
                             for i, (a, b) in enumerate(contacts)},
        "region_rmsf": {"NMP": float(rmsf[29:59].mean()), "LID": float(rmsf[121:159].mean())},
    }


def contrasts(trajectories):
    rows = []
    for a, b in CYCLES:
        for state in STATES:
            names = (f"{a}_{b}", a, b, "WT")
            by_genotype = [[trajectories.get(f"{name}_{state}_r{i}") for i in (1, 2)]
                           for name in names]
            if any(value is None for pair in by_genotype for value in pair):
                continue
            values = np.array([[run["probe_mean"] for run in pair] for pair in by_genotype])
            weights = np.array([1, -1, -1, 1])
            contrast = weights @ values.mean(axis=1)
            region_effects = {
                region: float(weights @ [np.mean([run["region_rmsf"][region] for run in pair])
                                         for pair in by_genotype])
                for region in ("NMP", "LID")
            }
            focal_sites = {int(a[1:-1]), int(b[1:-1])}
            contact_effects = {
                contact: float(weights @ [np.mean([run["contact_fraction"][contact] for run in pair])
                                          for pair in by_genotype])
                for contact in by_genotype[0][0]["contact_fraction"]
                if focal_sites.intersection(map(int, contact.split("-")))
            }
            rows.append({"pair": f"{a}+{b}", "start": state, "probe_contrast": contrast.tolist(),
                         "rmsf_contrast": region_effects, "contact_fraction_contrast": contact_effects,
                         "genotype_probe_means": dict(zip(names, values.mean(axis=1).tolist())),
                         "genotype_replica_absolute_difference":
                             dict(zip(names, np.abs(values[:, 0] - values[:, 1]).tolist()))})
    return rows


def analyze(panel, reference, out, cpptraj):
    refs = [reference / f"WT_{state}_a.pdb" for state in STATES]
    contacts = contact_pairs(refs)
    trajectories, missing = {}, []
    for genotype in SYSTEMS:
        for state in STATES:
            system = f"{genotype}_{state}"
            for replica in (1, 2):
                name = f"{system}_r{replica}"
                run = panel / "runs" / name
                trajectory = run / "prod01.nc"
                if (not (run / "prod01.rst7").is_file() or not trajectory.is_file()
                        or not (run / "prod01.out").is_file()
                        or "Final Performance Info" not in (run / "prod01.out").read_text(errors="replace")):
                    missing.append(name)
                    continue
                data = extract(cpptraj, panel / "build" / f"{system}.hmr.prmtop", trajectory,
                               refs, contacts, out / name)
                trajectories[name] = summarize(*data, contacts)
    result = {"probes": PROBES, "trajectories": trajectories, "missing": missing,
              "contrasts": contrasts(trajectories)}
    out.mkdir(parents=True, exist_ok=True)
    temporary = out / "summary.pending"
    temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    temporary.replace(out / "summary.json")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--cpptraj", type=Path, default=Path.home() / "ambertools25/bin/cpptraj")
    args = parser.parse_args()
    report = analyze(args.panel.resolve(), args.reference.resolve(), args.out.resolve(),
                     args.cpptraj.resolve())
    print(f"Extracted {len(report['trajectories'])} trajectories, {len(report['missing'])} missing",
          file=sys.stderr)


if __name__ == "__main__":
    main()
