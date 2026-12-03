"""Build a matched GB-Neck2 AdK panel from the established WT endpoints."""
import argparse
from pathlib import Path
import subprocess

SYSTEMS = {
    "WT": (), "D51A": (51,), "I52A": (52,), "D51A_I52A": (51, 52),
    "M53A": (53,), "V132A": (132,), "M53A_V132A": (53, 132),
}
EXPECTED = {51: "ASP", 52: "ILE", 53: "MET", 132: "VAL"}
ALANINE = {"N", "CA", "C", "O", "CB"}


def mutate(source, sites):
    changes = {site: set() for site in sites}
    lines = []
    for line in source.read_text().splitlines():
        if line.startswith("ATOM"):
            site = int(line[22:26])
            if site in changes:
                atom = line[12:16].strip()
                assert line[17:20] == EXPECTED[site]
                if atom not in ALANINE:
                    continue
                changes[site].add(atom)
                line = line[:17] + "ALA" + line[20:]
        lines.append(line)
    assert all(atoms == ALANINE for atoms in changes.values())
    return "\n".join(lines) + "\n"


def run(command, folder, source, log):
    with (folder / log).open("w") as output:
        subprocess.run(command, input=source, text=True, cwd=folder, check=True,
                       stdout=output, stderr=subprocess.STDOUT)


def build(reference, output, tools):
    output.mkdir(parents=True)
    names = []
    for genotype, sites in SYSTEMS.items():
        for state in ("open", "closed"):
            name = f"{genotype}_{state}"
            names.append(name)
            (output / f"{name}.pdb").write_text(mutate(reference / f"WT_{state}_a.pdb", sites))
            leap = ("source leaprc.protein.ff14SB\nset default PBradii mbondi3\n"
                    f"m = loadpdb {name}.pdb\ncheck m\n"
                    f"saveamberparm m {name}.prmtop {name}.inpcrd\nquit\n")
            (output / f"{name}.leap").write_text(leap)
            run([tools / "tleap", "-f", f"{name}.leap"], output, None, f"{name}.tleap.log")
            parm = f"HMassRepartition\noutparm {name}.hmr.prmtop\nquit\n"
            run([tools / "parmed", "-O", "-p", f"{name}.prmtop"], output, parm,
                f"{name}.parmed.log")
            for suffix in ("inpcrd", "hmr.prmtop"):
                assert (output / f"{name}.{suffix}").stat().st_size > 0
    (output / "systems.txt").write_text("\n".join(names) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tools", type=Path, default=Path.home() / "ambertools25/bin")
    args = parser.parse_args()
    build(args.reference.resolve(), args.output.resolve(), args.tools.resolve())
