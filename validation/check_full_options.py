"""Compare full output under non-default MCScanX options on Linux."""

import argparse
from itertools import product
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from run_validation import generate_fixture

OPTIONS = {
    "default": [],
    "intra": ["-b", "1"],
    "inter": ["-b", "2"],
    "scoring": ["-k", "40", "-s", "6", "-g", "-2", "-e", "1", "-w", "3", "-m", "12"],
    "no_gaps": ["-w", "0", "-m", "0"],
    "zero_evalue": ["-e", "0"],
    "no_chains": ["-s", "100"],
    "inter_short": ["-b", "2", "-w", "0", "-m", "2", "-g", "0", "-s", "3"],
}


def run(folder, command, stress):
    folder.mkdir()
    generate_fixture(folder / "case", stress=stress)
    subprocess.run(command, cwd=folder, env=dict(os.environ, LC_ALL="C"),
                   stdout=subprocess.DEVNULL, check=True, timeout=30)
    return {f.relative_to(folder).as_posix(): f.read_bytes() for f in folder.rglob("*")
            if f.is_file() and f.name not in ("case.gff", "case.blast")}


def check_reference(case, files):
    expected = {"case.collinearity", "case.tandem"}
    expected.update(f"case.html/{chrom}.html" for chrom in ("aa1", "aa2", "bb1"))
    if files.keys() != expected or not all(files.values()):
        raise ValueError(f"{case}: unexpected C++ file set or empty output, got {list(files)}")
    blocks = files["case.collinearity"]
    # Guard against builds of getopt that silently ignore options after a prefix.
    if case in ("intra", "inter", "inter_short"):
        intra = case == "intra"
        if (b"aa1&aa2" in blocks) != intra or (b"aa1&bb1" in blocks) == intra:
            raise ValueError(f"{case}: reference did not apply the species filter")
    if case in ("zero_evalue", "no_chains") and b"## Alignment" in blocks:
        raise ValueError(f"{case}: expected no alignments")
    if case == "scoring" and b"# MATCH_SCORE: 40\n" not in blocks:
        raise ValueError("Reference did not apply the match score")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rust", required=True, type=Path)
    parser.add_argument("--references", required=True, type=Path)
    args = parser.parse_args()
    passed = 0
    for mode, stress, name in product(("modern", "legacy"), (False, True), OPTIONS):
        flags = OPTIONS[name]
        cpp = (args.references / mode / "MCScanX").resolve()
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = run(root / "cpp", [cpp, *flags, "case"], stress)
            check_reference(name, reference)
            for threads in ("1", "4"):
                command = [args.rust.resolve(), "case", *flags, "-t", threads]
                if mode == "legacy":
                    command.append("--legacy-evalue")
                actual = run(root / threads, command, stress)
                if actual != reference:
                    diff = sorted(k for k in actual.keys() | reference.keys()
                                  if actual.get(k) != reference.get(k))
                    raise ValueError(f"{mode} stress={stress} {name} threads={threads}: {diff}")
                passed += 1
    print(f"{passed} full-mode comparisons matched byte for byte.")


if __name__ == "__main__":
    main()
