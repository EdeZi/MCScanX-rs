#!/usr/bin/env python3
"""Build explicitly modified C++ controls: only the chain-candidate sort is stable."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

PINS = {"modern": "0956cb8f900c152e2be8ba3196829e50ab454b94",
        "legacy": "94745c45bbb5cbde2c8b37aeaaf53df319f066f1"}
SOURCES = "struct.cc mcscan.cc read_data.cc out_utils.cc dagchainer.cc msa.cc permutation.cc".split()
ORIGINAL = "sort (high.begin(), high.end(), Descending_Score);"
MODIFIED = "stable_sort (high.begin(), high.end(), Descending_Score);"


def build(prepared, output):
    prepared, output = Path(prepared).resolve(), Path(output).resolve()
    # Validate both original source trees before creating any control output.
    for mode, pin in PINS.items():
        source = prepared / mode / "source"
        head = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
        status = subprocess.check_output(["git", "-C", str(source), "status", "--porcelain", "--untracked-files=all"], text=True)
        if head != pin or status:
            raise ValueError(f"Expected a clean pinned source tree: {source}")
        if (source / "dagchainer.cc").read_text().count(ORIGINAL) != 1:
            raise ValueError(f"Expected exactly one candidate sort in {source}")
    output.mkdir(parents=True, exist_ok=False)
    cxx = os.environ.get("CXX", "g++")
    (output / "compiler.txt").write_text(subprocess.check_output([cxx, "--version"], text=True))
    (output / "references.tsv").write_text("mode\tcommit\tmodification\n" + "".join(f"{mode}\t{pin}\tstable chain-candidate sort ONLY\n" for mode, pin in PINS.items()))
    for mode, pin in PINS.items():
        original = prepared / mode / "source"
        source = output / mode / "source"
        source.mkdir(parents=True)
        for item in original.iterdir():
            if item.is_file() and (item.suffix in (".cc", ".h") or item.name.startswith("LICENSE")):
                shutil.copyfile(item, source / item.name)
        target = source / "dagchainer.cc"
        content = target.read_bytes()
        target.write_bytes(content.replace(ORIGINAL.encode(), MODIFIED.encode()))
        command = [cxx, "-O3", "-std=c++11", *SOURCES, "-o", str(output / mode / "MCScanX")]
        (output / mode / "command.txt").write_text(shlex.join(command) + "\n")
        provenance = {"upstream": "https://github.com/wyp1125/MCScanX", "commit": pin,
                      "modified_control": True, "change": {"file": "dagchainer.cc", "before": ORIGINAL, "after": MODIFIED},
                      "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(source.iterdir())}}
        (output / mode / "source-provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
        with (output / mode / "build.log").open("w") as log:
            subprocess.run(command, cwd=source, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
    print(f"Modified diagnostic controls ready: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    build(args.references, args.output)
