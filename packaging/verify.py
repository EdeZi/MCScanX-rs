#!/usr/bin/env python3
"""Verify the exact set of native archives and the provenance in each one."""
from pathlib import Path
import hashlib
import sys
import tarfile
import tomllib
import zipfile

from build import ALIASES, TARGETS, TOOLS, ROOT, require, run


def verify(dist):
    version = tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"]
    commit = run("git", "rev-parse", "HEAD")
    expected = {}
    for label, target in TARGETS.items():
        name = f"MCScanX-rs-{version}-{label}"
        ext = ".zip" if label.startswith("windows") else ".tar.gz"
        expected[name + ext] = (name, target)
    require(set(p.name for p in dist.iterdir()) == set(expected), "Unexpected distribution files")
    checksums = []
    for filename, (root, target) in sorted(expected.items()):
        path = dist / filename
        if filename.endswith(".zip"):
            with zipfile.ZipFile(path) as archive:
                require(archive.testzip() is None, f"Bad ZIP {filename}")
                files = set(archive.namelist())
                build = archive.read(f"{root}/BUILD.txt")
                suffix = ".exe"
        else:
            with tarfile.open(path) as archive:
                files = {f.name for f in archive if f.isfile()}
                build = archive.extractfile(f"{root}/BUILD.txt").read()
                suffix = ""
                for tool in TOOLS:
                    require(archive.getmember(f"{root}/bin/{tool}").mode & 0o111, "Missing execute bit")
                for alias in ALIASES:
                    require(archive.getmember(f"{root}/compat/{alias}").mode & 0o111, "Missing execute bit")
        require(build.decode().splitlines()[:2] == [commit, target], f"Wrong build in {filename}")
        for item in ["README.txt", "LICENSE", "LICENSES/MCScanX.txt", "CITATION.cff", "examples/tiny.expected",
                     *[f"bin/{tool}{suffix}" for tool in TOOLS], *[f"compat/{a}{suffix}" for a in ALIASES]]:
            require(f"{root}/{item}" in files, f"Missing {item} from {filename}")
        checksums.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {filename}\n")
    (dist / "SHA256SUMS.txt").write_text("".join(checksums), encoding="ascii")
    print("".join(checksums), end="")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
