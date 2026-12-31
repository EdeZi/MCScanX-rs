#!/usr/bin/env python3
"""Build a native binary archive and run the installed programs after extraction."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ("mcscanx-rs", "mcscanx-gff3", "mcscanx-h-rs", "duplicate_gene_classifier-rs")
ALIASES = {"MCScanX": "mcscanx-rs", "MCScanX_h": "mcscanx-h-rs",
           "duplicate_gene_classifier": "duplicate_gene_classifier-rs"}
TARGETS = {
    "linux-x86_64": "x86_64-unknown-linux-musl",
    "linux-aarch64": "aarch64-unknown-linux-musl",
    "macos-x86_64": "x86_64-apple-darwin",
    "macos-aarch64": "aarch64-apple-darwin",
    "windows-x86_64": "x86_64-pc-windows-msvc",
}


def run(*cmd, cwd=ROOT):
    return subprocess.check_output(cmd, cwd=cwd, text=True, encoding="utf-8").strip()


def require(ok, what):
    if not ok:
        raise RuntimeError(what)


def collect_licenses(packages, dest):
    for package in packages:
        if package["source"] is None:
            continue
        folder = Path(package["manifest_path"]).parent
        notices = [p for p in folder.iterdir() if p.name.startswith(("LICENSE", "NOTICE", "COPYING")) and p.is_file()]
        require(notices, f"Review missing licenses for {folder.name}")
        target = dest / "LICENSES" / "dependencies" / folder.name
        target.mkdir(parents=True)
        for notice in notices:
            shutil.copyfile(notice, target / notice.name)


def smoke(root, version, suffix):
    def execute(tool, *args):
        return run(root / "bin" / (tool + suffix), *args, cwd=root)

    for name in TOOLS:
        require(execute(name, "--version").split()[:2] == [name, version], f"Wrong version for {name}")
    prefix = root / "examples" / "tiny"
    expected = prefix.with_suffix(".expected").read_bytes()
    execute("mcscanx-rs", "examples/tiny", "-a", "-t", "1")
    require(prefix.with_suffix(".collinearity").read_bytes() == expected, "Classic example differs")
    for alias, tool in ALIASES.items():
        binary = root / "compat" / (alias + suffix)
        require(binary.read_bytes() == (root / "bin" / (tool + suffix)).read_bytes(), alias)
        require("prefix_fn" in run(binary, "-h", cwd=root).splitlines()[0], alias)
    rows = [line.split("\t") for line in prefix.with_suffix(".blast").read_text().splitlines()]
    (root / "pairs.homology").write_text("".join(f"{r[0]}\t{r[1]}\t{r[10]}\n" for r in rows))
    execute("mcscanx-h-rs", "--gff", "examples/tiny.gff", "--homology", "pairs.homology",
            "--out", "hom", "-a", "-c", "1")
    require((root / "hom.collinearity").read_bytes() == expected, "Homology example differs")
    (root / "single.gff").write_text(prefix.with_suffix(".gff").read_text().replace("bb1\t", "aa2\t"))
    execute("duplicate_gene_classifier-rs", "--gff", "single.gff", "--blast", "examples/tiny.blast",
            "--out", "single")
    classes = (root / "single.gene_type").read_text().splitlines()
    require(len(classes) == 24 and all(s.endswith("\t4") for s in classes), "Classification differs")
    for ext in (".gff3", ".blast"):
        (root / ("in" + ext + ".gz")).write_bytes(gzip.compress(prefix.with_suffix(ext).read_bytes()))
    execute("mcscanx-gff3", "in.gff3.gz", "--check-blast", "in.blast.gz", "-o", "converted.gff")
    require((root / "converted.gff").read_bytes() == prefix.with_suffix(".gff").read_bytes(), "GFF3 differs")
    execute("mcscanx-rs", "--gff3", "in.gff3.gz", "--blast", "in.blast.gz", "--out", "demo",
            "--tsv", "--threads", "2", "--no-html")
    require((root / "demo.collinearity").read_bytes() == expected, "Compressed example differs")
    require(len((root / "demo.tsv").read_text().splitlines()) == 13, "Expected 12 TSV anchors")
    require(not (root / "demo.html").exists(), "Unexpected HTML")


def package(label, output):
    target = TARGETS[label]
    arch = {"amd64": "x86_64", "arm64": "aarch64"}.get(platform.machine().lower(), platform.machine().lower())
    system = {"Darwin": "macos"}.get(platform.system(), platform.system().lower())
    require(label == f"{system}-{arch}", f"Expected a native runner for {label}")
    meta = json.loads(run("cargo", "metadata", "--locked", "--format-version", "1", "--filter-platform", target))
    version = next(p["version"] for p in meta["packages"] if p["id"] == meta["resolve"]["root"])
    exe = ".exe" if system == "windows" else ""
    build = Path(meta["target_directory"]) / target / "release"
    name = f"MCScanX-rs-{version}-{label}"
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp) / name
        (stage / "bin").mkdir(parents=True)
        for tool in TOOLS:
            shutil.copy2(build / (tool + exe), stage / "bin")
        (stage / "compat").mkdir()
        for alias, tool in ALIASES.items():
            shutil.copy2(build / (tool + exe), stage / "compat" / (alias + exe))
        shutil.copytree(ROOT / "examples", stage / "examples",
                        ignore=shutil.ignore_patterns("*.collinearity", "*.html", "*.tandem", "*.tsv"))
        for file in ("LICENSE", "CITATION.cff", "LICENSES/MCScanX.txt"):
            (stage / file).parent.mkdir(exist_ok=True)
            shutil.copyfile(ROOT / file, stage / file)
        collect_licenses(meta["packages"], stage)
        sha = run("git", "rev-parse", "HEAD")
        url = f"https://github.com/EdeZi/MCScanX-rs/blob/{sha}/"
        cmd = r".\bin\mcscanx-rs.exe" if exe else "./bin/mcscanx-rs"
        (stage / "README.txt").write_text(
            f"MCScanX-rs {version} for {label}\n\n"
            f"From this directory, run\n\n    {cmd} examples/tiny -a\n\n"
            "Expect one forward block of 12 anchors in examples/tiny.collinearity.\n"
            "Compare with examples/tiny.expected. Programs are in bin/. Upstream names are in compat/.\n\n"
            f"Usage       {url}USAGE.md\nBenchmarks  {url}BENCHMARKS.md\n"
            f"Source      https://github.com/EdeZi/MCScanX-rs/tree/{sha}\n"
            "Cite the software version and Wang et al. (2012), doi:10.1093/nar/gkr1293.\n",
            encoding="utf-8")
        (stage / "BUILD.txt").write_text(f"{sha}\n{target}\n{run('rustc', '-Vv')}\n", encoding="utf-8")
        unpack = Path(tmp) / "smoke test"
        if exe:
            archive = output / (name + ".zip")
            with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
                for file in sorted(stage.rglob("*")):
                    if file.is_file():
                        z.write(file, file.relative_to(stage.parent))
            with zipfile.ZipFile(archive) as z:
                z.extractall(unpack)
        else:
            archive = output / (name + ".tar.gz")
            with tarfile.open(archive, "w:gz") as tar:
                tar.add(stage, arcname=name)
            with tarfile.open(archive) as tar:
                tar.extractall(unpack, filter="data")
        smoke(unpack / name, version, exe)
        print(f"{hashlib.sha256(archive.read_bytes()).hexdigest()}  {archive.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", choices=TARGETS)
    parser.add_argument("--output", type=Path, default=ROOT / "dist")
    args = parser.parse_args()
    package(args.label, args.output)
