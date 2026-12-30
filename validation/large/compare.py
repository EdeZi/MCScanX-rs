#!/usr/bin/env python3
"""Replay the four paired wheat measurements using local builds on Linux."""
import argparse
import csv
import filecmp
import json
import os
import subprocess
from pathlib import Path
from statistics import median

if __package__:
    from .wheat import check, save, sha
else:
    from wheat import check, save, sha


ARCHIVE = Path(__file__).resolve().parents[1] / "results" / "large-0.4.0.json"
ORDER = (("cpp", "rust"), ("rust", "cpp"), ("rust", "cpp"), ("cpp", "rust"))


def run(program, argv, inputs, folder):
    folder.mkdir()
    for ext, source in inputs.items():
        (folder / ("case" + ext)).symlink_to(source)
    cmd = ["/usr/bin/time", "-f", "%e\t%M", "-o", "timer.tsv", str(program), *argv]
    with (folder / "stdout.log").open("wb") as out, (folder / "stderr.log").open("wb") as err:
        subprocess.run(cmd, check=True, stdout=out, stderr=err, cwd=folder,
                       env={**os.environ, "LC_ALL": "C", "OMP_NUM_THREADS": "1"})
    seconds, rss = (folder / "timer.tsv").read_text().split()
    output = folder / "case.collinearity"
    check(output.stat().st_size > 0 and float(seconds) > 0 and int(rss) > 0, "Invalid run")
    check(not (folder / "case.html").exists() and not (folder / "case.tandem").exists(),
          "Unexpected full-mode output")
    return output, float(seconds), int(rss)


def benchmark(prefix, binaries, output, archive):
    ref = archive["datasets"]["wheat"]
    inputs = {ext: prefix.with_suffix(ext) for ext in (".gff", ".blast")}
    digests = {key: sha(f) for key, f in binaries.items()}

    def verify():
        check({k: sha(f) for k, f in inputs.items()} == ref["input_sha256"],
              "The positions or hits differ from the archive. Check wheat.json and DIAMOND.")
        check({k: sha(f) for k, f in binaries.items()} == digests, "Executable changed")

    output.mkdir(parents=True, exist_ok=False)
    save(output / "binaries.json", digests)
    times = {"cpp": [], "rust": []}
    with (output / "timings.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("dataset round position program seconds peak_rss_kib sha256".split())
        for i, order in enumerate(ORDER, 1):
            verify()
            files = {}
            rows = []
            for pos, key in enumerate(order, 1):
                print(f"Round {i}/4, {key}", flush=True)
                args = archive["programs"][key]["arguments"]
                files[key], seconds, rss = run(binaries[key], args, inputs, output / f"{i}-{key}")
                times[key].append(seconds)
                rows.append(["wheat", i, pos, key, seconds, rss])
            check(filecmp.cmp(files["cpp"], files["rust"], shallow=False), "Output mismatch")
            verify()
            for row in rows:
                digest = sha(files[row[3]])
                check(digest == ref["output_sha256"], "Output differs from archived C++")
                row.append(digest)
            writer.writerows(rows)
            stream.flush()
            # Retain one verified pair and all logs. Failed pairs remain available for inspection.
            if i > 1:
                for f in files.values():
                    f.unlink()
    cpp, rust = median(times["cpp"]), median(times["rust"])
    print(f"All four pairs matched. C++ {cpp:.3f} s, Rust {rust:.3f} s, {cpp/rust:.2f}x")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cpp", "rust", "prefix", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    opt = parser.parse_args()
    programs = {"cpp": opt.cpp.resolve(strict=True), "rust": opt.rust.resolve(strict=True)}
    check(not programs["cpp"].samefile(programs["rust"]), "Provide two different binaries")
    benchmark(opt.prefix.resolve(), programs, opt.output.resolve(),
              json.loads(ARCHIVE.read_text(encoding="utf-8")))
