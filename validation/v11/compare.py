#!/usr/bin/env python3
"""Build a one-change C++ control and test both companion programs on Linux."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess as sp
import sys
import time

UPSTREAM = "0956cb8f900c152e2be8ba3196829e50ab454b94"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(src, out, rust):
    def git(*args):
        return sp.check_output(["git", "-C", src, *args], text=True).strip()

    if git("rev-parse", "HEAD") != UPSTREAM or git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError(f"Expected clean MCScanX {UPSTREAM}")
    # Compile a pristine snapshot. No edits to either checkout.
    pristine = out / "source"
    pristine.mkdir()
    for name in git("ls-files").splitlines():
        if name.endswith((".h", ".cc")) and "/" not in name:
            shutil.copyfile(src / name, pristine / name)
    text = (pristine / "read_homology.cc").read_bytes()
    marker = b"cur_score.score = MATCH_SCORE;"
    if text.count(marker) != 1:
        raise ValueError("Unexpected read_homology.cc")
    patch = (b"cur_score.x_mid = gene_map[it->gene1].mid;\n"
             b"        cur_score.y_mid = gene_map[it->gene2].mid;\n        " + marker)
    (pristine / "initialized.cc").write_bytes(text.replace(marker, patch))
    hom = "struct mcscan_h read_homology out_homology dagchainer msa permutation"
    cls = "struct dup_classifier read_data out_utils dagchainer cls permutation"
    cmds = []
    for name, opt, units in [
        ("upstream", "-O2", hom), ("unoptimized", "-O0", hom),
        ("control", "-O2", hom.replace("read_homology", "initialized")),
        ("classifier", "-O2", cls),
    ]:
        exe = out / name
        cmd = ["g++", opt, *[x + ".cc" for x in units.split()], "-o", str(exe)]
        sp.run(cmd, check=True, cwd=pristine)
        cmds.append(cmd)
    for name, file in [("rust", "mcscanx-h-rs"), ("classes", "duplicate_gene_classifier-rs")]:
        shutil.copy2(rust / file, out / name)
    metadata = dict(upstream=UPSTREAM, host=platform.platform(), builds=cmds,
                    compiler=sp.check_output(["g++", "--version"], text=True).splitlines()[0],
                    source=sha(pristine / "read_homology.cc"), control=sha(pristine / "initialized.cc"),
                    binaries={n: sha(out / n) for n in
                              ("upstream", "unoptimized", "control", "classifier", "rust", "classes")})
    (out / "build.json").write_text(json.dumps(metadata, indent=2) + "\n")


def tiny(path, n, reverse=False):
    genes, hits = [], []
    for i in range(1, n + 1):
        genes += [f"aa1\t0_{i}\t{i}\t{i}", f"bb1\t1_{i}xxxx\t{i}\t{i}"]
        j = n + 1 - i if reverse else i
        hits.append(f"0_{i}\t1_{j}xxxx\t100")
    if reverse:
        hits.extend(["1_1xxxx\t0_12\t10", "0_4\t1_8xxxx\t55"])
    (path / "mcs.gff").write_text("\n".join(genes) + "\n")
    (path / "mcs.homology").write_text("\n".join(hits) + "\n")


def compare(src, out):
    failures = []
    rows = []
    def check(label, fixture, args, classifier=False, witness=False):
        root = out / label
        root.mkdir()
        if callable(fixture):
            fixture(root)
        else:
            for ext in ["gff", "blast" if classifier else "homology"]:
                shutil.copyfile(src / "data" / f"{fixture}.{ext}", root / f"mcs.{ext}")
        inputs = list(root.glob("mcs.*"))
        results = {}
        engines = ["classifier", "classes"] if classifier else ["control", "rust"]
        if not classifier:
            engines += ["upstream"]
            if witness:
                engines += ["unoptimized"]
        for engine in engines:
            for t in ([1, 4] if engine in ("rust", "classes") else [1]):
                variant = f"{engine}-{t}"
                d = root / variant
                d.mkdir()
                for file in inputs:
                    (d / file.name).symlink_to(file)
                cmd = [out / engine, *args]
                if engine in ("rust", "classes"):
                    cmd += ["-t", str(t)]
                cmd.append("mcs")
                start = time.monotonic()
                # Relative prefixes also avoid upstream's fixed-size path buffers.
                with (d / "stdout.log").open("w") as log:
                    p = sp.run(cmd, cwd=d, stdout=log, stderr=sp.STDOUT, timeout=900)
                dest = d / ("mcs.gene_type" if classifier else "mcs.collinearity")
                files = {str(f.relative_to(d)): sha(f) for f in sorted(d.rglob("mcs.*"))
                         if f.is_file() and not f.is_symlink()}
                files.update({str(f.relative_to(d)): sha(f) for f in sorted(d.glob("mcs.html/*"))})
                headers = []
                if dest.exists() and not classifier:
                    headers = [s for s in dest.read_text().splitlines() if s.startswith("## Alignment")]
                valid = p.returncode == 0 and dest.exists()
                results[variant] = dict(files=files, status=p.returncode, blocks=len(headers),
                                        first=headers[:1], seconds=round(time.monotonic()-start, 6))
                if not valid:
                    failures.append(f"{label} {variant} failed (see stdout.log)")
        ref = results[engines[0]+"-1"]
        for k, v in results.items():
            v["matches_control"] = v["files"] == ref["files"] and v["status"] == 0
            if k.startswith(("classes-", "rust-")) and not v["matches_control"]:
                failures.append(f"{label}: {k} differs from {engines[0]}")
        if label == "four-species":
            for variant, v in results.items():
                col = root / variant / "mcs.collinearity"
                if col.is_file():
                    anchors = [l for l in col.read_bytes().splitlines() if not l.startswith(b"#") and l.strip()]
                    v["anchors"] = len(anchors)
                    v["anchor_sha256"] = hashlib.sha256(b"\n".join(anchors)).hexdigest()
                    print(label, variant, v["blocks"], "blocks", len(anchors), "anchors", v["anchor_sha256"])
        if witness:
            relaxed = "-e" in args
            if ref["blocks"] != int(relaxed) or (relaxed and "e_value=0.00015 N=6" not in ref["first"][0]):
                failures.append(f"{label}: unexpected six-anchor control")
            print(label, {k: (v["blocks"], v["first"]) for k,v in results.items()}, flush=True)
        rows.append(dict(case=label, args=args, inputs={f.name: sha(f) for f in inputs}, results=results))
        (out / "report.json").write_text(json.dumps(dict(cases=rows, failures=failures), indent=2) + "\n")

    for m in ["25", "5"]:
        for relax in [False, True]:
            args = ["-a", "-b", "2", "-c", "2", "-m", m, "-s", "5"]
            check(f"six-m{m}-" + ("relaxed" if relax else "default"),
                  lambda d: tiny(d, 6), args + (["-e", "1"] if relax else []), witness=True)
    for c in ["0","1","2"]:
        check("reverse-" + c, lambda d: tiny(d, 12, True), ["-c", c])
    check("four-species", "at_gm_pt_vv", ["-a", "-c", "1"])
    for n in ["1", "10"]:
        check("arabidopsis-" + n, "at", ["-n", n], classifier=True)
    print(f"{len(rows)} cases. Unmodified C++ differences:",
          [row["case"] for row in rows if any(not v["matches_control"]
          for k,v in row["results"].items() if k.startswith(("upstream-", "unoptimized-")))])
    if failures:
        sys.exit("\n".join(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("rust_bin", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True)
    build(args.source.resolve(), output, args.rust_bin.resolve())
    compare(args.source.resolve(), output)
