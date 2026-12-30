"""Check archived RC1 measurements using the Python standard library, without the genomes."""
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "validation" / "results"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check():
    record = json.loads((DATA / "rc1-1.0.0.json").read_bytes())
    table = DATA / "rc1-1.0.0.tsv"
    sources = DATA / "rc1-sources.sha256"
    require(hashlib.sha256(sources.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == record["source_manifest_sha256"], "Source manifest changed")
    for line in sources.read_text().splitlines():
        expected, file = line.split("  ", 1)
        blob = (ROOT / file).read_bytes().replace(b"\r\n", b"\n")
        # The cluster used the internal 1.0.0 label before packaging rc.1.
        # Only the version field of this crate may differ in the two Cargo files.
        if file in ("Cargo.toml", "Cargo.lock"):
            prefix = b'[package]\n' if file == "Cargo.toml" else b'[[package]]\n'
            prefix += b'name = "mcscanx-rs"\nversion = "'
            blob = blob.replace(prefix + b'1.0.0-rc.1"', prefix + b'1.0.0"', 1)
        require(hashlib.sha256(blob).hexdigest() == expected, "Source mismatch: " + file)
    normalized = table.read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(normalized).hexdigest() == record["table_sha256"], "Timing table changed")
    rows = list(csv.DictReader(normalized.decode().splitlines(), delimiter="\t"))
    panels = record["panels"]
    required = {"wheat", "D3-threads", "wheat-threads"}
    require(set(panels) in (required, required | {"D3"}) and len(rows) == 8*len(panels), "Panels")
    for key, panel in panels.items():
        name = key.split("-")[0]
        threads = key.endswith("-threads")
        which = "threads" if threads else "engines"
        a, b = ("rust", "rust4") if threads else ("cpp", "rust")
        require(panel["arms"] == [a, b] and panel["byte_identical"] == [True]*4, key)
        sample = [r for r in rows if r["dataset"] == name and r["comparison"] == which]
        require([r["program"] for r in sample] == [a, b, b, a, b, a, a, b], key+" order")
        for i, row in enumerate(sample):
            require(row["sha256"] == panel["output"] and int(row["round"]) == i//2+1
                    and int(row["position"]) == i%2+1, key+" row")
        mids = []
        for program in (a, b):
            times = [Decimal(r["seconds"]) for r in sample if r["program"] == program]
            rss = [int(r["peak_rss_kib"]) for r in sample if r["program"] == program]
            stats = panel["statistics"][program]
            require(min(times)>0 and min(rss)>0 and median(times)==Decimal(stats["median_s"])
                    and [min(times), max(times)]==list(map(Decimal,stats["range_s"]))
                    and median(rss)==stats["median_rss_kib"], key+" statistics")
            mids.append(median(times))
        ratio = mids[0]/mids[1]
        require(round(ratio,4)==Decimal(panel["ratio_of_medians"]), key+" ratio")
        print(f"{key}: {mids[0]} s / {mids[1]} s = {ratio:.2f}x")
    archive = json.loads((DATA / "public-0.2.1.json").read_bytes())["cases"]
    require(len(record["public_examples"]) == len(archive) == 8, "Missing public checks")
    for ref in archive:
        label = ref["case"] + "_" + ref["mode"]
        item = record["public_examples"][label]
        require(item["cpp_full"] == ref["hashes"] and item["matches_archive"] is True, label)
        require(item["checks"] == [{"output": mode, "round": 0, "exact": True}
                                   for mode in ("pairwise", "full")], label)
    require(record["verified_primary"] == 32 and record["format_checks"] == 32, "Check count")
    print("Source hashes, timing table, summaries and public reference hashes verified.")


if __name__ == "__main__":
    check()
