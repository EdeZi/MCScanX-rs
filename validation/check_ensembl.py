#!/usr/bin/env python3
"""Independent field-by-field check on the specific Ensembl Plants release 60 file."""
import argparse
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile

SHA = "aa845e700335e44cfbccfaa233fe1d648bc0b9efa1f8cbfc8c5c5b5550a9eba7"


def check(binary, data, feature, prefix, count):
    expected = []
    for line in data.splitlines():
        if line.startswith(b"#"):
            continue
        fields = line.split(b"\t")
        if len(fields) != 9 or fields[2] != feature:
            continue
        ids = [s[3:] for s in fields[8].split(b";") if s.startswith(b"ID=")]
        if len(ids) != 1 or not ids[0].startswith(prefix):
            raise ValueError(f"Unexpected attributes in {line!r}")
        expected.append(b"\t".join([b"at_" + fields[0], ids[0][len(prefix):], fields[3], fields[4]]))
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "at.gff"
        subprocess.run([binary, "--species", "at", "-", "--feature", feature.decode(),
                        "--strip-id-prefix", prefix.decode(), "-o", output], input=data, check=True)
        result = output.read_bytes()
        if len(expected) != count or result != b"\n".join(expected) + b"\n":
            raise ValueError("Unexpected count or table content")
        print(feature.decode(), count, hashlib.sha256(result).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("annotation", type=Path)
    args = parser.parse_args()
    raw = args.annotation.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        parser.error("Expected the pinned Arabidopsis TAIR10.60 GFF3 archive")
    data = gzip.decompress(raw)
    check(args.binary.resolve(), data, b"gene", b"gene:", 27655)
    check(args.binary.resolve(), data, b"mRNA", b"transcript:", 48359)
