#!/usr/bin/env python3
"""GENESPACE entry point. Record just the child wall clock and RSS on Linux."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess as sp
import sys
import time

from cxx_env import engine_env

bin_dir = Path(os.environ["MC_BIN"])
if sys.argv[1:] == ["-h"]:
    os.execv(bin_dir / "rust", ["MCScanX_h", "-h"])
engine = os.environ["MC_ENGINE"]
stem = os.environ["MC_STEM"]
cmd = [bin_dir / ("rust" if engine.startswith("rust") else engine)]
if engine.startswith("rust"):
    cmd += ["-t", engine[-1]]
cmd += sys.argv[1:]
prefix = Path(sys.argv[-1])
digest = hashlib.sha256()
for ext in [".gff", ".homology"]:
    with prefix.with_suffix(ext).open("rb") as f:
        inner = hashlib.sha256()
        for chunk in iter(lambda: f.read(1048576), b""):
            inner.update(chunk)
        digest.update(inner.digest())
env = engine_env(engine)
with open(stem+".log", "w") as log:
    start = time.perf_counter()
    result = sp.run(cmd, env=env, stdout=log, stderr=sp.STDOUT)
    seconds = time.perf_counter()-start
dest = prefix.with_suffix(".collinearity")
if result.returncode or not dest.is_file():
    sys.exit(f"{engine} failed, see {stem}.log")
digest_out = hashlib.sha256()
anchors = blocks = 0
with dest.open("rb") as f:
    for line in f:
        digest_out.update(line)
        if line.startswith(b"## Alignment "):
            blocks += 1
        elif not line.startswith(b"#") and line.strip():
            anchors += 1
report = dict(engine=engine, status=result.returncode, inputs=digest.hexdigest(),
              output=digest_out.hexdigest(), blocks=blocks, anchors=anchors, seconds=seconds,
              rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              args=sys.argv[1:-1])
Path(stem+".json").write_text(json.dumps(report, indent=2) + "\n")
