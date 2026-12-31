#!/usr/bin/env bash
# GENESPACE fans out across processes. Use one thread per invocation.
set -euo pipefail
if [[ $1 == -h ]]; then exec "$MC_BIN/rust" -h; fi
trap 'touch "$MC_CALLS/FAILED"' ERR
if [[ " $* " == *" -m 25 "* ]]; then
    python3 "$MC_SCRIPT" "$@"
else
    "$MC_BIN/rust" -t 1 "$@"
    printf '1\n' >> "$MC_CALLS/refinements.txt"
fi
