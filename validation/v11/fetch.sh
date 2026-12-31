#!/usr/bin/env bash
# Stage sources on a networked node. No package installation or compilation.
set -euo pipefail
out=$(realpath "$1")
fetch() {
    local dir=$out/$1 url=$2 ref=$3
    mkdir "$dir"
    git -C "$dir" init --quiet
    git -C "$dir" fetch --quiet --depth 1 "$url" "$ref"
    git -C "$dir" checkout --quiet --detach FETCH_HEAD
    test "$(git -C "$dir" rev-parse HEAD)" = "$ref"
}
fetch GENESPACE https://github.com/jtlovell/GENESPACE.git 7561036be821e333c1dfb52461ccec7222e95582
if [[ ${2:-} == --cluster ]]; then
    fetch MCScanX https://github.com/wyp1125/MCScanX.git 0956cb8f900c152e2be8ba3196829e50ab454b94
    fetch data.table https://github.com/Rdatatable/data.table.git 4152c6cff80c60896e86b80f8b1c901a4ae93354
fi
