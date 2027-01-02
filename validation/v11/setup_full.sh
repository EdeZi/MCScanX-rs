#!/usr/bin/env bash
# Run once on a networked login node. Never source the cluster's Anaconda module.
set -euo pipefail
umask 077
cd "${1:?Expected run directory}"
[[ $(uname -sm) == 'Linux x86_64' ]] || { echo "Expected a Linux x86-64 login node." >&2; exit 1; }
export MAMBA_ROOT_PREFIX="$PWD/gs-mamba"
export CONDA_PKGS_DIRS="$MAMBA_ROOT_PREFIX/pkgs"
unset PYTHONHOME PYTHONPATH R_HOME
mkdir -p "$MAMBA_ROOT_PREFIX"
mm="$MAMBA_ROOT_PREFIX/micromamba"
url=https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-1/micromamba-linux-64
sha=73ffc9f5294c552c6abf3c647a014e3076a19e6dccd01286302e923a1cba9d1d
if [[ ! -e $mm ]]; then
    tmp=$(mktemp "$MAMBA_ROOT_PREFIX/download.XXXXXXXX")
    trap 'rm -f -- "$tmp"' EXIT
    curl -fsSL --retry 3 --connect-timeout 30 "$url" -o "$tmp"
    printf '%s  %s\n' "$sha" "$tmp" | sha256sum --check
    chmod 700 "$tmp"
    mv -- "$tmp" "$mm"
    trap - EXIT
fi
printf '%s  %s\n' "$sha" "$mm" | sha256sum --check
"$mm" --version
spec="$PWD/repo/validation/v11/environment.txt"
prefix="$PWD/gs-env"
# Keep the environment and package cache local to this run across retries.
if [[ -f $prefix/conda-meta/history ]]; then
    cmp "$spec" "$MAMBA_ROOT_PREFIX/spec.txt"
elif [[ ! -e $prefix ]]; then
    "$mm" create --yes -p "$prefix" --override-channels -c conda-forge -c bioconda --file "$spec"
    cp "$spec" "$MAMBA_ROOT_PREFIX/spec.txt"
else
    echo "Incomplete environment at $prefix. Inspect it before retrying." >&2
    exit 1
fi
"$mm" list --explicit --prefix "$prefix" > gs-environment.txt
"$mm" run -p "$prefix" bash -ec '
    for tool in orthofinder diamond Rscript python3; do
        [[ $(command -v "$tool") == "$CONDA_PREFIX/bin/$tool" ]] || { echo "Missing $tool in $CONDA_PREFIX" >&2; exit 1; }
    done
    diamond version
    Rscript --vanilla -e "library(data.table); library(Biostrings); library(dbscan); library(igraph); library(R.utils); library(ggplot2)"
'
