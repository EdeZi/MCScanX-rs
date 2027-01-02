#!/usr/bin/env bash
# All bulky work and private inputs stay on the compute nodes.
set -eo pipefail
umask 077
cd -P "${SLURM_SUBMIT_DIR:?}"
root=$PWD
v="$root/repo/validation/v11"
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
hostname
# Resolve the exact C++ runtime used for compilation, outside the R/Conda
# environment. Pass the library path only to the two C++ executables.
case "$1" in
    rcheck|pair|full)
        MC_CXX_LIBDIR=$(
            module load io-local >&2
            module load GCC/14.3.0 >&2
            runtime=$(g++ -print-file-name=libstdc++.so.6)
            [[ $runtime = /* && -s $runtime ]] || exit 1
            dirname "$runtime"
        )
        export MC_CXX_LIBDIR
        echo "C++ runtime: $(realpath -e "$MC_CXX_LIBDIR/libstdc++.so.6")"
        ;;
esac
case "$1" in
    check|split|audit)
        module load io-local
        module load GCC/14.3.0
        module load Rust/1.91.1-GCCcore-14.3.0
        module load Python/3.13.5-GCCcore-14.3.0 ;;
    rcheck|pair)
        module load bioinfo-ifb
        module load r/4.4.1
        export R_LIBS_USER="$root/Rlib" ;;
    full)
        export MAMBA_ROOT_PREFIX="$root/gs-mamba"
        export CONDA_PKGS_DIRS="$MAMBA_ROOT_PREFIX/pkgs"
        unset PYTHONHOME PYTHONPATH R_HOME
        mm="$MAMBA_ROOT_PREFIX/micromamba"
        hook=$("$mm" shell hook -s bash)
        eval "$hook"
        micromamba activate "$root/gs-env"
        [[ $CONDA_PREFIX == "$root/gs-env" ]]
        export R_LIBS_USER="$root/gs-lib" ;;
    *) exit 2 ;;
esac
module list
set -u
case "$1" in
    check)
        export CARGO_TARGET_DIR="$root/target" CARGO_NET_OFFLINE=true
        rustc -Vv
        lscpu
        (cd repo && cargo test --locked --offline -j 4 && cargo build --bins --release --locked --offline -j 4)
        python3 -u "$v/compare.py" MCScanX target/release check
        ;;
    rcheck)
        mkdir -p Rlib
        if [[ -f resumed-from.txt ]]; then python3 "$v/verify_resume.py" "$root"; fi
        if ! Rscript --vanilla -e 'stopifnot(requireNamespace("data.table", quietly=TRUE), packageVersion("data.table") >= "1.14.0")'; then
            # Conda R may point to a compiler that is absent from the module.
            printf 'CC = gcc\nCXX = g++\n' > "$root/Makevars"
            R_MAKEVARS_USER="$root/Makevars" R CMD INSTALL -l "$root/Rlib" --no-docs --no-multiarch data.table
        fi
        Rscript --vanilla -e 'library(data.table); print(sessionInfo())'
        python3 --version
        mkdir smoke
        ln -s "$root/check" smoke/check
        ln -s "$root/GENESPACE" smoke/GENESPACE
        bash "$v/smoke.sh" smoke
        ;;
    split)
        python3 -u "$v/panel.py" split "$2" "$3" panel --size 12
        ;;
    pair)
        lscpu
        Rscript --vanilla "$v/pair.R" "$root" "${SLURM_ARRAY_TASK_ID:?}" 4 25
        ;;
    audit)
        python3 "$v/panel.py" summarize "$root"
        ;;
    full)
        mkdir gs-lib
        R CMD INSTALL --library="$root/gs-lib" GENESPACE
        Rscript --vanilla "$v/full.R" "$root" "$2" "${SLURM_CPUS_PER_TASK:?}"
        python3 "$v/replay.py" --audit "$root/full"
        ;;
esac
