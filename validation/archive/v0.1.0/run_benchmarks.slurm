#!/bin/bash
#SBATCH --job-name=mcscanx_rs_bench
#SBATCH --partition=cpu-dedicated
#SBATCH --account=dedicated-cpu@cirad-normal
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --output=/scratch/users/grardl/MCScanX-rs/logs/mcscanx_rs_bench.%j.out
#SBATCH --error=/scratch/users/grardl/MCScanX-rs/logs/mcscanx_rs_bench.%j.err

set -euo pipefail

module load io-local
module load Rust/1.91.1-GCCcore-14.3.0
module load bioinfo-cirad
module load mcscanx/2

REPO="/scratch/users/grardl/MCScanX-rs"
SYNT="/scratch/users/grardl/ABBA_BABA_Saccharum_Miscanthus/03_annotations/02_syntelogs_MCScanX_Olivier"
DATA="${REPO}/benchmarks/data"
RES="${REPO}/benchmarks/results"
mkdir -p "${REPO}/logs" "${DATA}" "${RES}"

cd "${REPO}"

echo "=== [1/5] Compilation MCScanX-rs (release) + tests unitaires ==="
cargo test --offline
cargo build --release --offline
MCSCANX_RS="${REPO}/target/release/mcscanx-rs"
MCSCANX="$(command -v MCScanX)"
echo "MCScanX-rs : ${MCSCANX_RS}"
echo "MCScanX    : ${MCSCANX}"

SUMMARY="${RES}/benchmark_summary.tsv"
printf "dataset\tlabel\tn_genes\tn_blast_hits\ttool\tthreads\twall_sec\tmax_rss_mb\tn_alignments\tn_collinear_genes\tdiff_lines_vs_mcscanx\tsha256\n" > "${SUMMARY}"

run_timed() {
    local ds="$1" label="$2" ngenes="$3" nhits="$4" tool="$5" threads="$6" prefix="$7" ref_col="$8" extra="${9:-}"
    local tag="${tool}"
    [[ -n "${extra}" ]] && tag="${tool}_legacy"
    local tfile="${RES}/${ds}_${tag}_t${threads}.time"
    local col="${prefix}.collinearity"
    rm -f "${col}"

    if [[ -x /usr/bin/time ]]; then
        if [[ "${tool}" == "MCScanX" ]]; then
            /usr/bin/time -f "%e\t%M" -o "${tfile}" "${MCSCANX}" -a "${prefix}" > "${RES}/${ds}_${tag}_t${threads}.log" 2>&1
        else
            /usr/bin/time -f "%e\t%M" -o "${tfile}" "${MCSCANX_RS}" -a ${extra} -t "${threads}" "${prefix}" > "${RES}/${ds}_${tag}_t${threads}.log" 2>&1
        fi
    else
        local t0 t1
        t0=$(date +%s.%N)
        if [[ "${tool}" == "MCScanX" ]]; then
            "${MCSCANX}" -a "${prefix}" > "${RES}/${ds}_${tag}_t${threads}.log" 2>&1
        else
            "${MCSCANX_RS}" -a ${extra} -t "${threads}" "${prefix}" > "${RES}/${ds}_${tag}_t${threads}.log" 2>&1
        fi
        t1=$(date +%s.%N)
        awk -v a="${t0}" -v b="${t1}" 'BEGIN{printf "%.3f\t0\n", b-a}' > "${tfile}"
    fi

    local wall rss_kb rss_mb n_aln n_colg diff_l sha
    wall=$(awk '{print $1}' "${tfile}")
    rss_kb=$(awk '{print $2}' "${tfile}")
    rss_mb=$(awk -v k="${rss_kb}" 'BEGIN{printf "%.1f", k/1024.0}')
    n_aln=$(grep -c '^## Alignment ' "${col}" || true)
    n_colg=$(awk '/^# Number of collinear genes:/{gsub(",","",$6); print $6}' "${col}")
    sha=$(sha256sum "${col}" | awk '{print $1}')

    if [[ -n "${ref_col}" && -f "${ref_col}" && -s "${ref_col}" ]]; then
        diff_l=$(diff -u "${ref_col}" "${col}" | wc -l || true)
    else
        diff_l="NA"
    fi

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "${ds}" "${label}" "${ngenes}" "${nhits}" "${tag}" "${threads}" "${wall}" "${rss_mb}" "${n_aln}" "${n_colg}" "${diff_l}" "${sha}" >> "${SUMMARY}"
    echo "  [${ds}] ${tag} (t=${threads}) : ${wall}s | MaxRSS=${rss_mb} Mo | aln=${n_aln} | colg=${n_colg} | diff=${diff_l}"
}

# ==============================================================================
# JEU 1 : 2 génomes diploïdes réels (Sorghum bicolor + Erianthus rufipilus)
# ==============================================================================
echo "=== [2/5] Préparation et benchmark Jeu 1 : Sb + Ruf (2 diploïdes) ==="
cat "${SYNT}/inputs/per_genome/Sb.gff" "${SYNT}/inputs/per_genome/Ruf.gff" > "${DATA}/D1_2dip_mcscanx.gff"
cp "${DATA}/D1_2dip_mcscanx.gff" "${DATA}/D1_2dip_rustscan.gff"
awk -F'\t' '$1 ~ /^(Sb|Ruf)__/ && $2 ~ /^(Sb|Ruf)__/' "${SYNT}/results/all_11gen.blast" > "${DATA}/D1_2dip_mcscanx.blast"
ln -sf "${DATA}/D1_2dip_mcscanx.blast" "${DATA}/D1_2dip_rustscan.blast"

D1_NG=$(wc -l < "${DATA}/D1_2dip_mcscanx.gff")
D1_NH=$(wc -l < "${DATA}/D1_2dip_mcscanx.blast")
run_timed "D1_2dip" "2 diploids (Sb + Ruf)" "${D1_NG}" "${D1_NH}" "MCScanX" 1 "${DATA}/D1_2dip_mcscanx" ""
for T in 1 8 32; do
    run_timed "D1_2dip" "2 diploids (Sb + Ruf)" "${D1_NG}" "${D1_NH}" "MCScanX-rs" "${T}" "${DATA}/D1_2dip_rustscan" ""
done
for T in 1 8 32; do
    run_timed "D1_2dip" "2 diploids (Sb + Ruf)" "${D1_NG}" "${D1_NH}" "MCScanX-rs" "${T}" "${DATA}/D1_2dip_rustscan" "${DATA}/D1_2dip_mcscanx.collinearity" "--legacy-evalue"
done

# ==============================================================================
# JEU 2 : 4 génomes (Sb + Ruf + Mfl + Np-X autotétraploïde)
# ==============================================================================
echo "=== [3/5] Préparation et benchmark Jeu 2 : Sb + Ruf + Mfl + Npx (4 génomes, jusqu'à 4x) ==="
cat "${SYNT}/inputs/per_genome/Sb.gff" \
    "${SYNT}/inputs/per_genome/Ruf.gff" \
    "${SYNT}/inputs/per_genome/Mfl.gff" \
    "${SYNT}/inputs/per_genome/Npx.gff" > "${DATA}/D2_4gen_mcscanx.gff"
cp "${DATA}/D2_4gen_mcscanx.gff" "${DATA}/D2_4gen_rustscan.gff"
awk -F'\t' '$1 ~ /^(Sb|Ruf|Mfl|Npx)__/ && $2 ~ /^(Sb|Ruf|Mfl|Npx)__/' "${SYNT}/results/all_11gen.blast" > "${DATA}/D2_4gen_mcscanx.blast"
ln -sf "${DATA}/D2_4gen_mcscanx.blast" "${DATA}/D2_4gen_rustscan.blast"

D2_NG=$(wc -l < "${DATA}/D2_4gen_mcscanx.gff")
D2_NH=$(wc -l < "${DATA}/D2_4gen_mcscanx.blast")
run_timed "D2_4gen" "4 genomes (Sb+Ruf+Mfl+Npx)" "${D2_NG}" "${D2_NH}" "MCScanX" 1 "${DATA}/D2_4gen_mcscanx" ""
for T in 1 8 32; do
    run_timed "D2_4gen" "4 genomes (Sb+Ruf+Mfl+Npx)" "${D2_NG}" "${D2_NH}" "MCScanX-rs" "${T}" "${DATA}/D2_4gen_rustscan" ""
done
for T in 1 8 32; do
    run_timed "D2_4gen" "4 genomes (Sb+Ruf+Mfl+Npx)" "${D2_NG}" "${D2_NH}" "MCScanX-rs" "${T}" "${DATA}/D2_4gen_rustscan" "${DATA}/D2_4gen_mcscanx.collinearity" "--legacy-evalue"
done

# ==============================================================================
# JEU 3 : 11 génomes polyploïdes complets (all_11gen : 1,53 M gènes, 66,15 M hits)
# ==============================================================================
echo "=== [4/5] Benchmark Jeu 3 : all_11gen complet (11 polyploïdes, 1,53 M gènes, 66,15 M hits) ==="
ln -sf "${SYNT}/inputs/all_11gen.gff" "${DATA}/D3_11gen_rustscan.gff"
ln -sf "${SYNT}/results/all_11gen.blast" "${DATA}/D3_11gen_rustscan.blast"
ln -sf "${SYNT}/inputs/all_11gen.gff" "${DATA}/D3_11gen_rustscan_legacy.gff"
ln -sf "${SYNT}/results/all_11gen.blast" "${DATA}/D3_11gen_rustscan_legacy.blast"

D3_NG=$(wc -l < "${SYNT}/inputs/all_11gen.gff")
D3_NH=$(wc -l < "${SYNT}/results/all_11gen.blast")
REF_11=""
if [[ -s "${SYNT}/results/all_11gen.collinearity" ]]; then
    REF_11="${SYNT}/results/all_11gen.collinearity"
    echo "  Référence MCScanX 11 génomes trouvée et non vide : ${REF_11}"
else
    echo "  Note : ${SYNT}/results/all_11gen.collinearity encore en cours (job 12973674) -> comparaison diff à faire dès qu'il termine."
fi

for T in 1 8 32; do
    run_timed "D3_11gen" "11 polyploids (all_11gen)" "${D3_NG}" "${D3_NH}" "MCScanX-rs" "${T}" "${DATA}/D3_11gen_rustscan" ""
done
for T in 8 32; do
    run_timed "D3_11gen" "11 polyploids (all_11gen)" "${D3_NG}" "${D3_NH}" "MCScanX-rs" "${T}" "${DATA}/D3_11gen_rustscan_legacy" "${REF_11}" "--legacy-evalue"
done

echo "=== [5/5] Récapitulatif benchmark_summary.tsv ==="
column -t -s $'\t' "${SUMMARY}"
echo "TERMINÉ."
