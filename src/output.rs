//! Exact port of MCScanX `out_utils.cc` including C99 `printf("%.*g")` formatting.

use std::fs::File;
use std::io::{BufWriter, Write};

use crate::types::{Dataset, Params, SegFeat};

/// Formats `val` identically to C99/glibc `printf("%.*g", prec, val)`
/// (including 2-digit zero-padded exponents `e-05` / `e+10` and trailing-zero stripping).
pub fn fmt_c_g(val: f64, prec: usize) -> String {
    if val.is_nan() {
        return "nan".to_string();
    }
    if val.is_infinite() {
        return if val.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }

    let p = prec.max(1);
    let sign = if val.is_sign_negative() { "-" } else { "" };
    let x = val.abs();

    if x == 0.0 {
        return format!("{}0", sign);
    }

    // Rust's scientific formatting performs IEEE round-half-to-even with `p` significant digits.
    let sci = format!("{:.*e}", p - 1, x);
    let (mant_str, exp_str) = sci.split_once('e').unwrap();
    let exp: i32 = exp_str.parse().unwrap();

    if exp < -4 || exp >= p as i32 {
        // Scientific notation: trim trailing zeros in mantissa, pad exponent to >= 2 digits.
        let mant_clean = if mant_str.contains('.') {
            mant_str.trim_end_matches('0').trim_end_matches('.')
        } else {
            mant_str
        };
        let exp_sign = if exp < 0 { '-' } else { '+' };
        let exp_abs = exp.unsigned_abs();
        format!("{}{}e{}{:02}", sign, mant_clean, exp_sign, exp_abs)
    } else {
        // Fixed notation: place decimal point according to `exp`.
        let digits: String = mant_str.chars().filter(|&c| c != '.').collect();
        let fixed = if exp >= 0 {
            let split_at = (exp + 1) as usize;
            if split_at >= digits.len() {
                let mut s = digits;
                for _ in 0..(split_at - s.len()) {
                    s.push('0');
                }
                s
            } else {
                let int_part = &digits[..split_at];
                let frac_part = digits[split_at..].trim_end_matches('0');
                if frac_part.is_empty() {
                    int_part.to_string()
                } else {
                    format!("{}.{}", int_part, frac_part)
                }
            }
        } else {
            let zeros = (-exp - 1) as usize;
            let mut s = String::with_capacity(2 + zeros + digits.len());
            s.push_str("0.");
            for _ in 0..zeros {
                s.push('0');
            }
            s.push_str(&digits);
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        };
        format!("{}{}", sign, fixed)
    }
}

/// Writes `<prefix>.collinearity` identically to MCScanX `print_align()`.
pub fn write_collinearity(
    path: &str,
    dataset: &Dataset,
    segs: &[SegFeat],
    params: &Params,
) -> Result<(), String> {
    let file = File::create(path).map_err(|e| format!("Can't open {} to write: {}", path, e))?;
    let mut w = BufWriter::with_capacity(4 << 20, file);

    // Parameters header (exact match to `print_params`)
    writeln!(w, "############### Parameters ###############").map_err(|e| e.to_string())?;
    writeln!(w, "# MATCH_SCORE: {}", params.match_score).map_err(|e| e.to_string())?;
    writeln!(w, "# MATCH_SIZE: {}", params.match_size).map_err(|e| e.to_string())?;
    writeln!(w, "# GAP_PENALTY: {}", params.gap_penalty).map_err(|e| e.to_string())?;
    writeln!(w, "# OVERLAP_WINDOW: {}", params.overlap_window).map_err(|e| e.to_string())?;
    writeln!(w, "# E_VALUE: {}", fmt_c_g(params.e_value, 6)).map_err(|e| e.to_string())?;
    writeln!(w, "# MAX GAPS: {}", params.max_gaps).map_err(|e| e.to_string())?;

    // Collinear gene count via O(N) bitflag vector
    let mut seen = vec![false; dataset.genes.len()];
    let mut n_collinear: usize = 0;
    for seg in segs {
        for &pid in &seg.pids {
            let bm = &dataset.matches[pid as usize];
            let g1 = bm.gene1_id as usize;
            let g2 = bm.gene2_id as usize;
            if !seen[g1] {
                seen[g1] = true;
                n_collinear += 1;
            }
            if !seen[g2] {
                seen[g2] = true;
                n_collinear += 1;
            }
        }
    }

    let n_all = dataset.genes.len();
    let pct = if n_all > 0 {
        100.0 * (n_collinear as f64) / (n_all as f64)
    } else {
        0.0
    };

    writeln!(w, "############### Statistics ###############").map_err(|e| e.to_string())?;
    writeln!(
        w,
        "# Number of collinear genes: {}, Percentage: {:.2}",
        n_collinear, pct
    )
    .map_err(|e| e.to_string())?;
    writeln!(w, "# Number of all genes: {}", n_all).map_err(|e| e.to_string())?;
    writeln!(w, "##########################################").map_err(|e| e.to_string())?;

    for (i, seg) in segs.iter().enumerate() {
        let mol_pair = &dataset.mol_pairs[seg.mol_pair_idx].label;
        let strand = if seg.same_strand { "plus" } else { "minus" };
        writeln!(
            w,
            "## Alignment {}: score={:.1} e_value={} N={} {} {}",
            i,
            seg.score,
            fmt_c_g(seg.e_value, 2),
            seg.pids.len(),
            mol_pair,
            strand
        )
        .map_err(|e| e.to_string())?;

        for (j, &pid) in seg.pids.iter().enumerate() {
            let bm = &dataset.matches[pid as usize];
            let g1 = &dataset.genes[bm.gene1_id as usize].name;
            let g2 = &dataset.genes[bm.gene2_id as usize].name;
            let ev_str = fmt_c_g(bm.score, 1);
            writeln!(w, "{:3}-{:3}:\t{}\t{}\t{:>7}", i, j, g1, g2, ev_str)
                .map_err(|e| e.to_string())?;
        }
    }

    w.flush().map_err(|e| e.to_string())
}

/// Emit the same ordered anchors with their input start positions. Do not
/// collapse repeated occurrences or infer orientation from individual hits.
pub fn write_tsv(path: &str, data: &Dataset, segs: &[SegFeat]) -> std::io::Result<()> {
    write_hits_tsv(path, data, segs, false)
}

pub(crate) fn write_hits_tsv(
    path: &str,
    data: &Dataset,
    segs: &[SegFeat],
    homology: bool,
) -> std::io::Result<()> {
    let hit_column = if homology {
        "homology_score"
    } else {
        "hit_evalue"
    };
    let mut out = BufWriter::with_capacity(1 << 20, File::create(path)?);
    writeln!(out,"block_id\tchr1\tgene1\tpos1\tchr2\tgene2\tpos2\tstrand\tblock_score\tblock_evalue\t{hit_column}")?;
    for (i, seg) in segs.iter().enumerate() {
        let strand = if seg.same_strand { "+" } else { "-" };
        let block_ev = fmt_c_g(seg.e_value, 2);
        for &pid in &seg.pids {
            let hit = &data.matches[pid as usize];
            let a = &data.genes[hit.gene1_id as usize];
            let b = &data.genes[hit.gene2_id as usize];
            writeln!(
                out,
                "{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{strand}\t{:.1}\t{block_ev}\t{}",
                data.mols[a.mol_id as usize],
                a.name,
                a.mid,
                data.mols[b.mol_id as usize],
                b.name,
                b.mid,
                seg.score,
                fmt_c_g(hit.score, 1)
            )?;
        }
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fmt_c_g_matches_glibc() {
        assert_eq!(fmt_c_g(1e-5, 6), "1e-05");
        assert_eq!(fmt_c_g(1.23e-10, 2), "1.2e-10");
        assert_eq!(fmt_c_g(0.0, 2), "0");
        assert_eq!(fmt_c_g(1e-50, 1), "1e-50");
        assert_eq!(fmt_c_g(0.00012, 2), "0.00012");
        assert_eq!(fmt_c_g(0.000012, 2), "1.2e-05");
        assert_eq!(fmt_c_g(3.5e-8, 1), "4e-08");
        assert_eq!(fmt_c_g(0.0005, 1), "0.0005");
        assert_eq!(fmt_c_g(1.0, 1), "1");
        assert_eq!(fmt_c_g(10.0, 1), "1e+01");
        assert_eq!(fmt_c_g(0.999, 2), "1");
        assert_eq!(format!("{:>7}", fmt_c_g(1e-50, 1)), "  1e-50");
    }
}
