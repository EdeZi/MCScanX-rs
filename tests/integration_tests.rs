use std::fs;
use std::path::PathBuf;

use mcscanx_rs::types::Params;

fn temp_prefix(tag: &str) -> PathBuf {
    let mut dir = std::env::temp_dir();
    dir.push(format!("mcscanx_rs_test_{}_{}", tag, std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp dir");
    dir.join("sample")
}

/// Builds a rich synthetic dataset testing:
/// - Forward (`plus`) collinear block (10 anchors, 1 internal gap)
/// - Inverted (`minus`) collinear block (8 anchors)
/// - Local repeat collapsing within OVERLAP_WINDOW=5
/// - Gap > MAX_GAPS=25 splitting
/// - Self-comparison non-overlapping duplicated block vs overlapping tandem diagonal
/// - Inter- vs intra-species prefixes (`sp1`, `sp2`)
fn write_synthetic_dataset(prefix: &PathBuf) {
    let mut gff = String::new();
    // sp1: chr `aa1` with 80 genes (0..80), spacing 1000 bp
    for i in 0..80 {
        gff.push_str(&format!("aa1\taa1_g{:03}\t{}\t{}\n", i, i * 1000 + 100, i * 1000 + 800));
    }
    // sp2: chr `bb1` with 80 genes (0..80), spacing 1000 bp
    for i in 0..80 {
        gff.push_str(&format!("bb1\tbb1_g{:03}\t{}\t{}\n", i, i * 1000 + 100, i * 1000 + 800));
    }
    // sp1: chr `aa2` with 30 genes for intra-species synteny
    for i in 0..30 {
        gff.push_str(&format!("aa2\taa2_g{:03}\t{}\t{}\n", i, i * 1000 + 100, i * 1000 + 800));
    }

    let mut blast = String::new();
    let add_hit = |buf: &mut String, g1: &str, g2: &str, ev: &str| {
        buf.push_str(&format!(
            "{}\t{}\t95.0\t300\t10\t0\t1\t300\t1\t300\t{}\t500\n",
            g1, g2, ev
        ));
    };

    // 1. Forward block aa1[2..12] <-> bb1[5..15] with an extra redundant hit within OVERLAP_WINDOW=5
    for k in 0..10 {
        add_hit(
            &mut blast,
            &format!("aa1_g{:03}", 2 + k),
            &format!("bb1_g{:03}", 5 + k),
            "1e-50",
        );
        // duplicate weaker reverse hit (must deduplicate to 1e-50)
        add_hit(
            &mut blast,
            &format!("bb1_g{:03}", 5 + k),
            &format!("aa1_g{:03}", 2 + k),
            "1e-20",
        );
    }
    // Redundant hit within overlap_window=5 on y
    add_hit(&mut blast, "aa1_g005", "bb1_g010", "1e-30");

    // 2. Inverted block aa1[50..58] <-> bb1[57..50] (reverse order on bb1)
    //    Separated by > MAX_GAPS=25 from block 1 so it cannot chain with block 1.
    for k in 0..8 {
        add_hit(
            &mut blast,
            &format!("aa1_g{:03}", 50 + k),
            &format!("bb1_g{:03}", 57 - k),
            "1e-45",
        );
    }

    // 3. Self-comparison on aa1:
    //    (a) Tandem / overlapping diagonal aa1[0..7] <-> aa1[1..8] -> MUST be rejected by check_overlap
    for k in 0..7 {
        add_hit(
            &mut blast,
            &format!("aa1_g{:03}", k),
            &format!("aa1_g{:03}", k + 1),
            "1e-40",
        );
    }
    //    (b) Non-overlapping segmental duplication aa1[15..22] <-> aa1[65..72] -> MUST be kept!
    for k in 0..7 {
        add_hit(
            &mut blast,
            &format!("aa1_g{:03}", 15 + k),
            &format!("aa1_g{:03}", 65 + k),
            "1e-42",
        );
    }

    // 4. Intra-species block aa1[25..32] <-> aa2[5..12]
    for k in 0..7 {
        add_hit(
            &mut blast,
            &format!("aa1_g{:03}", 25 + k),
            &format!("aa2_g{:03}", 5 + k),
            "1e-60",
        );
    }

    // 5. Self-hit (must be ignored)
    add_hit(&mut blast, "aa1_g000", "aa1_g000", "0.0");

    fs::write(format!("{}.gff", prefix.display()), gff).expect("write gff");
    fs::write(format!("{}.blast", prefix.display()), blast).expect("write blast");
}

#[test]
fn test_synthetic_blocks_and_thread_determinism() {
    let p1 = temp_prefix("t1");
    let p4 = temp_prefix("t4");
    write_synthetic_dataset(&p1);
    write_synthetic_dataset(&p4);

    let mut params1 = Params::default();
    params1.prefix = p1.to_string_lossy().to_string();
    params1.is_pairwise = true;
    params1.threads = 1;

    let mut params4 = params1.clone();
    params4.prefix = p4.to_string_lossy().to_string();
    params4.threads = 4;

    let stats1 = mcscanx_rs::run(&params1).expect("run t=1");
    let stats4 = mcscanx_rs::run(&params4).expect("run t=4");

    assert_eq!(stats1.num_genes, 190);
    assert_eq!(stats1.num_alignments, 4, "Expected 4 blocks: aa1&aa1 dup, aa1&aa2, aa1&bb1 plus, aa1&bb1 minus");
    assert_eq!(stats1.num_alignments, stats4.num_alignments);

    let out1 = fs::read_to_string(format!("{}.collinearity", p1.display())).unwrap();
    let out4 = fs::read_to_string(format!("{}.collinearity", p4.display())).unwrap();
    assert_eq!(out1, out4, "Multithreaded output must be bit-for-bit identical to single-threaded");

    assert!(out1.contains("aa1&aa1 plus"));
    assert!(out1.contains("aa1&aa2 plus"));
    assert!(out1.contains("aa1&bb1 plus"));
    assert!(out1.contains("aa1&bb1 minus"));

    let _ = fs::remove_dir_all(p1.parent().unwrap());
    let _ = fs::remove_dir_all(p4.parent().unwrap());
}

#[test]
fn test_in_synteny_modes_and_tandem_output() {
    let p_intra = temp_prefix("intra");
    let p_inter = temp_prefix("inter");
    write_synthetic_dataset(&p_intra);
    write_synthetic_dataset(&p_inter);

    // -b 1: intra-species only (aa1&aa1, aa1&aa2) + test full MSA/tandem output (is_pairwise=false)
    let mut params_intra = Params::default();
    params_intra.prefix = p_intra.to_string_lossy().to_string();
    params_intra.in_synteny = 1;
    params_intra.is_pairwise = false;
    params_intra.threads = 2;
    let stats_intra = mcscanx_rs::run(&params_intra).expect("run intra");
    assert_eq!(stats_intra.num_alignments, 2);

    let tandem = fs::read_to_string(format!("{}.tandem", p_intra.display())).unwrap();
    assert!(tandem.contains("aa1_g000,aa1_g001"));

    // -b 2: inter-species only (aa1&bb1 plus & minus)
    let mut params_inter = Params::default();
    params_inter.prefix = p_inter.to_string_lossy().to_string();
    params_inter.in_synteny = 2;
    params_inter.is_pairwise = true;
    params_inter.threads = 2;
    let stats_inter = mcscanx_rs::run(&params_inter).expect("run inter");
    assert_eq!(stats_inter.num_alignments, 2);

    let _ = fs::remove_dir_all(p_intra.parent().unwrap());
    let _ = fs::remove_dir_all(p_inter.parent().unwrap());
}

#[test]
fn test_legacy_evalue_mode_and_determinism() {
    let p_leg1 = temp_prefix("leg1");
    let p_leg4 = temp_prefix("leg4");
    write_synthetic_dataset(&p_leg1);
    write_synthetic_dataset(&p_leg4);

    let mut params1 = Params::default();
    params1.prefix = p_leg1.to_string_lossy().to_string();
    params1.is_pairwise = true;
    params1.legacy_evalue = true;
    params1.threads = 1;

    let mut params4 = params1.clone();
    params4.prefix = p_leg4.to_string_lossy().to_string();
    params4.threads = 4;

    let stats1 = mcscanx_rs::run(&params1).expect("run legacy t=1");
    let stats4 = mcscanx_rs::run(&params4).expect("run legacy t=4");

    assert_eq!(stats1.num_alignments, 4);
    assert_eq!(stats1.num_alignments, stats4.num_alignments);

    let out1 = fs::read_to_string(format!("{}.collinearity", p_leg1.display())).unwrap();
    let out4 = fs::read_to_string(format!("{}.collinearity", p_leg4.display())).unwrap();
    assert_eq!(out1, out4, "Legacy e-value mode must be thread-deterministic");

    let _ = fs::remove_dir_all(p_leg1.parent().unwrap());
    let _ = fs::remove_dir_all(p_leg4.parent().unwrap());
}
