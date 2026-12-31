use flate2::{write::GzEncoder, Compression};
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

const GFF: &str = include_str!("../examples/tiny.gff");
const GFF3: &str = include_str!("../examples/tiny.gff3");
const HITS: &str = include_str!("../examples/tiny.blast");
const EXPECTED: &[u8] = include_bytes!("../examples/tiny.expected");

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(bytes).unwrap();
    enc.finish().unwrap()
}

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path =
            std::env::temp_dir().join(format!("mcscanx-pipeline-{}-{id}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
    fn put(&self, path: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(path), data).unwrap();
    }
    fn read(&self, path: &str) -> Vec<u8> {
        fs::read(self.0.join(path)).unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_mcscanx-rs"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn ok(&self, args: &[&str]) {
        let out = self.run(args);
        assert!(out.status.success(), "{args:?} {out:?}");
    }
    fn fail(&self, args: &[&str]) {
        let out = self.run(args);
        assert_eq!(out.status.code(), Some(1), "{args:?} {out:?}");
        assert!(!self.0.join("out.collinearity").exists());
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn explicit_inputs_gff3_bed_and_concatenated_gzip_are_equivalent() {
    let c = Case::new();
    c.put("a.gff3.gz", gzip(GFF3.as_bytes()));
    c.put("table.gz", gzip(GFF.as_bytes()));
    let mut bed = String::from("track name=example\n");
    for line in GFF.lines() {
        let x: Vec<_> = line.split('\t').collect();
        bed.push_str(&format!(
            "{}\t{}\t{}\t{}\t0\t-\n",
            x[0],
            x[2].parse::<i32>().unwrap() - 1,
            x[3],
            x[1]
        ));
    }
    c.put("a.bed.gz", gzip(bed.as_bytes()));
    let (a, b) = HITS.as_bytes().split_at(91);
    c.put("pairs.tsv.gz", [gzip(a), gzip(b)].concat());
    for (flag, path, prefix) in [
        ("--gff", "a.gff3.gz", "one/a"),
        ("--bed", "a.bed.gz", "two/b"),
        ("--gff", "table.gz", "three/c"),
    ] {
        c.ok(&[
            flag,
            path,
            "--blast",
            "pairs.tsv.gz",
            "--out",
            prefix,
            "--threads",
            "2",
            "--tsv",
            "-a",
        ]);
        assert_eq!(c.read(&format!("{prefix}.collinearity")), EXPECTED);
        assert!(!c.0.join(format!("{prefix}.html")).exists());
    }
    let table = c.read("one/a.tsv");
    assert_eq!(table, c.read("two/b.tsv"));
    assert_eq!(table, c.read("three/c.tsv"));
    let text = std::str::from_utf8(&table).unwrap();
    assert_eq!(text.lines().count(), 13);
    assert_eq!(text.lines().next().unwrap(),"block_id\tchr1\tgene1\tpos1\tchr2\tgene2\tpos2\tstrand\tblock_score\tblock_evalue\thit_evalue");
    for (i, row) in text.lines().skip(1).enumerate() {
        let n = i + 1;
        let pos = n * 1000;
        assert_eq!(
            row,
            format!("0\taa1\taa{n:02}\t{pos}\tbb1\tbb{n:02}\t{pos}\t+\t600.0\t1.2e-14\t1e-50")
        );
    }
}

#[test]
fn transcript_selection_and_compressed_converter_use_the_same_ids() {
    let c = Case::new();
    let source = GFF3
        .replace("\tgene\t", "\tmRNA\t")
        .replace("ID=", "Name=rna:");
    c.put("a.gz", gzip(source.as_bytes()));
    c.put("b.gz", gzip(HITS.as_bytes()));
    let opts = [
        "--feature",
        "mRNA",
        "--id-attr",
        "Name",
        "--strip-id-prefix",
        "rna:",
    ];
    let out = Command::new(env!("CARGO_BIN_EXE_mcscanx-gff3"))
        .current_dir(&c.0)
        .args(["a.gz", "--check-blast", "b.gz", "-o", "converted.gff"])
        .args(opts)
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(c.read("converted.gff"), GFF.as_bytes());
    c.ok(&[
        &["--gff3", "a.gz", "--blast", "b.gz", "--out", "demo", "-a"][..],
        &opts,
    ]
    .concat());
    assert_eq!(c.read("demo.collinearity"), EXPECTED);
}

#[test]
fn no_html_preserves_tandems_and_pairwise_still_skips_them() {
    let c = Case::new();
    let blast = format!("{HITS}aa01\taa02\t99\t1\t0\t0\t1\t1\t1\t1\t1e-10\t7\n");
    for prefix in ["classic", "pairs", "tandems"] {
        c.put(&format!("{prefix}.gff"), GFF);
        c.put(&format!("{prefix}.blast"), &blast);
    }
    c.ok(&["classic"]);
    c.ok(&["tandems", "--no-html", "--tsv"]);
    c.ok(&["pairs", "--no-html", "-a"]);
    assert_eq!(c.read("classic.tandem"), b"aa01,aa02\n");
    assert_eq!(c.read("classic.tandem"), c.read("tandems.tandem"));
    assert!(c.0.join("classic.html/aa1.html").exists());
    for prefix in ["pairs", "tandems"] {
        assert!(!c.0.join(format!("{prefix}.html")).exists());
        assert_eq!(
            c.read("classic.collinearity"),
            c.read(&format!("{prefix}.collinearity"))
        );
    }
    assert!(!c.0.join("pairs.tandem").exists());
    assert!(!c.0.join("classic.tsv").exists());
}

#[test]
fn tandem_rows_follow_the_cpp_combined_key_order() {
    let c = Case::new();
    c.put(
        "case.gff",
        "aa1\tz\t1\t1\naa1\ta\t2\t2\naa1\ta!\t3\t3\naa1\ty\t4\t4\naa1\ta1\t5\t5\n",
    );
    let mut hits = String::new();
    for (q, s) in [("a", "z"), ("y", "a!"), ("y", "a1"), ("a1", "y")] {
        hits.push_str(&format!("{q}\t{s}\t99\t1\t0\t0\t1\t1\t1\t1\t1e-10\t7\n"));
    }
    c.put("case.blast", hits);
    // Both C++ references sort the keys a!&y, a&z, a1&y, then emit in genomic order.
    for args in [&["case"][..], &["case", "--no-html"]] {
        c.ok(args);
        assert_eq!(c.read("case.tandem"), b"a!,y\nz,a\ny,a1\n");
        fs::remove_file(c.0.join("case.tandem")).unwrap();
    }
}

#[test]
fn chromosome_pages_never_replace_each_other() {
    let c = Case::new();
    c.put("case.gff", GFF.replace("bb1\t", "AA1\t"));
    c.put("case.blast", "");
    c.put("probe", "");
    let aliases = c.0.join("PROBE").exists();
    // Check both a fresh directory and a classic rerun.
    for _ in 0..2 {
        let out = c.run(&["case"]);
        let first = String::from_utf8(c.read("case.html/AA1.html")).unwrap();
        assert!(first.contains("bb01"));
        if aliases {
            assert_eq!(out.status.code(), Some(1));
            assert!(String::from_utf8_lossy(&out.stderr).contains("--no-html"));
        } else {
            assert!(out.status.success());
            assert_ne!(c.read("case.html/aa1.html"), first.as_bytes());
        }
    }
    c.ok(&["case", "--no-html"]);
}

#[test]
fn prefix_prefers_plain_files_and_gzip_corruption_is_reported() {
    let c = Case::new();
    c.put("out.gff.gz", gzip(GFF.as_bytes()));
    let mut data = gzip(HITS.as_bytes());
    data.pop();
    c.put("out.blast.gz", data);
    c.fail(&["out", "-a"]);
    c.put("out.blast.gz", gzip(HITS.as_bytes()));
    c.ok(&["out", "-a"]);
    assert_eq!(c.read("out.collinearity"), EXPECTED);
    c.put("out.gff.gz", b"not gzip");
    c.put("out.gff", GFF);
    c.ok(&["out", "-a"]);
    assert_eq!(c.read("out.collinearity"), EXPECTED);
}

#[test]
fn reject_invalid_intervals_ambiguous_ids_missing_overlap_and_output_collisions() {
    let c = Case::new();
    c.put("hits", HITS);
    for bed in [
        "x\t0\t0\ta",
        "x\t-1\t3\ta",
        "x\t3\t5",
        "x\t0\t5\t.",
        "x\t0\t3\ta\nx\t4\t10\ta",
        "x\t0\t5\tabsent",
        "x\t0\t2147483648\tid",
    ] {
        c.put("genes", bed);
        c.fail(&["--bed", "genes", "--blast", "hits", "--out", "out"]);
    }
    c.put("genes", GFF3);
    for args in [
        vec!["--gff3", "genes", "--out", "out"],
        vec![
            "--gff3", "genes", "--bed", "genes", "--blast", "hits", "--out", "out",
        ],
        vec![
            "prefix", "--gff3", "genes", "--blast", "hits", "--out", "out",
        ],
        vec![
            "--gff3",
            "genes",
            "--blast",
            "hits",
            "--out",
            "out",
            "--feature",
            "CDS",
        ],
        vec![
            "--gff3",
            "genes",
            "--blast",
            "hits",
            "--out",
            "out",
            "--threads",
            "0",
        ],
        vec!["--gff3", "-", "--blast", "-", "--out", "out"],
        vec![
            "--bed",
            "genes",
            "--blast",
            "hits",
            "--out",
            "out",
            "--feature",
            "gene",
        ],
    ] {
        c.fail(&args);
    }
    c.put("out.tsv", HITS);
    c.fail(&[
        "--gff3", "genes", "--blast", "out.tsv", "--out", "out", "--tsv",
    ]);
    assert_eq!(c.read("out.tsv"), HITS.as_bytes());
}

/// Fixed-width identifiers like those assigned in the public wheat panel must
/// survive reciprocal hits, changed row order, and independent lookup tables.
#[test]
fn short_numeric_identifiers_preserve_the_complete_classic_output() {
    fn rename(input: &str) -> String {
        let mut text = input.to_owned();
        for (old, new) in [("aa", "wa"), ("bb", "wb")] {
            for i in 1..=12 {
                text = text.replace(&format!("{old}{i:02}"), &format!("{new}{i:06}"));
            }
        }
        text
    }

    let case = Case::new();
    let expected = rename(std::str::from_utf8(EXPECTED).unwrap());
    case.put("panel.gff", rename(GFF));
    let hits = rename(HITS);
    let mut reversed = String::new();
    for row in hits.lines().rev() {
        let mut fields: Vec<_> = row.split('\t').collect();
        fields.swap(0, 1);
        reversed.push_str(&fields.join("\t"));
        reversed.push('\n');
    }
    for (threads, data) in [("1", hits.clone()), ("4", reversed + &hits)] {
        case.put("panel.blast", data);
        case.ok(&["panel", "-a", "-t", threads]);
        assert_eq!(case.read("panel.collinearity"), expected.as_bytes());
        fs::remove_file(case.0.join("panel.collinearity")).unwrap();
    }
}

const HOMOLOGY: &str = env!("CARGO_BIN_EXE_mcscanx-h-rs");
const CLASSIFIER: &str = env!("CARGO_BIN_EXE_duplicate_gene_classifier-rs");

impl Case {
    fn tool(&self, tool: &str, args: &[&str], success: bool) -> String {
        let out = Command::new(tool)
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.success(), success, "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

#[test]
fn homology_uses_positions_and_genespace_options() {
    let c = Case::new();
    assert!(c
        .tool(HOMOLOGY, &["-h"], true)
        .lines()
        .next()
        .unwrap()
        .contains("prefix_fn"));
    let mut genes = String::new();
    let mut hits = String::new();
    for i in 1..=6 {
        genes.push_str(&format!("aa1\t0_{i}\t{i}\t{i}\nbb1\t1_{i}xxxx\t{i}\t{i}\n"));
        hits.push_str(&format!("0_{i}\t1_{i}xxxx\t100\n"));
    }
    c.put("mcs.gff", genes);
    c.put("mcs.homology", hits);
    for m in ["5", "25"] {
        c.tool(
            HOMOLOGY,
            &["-a", "-b", "2", "-c", "2", "-m", m, "-s", "5", "mcs"],
            true,
        );
        assert!(!String::from_utf8(c.read("mcs.collinearity"))
            .unwrap()
            .contains("## Alignment"));
        c.tool(HOMOLOGY, &["-a", "-c2", "-m", m, "-e1", "mcs"], true);
        assert!(String::from_utf8(c.read("mcs.collinearity"))
            .unwrap()
            .contains("score=300.0 e_value=0.00015 N=6"));
    }
}

#[test]
fn reciprocal_scores_compressed_inputs_and_protection() {
    let c = Case::new();
    c.put("a.gff3.gz", gzip(GFF3.as_bytes()));
    let pairs = (1..=12)
        .map(|i| format!("aa{i:02}\tbb{i:02}\t100\nbb{i:02}\taa{i:02}\t20\n"))
        .collect::<String>();
    c.put("b.gz", gzip(pairs.as_bytes()));
    for (mode, score) in [("-c0", "0"), ("-c1", "2e+01"), ("-c2", "1e+02")] {
        let path = format!("case{mode}");
        let args = [
            "--gff3",
            "a.gff3.gz",
            "--homology",
            "b.gz",
            "--out",
            &path,
            "--tsv",
            "--threads=2",
            mode,
            "-a",
        ];
        let log = c.tool(HOMOLOGY, &args, true);
        assert!(log.contains("aa&bb\t12\t12\t100"));
        let tsv = String::from_utf8(c.read(&format!("{path}.tsv"))).unwrap();
        assert!(tsv.lines().next().unwrap().ends_with("homology_score"));
        assert_eq!(
            tsv.lines()
                .skip(1)
                .filter(|s| s.ends_with(&format!("\t{score}")))
                .count(),
            12
        );
        c.tool(HOMOLOGY, &args, false);
    }
    c.put("p.gff", GFF);
    c.put("p.homology", "aa01\tbb01\n");
    c.tool(HOMOLOGY, &["p", "-a"], true);
    for option in ["-c2", "-c3", "-n5", "--legacy-evalue", "--blast"] {
        c.tool(HOMOLOGY, &["p", option], false);
    }
    c.fail(&["-c2", "p"]);
    c.fail(&["-t2", "--threads=2", "p"]);
}

#[test]
fn classifier_priority_and_strict_distance_cutoff() {
    let c = Case::new();
    let mut genes = GFF.replace("bb1\t", "aa2\t");
    for i in 1..=15 {
        genes.push_str(&format!("aa3\tz{i}\t{i}\t{i}\n"));
    }
    let mut hits = HITS.to_string();
    for (a, b) in [("z1", "z2"), ("z2", "z4"), ("z5", "z15"), ("aa01", "aa02")] {
        hits.push_str(&format!(
            "{a}\t{b}\t95\t300\t10\t0\t1\t300\t1\t300\t1e-50\t500\n"
        ));
    }
    c.put("one.gff", genes);
    c.put("one.blast.gz", gzip(hits.as_bytes()));
    c.tool(CLASSIFIER, &["one", "-t1"], true);
    let output = String::from_utf8(c.read("one.gene_type")).unwrap();
    assert_eq!(output.lines().filter(|l| l.ends_with("\t4")).count(), 24);
    assert!(output.contains("z1\t3\nz2\t3\nz3\t0\nz4\t2\nz5\t1\n"));
    assert!(!c.0.join("one.collinearity").exists());
    c.tool(CLASSIFIER, &["-n1", "one"], true);
    assert!(String::from_utf8(c.read("one.gene_type"))
        .unwrap()
        .contains("z1\t1\nz2\t1\n"));
    c.tool(
        CLASSIFIER,
        &[
            "--gff",
            "one.gff",
            "--blast",
            "one.blast.gz",
            "--out",
            "one",
        ],
        false,
    );
    for option in ["-n-1", "-c2", "-b1", "--tsv", "-a", "--no-html"] {
        c.tool(CLASSIFIER, &["one", option], false);
    }
}

#[test]
fn pipeline_long_options_and_non_file_chromosome_names() {
    let c = Case::new();
    c.put("a.gff3", GFF3.replace("aa1\t", "aa%2F1\t"));
    c.put("b.blast", HITS);
    let common = [
        "--gff3=a.gff3",
        "--feature=gene",
        "--id-attr=ID",
        "--blast=b.blast",
        "--threads=1",
    ];
    for (mode, prefix) in [("-a", "pairs"), ("--no-html", "tandem")] {
        let out = format!("--out={prefix}");
        let mut args = common.to_vec();
        args.extend([mode, &out]);
        c.ok(&args);
        let text = String::from_utf8(c.read(&format!("{prefix}.collinearity"))).unwrap();
        assert!(text.contains("aa/1&bb1"));
    }
    let mut args = common.to_vec();
    args.push("--out=html");
    c.fail(&args);
    assert!(!c.0.join("html.collinearity").exists());
    for bad in ["--no-html=1", "--tsv=yes", "--threads=", "--out="] {
        c.fail(&["p", bad]);
    }
}
