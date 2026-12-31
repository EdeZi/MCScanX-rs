use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

struct Case(PathBuf);
impl Case {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("gff3-{}-{id}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn file(&self, name: &str, data: &str) {
        fs::write(self.0.join(name), data).unwrap();
    }

    fn convert(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_mcscanx-gff3"))
            .current_dir(&self.0)
            .args(["-o", "case.gff"])
            .args(args)
            .output()
            .unwrap()
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn matches_the_classic_position_file_and_output() {
    let c = Case::new();
    c.file("x.gff3", include_str!("../examples/tiny.gff3"));
    c.file("case.blast", include_str!("../examples/tiny.blast"));
    let out = c.convert(&["x.gff3", "--feature=gene", "--check-blast=case.blast"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        fs::read(c.0.join("case.gff")).unwrap(),
        include_bytes!("../examples/tiny.gff")
    );
    let status = Command::new(env!("CARGO_BIN_EXE_mcscanx-rs"))
        .current_dir(&c.0)
        .args(["case", "-a"])
        .status()
        .unwrap();
    assert!(status.success());
    assert_eq!(
        fs::read(c.0.join("case.collinearity")).unwrap(),
        include_bytes!("../examples/tiny.expected")
    );
}

#[test]
fn explicit_transcripts_two_species_and_escaped_values() {
    let c = Case::new();
    c.file("a", "##gff-version 3\r\n# test\r\n1\ts\tgene\t1\t20\t.\t+\t.\tID=g1\r\n1\ts\tmRNA\t2\t18\t.\t-\t.\tID=t1;Name=rna-A%3B1+2;Parent=g1\r\n##FASTA\r\n>1\r\nACGT\r\n");
    c.file("b", "1\ts\tmRNA\t1\t9\t.\t+\t.\tName=rna-B%3D2;ID=t2\n");
    let out = c.convert(&[
        "--species",
        "aa",
        "a",
        "--species",
        "bb",
        "b",
        "--feature",
        "mRNA",
        "--id-attr",
        "Name",
        "--strip-id-prefix",
        "rna-",
    ]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        fs::read_to_string(c.0.join("case.gff")).unwrap(),
        "aa_1\tA;1+2\t2\t18\nbb_1\tB=2\t1\t9\n"
    );
}

#[test]
fn rejects_ambiguous_or_malformed_positions_without_leaving_output() {
    let c = Case::new();
    let row = "chr1\ts\tgene\t1\t9\t.\t+\t.\t";
    for bad in [
        "Name=n",
        "ID=one;ID=two",
        "ID=a,b",
        "ID=a%2Cb",
        "ID=x%20y",
        "ID=x%Q2",
        "ID=x%09z",
        "ID=a&b",
        "ID=",
    ] {
        c.file("a", &format!("{row}{bad}\n"));
        let out = c.convert(&["a"]);
        assert!(!out.status.success(), "{bad}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("a:1:"));
        assert!(!c.0.join("case.gff").exists());
    }
    for bad in [
        "chr1\tid\t12\t24",
        "chr1\ts\tgene\t99\t9\t.\t+\t.\tID=a",
        "chr1\ts\tgene\t0\t10\t.\t+\t.\tID=a",
        "chr1\ts\tgene\t1\t3000000000\t.\t+\t.\tID=a",
        "chr1\ts\tCDS\t1\t9\t.\t+\t0\tID=a",
        "..%2Fchr1\ts\tgene\t1\t9\t.\t+\t.\tID=a",
    ] {
        c.file("a", bad);
        assert!(!c.convert(&["a"]).status.success(), "{bad}");
        assert!(!c.0.join("case.gff").exists());
    }
}

#[test]
fn duplicate_ids_and_zero_overlap_fail_and_existing_file_is_safe() {
    let c = Case::new();
    c.file("a", "1\ts\tgene\t1\t9\t.\t+\t.\tID=a\n");
    c.file("b", "2\ts\tgene\t2\t7\t.\t+\t.\tID=a\n");
    assert!(!c
        .convert(&["--species", "aa", "a", "--species", "bb", "b"])
        .status
        .success());
    assert!(!c
        .convert(&["--species", "aa", "a", "--species", "aa", "b"])
        .status
        .success());
    c.file("hits", "a\tb\t95\t1\t0\t0\t1\t1\t1\t1\t1e-10\t3\n");
    assert!(!c.convert(&["a", "--check-blast", "hits"]).status.success());
    assert!(!c.0.join("case.gff").exists());
    c.file("case.gff", "keep me");
    assert!(!c.convert(&["a"]).status.success());
    assert_eq!(fs::read_to_string(c.0.join("case.gff")).unwrap(), "keep me");
}
