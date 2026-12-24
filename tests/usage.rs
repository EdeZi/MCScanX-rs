use mcscanx_rs::cli::parse_args;
use mcscanx_rs::types::Params;
use std::fs;

fn parse(args: &[&str]) -> Result<Option<Params>, String> {
    parse_args(std::iter::once("mcscanx-rs").chain(args.iter().copied()).map(str::to_string))
}

#[test]
fn cli_requires_one_prefix_and_valid_ranges() {
    for args in [
        vec!["a", "b"], vec!["a", "--", "b"], vec!["a", "-b3"],
        vec!["a", "-t0"], vec!["a", "-k0"], vec!["a", "-s-1"],
        vec!["a", "-m-1"], vec!["a", "-w-1"], vec!["a", "-eNaN"],
        vec!["a", "-einf"], vec!["a", "-e-1"], vec!["a", "-k2147483647"],
    ] {
        assert!(parse(&args).is_err(), "{args:?}");
    }
    let params = parse(&["-t2", "-g", "-2", "--", "-prefix"]).unwrap().unwrap();
    assert_eq!(params.prefix, "-prefix");
    assert_eq!(params.gap_penalty, -2);
}

#[test]
fn reject_invalid_records_before_replacing_results() {
    let dir = std::env::temp_dir().join(format!("mcscanx_bad_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let prefix = dir.join("test");
    let result = prefix.with_extension("collinearity");
    fs::write(&result, "preserve").unwrap();
    let params = Params { prefix: prefix.to_string_lossy().into(), ..Params::default() };
    let genes = "aa1\tA\t100\naa1\tB\t200\n";
    for (gff, blast, expected) in [
        ("aa1 A 100\n", "", ".gff:1"),
        ("aa1\tA\tbad\n", "", ".gff:1"),
        ("aa1\tA\t100\n\naa1\tB\t200", "", ".gff:3"),
        ("../aa1\tA\t100", "", ".gff:1"),
        (genes, "A\tB\n", ".blast:1"),
        (genes, "A\tB\t99\t1\t0\t0\t1\t1\t1\t1\tNaN\t3", ".blast:1"),
    ] {
        fs::write(prefix.with_extension("gff"), gff).unwrap();
        fs::write(prefix.with_extension("blast"), blast).unwrap();
        let err = mcscanx_rs::run(&params).unwrap_err();
        assert!(err.contains(expected), "{err}");
        assert_eq!(fs::read_to_string(&result).unwrap(), "preserve");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn documented_example_and_reordered_reciprocal_hits() {
    let dir = std::env::temp_dir().join(format!("mcscanx_tiny_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let prefix = dir.join("tiny");
    fs::write(prefix.with_extension("gff"), include_str!("../examples/tiny.gff")).unwrap();
    let hits = include_str!("../examples/tiny.blast");
    let reordered = hits.lines().rev().collect::<Vec<_>>().join("\n");
    let reciprocal = "bb02\taa02\t90\t300\t10\t0\t1\t300\t1\t300\t1e-10\t100";
    for input in [hits.to_owned(), format!("{reciprocal}\n{reordered}\n{reciprocal}\n")] {
        fs::write(prefix.with_extension("blast"), input).unwrap();
        let params = Params {
            prefix: prefix.to_string_lossy().into(),
            is_pairwise: true,
            ..Params::default()
        };
        let stats = mcscanx_rs::run(&params).unwrap();
        assert_eq!((stats.num_genes, stats.num_matches, stats.num_alignments), (24, 12, 1));
        assert_eq!(fs::read_to_string(prefix.with_extension("collinearity")).unwrap(),
                   include_str!("../examples/tiny.expected"));
    }
    fs::remove_dir_all(dir).unwrap();
}
