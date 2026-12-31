//! Convert selected GFF3 records without modifying the collinearity engine.
use mcscanx_rs::annotation::{read_positions, Format, Selection};
use mcscanx_rs::io::reader;
use std::collections::HashSet;
use std::fs::OpenOptions;
use std::io::{BufRead, Write};
use std::process::ExitCode;

const HELP: &str = "\
mcscanx-gff3 — convert GFF3 positions to the four-column MCScanX format

Usage:
  mcscanx-gff3 annotations.gff3 -o genomes.gff [options]
  mcscanx-gff3 --species aa A.gff3 --species bb B.gff3 -o genomes.gff [options]

Options:
  -o, --output FILE       New output file. Existing files are never replaced
  --species XX FILE       Prefix chromosome names with XX_ (two ASCII letters)
  --feature TYPE          gene (default), mRNA or transcript, case-sensitive
  --id-attr KEY           Attribute matching the BLAST identifiers (default ID)
  --strip-id-prefix TEXT  Require and remove this literal prefix from every selected ID
  --check-blast FILE      Check non-self hits for matching query and subject IDs
  -h, --help              Show this help
  -v, --version           Show the version

Files ending in .gz are decompressed on the fly. Use - for a GFF3 stream on standard input. IDs must be unique across inputs.
All selected features are kept. No isoform or protein mapping is inferred.";

struct Options {
    inputs: Vec<(String, String)>,
    selection: Selection,
    output: String,
    blast: Option<String>,
}

fn options(mut args: impl Iterator<Item = String>) -> Result<Options, String> {
    let mut opt = Options {
        inputs: Vec::new(),
        selection: Selection::default(),
        output: String::new(),
        blast: None,
    };
    let mut codes = HashSet::new();
    while let Some(arg) = args.next() {
        let (key, mut inline) = match arg.split_once('=') {
            Some((flag, "")) if flag.starts_with("--") => {
                return Err(format!("{flag} needs a value"))
            }
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_owned())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .take()
                .or_else(|| args.next())
                .ok_or_else(|| format!("{arg} needs a value"))
        };
        match key {
            "-o" | "--output" if opt.output.is_empty() => opt.output = value()?,
            "--feature" => opt.selection.feature = value()?,
            "--id-attr" => opt.selection.attribute = value()?,
            "--strip-id-prefix" => opt.selection.strip = value()?,
            "--check-blast" if opt.blast.is_none() => opt.blast = Some(value()?),
            "--species" => {
                let code = value()?;
                if code.len() != 2 || !code.bytes().all(|c| c.is_ascii_alphabetic()) {
                    return Err("Each species code must contain two ASCII letters".into());
                }
                if !codes.insert(code.clone()) {
                    return Err(format!("Repeated species code {code}"));
                }
                opt.inputs.push((format!("{code}_"), value()?));
            }
            "-" => opt.inputs.push((String::new(), arg)),
            _ if arg.starts_with('-') => return Err(format!("Unknown or repeated option {arg}")),
            _ => opt.inputs.push((String::new(), arg)),
        }
    }
    if opt.output.is_empty() || opt.output == "-" || opt.inputs.is_empty() {
        return Err("Provide an input and a new output file with -o. See --help".into());
    }
    if opt.inputs.len() > 1 && opt.inputs.iter().any(|(prefix, _)| prefix.is_empty()) {
        return Err("For multiple files, use --species XX FILE for each".into());
    }
    if opt.inputs.iter().filter(|(_, file)| file == "-").count() > 1 {
        return Err("Standard input can only be read once".into());
    }
    opt.selection.validate()?;
    Ok(opt)
}

#[derive(Default)]
struct Table {
    ids: HashSet<String>,
    rows: String,
}

// Opt-in streaming audit. Hold only the ID set and one BLAST line in memory.
fn check_blast(path: &str, ids: &HashSet<String>) -> Result<(), String> {
    let mut input = reader(path)?;
    let mut line = String::new();
    let (mut row, mut hits, mut matched) = (0u64, 0u64, 0u64);
    let mut blank = false;
    loop {
        line.clear();
        if input
            .read_line(&mut line)
            .map_err(|e| format!("{path}: {e}"))?
            == 0
        {
            break;
        }
        row += 1;
        let record = line.trim_end_matches(['\r', '\n']);
        if record.is_empty() {
            blank = true;
            continue;
        }
        if blank {
            return Err(format!("{path}:{row}: data after an empty line"));
        }
        let mut cols = record.split('\t');
        let a = cols.next().unwrap_or("");
        let b = cols.next().unwrap_or("");
        if a.is_empty() || b.is_empty() || cols.nth(8).is_none() {
            return Err(format!(
                "{path}:{row}: expected tabular BLAST hits with column 11"
            ));
        }
        if a == b {
            continue;
        }
        hits += 1;
        if ids.contains(a) && ids.contains(b) {
            matched += 1;
        }
    }
    eprintln!("{path}: {matched}/{hits} non-self BLAST rows have both IDs in the table");
    if matched == 0 {
        return Err("No usable ID pairs. Check --feature, --id-attr and BLAST IDs".into());
    }
    if matched != hits {
        eprintln!(
            "Warning: {} rows have unmatched IDs and will be ignored by MCScanX",
            hits - matched
        );
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        println!("{HELP}");
        return Ok(());
    }
    if args == ["-v"] || args == ["--version"] {
        println!("mcscanx-gff3 {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    let opt = options(args.into_iter())?;
    if opt.blast.as_deref() == Some("-") && opt.inputs.iter().any(|(_, path)| path == "-") {
        return Err("Cannot read both BLAST and GFF3 from standard input".into());
    }
    let mut table = Table::default();
    for (prefix, path) in &opt.inputs {
        let n = read_positions(path, Format::Gff3, &opt.selection, |pos| {
            use std::fmt::Write as _;
            mcscanx_rs::annotation::check_html_name(&pos.chrom)?;
            if table.ids.contains(&pos.id) {
                return Err(format!(
                    "Repeated ID {:?}. Supply one record per unique BLAST identifier",
                    pos.id
                ));
            }
            writeln!(
                &mut table.rows,
                "{prefix}{}\t{}\t{}\t{}",
                pos.chrom, pos.id, pos.start, pos.end
            )
            .unwrap();
            table.ids.insert(pos.id);
            Ok(())
        })?;
        eprintln!("{path}: {n} {} records", opt.selection.feature);
    }
    if let Some(path) = &opt.blast {
        check_blast(path, &table.ids)?;
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&opt.output)
        .map_err(|e| format!("Cannot create {}: {e}", opt.output))?;
    file.write_all(table.rows.as_bytes())
        .map_err(|e| format!("{}: {e}", opt.output))?;
    eprintln!("Wrote {} positions to {}", table.ids.len(), opt.output);
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("mcscanx-gff3: {message}");
            ExitCode::FAILURE
        }
    }
}
