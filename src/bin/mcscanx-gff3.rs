//! Convert selected GFF3 records without modifying the collinearity engine.
use std::collections::HashSet;
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Write};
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

Use - for a GFF3 stream on standard input. IDs must be unique across inputs.
All selected features are kept. No isoform or protein mapping is inferred.";

struct Options {
    inputs: Vec<(String, String)>,
    feature: String,
    attribute: String,
    strip: String,
    output: String,
    blast: Option<String>,
}

fn options(mut args: impl Iterator<Item = String>) -> Result<Options, String> {
    let mut opt = Options {
        inputs: Vec::new(),
        feature: "gene".into(),
        attribute: "ID".into(),
        strip: String::new(),
        output: String::new(),
        blast: None,
    };
    let mut codes = HashSet::new();
    while let Some(arg) = args.next() {
        let mut value = || args.next().ok_or_else(|| format!("{arg} needs a value"));
        match arg.as_str() {
            "-o" | "--output" if opt.output.is_empty() => opt.output = value()?,
            "--feature" => opt.feature = value()?,
            "--id-attr" => opt.attribute = value()?,
            "--strip-id-prefix" => opt.strip = value()?,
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
    if !matches!(opt.feature.as_str(), "gene" | "mRNA" | "transcript") {
        return Err(
            "Choose gene, mRNA or transcript. Split CDS/exon rows need prior aggregation".into(),
        );
    }
    if opt.attribute.is_empty() || opt.attribute.contains([';', '=', ',']) {
        return Err("Expected one attribute name for --id-attr".into());
    }
    Ok(opt)
}

// Split attributes before decoding. A plus sign is literal in GFF3.
fn decode(raw: &str) -> Result<String, String> {
    if !raw.contains('%') {
        return Ok(raw.to_owned());
    }
    let mut bytes = raw.bytes();
    let mut out = Vec::with_capacity(raw.len());
    while let Some(b) = bytes.next() {
        if b == b'%' {
            let mut hex = || {
                bytes
                    .next()
                    .and_then(|v| (v as char).to_digit(16))
                    .ok_or("Malformed percent escape")
            };
            out.push((16 * hex()? + hex()?) as u8);
        } else {
            out.push(b);
        }
    }
    String::from_utf8(out).map_err(|_| "Invalid UTF-8 after percent decoding".into())
}

fn identifier(attributes: &str, opt: &Options) -> Result<String, String> {
    let mut found = None;
    for field in attributes.split(';').filter(|s| !s.is_empty()) {
        let (key, value) = field
            .split_once('=')
            .ok_or("Expected GFF3 key=value attributes")?;
        if key == opt.attribute {
            if found.is_some() || value.contains(',') {
                return Err(format!("Ambiguous {} attribute", opt.attribute));
            }
            found = Some(value);
        }
    }
    let raw = found.ok_or_else(|| format!("Missing {} on {}", opt.attribute, opt.feature))?;
    let mut id = decode(raw)?;
    if !id.starts_with(&opt.strip) {
        return Err(format!("ID {id:?} lacks required prefix {:?}", opt.strip));
    }
    if !opt.strip.is_empty() {
        id.drain(..opt.strip.len());
    }
    valid_field(&id)?;
    if id.contains(',') {
        return Err("A comma in a gene ID is ambiguous in .tandem output".into());
    }
    Ok(id)
}

fn valid_field(value: &str) -> Result<(), String> {
    if value.is_empty()
        || value == "."
        || value.contains('&')
        || value.chars().any(|c| c.is_whitespace() || c.is_control())
    {
        return Err(format!("Invalid MCScanX identifier {value:?}"));
    }
    Ok(())
}

#[derive(Default)]
struct Table {
    ids: HashSet<String>,
    rows: String,
}

fn add_record(line: &str, prefix: &str, opt: &Options, table: &mut Table) -> Result<(), String> {
    let mut fields = line.split('\t');
    let mut cols = [""; 9];
    for col in &mut cols {
        *col = fields
            .next()
            .ok_or("Expected nine tab-separated GFF3 columns")?;
    }
    if fields.next().is_some() {
        return Err("Extra tab in GFF3 record".into());
    }
    if cols[2] != opt.feature {
        return Ok(());
    }
    let pos = |s: &str| {
        s.parse::<i32>()
            .ok()
            .filter(|&v| v > 0)
            .ok_or("Expected positive 32-bit GFF3 coordinates")
    };
    let (start, end) = (pos(cols[3])?, pos(cols[4])?);
    if end < start {
        return Err("GFF3 end precedes start".into());
    }
    let chrom = decode(cols[0])?;
    valid_field(&chrom)?;
    if chrom.contains(['/', '\\']) || cfg!(windows) && chrom.contains(':') {
        return Err(format!("Unsafe chromosome name for HTML output {chrom:?}"));
    }
    let id = identifier(cols[8], opt)?;
    if table.ids.contains(&id) {
        return Err(format!(
            "Repeated ID {id:?}. Supply one record per unique BLAST identifier"
        ));
    }
    use std::fmt::Write as _;
    writeln!(&mut table.rows, "{prefix}{chrom}\t{id}\t{start}\t{end}").unwrap();
    table.ids.insert(id);
    Ok(())
}

fn reader(path: &str) -> Result<Box<dyn BufRead>, String> {
    if path == "-" {
        Ok(Box::new(io::stdin().lock()))
    } else {
        let file = File::open(path).map_err(|e| format!("{path}: {e}"))?;
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

fn read_features(path: &str, prefix: &str, opt: &Options, table: &mut Table) -> Result<(), String> {
    let before = table.ids.len();
    for (index, line) in reader(path)?.lines().enumerate() {
        let line = line.map_err(|e| format!("{path}:{}: {e}", index + 1))?;
        if line.trim_end() == "##FASTA" {
            break;
        }
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        add_record(&line, prefix, opt, table).map_err(|e| format!("{path}:{}: {e}", index + 1))?;
    }
    if before == table.ids.len() {
        return Err(format!(
            "{path}: no {} records. Check --feature",
            opt.feature
        ));
    }
    eprintln!(
        "{path}: {} {} records",
        table.ids.len() - before,
        opt.feature
    );
    Ok(())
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
        read_features(path, prefix, &opt, &mut table)?;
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
