use crate::annotation::Format;
use crate::types::{Params, Program};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub fn print_help(prog: &str) {
    help(prog, Program::Classic);
}

fn help(prog: &str, program: Program) {
    println!("[Usage] {prog} prefix_fn [options]");
    let def = Params::default();
    println!("  -k  MATCH_SCORE (default {})\n  -g  GAP_PENALTY (default {})\n  -s  MATCH_SIZE (default {})\n  -e  E_VALUE (default {:e})\n  -m  MAX_GAPS (default {})\n  -t, --threads N  Worker threads (default {})",
        def.match_score, def.gap_penalty, def.match_size, def.e_value, def.max_gaps, def.threads);
    if program != Program::Homology {
        println!(
            "  -w  OVERLAP_WINDOW for BLAST matches (default {})",
            def.overlap_window
        );
    }
    if program == Program::Classifier {
        println!("  -n N  Proximal if rank distance < N (default 10)\n  Use one genome. Writes prefix_fn.gene_type.");
    } else {
        println!("  -a  Only build pairwise blocks (.collinearity)\n  -b  0: all, 1: intra-species, 2: inter-species (default {})\n  --no-html  Keep tandem pairs, skip HTML layout\n  --tsv      Also write one row per anchor", if program == Program::Homology {2} else {0});
    }
    if program == Program::Homology {
        println!("  -c  Score in .homology column 3: 0 ignore (default), 1 minimize, 2 maximize\n  -w  Recorded for compatibility, no window collapse");
    } else {
        println!("  --legacy-evalue  Use the pre-Dec-2024 E-value calculation (before PR #77)");
    }
    let input = input_flag(program);
    println!("  --stable-ties  Use MCScanX-rs 0.1.0 tie order (default GNU reference)\n  -v  Print version\n  -h  Print this help page

Pipeline mode (use a fresh output prefix):
  {prog} (--gff FILE | --gff3 FILE | --bed FILE) {input} FILE --out PREFIX [options]
  --gff reads MCScanX positions or *.gff3. Use --gff3 for any GFF3 filename.
  --bed reads BED4+ with unique IDs. Input files ending in .gz are decompressed.
  --feature gene|mRNA|transcript  Choose GFF3 records (default gene)
  --id-attr KEY                   GFF3 ID attribute (default ID)
  --strip-id-prefix TEXT          Remove a required literal GFF3 ID prefix");
}

fn input_flag(program: Program) -> &'static str {
    if program == Program::Homology {
        "--homology"
    } else {
        "--blast"
    }
}

pub fn main_for(program: Program) {
    let result = parse_for(program, std::env::args()).and_then(|params| {
        if let Some(p) = params {
            crate::run(&p)?;
        }
        Ok(())
    });
    if let Err(message) = result {
        eprintln!("[Error] {message}");
        std::process::exit(1);
    }
}

/// Parses MCScanX-compatible CLI flags (supporting flags before or after `prefix_fn`,
/// as well as attached values such as `-k50` or `-t16`).
pub fn parse_args<I>(args: I) -> Result<Option<Params>, String>
where
    I: IntoIterator<Item = String>,
{
    parse_for(Program::Classic, args)
}

pub fn parse_for(
    program: Program,
    args: impl IntoIterator<Item = String>,
) -> Result<Option<Params>, String> {
    let argv: Vec<String> = args.into_iter().collect();
    let prog = argv.first().map(String::as_str).unwrap_or("mcscanx-rs");

    if argv.len() < 2 {
        help(prog, program);
        return Ok(None);
    }

    let mut params = Params {
        program,
        in_synteny: if program == Program::Homology { 2 } else { 0 },
        is_pairwise: program == Program::Classifier,
        ..Params::default()
    };
    let mut prefix: Option<String> = None;
    let mut i = 1usize;
    let (mut annotation, mut blast, mut output) = (None, None, None);
    let mut seen = std::collections::HashSet::new();
    let mut positional_only = false;

    while i < argv.len() {
        let arg = &argv[i];
        if positional_only {
            if prefix.replace(arg.clone()).is_some() {
                return Err("Expected one input prefix.".into());
            }
            i += 1;
            continue;
        }
        if arg == "-h" || arg == "--help" {
            help(prog, program);
            return Ok(None);
        }
        if arg == "-v" || arg == "--version" {
            println!(
                "{} {} (independent MCScanX collinearity engine)",
                program.name(),
                VERSION
            );
            return Ok(None);
        }
        if arg == "-a" && program != Program::Classifier {
            params.is_pairwise = true;
            i += 1;
            continue;
        }
        if arg == "--legacy-evalue" && program != Program::Homology {
            params.legacy_evalue = true;
            i += 1;
            continue;
        }
        if arg == "--stable-ties" {
            params.stable_ties = true;
            i += 1;
            continue;
        }
        if arg.starts_with("--") && arg != "--" {
            let (option, inline) = match arg.split_once('=') {
                Some((flag, "")) => return Err(format!("{flag} requires a value")),
                Some((flag, value)) => (flag, Some(value)),
                None => (arg.as_str(), None),
            };
            if !seen.insert(option) {
                return Err(format!("Repeated option {arg}"));
            }
            let mut value = || -> Result<String, String> {
                if let Some(n) = inline {
                    return Ok(n.to_owned());
                }
                i += 1;
                argv.get(i)
                    .filter(|v| !v.is_empty() && !v.starts_with("--"))
                    .cloned()
                    .ok_or_else(|| format!("{arg} requires a value"))
            };
            match option {
                "--gff" | "--gff3" | "--bed" => {
                    let path = value()?;
                    if annotation.is_some() {
                        return Err("Choose one of --gff, --gff3 or --bed".into());
                    }
                    let name = path.strip_suffix(".gz").unwrap_or(&path);
                    params.format = match option {
                        "--bed" => Format::Bed,
                        "--gff3" => Format::Gff3,
                        _ if name.ends_with(".gff3") => Format::Gff3,
                        _ => Format::Classic,
                    };
                    annotation = Some(path);
                }
                flag if flag == input_flag(program) => blast = Some(value()?),
                "--out" => output = Some(value()?),
                "--feature" => params.selection.feature = value()?,
                "--id-attr" => params.selection.attribute = value()?,
                "--strip-id-prefix" => params.selection.strip = value()?,
                "--threads" => {
                    params.threads = value()?
                        .parse::<usize>()
                        .ok()
                        .filter(|n| *n > 0)
                        .ok_or("--threads requires a positive integer")?;
                }
                "--no-html" if inline.is_none() && program != Program::Classifier => {
                    params.no_html = true
                }
                "--tsv" if inline.is_none() && program != Program::Classifier => params.tsv = true,
                _ => return Err(format!("Unknown option '{arg}'.")),
            }
            i += 1;
            continue;
        }
        if arg.starts_with('-') && arg.len() >= 2 && arg != "--" {
            let bytes = arg.as_bytes();
            let flag = bytes[1] as char;
            if flag == 't' && !seen.insert("--threads") {
                return Err("Repeated thread count".into());
            }
            if (flag == 'b' && program == Program::Classifier)
                || (flag == 'n' && program != Program::Classifier)
                || (flag == 'c' && program != Program::Homology)
            {
                return Err(format!("Unsupported option -{flag} for {}", program.name()));
            }
            match flag {
                'c' | 'n' | 'k' | 'g' | 's' | 'e' | 'b' | 'm' | 'w' | 't' => {
                    let val_str = if arg.len() > 2 {
                        arg[2..].to_string()
                    } else {
                        i += 1;
                        if i >= argv.len() {
                            return Err(format!("Option -{} requires an argument.", flag));
                        }
                        argv[i].clone()
                    };
                    match flag {
                        'c' => {
                            params.homology_score = val_str
                                .parse::<u8>()
                                .ok()
                                .filter(|v| *v <= 2)
                                .ok_or("Option -c must be 0, 1 or 2")?;
                        }
                        'n' => {
                            params.proximal = val_str
                                .parse()
                                .map_err(|_| "Option -n must be a nonnegative integer")?
                        }
                        'k' => {
                            params.match_score = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -k: '{}'", val_str))?;
                        }
                        'g' => {
                            params.gap_penalty = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -g: '{}'", val_str))?;
                        }
                        's' => {
                            params.match_size = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -s: '{}'", val_str))?;
                        }
                        'e' => {
                            params.e_value = val_str
                                .parse::<f64>()
                                .map_err(|_| format!("Invalid float for -e: '{}'", val_str))?;
                        }
                        'b' => {
                            params.in_synteny = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -b: '{}'", val_str))?;
                        }
                        'm' => {
                            params.max_gaps = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -m: '{}'", val_str))?;
                        }
                        'w' => {
                            params.overlap_window = val_str
                                .parse::<i32>()
                                .map_err(|_| format!("Invalid integer for -w: '{}'", val_str))?;
                        }
                        't' => {
                            let t = val_str.parse::<usize>().map_err(|_| {
                                format!("Invalid thread count for -t: '{}'", val_str)
                            })?;
                            if t == 0 {
                                return Err("Option -t must be >= 1.".to_string());
                            }
                            params.threads = t;
                        }
                        _ => unreachable!(),
                    }
                    i += 1;
                    continue;
                }
                _ => {
                    return Err(format!("Unknown option `{}'.", arg));
                }
            }
        }
        if arg == "--" {
            positional_only = true;
        } else if prefix.replace(arg.clone()).is_some() {
            return Err("Expected one input prefix, without a file extension.".into());
        }
        i += 1;
    }

    params.prefix = match (prefix, annotation, blast, output) {
        (Some(p), None, None, None) => p,
        (None, Some(a), Some(b), Some(out)) => {
            if a == "-" && b == "-" {
                return Err("Only one input may use standard input".into());
            }
            if out == "-" || out.ends_with(std::path::is_separator) {
                return Err("--out requires a file prefix".into());
            }
            params.inputs = Some((a, b));
            out
        }
        _ => {
            return Err(format!(
                "Provide either one classic prefix or --gff/--gff3/--bed FILE {} FILE --out PREFIX",
                input_flag(program)
            ))
        }
    };
    if params.format != Format::Gff3
        && ["--feature", "--id-attr", "--strip-id-prefix"]
            .iter()
            .any(|k| seen.contains(k))
    {
        return Err(
            "Feature and ID options require GFF3. Use --gff3 FILE for a nonstandard filename."
                .into(),
        );
    }
    params.selection.validate()?;
    if !(0..=2).contains(&params.in_synteny) {
        return Err("Option -b must be 0, 1 or 2.".into());
    }
    if !params.e_value.is_finite() || params.e_value < 0.0 {
        return Err("Option -e must be finite and nonnegative.".into());
    }
    if params.match_score < 1 || params.match_size < 1 {
        return Err("Options -k and -s must be positive.".into());
    }
    if params.max_gaps < 0 || params.overlap_window < 0 {
        return Err("Options -m and -w must be nonnegative.".into());
    }
    params.cutoff_score = params
        .match_score
        .checked_mul(params.match_size)
        .ok_or("Product of -k and -s exceeds the 32-bit score range.")?;
    params
        .max_gaps
        .checked_mul(params.gap_penalty)
        .ok_or("Product of -m and -g exceeds the 32-bit score range.")?;
    Ok(Some(params))
}
