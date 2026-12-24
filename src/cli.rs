use crate::types::Params;

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub fn print_help(prog: &str) {
    let def = Params::default();
    println!(
        "[Usage] {} prefix_fn [options]\n\
         \x20-k  MATCH_SCORE, final score=MATCH_SCORE+NUM_GAPS*GAP_PENALTY\n\
         \x20    (default: {})\n\
         \x20-g  GAP_PENALTY, gap penalty (default: {})\n\
         \x20-s  MATCH_SIZE, number of genes required to call a collinear block\n\
         \x20    (default: {})\n\
         \x20-e  E_VALUE, alignment significance (default: {:e})\n\
         \x20-m  MAX_GAPS, maximum gaps allowed (default: {})\n\
         \x20-w  OVERLAP_WINDOW, maximum distance (# of genes) to collapse BLAST matches (default: {})\n\
         \x20-a  only builds the pairwise blocks (.collinearity file)\n\
         \x20-b  patterns of collinear blocks. 0:intra- and inter-species (default); 1:intra-species; 2:inter-species\n\
         \x20-t  THREADS, number of worker threads (default: available CPUs = {})\n\
         \x20--legacy-evalue  use the pre-Dec-2024 E-value calculation (before PR #77)\n\
         \x20--stable-ties  use MCScanX-rs 0.1.0 candidate ordering (default: GNU reference ordering)\n\
         \x20-v  print version and exit\n\
         \x20-h  print this help page",
        prog,
        def.match_score,
        def.gap_penalty,
        def.match_size,
        def.e_value,
        def.max_gaps,
        def.overlap_window,
        def.threads
    );
}

/// Parses MCScanX-compatible CLI flags (supporting flags before or after `prefix_fn`,
/// as well as attached values such as `-k50` or `-t16`).
pub fn parse_args<I>(args: I) -> Result<Option<Params>, String>
where
    I: IntoIterator<Item = String>,
{
    let argv: Vec<String> = args.into_iter().collect();
    let prog = argv.first().map(String::as_str).unwrap_or("mcscanx-rs");

    if argv.len() < 2 {
        print_help(prog);
        return Ok(None);
    }

    let mut params = Params::default();
    let mut prefix: Option<String> = None;
    let mut i = 1usize;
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
            print_help(prog);
            return Ok(None);
        }
        if arg == "-v" || arg == "--version" {
            println!("mcscanx-rs {} (independent MCScanX collinearity engine)", VERSION);
            return Ok(None);
        }
        if arg == "-a" {
            params.is_pairwise = true;
            i += 1;
            continue;
        }
        if arg == "--legacy-evalue" {
            params.legacy_evalue = true;
            i += 1;
            continue;
        }
        if arg == "--stable-ties" {
            params.stable_ties = true;
            i += 1;
            continue;
        }
        if arg.starts_with('-') && arg.len() >= 2 && arg != "--" {
            let bytes = arg.as_bytes();
            let flag = bytes[1] as char;
            match flag {
                'k' | 'g' | 's' | 'e' | 'b' | 'm' | 'w' | 't' => {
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
                            let t = val_str
                                .parse::<usize>()
                                .map_err(|_| format!("Invalid thread count for -t: '{}'", val_str))?;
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
            return Err("Expected one input prefix, without .gff or .blast.".into());
        }
        i += 1;
    }

    let prefix = prefix.ok_or_else(|| "Please enter your input file".to_string())?;
    params.prefix = prefix;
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
    params.cutoff_score = params.match_score.checked_mul(params.match_size)
        .ok_or("Product of -k and -s exceeds the 32-bit score range.")?;
    params.max_gaps.checked_mul(params.gap_penalty)
        .ok_or("Product of -m and -g exceeds the 32-bit score range.")?;
    Ok(Some(params))
}
