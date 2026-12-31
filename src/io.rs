use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::types::{BlastMatch, Dataset, FxHashMap, Gene, MolPairBucket, Params};

#[inline]
pub(crate) fn mol_prefix2(mol: &str) -> &[u8] {
    let b = mol.as_bytes();
    if b.len() >= 2 {
        &b[..2]
    } else {
        b
    }
}

/// Stream plain files or concatenated gzip members. Decode to EOF to validate CRCs.
pub fn reader(path: &str) -> Result<Box<dyn BufRead>, String> {
    if path == "-" {
        return Ok(Box::new(std::io::stdin().lock()));
    }
    let file = File::open(path).map_err(|e| format!("Can't open {path} to read: {e}"))?;
    if path.ends_with(".gz") {
        let gzip = flate2::bufread::MultiGzDecoder::new(BufReader::with_capacity(128 << 10, file));
        Ok(Box::new(BufReader::with_capacity(1 << 20, gzip)))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

fn classic_path(prefix: &str, suffix: &str) -> String {
    let path = format!("{prefix}.{suffix}");
    let gzip = format!("{path}.gz");
    if !std::path::Path::new(&path).exists() && std::path::Path::new(&gzip).exists() {
        gzip
    } else {
        path
    }
}

type Positions = FxHashMap<String, (String, i32)>;

fn positions(gff_path: &str, params: &Params) -> Result<Positions, String> {
    let mut raw_genes = Positions::default();
    if params.format != crate::annotation::Format::Classic {
        crate::annotation::read_positions(gff_path, params.format, &params.selection, |pos| {
            if !params.is_pairwise && !params.no_html {
                crate::annotation::check_html_name(&pos.chrom)?;
            }
            if raw_genes.contains_key(&pos.id) {
                return Err(format!(
                    "Repeated ID {:?}. Supply one record per unique BLAST identifier",
                    pos.id
                ));
            }
            raw_genes.insert(pos.id, (pos.chrom, pos.start));
            Ok(())
        })?;
        return Ok(raw_genes);
    }
    let mut gff_reader = reader(gff_path)?;
    // Classic MCScanX keeps the last record for a duplicate ID.
    let mut line = String::with_capacity(256);
    let mut row = 0usize;
    let mut blank = false;
    loop {
        line.clear();
        let n = gff_reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", gff_path, e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        row += 1;
        if trimmed.is_empty() {
            blank = true;
            continue;
        }
        if blank {
            return Err(format!("{gff_path}:{row}: data after an empty line."));
        }
        let mut cols = trimmed.split('\t');
        let mol = cols.next().unwrap_or("");
        let name = cols.next().unwrap_or("");
        if mol.is_empty() || name.is_empty() || mol.contains('&') || name.contains('&') {
            return Err(format!("{gff_path}:{row}: expected chromosome and gene ID separated by a tab, without '&'."));
        }
        if !params.is_pairwise
            && !params.no_html
            && (mol.contains(['/', '\\']) || cfg!(windows) && mol.contains(':'))
        {
            return Err(format!(
                "{gff_path}:{row}: unsafe chromosome name for HTML output."
            ));
        }
        let mid = cols.next().and_then(|s| s.trim().parse::<i32>().ok())
            .filter(|&value| value >= 0)
            .ok_or_else(|| format!("{gff_path}:{row}: expected a nonnegative 32-bit position in column 3 (MCScanX format)."))?;
        raw_genes.insert(name.to_string(), (mol.to_string(), mid));
    }

    if raw_genes.is_empty() {
        return Err(format!("{gff_path}: no genes found."));
    }

    Ok(raw_genes)
}

/// Load gene positions and deduplicate hits before grouping by chromosome pair.
pub fn load_dataset(params: &Params) -> Result<Dataset, String> {
    let homology = params.program == crate::types::Program::Homology;
    let suffix = if homology { "homology" } else { "blast" };
    let (gff_path, blast_path) = params.inputs.clone().unwrap_or_else(|| {
        (
            classic_path(&params.prefix, "gff"),
            classic_path(&params.prefix, suffix),
        )
    });
    let raw_genes = positions(&gff_path, params)?;

    // Sort all genes by `(mol, mid, name)` (exact `geneCmp` order in MCScanX `struct.h`).
    let mut sorted_raw: Vec<(String, i32, String)> = raw_genes
        .into_iter()
        .map(|(name, (mol, mid))| (mol, mid, name))
        .collect();
    sorted_raw.sort_unstable_by(|a, b| {
        a.0.as_bytes()
            .cmp(b.0.as_bytes())
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.as_bytes().cmp(b.2.as_bytes()))
    });

    let mut mols: Vec<String> = Vec::new();
    let mut genes: Vec<Gene> = Vec::with_capacity(sorted_raw.len());
    for (idx, (mol, mid, name)) in sorted_raw.into_iter().enumerate() {
        let mol_id = match mols.last() {
            Some(last) if last == &mol => (mols.len() - 1) as u32,
            _ => {
                mols.push(mol);
                (mols.len() - 1) as u32
            }
        };
        genes.push(Gene {
            name,
            mol_id,
            mid,
            gene_id: idx as u32,
        });
    }

    // Borrow gene names directly from `genes` to avoid duplicating 1.5M+ heap strings.
    let mut name_to_id: std::collections::HashMap<&str, u32> =
        std::collections::HashMap::with_capacity(genes.len());
    for g in &genes {
        name_to_id.insert(g.name.as_str(), g.gene_id);
    }

    // Deduplicate unordered gene pairs, including reciprocal hits.
    let label = if homology { "homology" } else { "BLAST" };
    println!("Reading {label} file and pre-processing");
    let maximize = homology && params.homology_score == 2;
    let mut blast_reader = reader(&blast_path)?;
    let mut line = String::with_capacity(256);
    let mut blast_map: FxHashMap<u64, f64> = FxHashMap::default();
    let mut total_blast_records: usize = 0;
    let mut row = 0usize;
    let mut blank = false;
    let mut matched = 0usize;

    loop {
        line.clear();
        let n = blast_reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading {}: {}", blast_path, e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        row += 1;
        if trimmed.is_empty() {
            blank = true;
            continue;
        }
        if blank {
            return Err(format!("{blast_path}:{row}: data after an empty line."));
        }
        let mut cols = trimmed.split('\t');
        let g1 = cols.next().unwrap_or("");
        let g2 = cols.next().unwrap_or("");
        if g1.is_empty() || g2.is_empty() {
            return Err(format!(
                "{blast_path}:{row}: expected tab-separated query and subject IDs."
            ));
        }
        let evalue = if homology {
            if params.homology_score == 0 {
                0.0
            } else {
                cols.next()
                    .and_then(|s| s.trim().parse::<f64>().ok())
                    .filter(|value| value.is_finite())
                    .ok_or_else(|| {
                        format!("{blast_path}:{row}: expected a finite homology score in column 3.")
                    })?
            }
        } else {
            cols.nth(8)
                .and_then(|s| s.trim().parse::<f64>().ok())
                .filter(|value| value.is_finite() && *value >= 0.0)
                .ok_or_else(|| {
                    format!(
                        "{blast_path}:{row}: expected a finite nonnegative E-value in column 11."
                    )
                })?
        };
        if g1 == g2 {
            continue;
        }

        total_blast_records += 1;

        let id1 = match name_to_id.get(g1) {
            Some(&id) => id,
            None => continue,
        };
        let id2 = match name_to_id.get(g2) {
            Some(&id) => id,
            None => continue,
        };

        matched += 1;
        let (lo, hi) = if id1 < id2 { (id1, id2) } else { (id2, id1) };
        let key = ((lo as u64) << 32) | (hi as u64);

        blast_map
            .entry(key)
            .and_modify(|cur| {
                if (maximize && evalue > *cur) || (!maximize && evalue < *cur) {
                    *cur = evalue;
                }
            })
            .or_insert(evalue);
    }

    drop(name_to_id);

    println!("Generating {label} list");
    if params.format != crate::annotation::Format::Classic {
        if matched == 0 {
            return Err(format!(
                "{blast_path}: no usable ID pairs. Check --feature, --id-attr and {label} IDs."
            ));
        }
        if matched != total_blast_records {
            eprintln!("Warning: {matched}/{total_blast_records} non-self {label} rows have both IDs in the annotation.");
        }
    }

    let mut matches: Vec<BlastMatch> = Vec::with_capacity(blast_map.len());
    let mut pair_buckets: FxHashMap<(u32, u32), Vec<u32>> = FxHashMap::default();

    for (key, evalue) in blast_map {
        let lo = (key >> 32) as u32;
        let hi = (key & 0xFFFF_FFFF) as u32;
        let g1 = &genes[lo as usize];
        let g2 = &genes[hi as usize];
        let m1 = &mols[g1.mol_id as usize];
        let m2 = &mols[g2.mol_id as usize];

        if m1.is_empty() || m2.is_empty() {
            continue;
        }
        if params.in_synteny == 1 && mol_prefix2(m1) != mol_prefix2(m2) {
            continue;
        }

        // Because `genes` is sorted by `(mol, mid, name)` and `lo < hi`,
        // `(g1, g2)` is already in MCScanX's exact canonical orientation
        // (`mol1 < mol2`, or `mol1 == mol2 && mid1 <= mid2` with `name1 < name2` on ties).
        let pair_id = matches.len() as u32;
        matches.push(BlastMatch {
            pair_id,
            gene1_id: lo,
            gene2_id: hi,
            score: evalue,
        });

        if params.in_synteny != 2 || mol_prefix2(m1) != mol_prefix2(m2) {
            pair_buckets
                .entry((g1.mol_id, g2.mol_id))
                .or_default()
                .push(pair_id);
        }
    }

    let selected_num = matches.len();
    let discarded = total_blast_records.saturating_sub(selected_num);
    println!(
        "{} matches imported ({} discarded)",
        selected_num, discarded
    );

    // Sort `mol_pairs` in exact ASCII lexicographic order of `"mol1&mol2"`
    // to match MCScanX's `std::map<string, int>` iteration order bit-for-bit.
    let mut mol_pairs: Vec<MolPairBucket> = pair_buckets
        .into_iter()
        .map(|((mol1_id, mol2_id), pids)| {
            let label = format!("{}&{}", mols[mol1_id as usize], mols[mol2_id as usize]);
            MolPairBucket {
                mol1_id,
                mol2_id,
                label,
                pids,
            }
        })
        .collect();
    mol_pairs.sort_unstable_by(|a, b| a.label.as_bytes().cmp(b.label.as_bytes()));

    Ok(Dataset {
        mols,
        genes,
        matches,
        mol_pairs,
        total_blast_records,
    })
}
