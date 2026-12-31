pub mod annotation;
mod chain_order;
pub mod cli;
pub mod dagchainer;
mod extra;
pub mod io;
pub mod msa;
pub mod output;
pub mod permutation;
pub mod types;

use std::time::Instant;

use crate::types::{Params, Program};

/// Summary metrics returned by `run()`.
#[derive(Debug, Clone)]
pub struct RunStats {
    pub num_genes: usize,
    pub num_matches: usize,
    pub num_mol_pairs: usize,
    pub num_alignments: usize,
    pub elapsed_secs: f64,
}

/// Runs the complete MCScanX-compatible pipeline on `<prefix>.gff` and `<prefix>.blast`.
pub fn run(params: &Params) -> Result<RunStats, String> {
    let t0 = Instant::now();

    // Explicit inputs can have any name, including the name of an output.
    // Require a fresh destination before creating any result in this mode.
    if params.inputs.is_some() {
        let mut suffixes = vec![if params.program == Program::Classifier {
            "gene_type"
        } else {
            "collinearity"
        }];
        if params.tsv {
            suffixes.push("tsv");
        }
        if !params.is_pairwise {
            suffixes.push("tandem");
            if !params.no_html {
                suffixes.push("html");
            }
        }
        for ext in suffixes {
            let path = format!("{}.{ext}", params.prefix);
            if std::fs::symlink_metadata(&path).is_ok() {
                return Err(format!(
                    "{path} already exists. Choose a fresh --out prefix."
                ));
            }
        }
    }
    let dataset = io::load_dataset(params)?;
    if params.inputs.is_some() {
        if let Some(dir) = std::path::Path::new(&params.prefix).parent() {
            std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        }
    }
    let align_fn = format!("{}.collinearity", params.prefix);

    println!(
        "{} pairwise comparisons ({} threads)",
        dataset.mol_pairs.len(),
        params.threads
    );

    let segs = dagchainer::run_all_pairs(&dataset, params);

    println!("{} alignments generated", segs.len());
    let stats = || RunStats {
        num_genes: dataset.genes.len(),
        num_matches: dataset.matches.len(),
        num_mol_pairs: dataset.mol_pairs.len(),
        num_alignments: segs.len(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
    };
    if params.program == Program::Classifier {
        extra::classify(&dataset, &segs, params)?;
        return Ok(stats());
    }
    output::write_collinearity(&align_fn, &dataset, &segs, params)?;
    if params.program == Program::Homology {
        extra::homology_stats(&dataset, &segs);
    }

    let elapsed_col = t0.elapsed().as_secs_f64();
    println!(
        "Pairwise collinear blocks written to {} [{:.3} seconds elapsed]",
        align_fn, elapsed_col
    );

    if params.tsv {
        let path = format!("{}.tsv", params.prefix);
        output::write_hits_tsv(&path, &dataset, &segs, params.program == Program::Homology)
            .map_err(|e| format!("{path}: {e}"))?;
    }
    if !params.is_pairwise && params.no_html {
        msa::write_tandems(
            &params.prefix,
            &dataset,
            &mut vec![false; dataset.genes.len()],
        )?;
    } else if !params.is_pairwise {
        msa::run_msa(&params.prefix, &dataset, &segs)?;
        let elapsed_tot = t0.elapsed().as_secs_f64();
        println!("Done! [{:.3} seconds elapsed]", elapsed_tot);
    }

    Ok(stats())
}
