pub mod cli;
mod chain_order;
pub mod dagchainer;
pub mod io;
pub mod msa;
pub mod output;
pub mod permutation;
pub mod types;

use std::time::Instant;

use crate::types::Params;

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

    let dataset = io::load_dataset(params)?;
    let align_fn = format!("{}.collinearity", params.prefix);

    println!(
        "{} pairwise comparisons ({} threads)",
        dataset.mol_pairs.len(),
        params.threads
    );

    let segs = dagchainer::run_all_pairs(&dataset, params);

    println!("{} alignments generated", segs.len());
    output::write_collinearity(&align_fn, &dataset, &segs, params)?;

    let elapsed_col = t0.elapsed().as_secs_f64();
    println!(
        "Pairwise collinear blocks written to {} [{:.3} seconds elapsed]",
        align_fn, elapsed_col
    );

    if !params.is_pairwise {
        msa::run_msa(&params.prefix, &dataset, &segs)?;
        let elapsed_tot = t0.elapsed().as_secs_f64();
        println!("Done! [{:.3} seconds elapsed]", elapsed_tot);
    }

    Ok(RunStats {
        num_genes: dataset.genes.len(),
        num_matches: dataset.matches.len(),
        num_mol_pairs: dataset.mol_pairs.len(),
        num_alignments: segs.len(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}
