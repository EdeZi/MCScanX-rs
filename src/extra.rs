use crate::types::{Dataset, Params, SegFeat};
use std::io::{BufWriter, Write};

/// Higher codes override lower ones, independently of input order.
pub fn classify(data: &Dataset, blocks: &[SegFeat], params: &Params) -> Result<(), String> {
    let mut codes = vec![0u8; data.genes.len()];
    for hit in &data.matches {
        let (a, b) = (hit.gene1_id as usize, hit.gene2_id as usize);
        let distance = a.abs_diff(b);
        // Upstream tests adjacency inside the strict proximal threshold.
        let code = if data.genes[a].mol_id == data.genes[b].mol_id
            && distance < params.proximal as usize
        {
            if distance == 1 {
                3
            } else {
                2
            }
        } else {
            1
        };
        codes[a] = codes[a].max(code);
        codes[b] = codes[b].max(code);
    }
    for pid in blocks.iter().flat_map(|block| &block.pids) {
        let hit = &data.matches[*pid as usize];
        codes[hit.gene1_id as usize] = 4;
        codes[hit.gene2_id as usize] = 4;
    }
    let path = format!("{}.gene_type", params.prefix);
    let fail = |e| format!("{path}: {e}");
    let mut file = BufWriter::new(std::fs::File::create(&path).map_err(fail)?);
    let mut counts = [0usize; 5];
    for (gene, code) in data.genes.iter().zip(codes) {
        counts[code as usize] += 1;
        writeln!(file, "{}\t{}", gene.name, code).map_err(fail)?;
    }
    file.flush().map_err(fail)?;
    println!("Type of dup\tCode\tNumber");
    for (i, label) in [
        "Singleton",
        "Dispersed",
        "Proximal",
        "Tandem",
        "WGD or segmental",
    ]
    .iter()
    .enumerate()
    {
        println!("{label}\t{i}\t{}", counts[i]);
    }
    Ok(())
}

pub fn homology_stats(data: &Dataset, blocks: &[SegFeat]) {
    use crate::io::mol_prefix2;
    let key = |bucket: &crate::types::MolPairBucket| {
        (
            mol_prefix2(&data.mols[bucket.mol1_id as usize]),
            mol_prefix2(&data.mols[bucket.mol2_id as usize]),
        )
    };
    // Use chromosome order for both counts even if gene IDs sort differently.
    let mut counts = std::collections::BTreeMap::new();
    for bucket in &data.mol_pairs {
        counts.entry(key(bucket)).or_insert((0usize, 0usize)).1 += bucket.pids.len();
    }
    for block in blocks {
        counts
            .get_mut(&key(&data.mol_pairs[block.mol_pair_idx]))
            .unwrap()
            .0 += block.pids.len();
    }
    println!("Species\t# of collinear homolog pairs\t# of homolog pairs\tPercentage");
    for ((a, b), (col, total)) in counts {
        println!(
            "{}&{}\t{col}\t{total}\t{}",
            String::from_utf8_lossy(a),
            String::from_utf8_lossy(b),
            crate::output::fmt_c_g(100.0 * col as f64 / total as f64, 6)
        );
    }
}
