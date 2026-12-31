use std::collections::HashMap;
use std::hash::{BuildHasher, Hasher};

/// Fast non-cryptographic FxHasher (zero external crate dependencies).
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

const FX_K: u64 = 0x517cc1b727220a95;

impl FxHasher {
    #[inline]
    fn add_to_hash(&mut self, i: u64) {
        self.hash = self.hash.rotate_left(5).bitxor(i).wrapping_mul(FX_K);
    }
}

trait BitXorExt {
    fn bitxor(self, rhs: Self) -> Self;
}

impl BitXorExt for u64 {
    #[inline]
    fn bitxor(self, rhs: Self) -> Self {
        self ^ rhs
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline]
    fn write(&mut self, mut bytes: &[u8]) {
        while bytes.len() >= 8 {
            let chunk = u64::from_ne_bytes(bytes[..8].try_into().unwrap());
            self.add_to_hash(chunk);
            bytes = &bytes[8..];
        }
        if bytes.len() >= 4 {
            let chunk = u32::from_ne_bytes(bytes[..4].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[4..];
        }
        if bytes.len() >= 2 {
            let chunk = u16::from_ne_bytes(bytes[..2].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[2..];
        }
        if let Some(&b) = bytes.first() {
            self.add_to_hash(b as u64);
        }
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add_to_hash(i);
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add_to_hash(i as u64);
    }
}

#[derive(Clone, Default)]
pub struct FxBuildHasher;

impl BuildHasher for FxBuildHasher {
    type Hasher = FxHasher;

    #[inline]
    fn build_hasher(&self) -> FxHasher {
        FxHasher::default()
    }
}

pub type FxHashMap<K, V> = HashMap<K, V, FxBuildHasher>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Program {
    Classic,
    Homology,
    Classifier,
}

impl Program {
    pub fn name(self) -> &'static str {
        match self {
            Self::Classic => "mcscanx-rs",
            Self::Homology => "mcscanx-h-rs",
            Self::Classifier => "duplicate_gene_classifier-rs",
        }
    }
}

/// MCScanX-compatible execution parameters.
#[derive(Debug, Clone)]
pub struct Params {
    pub program: Program,
    pub homology_score: u8,
    pub proximal: u32,
    /// Output prefix, also used to locate classic inputs unless paths are explicit.
    pub prefix: String,
    pub inputs: Option<(String, String)>,
    pub format: crate::annotation::Format,
    pub selection: crate::annotation::Selection,
    pub no_html: bool,
    pub tsv: bool,
    pub match_score: i32,
    pub match_size: i32,
    pub gap_penalty: i32,
    pub overlap_window: i32,
    pub e_value: f64,
    pub max_gaps: i32,
    pub in_synteny: i32,
    pub is_pairwise: bool,
    pub cutoff_score: i32,
    pub threads: usize,
    pub legacy_evalue: bool,
    /// Preserve the candidate tie order used by MCScanX-rs 0.1.0.
    pub stable_ties: bool,
}

impl Default for Params {
    fn default() -> Self {
        let default_threads = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1);
        let match_score = 50;
        let match_size = 5;
        Self {
            program: Program::Classic,
            homology_score: 0,
            proximal: 10,
            prefix: String::new(),
            inputs: None,
            format: Default::default(),
            selection: Default::default(),
            no_html: false,
            tsv: false,
            match_score,
            match_size,
            gap_penalty: -1,
            overlap_window: 5,
            e_value: 1e-5,
            max_gaps: 25,
            in_synteny: 0,
            is_pairwise: false,
            cutoff_score: match_score * match_size,
            threads: default_threads,
            legacy_evalue: false,
            stable_ties: false,
        }
    }
}

/// Compact representation of a GFF gene entry, sorted by `(mol, mid, name)`.
#[derive(Debug, Clone)]
pub struct Gene {
    pub name: String,
    pub mol_id: u32,
    pub mid: i32,
    pub gene_id: u32,
}

/// Deduplicated BLAST anchor pair indexed by compact integer IDs.
#[derive(Debug, Clone, Copy)]
pub struct BlastMatch {
    pub pair_id: u32,
    pub gene1_id: u32,
    pub gene2_id: u32,
    pub score: f64, // BLAST E-value or homology score
}

/// Active chromosome pair bucket ready for DAGchainer.
#[derive(Debug, Clone)]
pub struct MolPairBucket {
    pub mol1_id: u32,
    pub mol2_id: u32,
    pub label: String, // exact "mol1&mol2" string
    pub pids: Vec<u32>,
}

/// Node in the per-chromosome-pair DAGchainer DP.
#[derive(Debug, Clone, Copy)]
pub struct ScoreNode {
    pub pair_id: u32,
    pub x: i32,
    pub y: i32,
    pub x_mid: i32,
    pub y_mid: i32,
    pub score: f32,
}

/// Identified significant syntenic block (`Seg_feat` in MCScanX).
#[derive(Debug, Clone)]
pub struct SegFeat {
    pub pids: Vec<u32>,
    pub s1: u32,
    pub t1: u32,
    pub s2: u32,
    pub t2: u32,
    pub score: f64,
    pub e_value: f64,
    pub mol_pair_idx: usize,
    pub same_strand: bool,
}

/// Loaded dataset from `<prefix>.gff` and `<prefix>.blast`.
pub struct Dataset {
    pub mols: Vec<String>,
    pub genes: Vec<Gene>,
    pub matches: Vec<BlastMatch>,
    pub mol_pairs: Vec<MolPairBucket>,
    pub total_blast_records: usize,
}
