//! Multithreaded MCScanX chaining with explicit candidate tie ordering.

use std::cmp::Ordering;
use std::f64::consts::LN_2;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

use crate::permutation::ln_perm;
use crate::types::{BlastMatch, Dataset, Gene, Params, ScoreNode, SegFeat};

#[derive(Clone, Copy)]
struct PathCandidate {
    score: f32,
    rc: i32,
    sub: usize,
}

/// Exact port of `filter_matches_x` in `read_data.cc`.
/// Collapses consecutive matches sharing the same `x` within `overlap_window` on `y`,
/// keeping the minimum-score element (first on ties, matching `std::min_element`).
fn filter_matches_x(score: &mut Vec<ScoreNode>, overlap_window: i32) {
    if score.len() <= 1 {
        return;
    }
    score.sort_unstable_by(|a, b| a.x.cmp(&b.x).then_with(|| a.y.cmp(&b.y)));

    let mut out = Vec::with_capacity(score.len());
    let mut prev = score[0];
    let mut best = score[0];

    for &cur in &score[1..] {
        if prev.x != cur.x || (cur.y - prev.y) > overlap_window {
            out.push(best);
            best = cur;
        } else if cur.score < best.score {
            best = cur;
        }
        prev = cur;
    }
    out.push(best);
    *score = out;
}

/// Exact port of `filter_matches_y` in `read_data.cc`.
/// Leaves `score` sorted by `(y, x)` so `score[n-1].y == Max_Y`.
fn filter_matches_y(score: &mut Vec<ScoreNode>, overlap_window: i32) {
    if score.len() <= 1 {
        return;
    }
    score.sort_unstable_by(|a, b| a.y.cmp(&b.y).then_with(|| a.x.cmp(&b.x)));

    let mut out = Vec::with_capacity(score.len());
    let mut prev = score[0];
    let mut best = score[0];

    for &cur in &score[1..] {
        if prev.y != cur.y || (cur.x - prev.x) > overlap_window {
            out.push(best);
            best = cur;
        } else if cur.score < best.score {
            best = cur;
        }
        prev = cur;
    }
    out.push(best);
    *score = out;
}

/// Exact port of `is_significant` in `dagchainer.cc`.
#[inline]
fn compute_evalue(
    s1_id: u32,
    t1_id: u32,
    s2_id: u32,
    t2_id: u32,
    pids: &[u32],
    score: &[ScoreNode],
    genes: &[Gene],
    matches: &[BlastMatch],
    legacy_evalue: bool,
) -> f64 {
    let s1_a = genes[s1_id as usize].mid;
    let s1_b = genes[t1_id as usize].mid;
    let s2_a = genes[s2_id as usize].mid;
    let s2_b = genes[t2_id as usize].mid;

    let m = pids.len() as i32;

    let mut n_box: i32 = 0;
    if legacy_evalue {
        for node in score {
            if node.x >= s1_a && node.x <= s1_b && node.y >= s2_a && node.y <= s2_b {
                n_box += 1;
            }
        }
    } else {
        for node in score {
            if node.x_mid >= s1_a && node.x_mid <= s1_b && node.y_mid >= s2_a && node.y_mid <= s2_b
            {
                n_box += 1;
            }
        }
    }

    let first_m = &matches[pids[0] as usize];
    let mut l1_pos1 = genes[first_m.gene1_id as usize].mid;
    let mut l2_pos1 = genes[first_m.gene2_id as usize].mid;
    let mut summation = 0.0_f64;

    for &pid in &pids[1..] {
        let mr = &matches[pid as usize];
        let l1_pos2 = genes[mr.gene1_id as usize].mid;
        let l2_pos2 = genes[mr.gene2_id as usize].mid;
        let l1 = (l1_pos2 - l1_pos1).abs() as f64;
        let l2 = (l2_pos2 - l2_pos1).abs() as f64;
        l1_pos1 = l1_pos2;
        l2_pos1 = l2_pos2;
        summation += l1.ln() + l2.ln();
    }

    let big_l1 = (s1_b - s1_a) as f64;
    let big_l2 = (s2_b - s2_a) as f64;

    (LN_2 + ln_perm(n_box, m) + summation - ((m - 1) as f64) * (big_l1.ln() + big_l2.ln())).exp()
}

/// Exact port of `print_chains` in `dagchainer.cc`.
fn print_chains(
    score: &mut Vec<ScoreNode>,
    mol_pair_idx: usize,
    is_self: bool,
    genes: &[Gene],
    matches: &[BlastMatch],
    params: &Params,
    out_segs: &mut Vec<SegFeat>,
) {
    if score.is_empty() {
        return;
    }

    let max_gaps = params.max_gaps;
    let gap_penalty = params.gap_penalty;
    let cutoff_score = params.cutoff_score as f32;

    score.sort_unstable_by(|a, b| a.x.cmp(&b.x).then_with(|| a.y.cmp(&b.y)));

    let mut path_score: Vec<f32> = Vec::with_capacity(score.len());
    let mut from: Vec<i32> = Vec::with_capacity(score.len());
    let mut high: Vec<PathCandidate> = Vec::new();
    let mut ans: Vec<usize> = Vec::new();

    loop {
        let mut done = true;
        let n = score.len();
        if n == 0 {
            break;
        }

        path_score.clear();
        path_score.extend(score.iter().map(|s| s.score));
        from.clear();
        from.resize(n, -1);

        for j in 1..n {
            let sj_x = score[j].x;
            let sj_y = score[j].y;
            let sj_score = score[j].score;
            let mut best_score = path_score[j];
            let mut best_from = -1_i32;

            for i in (0..j).rev() {
                let del_x = sj_x - score[i].x - 1;
                let del_y = sj_y - score[i].y - 1;
                if del_x >= 0 && del_y >= 0 {
                    if del_x > max_gaps {
                        break;
                    }
                    if del_y > max_gaps {
                        continue;
                    }
                    let num_gaps = if del_x > del_y { del_x } else { del_y };
                    // Both C++ operands are float. Only the sum is promoted to double.
                    let mut x = (path_score[i] + sj_score) as f64;
                    if num_gaps > 0 {
                        x += (num_gaps * gap_penalty) as f64;
                    }
                    if x > best_score as f64 {
                        best_score = x as f32;
                        best_from = i as i32;
                    }
                }
            }
            path_score[j] = best_score;
            from[j] = best_from;
        }

        high.clear();
        for i in 0..n {
            if path_score[i] >= cutoff_score {
                high.push(PathCandidate {
                    score: path_score[i],
                    rc: score[i].x + score[i].y,
                    sub: i,
                });
            }
        }

        if params.stable_ties {
            high.sort_by(|a, b| {
                b.score
                    .partial_cmp(&a.score)
                    .unwrap_or(Ordering::Equal)
                    .then_with(|| b.rc.cmp(&a.rc))
            });
        } else {
            crate::chain_order::reference_sort(&mut high, |a, b| {
                a.score > b.score || (a.score == b.score && a.rc > b.rc)
            });
        }

        for cand in &high {
            if from[cand.sub] != -2 {
                ans.clear();
                let mut cur = cand.sub;
                while from[cur] >= 0 {
                    ans.push(cur);
                    cur = from[cur] as usize;
                }
                ans.push(cur);

                if from[cur] == -2 {
                    done = false;
                    break;
                } else {
                    ans.reverse();
                    let mut overlap = false;
                    if is_self {
                        let mut xmin = i32::MAX;
                        let mut xmax = i32::MIN;
                        let mut ymin = i32::MAX;
                        let mut ymax = i32::MIN;
                        for &idx in &ans {
                            from[idx] = -2;
                            let sx = score[idx].x;
                            let sy = score[idx].y;
                            if sx < xmin {
                                xmin = sx;
                            }
                            if sx > xmax {
                                xmax = sx;
                            }
                            if sy < ymin {
                                ymin = sy;
                            }
                            if sy > ymax {
                                ymax = sy;
                            }
                        }
                        overlap = xmin <= ymax && ymin <= xmax;
                    }

                    if !overlap {
                        let seg_score = path_score[cand.sub] as f64;
                        let mut pids = Vec::with_capacity(ans.len());
                        for &idx in &ans {
                            from[idx] = -2;
                            pids.push(score[idx].pair_id);
                        }

                        let first_m = &matches[pids[0] as usize];
                        let last_m = &matches[*pids.last().unwrap() as usize];
                        let s1 = first_m.gene1_id;
                        let mut s2 = first_m.gene2_id;
                        let t1 = last_m.gene1_id;
                        let mut t2 = last_m.gene2_id;

                        let same_strand = s2 < t2;
                        if !same_strand {
                            std::mem::swap(&mut s2, &mut t2);
                        }

                        let e_val = compute_evalue(
                            s1,
                            t1,
                            s2,
                            t2,
                            &pids,
                            score,
                            genes,
                            matches,
                            params.legacy_evalue,
                        );
                        if e_val < params.e_value {
                            out_segs.push(SegFeat {
                                pids,
                                s1,
                                t1,
                                s2,
                                t2,
                                score: seg_score,
                                e_value: e_val,
                                mol_pair_idx,
                                same_strand,
                            });
                        }
                    }
                }
            }
        }

        if !done {
            let mut write_idx = 0usize;
            for read_idx in 0..n {
                if from[read_idx] != -2 {
                    if read_idx != write_idx {
                        score[write_idx] = score[read_idx];
                    }
                    write_idx += 1;
                }
            }
            score.truncate(write_idx);
        } else {
            break;
        }
    }
}

/// Processes a single chromosome pair (`feed_dag` + `dag_main`).
fn process_mol_pair(mol_pair_idx: usize, dataset: &Dataset, params: &Params) -> Vec<SegFeat> {
    let bucket = &dataset.mol_pairs[mol_pair_idx];
    if (bucket.pids.len() as i32) < params.match_size {
        return Vec::new();
    }

    let match_score = params.match_score as f32;
    let mut score: Vec<ScoreNode> = Vec::with_capacity(bucket.pids.len());
    for &pid in &bucket.pids {
        let bm = &dataset.matches[pid as usize];
        let g1 = &dataset.genes[bm.gene1_id as usize];
        let g2 = &dataset.genes[bm.gene2_id as usize];
        score.push(ScoreNode {
            pair_id: bm.pair_id,
            x: g1.gene_id as i32,
            y: g2.gene_id as i32,
            x_mid: g1.mid,
            y_mid: g2.mid,
            score: match_score,
        });
    }

    // MCScanX_h chains the full set of distinct pairs, without window collapse.
    let max_y = if params.program == crate::types::Program::Homology {
        score.iter().map(|n| n.y).max().unwrap_or_default()
    } else {
        filter_matches_x(&mut score, params.overlap_window);
        filter_matches_y(&mut score, params.overlap_window);
        score.last().map(|n| n.y).unwrap_or_default()
    };

    if score.is_empty() {
        return Vec::new();
    }

    let is_self = bucket.mol1_id == bucket.mol2_id;
    let mut out_segs = Vec::new();

    // Forward direction
    print_chains(
        &mut score,
        mol_pair_idx,
        is_self,
        &dataset.genes,
        &dataset.matches,
        params,
        &mut out_segs,
    );

    // Reverse complement second coordinate set (exact MCScanX `dag_main`)
    for node in &mut score {
        node.y = max_y - node.y + 1;
    }

    // Reverse direction
    print_chains(
        &mut score,
        mol_pair_idx,
        is_self,
        &dataset.genes,
        &dataset.matches,
        params,
        &mut out_segs,
    );

    out_segs
}

/// Executes DAGchainer across all chromosome pairs in parallel with dynamic work stealing,
/// returning segments in exact deterministic MCScanX `mol_pairs` order.
pub fn run_all_pairs(dataset: &Dataset, params: &Params) -> Vec<SegFeat> {
    let active_indices: Vec<usize> = dataset
        .mol_pairs
        .iter()
        .enumerate()
        .filter_map(|(idx, b)| {
            if (b.pids.len() as i32) >= params.match_size {
                Some(idx)
            } else {
                None
            }
        })
        .collect();

    if active_indices.is_empty() {
        return Vec::new();
    }

    let num_threads = params.threads.min(active_indices.len()).max(1);

    if num_threads == 1 {
        let mut all_segs = Vec::new();
        for &idx in &active_indices {
            all_segs.extend(process_mol_pair(idx, dataset, params));
        }
        return all_segs;
    }

    let next_pos = AtomicUsize::new(0);
    let active_ref = &active_indices;
    let chunk_size = (active_ref.len() / (num_threads * 64)).clamp(1, 64);

    let per_thread: Vec<Vec<(usize, Vec<SegFeat>)>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(num_threads);
        for _ in 0..num_threads {
            handles.push(s.spawn(|| {
                let mut local = Vec::new();
                loop {
                    let start = next_pos.fetch_add(chunk_size, AtomicOrdering::Relaxed);
                    if start >= active_ref.len() {
                        break;
                    }
                    let end = (start + chunk_size).min(active_ref.len());
                    for &mol_pair_idx in &active_ref[start..end] {
                        let segs = process_mol_pair(mol_pair_idx, dataset, params);
                        if !segs.is_empty() {
                            local.push((mol_pair_idx, segs));
                        }
                    }
                }
                local
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().expect("worker thread panicked"))
            .collect()
    });

    // Reassemble in exact `mol_pair_idx` order (deterministic regardless of thread scheduling).
    let mut collected: Vec<(usize, Vec<SegFeat>)> = per_thread.into_iter().flatten().collect();
    collected.sort_unstable_by_key(|(idx, _)| *idx);

    let total_segs: usize = collected.iter().map(|(_, v)| v.len()).sum();
    let mut all_segs = Vec::with_capacity(total_segs);
    for (_, segs) in collected {
        all_segs.extend(segs);
    }
    all_segs
}
