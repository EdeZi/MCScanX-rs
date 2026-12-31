//! Exact port of MCScanX `msa.cc` (progressive multiple alignment HTML + `.tandem`),
//! invoked only when `-a` is NOT passed.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::types::{Dataset, SegFeat};

#[derive(Clone, Copy)]
struct Endpoint {
    node_id: u32,
    end_id: u32,
    index: usize,
    start: bool,
}

fn html_text(name: &str) -> std::borrow::Cow<'_, str> {
    if name.contains(['&', '<', '>']) {
        name.replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;")
            .into()
    } else {
        name.into()
    }
}

/// Runs progressive MSA layout, writes `<prefix>.tandem` and `<prefix>.html/*.html`.
pub fn run_msa(prefix: &str, dataset: &Dataset, segs: &[SegFeat]) -> Result<(), String> {
    let n_genes = dataset.genes.len();
    let mut cursors: Vec<Vec<i32>> = vec![Vec::new(); n_genes];

    // 1. Build and sort endpoints (exact `New_endpoint::operator<`: by `(mol, mid)`).
    let mut endpoints: Vec<Endpoint> = Vec::with_capacity(segs.len() * 4);
    for (i, seg) in segs.iter().enumerate() {
        endpoints.push(Endpoint {
            node_id: seg.s1,
            end_id: seg.t1,
            index: 2 * i,
            start: true,
        });
        endpoints.push(Endpoint {
            node_id: seg.t1,
            end_id: seg.s1,
            index: 2 * i,
            start: false,
        });
        endpoints.push(Endpoint {
            node_id: seg.s2,
            end_id: seg.t2,
            index: 2 * i + 1,
            start: true,
        });
        endpoints.push(Endpoint {
            node_id: seg.t2,
            end_id: seg.s2,
            index: 2 * i + 1,
            start: false,
        });
    }

    // Equal starts compete for the first free HTML track. Reproduce the same
    // GNU sort permutation as msa.cc, including the non-start endpoints.
    crate::chain_order::reference_sort(&mut endpoints, |a, b| {
        let ga = &dataset.genes[a.node_id as usize];
        let gb = &dataset.genes[b.node_id as usize];
        (ga.mol_id, ga.mid) < (gb.mol_id, gb.mid)
    });

    // 2. Traverse endpoints and assign block tracks (`max_level`).
    let mut max_level: usize = 1;
    for ep in &endpoints {
        if !ep.start {
            continue;
        }
        let k = cursors[ep.node_id as usize].len();
        let lev = if k == 0 {
            1
        } else {
            let mut found = None;
            for j in 0..k {
                if cursors[ep.node_id as usize][j] == 0 {
                    found = Some(j + 1);
                    break;
                }
            }
            found.unwrap_or(k + 1)
        };
        if lev > max_level {
            max_level = lev;
        }

        // add_block(s, t, lev)
        let s_id = ep.node_id as usize;
        let t_mol = dataset.genes[ep.end_id as usize].mol_id;
        let t_mid = dataset.genes[ep.end_id as usize].mid;
        let mut cur_id = s_id;
        while cur_id < n_genes {
            let g = &dataset.genes[cur_id];
            if g.mol_id != t_mol || g.mid > t_mid {
                break;
            }
            let c = &mut cursors[cur_id];
            if c.len() < lev {
                c.resize(lev - 1, 0);
                c.push(1);
            } else {
                c[lev - 1] = 1;
            }
            cur_id += 1;
        }

        // add_matchpoints(ep.index, lev)
        let seg = &segs[ep.index / 2];
        if ep.index % 2 == 0 {
            for &pid in &seg.pids {
                let gid = dataset.matches[pid as usize].gene1_id as usize;
                if cursors[gid].len() >= lev {
                    cursors[gid][lev - 1] = (pid as i32) + 2;
                }
            }
        } else {
            for &pid in &seg.pids {
                let gid = dataset.matches[pid as usize].gene2_id as usize;
                if cursors[gid].len() >= lev {
                    cursors[gid][lev - 1] = -((pid as i32) + 2);
                }
            }
        }
    }

    // 3. Mark tandems and compute duplication depth.
    let mut depth: Vec<usize> = Vec::with_capacity(n_genes);
    let mut is_tandem: Vec<bool> = vec![false; n_genes];
    for c in &cursors {
        depth.push(c.iter().filter(|&&v| v != 0).count());
    }

    write_tandems(prefix, dataset, &mut is_tandem)?;

    // 4. Write HTML files in `<prefix>.html/`.
    println!("Writing multiple syntenic blocks to HTML files");
    let html_dir = format!("{}.html", prefix);
    fs::create_dir_all(&html_dir)
        .map_err(|e| format!("Can't create HTML directory {}: {}", html_dir, e))?;

    // Only overwrite exact filenames from a previous classic run. Let the
    // filesystem decide whether two new names (e.g. AA1 and aa1) alias.
    let mut previous = std::collections::HashSet::new();
    let list_error = |e| format!("Can't list HTML directory {html_dir}: {e}");
    for entry in fs::read_dir(&html_dir).map_err(list_error)? {
        let entry = entry.map_err(list_error)?;
        if entry.file_type().map_err(list_error)?.is_file() {
            previous.insert(entry.file_name());
        }
    }

    let mut prev_mol_id: Option<u32> = None;
    let mut cur_writer: Option<BufWriter<File>> = None;

    for g in &dataset.genes {
        if prev_mol_id != Some(g.mol_id) {
            if let Some(mut w) = cur_writer.take() {
                write!(w, "</table></html>").map_err(|e| e.to_string())?;
                w.flush().map_err(|e| e.to_string())?;
            }
            let mol_name = &dataset.mols[g.mol_id as usize];
            let filename = format!("{mol_name}.html");
            let html_path = Path::new(&html_dir).join(&filename);
            let f = if previous.remove(std::ffi::OsStr::new(&filename)) {
                File::create(&html_path)
            } else {
                File::create_new(&html_path)
            }
            .map_err(|e| {
                if e.kind() == std::io::ErrorKind::AlreadyExists {
                    format!(
                        "Conflicting HTML filename {}. Use distinct chromosome names or --no-html.",
                        html_path.display()
                    )
                } else {
                    format!("Can't create {}: {e}", html_path.display())
                }
            })?;
            let mut w = BufWriter::new(f);
            writeln!(
                w,
                "<html><table cellspacing='0' cellpadding='0' align='left'>\
                 <tr align='center'><td>Duplication depth</td><td>&nbsp;&nbsp;Reference chromosome</td>\
                 <td align='left' colspan='{}'>&nbsp;&nbsp;Collinear blocks</td></tr>",
                2 * max_level
            )
            .map_err(|e| e.to_string())?;
            cur_writer = Some(w);
            prev_mol_id = Some(g.mol_id);
        }

        if let Some(w) = cur_writer.as_mut() {
            let gid = g.gene_id as usize;
            let color = if is_tandem[gid] {
                "'#ee0000'"
            } else {
                "'#dddddd'"
            };
            write!(
                w,
                "<tr align='center'><td>{}</td><td bgcolor={}>{}</td>",
                depth[gid],
                color,
                html_text(&g.name)
            )
            .map_err(|e| e.to_string())?;
            for &val in &cursors[gid] {
                write!(w, "<td>&nbsp;&nbsp;</td>").map_err(|e| e.to_string())?;
                if val == 0 {
                    write!(w, "<td>&nbsp;</td>").map_err(|e| e.to_string())?;
                } else if val == 1 {
                    write!(w, "<td>|&nbsp;|</td>").map_err(|e| e.to_string())?;
                } else if val > 1 {
                    let pid = (val - 2) as usize;
                    let g2 = &dataset.genes[dataset.matches[pid].gene2_id as usize].name;
                    write!(w, "<td bgcolor='#ffff99'>{}</td>", html_text(g2))
                        .map_err(|e| e.to_string())?;
                } else {
                    let pid = (-val - 2) as usize;
                    let g1 = &dataset.genes[dataset.matches[pid].gene1_id as usize].name;
                    write!(w, "<td bgcolor='#ffff99'>{}</td>", html_text(g1))
                        .map_err(|e| e.to_string())?;
                }
            }
            for _ in cursors[gid].len()..max_level {
                write!(w, "<td>&nbsp;</td>").map_err(|e| e.to_string())?;
            }
            writeln!(w, "</tr>").map_err(|e| e.to_string())?;
        }
    }

    if let Some(mut w) = cur_writer.take() {
        // Preserve the original MCScanX trailer for byte-compatible HTML files.
        writeln!(w, "<html><table>").map_err(|e| e.to_string())?;
        w.flush().map_err(|e| e.to_string())?;
    }

    Ok(())
}

/// Write adjacent pairs without requiring alignment tracks in --no-html mode.
pub fn write_tandems(
    prefix: &str,
    dataset: &Dataset,
    is_tandem: &mut [bool],
) -> Result<(), String> {
    let mut tandem_pairs: Vec<(u32, u32)> = Vec::new();
    for bm in &dataset.matches {
        let g1 = &dataset.genes[bm.gene1_id as usize];
        let g2 = &dataset.genes[bm.gene2_id as usize];
        if g1.mol_id == g2.mol_id && (g2.gene_id as i64 - g1.gene_id as i64).abs() == 1 {
            is_tandem[g1.gene_id as usize] = true;
            is_tandem[g2.gene_id as usize] = true;
            tandem_pairs.push((bm.gene1_id, bm.gene2_id));
        }
    }

    if !tandem_pairs.is_empty() {
        // The C++ map sorts the joined key, including '&'. A tuple of names
        // would put "a&z" before "a!&y". Compare bytes without allocating keys.
        let key = |(a, b): (u32, u32)| {
            let x = dataset.genes[a as usize].name.as_str();
            let y = dataset.genes[b as usize].name.as_str();
            let (lo, hi) = if x < y { (x, y) } else { (y, x) };
            lo.bytes().chain([b'&']).chain(hi.bytes())
        };
        tandem_pairs.sort_unstable_by(|&a, &b| key(a).cmp(key(b)));

        let tandem_path = format!("{}.tandem", prefix);
        println!("Tandem pairs written to {}", tandem_path);
        let f = File::create(&tandem_path)
            .map_err(|e| format!("Can't open {} to write: {}", tandem_path, e))?;
        let mut w = BufWriter::new(f);
        for (g1, g2) in tandem_pairs {
            writeln!(
                w,
                "{},{}",
                dataset.genes[g1 as usize].name, dataset.genes[g2 as usize].name
            )
            .map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
    }

    Ok(())
}
