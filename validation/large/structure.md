# Why gene count alone does not predict runtime

[Measured times](../../BENCHMARKS-0.4.0.md#large-datasets) · [Sugarcane panel](grass-panel.md) · [Wheat protocol](README.md) · [Input hashes](../results/large-0.4.0.json)

In the archived 0.4.0 comparison, the two panels have almost the same number of genes. With one thread, the C++ reference took **5.24 times as long on sugarcane and relatives** as on wheat. MCScanX-rs took **4.08 times as long on wheat** as on sugarcane and relatives. These factors multiply to explain the difference between the two speedup ratios. The counts below help interpret the C++ part of that comparison.

## How many times does the reference scan the matches?

A sequence pair groups hits by the two sequence identifiers in the coordinate file. A sequence may be a chromosome or an unplaced scaffold. After import, each distinct unordered gene pair counts once. The [C++ loop](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/mcscan.cc#L142-L148) skips sequence pairs with fewer than five matches under the benchmark settings.

| Quantity | Sugarcane and relatives | Wheat |
| :--- | ---: | ---: |
| Sequence identifiers | 7,486 | 231 |
| Distinct gene matches (M) | 33,614,298 | 44,233,329 |
| Nonempty sequence pairs | 489,386 | 24,255 |
| Pairs with at least five matches (P) | 151,195 | 24,255 |
| Expected loop iterations (M × P) | 5,082,313,786,110 | 1,072,879,394,895 |

For each eligible pair, [`feed_dag`](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/read_data.cc#L254-L282) scans all M matches. This predicts **4.74 times as many iterations** in that specific loop on the sugarcane panel. The standard log reports all nonempty pairs. Using that number directly would overcount the eligible pairs by 338,191 on this panel.

[MCScanX-rs](../../src/io.rs) groups match indices by sequence pair during loading. It can then access each group directly. Loading, filtering, chaining, scoring and writing have their own costs. The iteration ratio alone cannot predict a runtime ratio or identify how much of the overall speedup comes from grouping.

## Check the counts

These counts come from the Rust import of the [two archived inputs](../results/large-0.4.0.json). The last row is calculated from the reference source code. It is an operation count, independent of the timing measurements. To check the counts using the 0.4.0 library on Linux, first prepare the wheat input through [step 2](README.md#2-prepare-positions-and-similarity-hits). From the repository root in the same shell, run the following commands.

```bash
cargo build --lib --locked --release --target-dir "$work/target"
lib="$work/target/release"
rustc --edition=2021 -O -C lto --extern mcscanx_rs="$lib/libmcscanx_rs.rlib" \
  -L dependency="$lib/deps" -o "$work/counts" - <<'RS'
use mcscanx_rs::{io::load_dataset, types::Params};

fn main() -> Result<(), String> {
    let params = Params {
        prefix: std::env::args().nth(1).ok_or("Pass a classic input prefix")?,
        is_pairwise: true,
        threads: 1,
        ..Params::default()
    };
    let data = load_dataset(&params)?;
    let eligible = data.mol_pairs.iter()
        .filter(|pair| pair.pids.len() >= params.match_size as usize)
        .count();
    let matches = data.matches.len();
    println!("sequence IDs = {}", data.mols.len());
    println!("distinct matches = {matches}");
    println!("nonempty pairs = {}", data.mol_pairs.len());
    println!("eligible pairs = {eligible}");
    println!("expected visits = {}", matches as u128 * eligible as u128);
    Ok(())
}
RS
"$work/counts" "$work/inputs/wheat"
```

For a quick check, run `"$work/counts" examples/tiny` from the repository root. Expect 12 matches, one eligible pair and 12 visits. Loading a prefix reads its coordinate and hit files without running the chaining algorithm or writing any alignment files.
