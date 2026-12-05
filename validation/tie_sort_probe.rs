#[path = "../src/chain_order.rs"]
mod chain_order;

use std::io::{self, Read, Write};

fn main() {
    let heap = std::env::args().nth(1).as_deref() == Some("heap");
    let mut input = String::new();
    io::stdin().read_to_string(&mut input).unwrap();
    let mut tokens = input.split_whitespace();
    let stdout = io::stdout();
    let mut output = io::BufWriter::new(stdout.lock());
    while let Some(size) = tokens.next() {
        let size: usize = size.parse().unwrap();
        let mut items: Vec<(f32, i32, usize)> = (0..size).map(|id| {
            let score = tokens.next().unwrap().parse().unwrap();
            let rc = tokens.next().unwrap().parse().unwrap();
            (score, rc, id)
        }).collect();
        let before = |a: &(f32, i32, usize), b: &(f32, i32, usize)| {
            a.0 > b.0 || (a.0 == b.0 && a.1 > b.1)
        };
        if heap { chain_order::reference_heap_sort(&mut items, &before); }
        else { chain_order::reference_sort(&mut items, before); }
        for (index, item) in items.iter().enumerate() {
            if index > 0 { write!(output, " ").unwrap(); }
            write!(output, "{}", item.2).unwrap();
        }
        writeln!(output).unwrap();
    }
}
