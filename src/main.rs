use std::process;

fn main() {
    let params = match mcscanx_rs::cli::parse_args(std::env::args()) {
        Ok(Some(p)) => p,
        Ok(None) => process::exit(0),
        Err(msg) => {
            eprintln!("[Error] {}", msg);
            process::exit(1);
        }
    };

    if let Err(err) = mcscanx_rs::run(&params) {
        eprintln!("[Error] {}", err);
        process::exit(1);
    }
}
