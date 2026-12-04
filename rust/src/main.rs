fn main() {
    if let Err(error) = trivoroboost::cli::run(std::env::args()) {
        match error.downcast_ref::<clap::Error>() {
            Some(usage) => usage.exit(),
            None => {
                eprintln!("error: {error}");
                std::process::exit(1);
            }
        }
    }
}
