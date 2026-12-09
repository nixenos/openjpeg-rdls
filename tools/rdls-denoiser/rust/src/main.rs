fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    std::process::exit(rdls_denoise::cli::run(&args));
}
