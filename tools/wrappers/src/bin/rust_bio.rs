//! rust-bio as a command: its indexed reader and its record reader. It has no indexer.

#![forbid(unsafe_code)]

use std::fs::File;
use std::io::{self, BufReader};
use std::{env, process};

use bio::io::fasta::{IndexedReader, Reader};

#[path = "../get.rs"]
mod get;
#[path = "../stats.rs"]
mod stats;

const USAGE: &str = "Usage: rust-bio-adapter get FASTA REGION... | --regions FILE | --names FILE | --bed FILE [--rc]
       rust-bio-adapter stats FASTA
       rust-bio-adapter --version";

struct Indexed {
    reader: IndexedReader<File>,
    bases: Vec<u8>,
}

impl get::Source for Indexed {
    fn fetch(&mut self, name: &str, range: Option<(u64, u64)>, sink: &mut dyn FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        match range {
            None => self.reader.fetch_all(name)?,
            Some((0, _)) => return Err(get::invalid("a position starts at 1")),
            Some((start, end)) => self.reader.fetch(name, start - 1, end)?,
        }
        self.reader.read(&mut self.bases)?;
        sink(&self.bases)
    }
}

fn run(args: &[String]) -> io::Result<()> {
    let fasta = &args[1];
    if args[0] == "get" {
        let reader = IndexedReader::from_file(fasta).map_err(|error| get::invalid(&error.to_string()))?;
        return get::run(&mut Indexed { reader, bases: Vec::new() }, &args[2..]);
    }
    let mut tally = stats::Tally::default();
    for record in Reader::new(BufReader::new(File::open(fasta)?)).records() {
        let record = record?;
        tally.add(record.id(), record.seq());
    }
    tally.report()
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.iter().map(String::as_str).collect::<Vec<_>>().as_slice() {
        ["--version"] => println!("rust-bio-adapter {}; engine=rust-bio 4.2.2; threads=1", env!("CARGO_PKG_VERSION")),
        ["stats", _] | ["get", _, _, ..] => {
            if let Err(error) = run(&args) {
                eprintln!("error: {error}");
                process::exit(1);
            }
        }
        _ => {
            eprintln!("{USAGE}");
            process::exit(2);
        }
    }
}
