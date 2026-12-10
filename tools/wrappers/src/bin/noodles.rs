//! noodles-fasta as a command: its own indexer, its indexed reader, and its record reader.

#![forbid(unsafe_code)]

use std::fs::File;
use std::io::{self, BufReader};
use std::{env, process};

use noodles_core::{Position, Region};
use noodles_fasta::{fai, fs, io::IndexedReader, io::Reader};

#[path = "../get.rs"]
mod get;
#[path = "../stats.rs"]
mod stats;

const USAGE: &str = "Usage: noodles-adapter index FASTA
       noodles-adapter get FASTA REGION... | --regions FILE | --names FILE | --bed FILE [--rc]
       noodles-adapter stats FASTA
       noodles-adapter --version";

struct Indexed(IndexedReader<BufReader<File>>);

impl get::Source for Indexed {
    fn fetch(&mut self, name: &str, range: Option<(u64, u64)>, sink: &mut dyn FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        let region = match range {
            None => Region::new(name, ..),
            Some((start, end)) => Region::new(name, position(start)?..=position(end)?),
        };
        sink(self.0.query(&region)?.sequence().as_ref())
    }
}

fn position(value: u64) -> io::Result<Position> {
    Position::try_from(value as usize).map_err(|_| get::invalid("a position starts at 1"))
}

fn run(args: &[String]) -> io::Result<()> {
    let fasta = &args[1];
    match args[0].as_str() {
        "index" => fai::fs::write(format!("{fasta}.fai"), &fs::index(fasta)?),
        "get" => {
            let index = fai::fs::read(format!("{fasta}.fai"))?;
            let reader = IndexedReader::new(BufReader::new(File::open(fasta)?), index);
            get::run(&mut Indexed(reader), &args[2..])
        }
        _ => {
            let mut tally = stats::Tally::default();
            for record in Reader::new(BufReader::new(File::open(fasta)?)).records() {
                let record = record?;
                tally.add(&String::from_utf8_lossy(record.name()), record.sequence().as_ref());
            }
            tally.report()
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.iter().map(String::as_str).collect::<Vec<_>>().as_slice() {
        ["--version"] => println!("noodles-adapter {}; engine=noodles-fasta 0.70.0; threads=1", env!("CARGO_PKG_VERSION")),
        ["index" | "stats", _] | ["get", _, _, ..] => {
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
