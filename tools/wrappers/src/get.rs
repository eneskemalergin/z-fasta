//! Requests and output shared by the adapters' `get`: the library fetches, this file does the rest.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

/// One library's indexed FASTA reader.
pub trait Source {
    /// Passes the bases of `name` to `sink`: `range` is 1-based and inclusive, `None` the whole record.
    fn fetch(&mut self, name: &str, range: Option<(u64, u64)>, sink: &mut dyn FnMut(&[u8]) -> io::Result<()>) -> io::Result<()>;
}

/// `get FASTA REGION... | --regions FILE | --names FILE | --bed FILE`, each with `--rc` for reverse complement.
pub fn run(source: &mut impl Source, args: &[String]) -> io::Result<()> {
    let rc = args.iter().any(|arg| arg == "--rc");
    let rest: Vec<&str> = args.iter().map(String::as_str).filter(|arg| *arg != "--rc").collect();
    let mut out = BufWriter::new(io::stdout().lock());
    match rest.as_slice() {
        ["--regions", path] => {
            for line in lines(path)? {
                region(source, &mut out, &line?, rc)?;
            }
        }
        ["--names", path] => {
            for line in lines(path)? {
                let name = line?;
                record(source, &mut out, &name, &name, None, rc)?;
            }
        }
        ["--bed", path] => {
            for line in lines(path)? {
                let line = line?;
                let mut fields = line.split('\t');
                let (Some(name), Some(start), Some(end)) = (fields.next(), fields.next(), fields.next()) else {
                    return Err(invalid(&format!("not a BED row: {line}")));
                };
                let (Ok(start), Ok(end)) = (start.parse::<u64>(), end.parse::<u64>()) else {
                    return Err(invalid(&format!("not a BED row: {line}")));
                };
                record(source, &mut out, &format!("{name}:{}-{end}", start + 1), name, Some((start + 1, end)), rc)?;
            }
        }
        [] => return Err(invalid("no region")),
        regions => {
            for text in regions {
                region(source, &mut out, text, rc)?;
            }
        }
    }
    out.flush()
}

fn lines(path: &str) -> io::Result<io::Lines<BufReader<File>>> {
    Ok(BufReader::new(File::open(path)?).lines())
}

/// NAME:START-END, or the whole text as a name when it does not end in two numbers.
fn region(source: &mut impl Source, out: &mut impl Write, text: &str, rc: bool) -> io::Result<()> {
    let parsed = text.rsplit_once(':').and_then(|(name, range)| {
        let (start, end) = range.split_once('-')?;
        Some((name, (start.parse().ok()?, end.parse().ok()?)))
    });
    match parsed {
        Some((name, range)) => record(source, out, text, name, Some(range), rc),
        None => record(source, out, text, text, None, rc),
    }
}

fn record(source: &mut impl Source, out: &mut impl Write, header: &str, name: &str, range: Option<(u64, u64)>, rc: bool) -> io::Result<()> {
    writeln!(out, ">{header}")?;
    source.fetch(name, range, &mut |bases| {
        if rc {
            let reversed: Vec<u8> = bases.iter().rev().map(|base| COMPLEMENT[*base as usize]).collect();
            wrap(out, &reversed)
        } else {
            wrap(out, bases)
        }
    })
}

fn wrap(out: &mut impl Write, bases: &[u8]) -> io::Result<()> {
    for line in bases.chunks(60) {
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

/// The complement of every byte; what is not a base stays as it is.
const COMPLEMENT: [u8; 256] = {
    const FROM: &[u8; 32] = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn";
    const TO: &[u8; 32] = b"TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn";
    let mut table = [0; 256];
    let mut at = 0;
    while at < 256 {
        table[at] = at as u8;
        at += 1;
    }
    at = 0;
    while at < FROM.len() {
        table[FROM[at] as usize] = TO[at];
        at += 1;
    }
    table
};

pub fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}
