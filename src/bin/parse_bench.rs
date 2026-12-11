//! Compare FASTQ parser throughput while touching sequence and quality bytes.
use std::time::Instant;
use std::{env, fs::File};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: parse_bench <needletail|seqio|helicase|needletail-rapid|helicase-rapid> <file> <max-records>");
        std::process::exit(2);
    }
    let limit: u64 = args[3].parse()?;
    let start = Instant::now();
    let (mut count, mut bases, mut checksum) = (0u64, 0u64, 0u64);
    macro_rules! tally {
        ($seq:expr, $qual:expr) => {{
            let seq: &[u8] = $seq;
            let qual: Option<&[u8]> = $qual;
            count += 1;
            bases += seq.len() as u64;
            checksum = checksum
                .wrapping_add(seq.first().copied().unwrap_or(0) as u64)
                .wrapping_add(seq.last().copied().unwrap_or(0) as u64)
                .wrapping_add(qual.and_then(|q| q.first().copied()).unwrap_or(0) as u64)
                .wrapping_add(qual.and_then(|q| q.last().copied()).unwrap_or(0) as u64);
        }};
    }
    match args[1].as_str() {
        "needletail" | "needletail-rapid" => {
            let mut reader = if args[1] == "needletail" {
                needletail::parse_fastx_file(&args[2])?
            } else {
                let decoder = rapidgzip_core::Decoder::builder()
                    .decoder_threads(4)
                    .build()?;
                needletail::parse_fastx_reader(decoder.open(&args[2])?)?
            };
            while count < limit {
                let Some(record) = reader.next() else { break };
                let record = record?;
                let seq = record.seq();
                tally!(seq.as_ref(), record.qual());
            }
        }
        "seqio" => {
            use seq_io::fastq::Record;
            let mut reader = seq_io::fastq::Reader::new(File::open(&args[2])?);
            while count < limit {
                let Some(record) = reader.next() else { break };
                let record = record?;
                tally!(record.seq(), Some(record.qual()));
            }
        }
        "helicase" | "helicase-rapid" => {
            let mut reader = if args[1] == "helicase" {
                helicase::parse_fastx_file(&args[2])?
            } else {
                let decoder = rapidgzip_core::Decoder::builder()
                    .decoder_threads(4)
                    .build()?;
                helicase::parse_fastx_reader(decoder.open(&args[2])?)?
            };
            while count < limit {
                let Some(record) = reader.next() else { break };
                let record = record?;
                let seq = record.seq();
                tally!(seq.as_ref(), record.qual());
            }
        }
        _ => return Err("unknown parser".into()),
    }
    println!(
        "{}\t{}\t{}\t{}\t{:.3}",
        args[1],
        count,
        bases,
        checksum,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
