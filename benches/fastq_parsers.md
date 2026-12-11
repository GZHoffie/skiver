# FASTQ parser comparison

Run on an Intel Xeon Platinum 8259CL (16 visible CPUs), with Rust release mode and
`RUSTFLAGS='-C target-cpu=native'`. The benchmark touches the first and last base
and quality byte of every record, and reports count, total bases, and a checksum
to check that all parser paths return the same data. Times below are wall seconds
from warmed runs; cold file reads were sometimes over 20 times slower.

Build and run:

```sh
RUSTFLAGS='-C target-cpu=native' cargo build --release --features parser-bench --bin parse_bench
target/release/parse_bench helicase /path/to/reads.fastq 999999999
```

The short-read plain FASTQ sample was made with:

```sh
gzip -dc ERR2935851_1.fastq.gz | head -n 4000000 > /tmp/skiver-zymo-1m.fastq
```

Use `seqio`, `needletail`, or `helicase` for plain FASTQ; use
`needletail`, `needletail-rapid`, `helicase`, or `helicase-rapid` for gzip.
The `-rapid` modes use four `rapidgzip-core` decoder threads. The other gzip
modes use each parser's own gzip decoder. This is parser throughput, not a
benchmark of the full Skiver sketch pipeline.

| Zymo input | Records read | Current parser | Helicase | Result |
| --- | ---: | ---: | ---: | --- |
| `ERR2935851_1.fastq.gz`, complete (1.5 GB compressed) | 23,164,220 | needletail + rapidgzip: 7.85 s | helicase + rapidgzip: 7.84 s | tied |
| `ERR3152366.fastq.gz`, complete (17.1 GB compressed) | 3,667,480 | needletail + rapidgzip: 68.28 s | helicase + rapidgzip: 68.60 s | tied |
| `SRR7498042.fastq`, complete (3.2 GB) | 163,478 | seq_io: 0.50 s | helicase: 0.55 s | seq_io slightly faster |
| `SRR13128014.fastq`, first 100,000 long reads | 100,000 | seq_io: 0.29 s | helicase: 0.29 s | tied |
| first 1,000,000 reads from `ERR2935851_1.fastq.gz`, written as plain FASTQ | 1,000,000 | seq_io: 0.087 s | helicase: 0.052 s | helicase 1.7x faster in parser-only test |

All compared modes agreed on record count, base count, and checksum for each
input. On the complete `ERR2935851_1.fastq.gz`, helicase's own gzip decoder
took 9.1 s. On the short-read plain sample, needletail took 0.105 s.
The complete `ERR3152366.fastq.gz` yielded 16,506,755,978 bases and checksum
852,343,722 with both parsers. Its first cold needletail pass took 127.90 s;
the warmed needletail pass took 68.28 s, showing that cache state dominated
the initial comparison.

The production plain FASTQ path uses `seq_io_parallel`, so a parser-only speedup
on short reads does not establish an end-to-end sketch speedup. The gzip path
already uses `rapidgzip-core`, with which helicase was tied on the larger inputs.
These results do not support switching the production parser yet.
