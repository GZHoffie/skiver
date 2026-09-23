# Done. `skiver assign-qualities` can now gzip its output.

## What you get

```bash
skiver assign-qualities -s seq.kvmer -f reads.fastq --gzip -o reads.fastq.gz
skiver assign-qualities -s seq.kvmer -f reads.fastq -o reads.fastq.gz   # .gz implies --gzip
skiver assign-qualities -s seq.kvmer -f reads.fastq --gzip -o - | ...    # stdout too
```

| option           | default | meaning                                                                        |
|------------------|---------|--------------------------------------------------------------------------------|
| `-z`, `--gzip`   | off     | compress the output (`.gz` path implies it)                                    |
| `--gzip-level`   | 6       | 1–12; 9 = best ratio standard gzip reaches, 10–12 (libdeflate-only) go further |
| `--gzip-threads` | 0       | compression threads; 0 follows `--threads`                                     |
## Choosing the library (benchmarked, 620 MB FASTQ-like data)

| level | flate2/zlib-rs | libdeflate                       |
|-------|----------------|----------------------------------|
| 6     | 56 MB/s        | **89 MB/s** (ratio 5.68 vs 5.77) |
| 9     | 8 MB/s         | **24 MB/s**                      |
| 12    | unsupported    | 3 MB/s (best ratio 6.13)         |
**libdeflater** wins on every level (1.6× at 6, 3× at 9) and reaches levels 10–12 that flate2 can't. It's an *optional* dep behind a new default-on `gzip-output` feature, so it doesn't disturb the existing `bam`/`parallel-gzip` configuration; with `--no-default-features` the three options simply don't exist.

## Design notes

- Output is a sequence of **4 MiB independent gzip members** — an ordinary `.gz` that `gunzip`/`zcat`/`samtools`/`pysam` read unchanged. Members compress in parallel and are emitted in input order, so bytes don't depend on thread counts. BGZF would cost ~5% of ratio for seekability a pipeline doesn't need.
- Member boundaries are filled **stream-relative**, so you get the same file no matter how records are chunked by writers.
- Small outputs never spawn a thread: the first member compresses inline and the pool starts only when a second member is coming.

## Real bugs the tests caught and I fixed

1. **Corrupt output at `--gzip-threads > 1`** — members finish out of order; they were being written as if ordered. Now parked in an ordered map.
2. **Non-reproducible output** — member boundaries depended on write sizes.
3. `flush` on empty input produced a 0-byte file that `gunzip` rejects.
4. A validation warning was emitted before the logger existed, so it vanished.
5. `Drop` could leave workers blocked on a full channel; both channels are now closed before joining.

## Verified

62 MB / 200k-read run: `gzip -t` passes, `gunzip -c | cmp` matches the plain FASTQ byte for byte, and md5 is identical across every `-t`/`--gzip-threads` combination. Default level 6 added ~0.3 s to a 7 s run; level 12 went from 26 s serial to 11 s with 8 threads. 5 new unit tests; `--no-default-features` builds and tests clean. The only test failure left is the pre-existing placeholder `test_kmer_neighbors` (`assert_eq!(1., 2.)`), which fails identically on HEAD.

One thing I did **not** do, in case you want it: parallelize gzip *input* decompression. The current path is serial `flate2` via needletail, and the earlier `HANDOFF4.md` measurement says it costs ~0.5 s on a 225 MB input — not worth the churn.
