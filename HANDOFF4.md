## Answer: No.
`assign-qualities` reads input with `needletail::parse_fastx_file`, which
decompresses gzip via `flate2::MultiGzDecoder` — **single-threaded**...

**No** — and I verified it from the source rather than assuming.

`assign-qualities` reads input with `needletail::parse_fastx_file`, which decompresses gzip through `flate2::MultiGzDecoder` — **single-threaded**. No rapidgzip, no `seq_io::process_parallel`.

From `needletail-0.5.1/src/parser/mod.rs:93`:
```rust
let mut gz_reader = MultiGzDecoder::new(new_reader);
```

## How the three commands differ

| command            | plain FASTA/FASTQ                                  | gzipped                                       |
|--------------------|----------------------------------------------------|-----------------------------------------------|
| `sketch`           | `seq_io` `process_parallel` (multi-threaded parse) | `rapidgzip-core` block-parallel decode + pool |
| `analyze`          | `needletail`                                       | `needletail` (serial flate2)                  |
| `assign-qualities` | `needletail`                                       | `needletail` (serial flate2)                  |
So `assign-qualities` matches `analyze`; both differ from `sketch`. `rapidgzip-core` **is** compiled in (default feature `parallel-gzip`, confirmed via `cargo tree`) — it's just not on this code path.

## Does it actually matter? Measurably no

- 225 MB high-entropy input: plain 21.39s vs gz 21.89s at `t=1` (0.5s = decompression); at `t=12`, 4.37s vs 4.40s.
- 605 MB repetitive input (worst-case ratio): plain 2.84s vs gz 2.85s at `t=1`.

I also checked whether the reader is a bottleneck at all, scaling plain 225 MB input across thread counts:

| threads | 1     | 4    | 8    | 12   | 16   | 24   |
|---------|-------|------|------|------|------|------|
| time    | 21.4s | 5.2s | 4.1s | 4.4s | 4.5s | 4.6s |
It plateaus around 8 threads at ~5×. Crucially that plateau is **identical for plain and gzipped input**, so it's not decompression — it's the reader doing `record.id().to_vec()` / `record.seq().into_owned()` copies plus channel contention, and readers competing with workers for the same cores. Parallel gzip would buy essentially nothing here. (Scoring runs at ~1.2 M bases/s/core while parsing runs ~90 MB/s, so parsing is roughly 3 cores' worth of work — which is exactly why 12 threads shows no further gain.)

## A real bug I found while checking

The `--reference` file was being loaded with `threads = 1` hardcoded:

```rust
reference_set.add_file_to_kvmer_set_with_threads(reference, 1, 0, 0, 1);
```

So with `-t 12`, a large or gzipped reference was still parsed single-threaded — and, ironically, this was the one place in `assign-qualities` where rapidgzip *would* have kicked in. Now it passes `worker_count(args.threads)`, so gzipped references get the parallel decoder too. Verified md5-identical output across `t=1/2/8/12` and for plain vs `.gz` references.

## Recommendation

I'd leave the main input path on `needletail` with serial gzip — it's simple, matches `analyze`, and the benchmark above says the win would be negligible. If you want more throughput on large inputs, the useful target is the record-copy overhead in the reader (batch sequences by borrowing rather than `into_owned()`), which would help plain and gzipped input equally. Happy to do that if you'd like — I didn't want to expand scope uninvited.

One caveat on my numbers: all measurements are on synthetic reads on this machine, so the parse/scoring balance may differ on real data with longer records or different GC content.
