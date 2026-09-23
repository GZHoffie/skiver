    content: # Task: bounded-memory reference loading for assign-qualities — COMPLETE
(scoped strictly to assign-qualities.rs; no changes to kvmer.rs/summary.rs/analyze/sketch)

## The fix
The reference is no longer materialized as a f...

Done — scoped strictly to `assign-qualities.rs`.

## The fix

The reference is no longer materialized as a full `KVmerSet`. It's reduced *as it's read* to a compact `key -> value(s)` map containing **only keys the sketch contains**. This is behaviour-preserving because `get_stats_with_reference*` already skipped reference keys absent from the sketch.

Three independent wins:

1. **Semantic collapse** — `HashMap<u64, HashMap<u64, Vec<ValueInfo>>>` → `HashMap<u64, ReferenceValue>` where `ReferenceValue` is `Unique(u64) | Ambiguous`. The per-position `ValueInfo` records are never read on this path; `Ambiguous` exactly reproduces the old `ref_value_map.len() > 1` skip.
2. **Pre-filtering by the sketch** — keys absent from the sketch are dropped at observation time, so memory tracks the *intersection*, not the reference.
3. **Chunking long records** — the seeder allocates a `ValueInfo` per k,v-mer it emits even though this path discards them, so one long contig allocated hundreds of MB transiently.

Reference reading stays multi-threaded (reader thread + worker pool, merged order-independently). `get_stats_with_reference_values` mirrors the original logic in-module, so `kvmer.rs`, `summary.rs`, `analyze` and `sketch` are untouched.

## Results

| reference | old peak RSS   | new peak RSS | old time | new time |
|-----------|----------------|--------------|----------|----------|
| 1 MB      | 1.19 GB        | 0.13 GB      | 2.25s    | 0.29s    |
| 5 MB      | 4.89 GB        | 0.13 GB      | 10.90s   | 0.43s    |
| 10 MB     | 9.67 GB        | 0.15 GB      | 23.19s   | 0.61s    |
| **60 MB** | **OOM-killed** | **0.25 GB**  | —        | 2.4s     |
Memory is now essentially flat in reference size for the common case.

## A critical bug I found *and* a flawed verification I had to correct

My first chunk overlap was `k + v - 1` = 33 bases. The **AVX2 seeder silently drops the tail** of each slice, so every chunk boundary lost k,v-mers: 599,904 reference k-mers seen instead of 599,934 → 227 wrong quality bytes. Fixed with a 1024-base overlap.

I only caught this because I built a real baseline binary from HEAD in a git worktree and diffed against it. Two of my earlier "identical" checks this turn were invalid — one used a stale output file, the other used a `SKIVER_LEGACY_REF` env var that doesn't exist, so both runs silently used the new code and trivially "matched." I've discarded those results. Also worth noting: a `git stash push` I ran briefly reverted *all* my uncommitted work, not just this turn's — I caught it and popped the stash, but it's why an intermediate comparison ran against a mangled binary.

## Verification

Everything is byte-identical to the HEAD baseline across: 300 kb single-line reference (crosses chunk boundaries), multi-contig reference, small/big references, the corrected-FASTQ dataset, and both no-reference paths.

The new `reference_chunking_preserves_every_kvmer` test is **mutation-tested** — setting the overlap back to 33 makes it fail, so it genuinely guards the bug. 17 tests pass, clippy is clean for the module, fmt is clean, and the temp worktree is removed.

One caveat: all measurements are on synthetic references on this machine. The chunk constants (64 KiB / 1024) are tuned so the overlap comfortably exceeds any seeder tail effect, but if you ever hit a reference where quality output shifts, the first thing to check is that overlap constant.
