Done. `--gzip-threads` now defaults to three quarters of `--threads`, taken out of the same budget as `sketch` does.

## The split

| `--threads` | compression                               | scoring |
|-------------|-------------------------------------------|---------|
| 1           | 0 (compressed inline, no threads started) | 1       |
| 2           | 1                                         | 1       |
| 4           | 3                                         | 1       |
| 8           | 6                                         | 2       |
| **11**      | **8**                                     | **3**   |
| 12          | 9                                         | 3       |
| 16          | 12                                        | 4       |
Formula: `(threads * 3 / 4).max(1).min(threads - 1)`, exactly as `sketch`. With `--threads 11` → 8 compressors, 3 scorers.

## Measured (12 cores, level 12)

| invocation                | peak `gzip-out` | peak total |
|---------------------------|-----------------|------------|
| `-t 11` (unset)           | **8**           | 13         |
| `-t 11 --gzip-threads 11` | 11              | 12         |
| `-t 11 --gzip-threads 3`  | 3               | 13         |
| `-t 1` (unset)            | 0               | 2          |
Runtime logs it directly: `Compressing output as gzip with 8 thread(s); 3 thread(s) left for scoring.`

## Two deliberate departures from `sketch`, both of which I'd flag

1. **`--threads 1` yields 0 compression threads, not 1.** `sketch` clamps to `max(1)` because its decoder thread is the thing doing the reading — without it nothing progresses. My writer has no dedicated thread: one worker just compresses inline. Spawning a single thread to hand work to itself would be pure overhead, so `threads <= 1` returns 0 and the pool never starts. The result is the same file.

2. **An explicit `--gzip-threads` is honoured as written**, not re-split. I chose this because it's the predictable reading of a flag: `--gzip-threads 11 --threads 11` giving you 8 would be surprising. The consequence is that it can exceed the budget (11 compressors + 1 scorer above; `--gzip-threads 14 -t 4` gives 14 + 1). Scoring always keeps at least one thread. If you'd rather have it *always* sum to exactly `--threads`, that's a small change — say the word.

I also kept `--threads` as a per-stage budget rather than a process-wide cap, matching `sketch`: sketch loading, reference loading, summarization and training all run when nothing is compressing, so they keep the full budget. Only the scoring/compression overlap shares it.

## Performance note

This makes the default *slower* on a compression-bound run, because scoring cedes three quarters of the budget: on a 125 MB set at level 12, 14.4 s at `-t 11` versus 13.3 s at `-t 16`. At the default level 6 the effect is ~0.3 s (8.3 s vs 8.0 s), since scoring is still the dominant cost there and compression overlaps it. Raising `--threads` is the cheap fix when compression-bound — that's the main reason I left the earlier default alone in my first pass, but you asked for parity with `sketch`, and the budget accounting is certainly more honest this way.

## Verification

- Determinism intact: md5 identical across `-t 1/4/11/16` and `--gzip-threads 0/1/3`, and `gunzip -c | cmp` matches the plain FASTQ byte for byte.
- Extended the option test to assert both halves of the split across 9 thread counts, plus the explicit-flag, over-budget, and gzip-off cases.
- Builds clean for all four feature combinations (`--no-default-features`, `+gzip-output`, `+parallel-gzip`, default); clippy clean for the module in both.
- The only failing test remains the pre-existing `test_kmer_neighbors` placeholder in `src/lib.rs`.
