## Answer
It was **not** multi-threaded before. It now is, with `-t/--threads` (default 0 =
all CPUs), matching the `sketch`/`analyze` convention.

## Where the time...

No — it was **single-threaded everywhere**. It now uses `-t/--threads` (default 0 = all CPUs), matching the `sketch`/`analyze` convention.

I profiled before touching anything (12 cores, 257 MB sketch, 4.5M bases):

| stage                 | time       |
|-----------------------|------------|
| load sketch (bincode) | 3.2 s      |
| **get_stats**         | **10.1 s** |
| outlier filter        | 0.17 s     |
| build_training_set    | 2.8 s      |
| logistic fit          | 0.02 s     |
| predict + write       | 0.7 s      |
So ~76% was parallelizable, and the dense fit is negligible — it stays single-threaded.

## What I parallelized

All three stages are **order-preserving**, so output is byte-identical regardless of thread count:

1. **Sketch summarization** — split by contiguous *ascending* key ranges, shards merged in range order. This needed new `KVmerSet::sorted_keys`, `get_stats_range`, `get_stats_with_reference_range`, plus `merge` on `KVmerStats` and the five summary structs. The per-key vectors must append in order because the inference code indexes them positionally.
2. **Training-set construction** — split by key range, shards folded by `BaseContext::cell_key`, so shard order provably cannot matter.
3. **Prediction/output** — reader thread + worker pool + ordered writer, batching 512 records.

Tiny sketches (< 4096 keys) fall back to one thread.

## Speedup (4.5M bases)

| threads | 1     | 2    | 4    | 8    | 12   |
|---------|-------|------|------|------|------|
| time    | 16.4s | 9.5s | 6.0s | 4.9s | 4.4s |
| speedup | 1.0×  | 1.7× | 2.7× | 3.3× | 3.7× |
Amdahl-limited by the serial bincode sketch load (19%) and the fit. The parallelizable portion itself scales ~3.4× at 8 threads.

## A real bug I found and fixed

My first `score_parallel` draft **deadlocked** when a record failed mid-stream: the writer returned early, workers blocked on the bounded result channel, which blocked the reader on the bounded work channel. The writer now drains-and-discards remaining results before returning. Verified with an empty record at index 15000 of 30000 — exits 1 with the correct message, no hang, at both 1 and 8 threads.

## Verification

- **16 unit tests pass**, including 4 new ones — most importantly `scoring_is_independent_of_thread_count`, which builds a real sketch and runs the actual `run()` at 1 vs 6 threads, comparing FASTQ bytes.
- md5-identical output at `-t 1` vs `-t 0` for default, reference+use-all, big sketch, and the corrected dataset — **and identical to the pre-threading output**, so nothing regressed.
- Error paths fail cleanly at 1 and 8 threads; stdout, single-record input, `N` fallback all fine.
- `get_stats` and `get_stats_with_reference` kept their original signatures, so `analyze` is untouched.
- clippy clean for my module; rustfmt clean in all three files I edited.

One caveat worth noting: the bincode sketch load is ~19% of runtime and remains serial. If you routinely run this on large sketches with small inputs, that becomes the next bottleneck — but parallelizing it would mean changing the sketch file format, which I didn't think was worth doing uninvited.
