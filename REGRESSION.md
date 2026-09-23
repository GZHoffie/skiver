# What exactly are the predictor variables in the base-per-base regression to predict each base-per-base quality score in assign-qualities?

## Short answer

There are **6** predictors, giving **124** design-matrix columns plus an intercept. `gc_content` is **carried around but never used** as a predictor (details below).

## The predictors

All are computed by `extract_context` (`src/assign-qualities.rs:1007`) for *any* position in *any* read — that's what makes prediction possible on reads the sketch never saw.

| # | Field            | Type             | Levels / columns         | Definition                                                                         |
|---|------------------|------------------|--------------------------|------------------------------------------------------------------------------------|
| 1 | `base`           | categorical      | 5 levels → **4** dummies | observed base at this position; 0=A, 1=C, 2=G, 3=T, 4=unknown                      |
| 2 | `prev_base`      | categorical      | 5 → **4**                | base at `index-1`, or 4 if `index==0`                                              |
| 3 | `next_base`      | categorical      | 5 → **4**                | base at `index+1`, or 4 if `index+1 >= len`                                        |
| 4 | `homopolymer`    | categorical      | 16 → **16**              | run length of the same base around this position, capped at `MAX_HOMOPOLYMER = 16` |
| 5 | `pos_from_start` | bucketed numeric | **32**                   | `index`                                                                            |
| 6 | `pos_from_end`   | bucketed numeric | **32**                   | `len - 1 - index`                                                                  |
| — | `read_length`    | bucketed numeric | **32**                   | `read.len()`                                                                       |
That's 4+4+4+16+32+32+32 = **124** features, and `FeatureLayout::new()` computes exactly `num_columns = numeric_offset + 3 * NUM_BUCKETS` = 28 + 96 = 124.

If you count `read_length` as a seventh predictor, it's 7; I listed it separately only because you asked about *base*-level predictors. It is included.

## How the numerics are encoded

`pos_from_start`, `pos_from_end` and `read_length` are **not** used as raw numbers — each is bucketed via `bucket_of` into one of 32 one-hot buckets, so the model is piecewise-constant in them:

```
BUCKET_BOUNDS = [1,2,3,...,16, 20,24,28,32, 40,48,56,64, 80,96,128,160,200,256,512]
```

Finer resolution near 0 (where read-end effects concentrate), coarser further out; `value >= 512` lands in the last bucket. Buckets are 0-based, so the first bucket covers `{0}`.

## The baseline / reference level

Categorical blocks omit level 0 (`write_columns` only pushes when `level > 0`). So **A is the baseline** for `base`/`prev_base`/`next_base`, and homopolymer length 1 is the baseline. All differences are relative to those, absorbed into the intercept.

## Two details that matter

**1. The "unknown" level (4) is dual-purpose.** It's used for read boundaries (`prev_base` at index 0, `next_base` at the last base) *and* for positions just outside the `k + v` sketch window during training (an insertion shifts everything downstream, so the base past the window edge is genuinely unobserved). Its coefficient stays at roughly zero, so it behaves as an "average neighbour".

**2. `gc_content` is genuinely not a predictor — despite what the docs say.** I traced every use:

- `BaseContext.gc_content` is set (`line 1038`, `line 1144`)
- but `cell_key()` does **not** pack it (only 7 fields: base, prev, next, homopolymer, and 3 buckets)
- `write_columns()` does **not** emit a column for it
- `FeatureLayout` allocates no GC block (`categorical_offsets` has only 4 entries)

Its only remaining role is being copied into `BaseContext` and asserted against the sketch's GC definition in one test (`observations_agree_with_direct_read_contexts`, line 2346). So a read's GC content currently has **no effect** on predicted quality.

This contradicts the module doc comment, the `--help` text, and the README, all of which list "GC content" among the predictors. That's a documentation bug (or an unimplemented feature) rather than a behaviour bug — the model is trained without GC, so no skew is introduced, and I left it untouched as you asked. Worth deciding whether you want GC actually added as a predictor (it's the one item from your original feature list that didn't make it in) or the docs corrected.

## How an observation is labelled

Not a predictor, but the target: an observation is `(BaseContext, is_error)` where `is_error` is true when the base in a sketched value disagrees with the consensus. The scan over a value **stops at the first mismatch** (the hazard convention), so insertions can't masquerade as a run of errors. The model then predicts `P(error)`, and Phred is `-10·log10(P)` clamped to `[--min-q, --max-q]`.
