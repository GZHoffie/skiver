`skiver assign-qualities` no longer tries to cover every base with the exact *(k,v)*-mer context that witnessed it. It now **fits a per-base error-rate model to the sketch and predicts the error rate of every base**, exactly as you described.

**Pipeline** (`src/assign-qualities.rs`, full rewrite):

1. Summarize the sketch (`KVmerSet::get_stats`) to get a consensus value per key, then apply skiver's existing iterative Binomial outlier filter so only reliable keys train the model.
2. Turn every base inside every consensus-supported value into a labelled `correct`/`error` observation, attributed with skiver's usual **hazard convention** (scan the value against its consensus, stop at the first mismatch). Read-oriented coordinates are reconstructed for both forward and RC k,v-mers.
3. Fit a **ridge-regularised binomial logistic regression** by Newton/IRLS with a backtracking line search. Observations are aggregated by feature cell (no per-base design matrix), and every coefficient is shrunk toward the global error rate — which is what makes never-seen contexts fall back gracefully instead of extrapolating wildly.
4. Predict `P(error)` for every base; Phred is `-10·log10(p)`, clamped to `[--min-q, --max-q]`. Ambiguous bases use `--fallback-q`.

**Features** (all measurable from the read alone — no consensus base needed, which is what makes arbitrary input scoreable): position from read start/end, read length, observed base, previous/next observed base, capped homopolymer length, read GC content.

## Validation

I built a synthetic genome + read set with a *known* error model (elevated error at read start/end and in homopolymers):

|                    | true    | predicted                          |
|--------------------|---------|------------------------------------|
| overall error rate | 1.52e-3 | 1.34e-3 (ratio 1.13, conservative) |
| read position 0    | 1.17e-2 | 9.4e-3                             |
| read interior      | 7.6e-4  | 7.1e-4                             |
| homopolymer ≥ 5    | ~2.0e-2 | ~1.7e-2                            |
Also verified: 11 unit tests (including an empirical round-trip of the coordinate reconstruction against the real `fmh_seeds_masked` extractor), clippy clean, deterministic output, FASTA+FASTQ input, `N` fallback, clamps, `--use-all`, output-file protection, stdout. Performance: 82M training observations in ~2.5 s; 4.5M bases predicted in ~1.5 s.

Also updated `src/cmdline.rs` help text and added an "Assigning quality scores" section to the README.

One thing worth flagging: I had to fix the RC coordinate convention (`value position p ↔ read position start_index - 1 - p`) and the intercept prior (it must be rate-centred or Newton diverges at these tiny error rates) — both were non-obvious and are now covered by tests.
