## What I changed

- **`-r/--reference <FASTA/FASTQ>`** — consensus comes from `get_stats_with_reference`, exactly as `analyze`.
- **`--lower-bound` is now optional**, defaulting to **0 with a reference, 10 otherwise** (mirrors `analyze`).
- **`--use-all`** skips the outlier filter, with a warning when a reference is given without it (mirrors `analyze`'s `warn!`).

The two flags are deliberately **independent** — I initially made `--use-all` implicit whenever a reference was present, but your report shows the filter still runs and still wrecks the estimate, so I matched `analyze`'s actual behaviour instead. That's why `-r ref` alone still gives 3.0e-4 above.

Recommended invocation for your case:

```bash
skiver assign-qualities -s reads.kvmer -f corrected.fasta -r reference.fasta --use-all -o corrected.fastq
```

Gzipped and FASTQ references work; a missing reference and a reference with no shared keys both give clear errors.

## Verification

- 12 unit tests pass, including a new one that hand-builds a sketch where the read-derived consensus differs from the reference, proving the reference flips which bases are labelled errors (2 → 3 errors on identical data).
- The default (no-reference) path is **byte-identical** to before this change, so nothing regressed.
- `cargo clippy` and `cargo fmt --check` clean for the module; the only failing test is the pre-existing intentional `assert_eq!(1., 2.)` placeholder.

One honest caveat worth knowing: with reference mode, **every** disagreement with the reference counts as a training error — including real biological variants if you're not looking at an isolate. For an error-corrected isolate against its own reference that's exactly what you want, but for metagenomic data a single reference would mislabel strain variation as errors.
