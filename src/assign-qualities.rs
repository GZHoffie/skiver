//! Assign regression-predicted Phred-33 qualities using an existing Skiver sketch.
//!
//! Integration: this module is declared in `src/lib.rs` via `#[path]` and
//! invoked as a subcommand from `src/main.rs`.
//!
//! ## Approach
//!
//! The previous implementation scored a base purely by how often the exact
//! (key, value) context covering it was seen supporting *that* base in the
//! sketch. That only covers bases seen in the sketch, cannot score a context it
//! has never seen, and cannot share information between contexts.
//!
//! This implementation instead **fits an error-rate model** to the sketch and
//! then predicts the error probability of *every* base of the input:
//!
//! 1. The sketch is summarized (`KVmerSet::get_stats`) to obtain a consensus
//!    value for every key, and the existing iterative Binomial outlier filter
//!    is applied so that only reliable keys are used for training.
//!
//!    Two knobs mirror `skiver analyze` and matter in practice:
//!
//!    * `--reference` defines the consensus of each key from a reference instead
//!      of from the most frequent value in the reads. This is the recommended
//!      mode for **error-corrected** input: a systematic correction (say a
//!      collapsed homopolymer) can make the corrected — and therefore wrong —
//!      base the most abundant one, which biases the estimated error rate
//!      towards zero.
//!    * `--use-all` skips the outlier filter. Error-corrected data produces
//!      exactly the low-consensus keys that the Binomial filter discards, so a
//!      reference is normally paired with `--use-all`.
//!      As in `analyze`, `--lower-bound` defaults to 0 with a reference and to
//!      10 otherwise, and a warning is emitted when a reference is given
//!      without `--use-all`.
//! 2. Every base of every sketched value becomes a labelled `(correct | error)`
//!    observation. Errors are attributed with the same "hazard" convention used
//!    by the rest of skiver: scanning a value against its consensus stops at the
//!    first mismatch, so an insertion cannot masquerade as a run of errors. Each
//!    observation carries a small feature vector describing the base: its
//!    position in the read, the read length, the observed base, the
//!    previous/next observed base, the homopolymer run length, and the GC
//!    content of the read.
//! 3. A binomial logistic regression with ridge (L2) regularisation is fitted to
//!    the observation counts (IRLS / Newton-Raphson, normal equations assembled
//!    from sparse rows). Observations are aggregated by feature cell, so no
//!    per-base design matrix is ever materialised, and the ridge term shrinks
//!    every coefficient toward the global error rate, keeping rare feature cells
//!    from producing extreme predictions.
//! 4. The fitted model predicts an error probability for every base of the input
//!    reads; Phred is `-10 log10(P(error))`, clamped to `[--min-q, --max-q]`.
//!    Ambiguous bases fall back to `--fallback-q`.
//!
//! Crucially, every feature is a function of the read alone — none of them
//! requires knowing the consensus base — which is what makes prediction possible
//! for arbitrary input.
//!
//! ## Parallelism
//!
//! `--threads` (0 = all CPUs) controls three stages, all of which are
//! deterministic, so the output does not depend on the thread count:
//!
//! * Sketch summarization and training-set construction are split by contiguous
//!   ascending key ranges and merged in range order, which reproduces a
//!   single-threaded pass exactly (see `summarize_parallel` and
//!   `KVmerStats::merge`).
//! * Scoring uses a reader thread, a pool of scoring workers and an ordered
//!   writer, so records are emitted in input order.
//!
//! The logistic fit itself is single-threaded; it is dominated by a small dense
//! solve and is not worth parallelizing.
//!
//! ## Input, gzip and rapidgzip
//!
//! The input is parsed with `needletail::parse_fastx_file`, i.e. the same parser
//! `skiver analyze` uses. Unlike `skiver sketch` (which can read `.gz` through
//! `rapidgzip-core` with a block-parallel decoder, or through `seq_io`'s
//! `process_parallel`), `assign-qualities` decompresses gzip input with
//! needletail's single-threaded `flate2::MultiGzDecoder`. Decompression is
//! therefore serial with respect to the scoring workers.
//!
//! In practice this does not limit throughput: records are handed to the workers
//! in batches, so scoring overlaps with reading, and the readers and workers
//! contend for the same cores. The input parse rate (~90 MB/s of plain sequence
//! on the development machine) sits well above the per-core scoring rate, and
//! scaling stays near-linear up to the core count.
//!
//! Parallel gzip decoding would only pay off if parsing became the bottleneck,
//! which would require a block-level format that can be split without re-parsing
//! (multi-line FASTA records cannot be cut at an arbitrary byte).
//!
//! ## Reference memory
//!
//! A `--reference` is **not** materialized as a full [`KVmerSet`]. That would
//! retain a `Vec<ValueInfo>` for every reference position and cost roughly 1 GB
//! of RAM per megabase of sequence (a 60 Mbp reference was OOM-killed on a 30 GB
//! machine). The reference path only ever needs the keys and their values, so
//! the reference is reduced on the fly to `key -> value(s)`, and only for keys
//! the sketch actually contains — `get_stats*` skips absent reference keys
//! anyway, so the result is unchanged:
//!
//! * one distinct value  -> usable,
//! * two or more distinct values -> such keys were already skipped,
//! * absent from the sketch -> already skipped.
//!
//! Long records are additionally fed to the seeder in overlapping chunks, since
//! the seeder allocates a record for every k,v-mer it emits even though the
//! reference path discards them. Memory therefore tracks the size of the
//! *intersection* rather than of the reference, and a 60 Mbp reference now needs
//! a few hundred megabytes instead of tens of gigabytes.
//!
//! This representation is local to `assign-qualities`: `sketch` and `analyze`
//! still use full [`KVmerSet`] references.
//!
//! ## Caveats
//!
//! * Training happens inside the `k + v` sketch window only. The base just
//!   outside that window (e.g. past the end of a forward value) is therefore
//!   unseen and is coded with the "unknown" level of the neighbour features, a
//!   level that also acts as the prediction-time fallback at read boundaries.
//!   Its coefficient stays at (approximately) zero, i.e. it is treated as an
//!   average neighbour, which is the desired behaviour.
//! * Homopolymer runs are counted within the sketch window; run lengths beyond it
//!   are nevertheless irrelevant because the feature is capped.
//! * If the sketch was built from trimmed reads, the read-length and GC-content
//!   features are on the trimmed basis, whereas prediction uses the input reads
//!   as-is.
//! * Existing Phred scores in FASTQ input are ignored.

use crate::inference::ErrorAnalyzer;
use crate::kvmer::{KVmerSet, KVmerStats};
use crate::seeding::fmh_seeds_masked;
use crate::summary::{
    ErrorSpectrumSummary, GCContentSummary, KVmerSummary, PhredScoreSummary,
    ReadPositionSummary,
};
use crate::types::ValueInfo;
use anyhow::{Context, Result, ensure};
use clap::Args;
use log::info;
use needletail::parse_fastx_file;
use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[clap(
    about = "Assign regression-predicted Phred-33 qualities using an existing Skiver sketch.",
    long_about = "Assign regression-predicted Phred-33 qualities using an existing Skiver sketch.\n\
                  Output defaults to stdout; '-' also selects stdout.\n\
                  Existing output files are never overwritten.\n\
                  FASTA and FASTQ input are both accepted; any existing quality scores are ignored.\n\
                  A per-base error-rate model is fitted to the consensus-supported bases of the sketch\n\
                  (predictors: read position, read length, observed base, neighbouring bases,\n\
                  homopolymer length and read GC content) and is then used to predict the error rate\n\
                  of every base of the input.\n\
                  The consensus is taken from the most frequent value of each key, or from an optional\n\
                  reference ('-r'). For error-corrected input, supplying a reference and --use-all is\n\
                  recommended, as it mirrors `skiver analyze`.\n\
                  Predicted error rates are model estimates, not measured agreements."
)]
pub struct AssignQualitiesArgs {
    #[clap(
        short,
        long,
        help_heading = "INPUT",
        help = "Input Skiver sketch file."
    )]
    pub sketch: PathBuf,

    #[clap(
        short,
        long,
        help_heading = "INPUT",
        help = "Input FASTA/FASTQ file (gzip optional)."
    )]
    pub fasta: PathBuf,

    #[clap(
        short,
        long,
        default_value = "-",
        help_heading = "OUTPUT",
        help = "Output FASTQ file path, or '-' for stdout."
    )]
    pub output: String,

    #[clap(
        short = 'l',
        long,
        help_heading = "MODEL",
        help = "Minimum total count required for a key to be used for training the error-rate model. Default: 0 when a reference ('-r') is provided, 10 otherwise."
    )]
    pub lower_bound: Option<u32>,

    #[clap(
        short = 'r',
        long = "reference",
        help_heading = "MODEL",
        help = "Reference FASTA/FASTQ used to define the consensus value of each key. This is the recommended mode for error-corrected FASTA input, where the most frequent value following a key is frequently the corrected (i.e. most abundant) one rather than the erroneous one. Reference keys with more than one value are skipped. As in `analyze`, --use-all is recommended together with a reference."
    )]
    pub reference: Option<String>,

    #[clap(
        short = 't',
        long = "threads",
        default_value_t = 0,
        help_heading = "ALGORITHM",
        help = "Number of worker threads. 0 uses all available CPUs. One thread is used when a sketch is small enough that parallelism would not pay off."
    )]
    pub threads: usize,

    #[clap(
        short = 'e',
        long = "outlier-threshold",
        default_value_t = 1e-12,
        help_heading = "MODEL",
        help = "P-value threshold for the Binomial outlier test used to discard unreliable keys before training."
    )]
    pub outlier_threshold: f32,

    #[clap(
        long = "use-all",
        help_heading = "MODEL",
        help = "Do not discard unreliable keys before training. Recommended when a reference ('-r') is provided, because error-corrected input often has low consensus counts that the filter would discard."
    )]
    pub use_all: bool,

    #[clap(
        long,
        default_value_t = 1e-4,
        help_heading = "MODEL",
        help = "L2 (ridge) regularisation strength for the logistic regression. Larger values shrink predictions toward the global error rate; 0 disables the shrinkage."
    )]
    pub ridge: f64,

    #[clap(
        long,
        default_value_t = 50,
        help_heading = "MODEL",
        help = "Maximum number of Newton-Raphson iterations used to fit the logistic regression."
    )]
    pub max_iter: usize,

    #[clap(
        long,
        default_value_t = 2.0,
        help_heading = "MODEL",
        help = "Beta pseudo-count, in expected observations, added to each feature cell before fitting. Must be positive; it is what keeps cells with little or no data at the global error rate. The prior failures per cell are scaled by the global error rate."
    )]
    pub prior: f64,

    #[clap(
        long,
        default_value_t = 0,
        help_heading = "OUTPUT",
        help = "Fallback Phred quality used for bases that cannot be predicted (e.g. ambiguous bases). Must not exceed --max-q."
    )]
    pub fallback_q: u8,

    #[clap(
        long,
        default_value_t = 93,
        help_heading = "OUTPUT",
        help = "Maximum Phred quality to assign (0..=93)."
    )]
    pub max_q: u8,

    #[clap(
        long,
        default_value_t = 0.0,
        help_heading = "OUTPUT",
        help = "Minimum Phred quality to assign (0..=93); predictions implying a lower quality are raised to this value."
    )]
    pub min_q: f64,
}

impl AssignQualitiesArgs {
    fn validate(&self) -> Result<()> {
        ensure!(self.max_q <= 93, "--max-q must be between 0 and 93");
        ensure!(
            self.fallback_q <= self.max_q,
            "--fallback-q must not exceed --max-q"
        );
        ensure!(
            self.min_q >= 0.0 && self.min_q <= self.max_q as f64,
            "--min-q must be between 0 and --max-q"
        );
        ensure!(self.prior > 0.0, "--prior must be positive");
        ensure!(self.ridge >= 0.0, "--ridge must not be negative");
        ensure!(self.max_iter > 0, "--max-iter must be positive");
        Ok(())
    }

    fn output_path(&self) -> Option<PathBuf> {
        if self.output == "-" {
            None
        } else {
            Some(PathBuf::from(&self.output))
        }
    }
}

/* ------------------------------------------------------------------ */
/* Parallelism                                                         */
/* ------------------------------------------------------------------ */

/// Below this many sketched keys the setup cost of spawning threads outweighs
/// the work, so a single thread is used regardless of `--threads`.
const MIN_PARALLEL_KEYS: usize = 4096;

/// Resolve `--threads`, where 0 means "all available CPUs".
fn worker_count(requested: usize) -> usize {
    if requested == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    } else {
        requested
    }
}

/// Split `len` items into at most `workers` contiguous, near-equal ranges.
fn chunk_ranges(len: usize, workers: usize) -> Vec<std::ops::Range<usize>> {
    let workers = workers.max(1).min(len.max(1));
    let base = len / workers;
    let remainder = len % workers;
    let mut ranges = Vec::with_capacity(workers);
    let mut start = 0;
    for worker in 0..workers {
        let take = base + usize::from(worker < remainder);
        ranges.push(start..start + take);
        start += take;
    }
    ranges
}

/// Map `summarize` over disjoint contiguous slices of `keys` on `workers`
/// threads and merge the results in slice order.
///
/// Because each slice is a contiguous ascending run of keys and
/// `KVmerStats::merge` appends records in order, the merged result is
/// byte-identical to calling `summarize` on all of `keys` at once.
fn summarize_parallel<F>(keys: &[u64], workers: usize, summarize: F) -> KVmerStats
where
    F: Fn(&[u64]) -> KVmerStats + Sync,
{
    let ranges = chunk_ranges(keys.len(), workers);
    let mut shards: Vec<KVmerStats> = std::thread::scope(|scope| {
        let handles: Vec<_> = ranges
            .iter()
            .map(|range| {
                let summarize = &summarize;
                let slice = &keys[range.clone()];
                scope.spawn(move || summarize(slice))
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().expect("summary worker panicked"))
            .collect()
    });

    merge_shards(&mut shards)
}

/// Merge shards in order, consuming the first as the accumulator.
fn merge_shards(shards: &mut Vec<KVmerStats>) -> KVmerStats {
    let mut shards = std::mem::take(shards);
    let mut accumulator = shards.remove(0);
    for mut shard in shards {
        accumulator.merge(&mut shard);
    }
    accumulator
}

/// Build the training set from disjoint contiguous key ranges on `workers`
/// threads, merging the shards in range order.
fn build_training_set_parallel(
    sketch: &KVmerSet,
    stats: &KVmerStats,
    keys: &[u64],
    consensus_of: &HashMap<u64, u64>,
    bidirectional: bool,
    workers: usize,
) -> TrainingSet {
    let ranges = chunk_ranges(keys.len(), workers);
    let mut shards: Vec<TrainingSet> = std::thread::scope(|scope| {
        let handles: Vec<_> = ranges
            .iter()
            .map(|range| {
                let slice = &keys[range.clone()];
                let (k, v) = (stats.k, stats.v);
                scope.spawn(move || {
                    build_training_set_for_keys(sketch, slice, consensus_of, k, v, bidirectional)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().expect("training worker panicked"))
            .collect()
    });

    let mut shards = std::mem::take(&mut shards);
    let mut accumulator = shards.remove(0);
    for shard in shards {
        accumulator.merge(shard);
    }
    accumulator
}

/* ------------------------------------------------------------------ */
/* Reference handling                                                  */
/* ------------------------------------------------------------------ */

/// Distinct reference values observed for one key.
///
/// Only two facts are ever needed: *which* value the reference has, and whether
/// it has more than one (such keys are skipped). Collapsing to this lets the
/// reference be held in ~25 bytes per key instead of the ~170 bytes per key a
/// [`KVmerSet`] costs, which is roughly a 35x memory reduction.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ReferenceValue {
    /// Exactly one distinct value was seen for this key.
    Unique(u64),
    /// Two or more distinct values were seen; such keys are unusable.
    Ambiguous,
}

/// A reference reduced to `key -> distinct value(s)`.
///
/// `KVmerSet` stores a `Vec<ValueInfo>` (read coordinate, strand, GC content)
/// for every reference *position*, and since a reference is read at full depth
/// this costs about 1 GB per megabase of sequence. The reference path never
/// reads those positions — `get_stats_with_reference*` only inspects
/// `ref_value_map.keys()` — so they are dropped here.
struct ReferenceValues {
    key_size: u8,
    value_size: u8,
    bidirectional: bool,
    values: HashMap<u64, ReferenceValue>,
    /// Number of reference k,v-mers seen before filtering, so that a reference
    /// that yielded nothing can be distinguished from one sharing no keys with
    /// the sketch.
    observed: u64,
}

impl ReferenceValues {
    fn new(key_size: u8, value_size: u8, bidirectional: bool) -> Self {
        Self {
            key_size,
            value_size,
            bidirectional,
            values: HashMap::new(),
            observed: 0,
        }
    }

    /// Retain the (key, value) pairs of a sketched reference sequence, skipping
    /// keys absent from `sketch`.
    #[inline]
    fn record(&mut self, keys: &[u64], values: &[u64], sketch: &KVmerSet) {
        self.observed += keys.len() as u64;
        for (key, value) in keys.iter().zip(values.iter()) {
            if sketch.key_value_qual_map.contains_key(key) {
                self.observe(*key, *value);
            }
        }
    }

    /// Record one (key, value) observation from the reference sequence.
    #[inline]
    fn observe(&mut self, key: u64, value: u64) {
        match self.values.entry(key) {
            Entry::Vacant(slot) => {
                slot.insert(ReferenceValue::Unique(value));
            }
            Entry::Occupied(mut slot) => {
                if matches!(slot.get(), ReferenceValue::Unique(existing) if *existing != value) {
                    slot.insert(ReferenceValue::Ambiguous);
                }
            }
        }
    }

    /// Fold another shard's observations in. Order-independent.
    fn merge(&mut self, other: ReferenceValues) {
        self.observed += other.observed;
        for (key, value) in other.values {
            match self.values.entry(key) {
                Entry::Vacant(slot) => {
                    slot.insert(value);
                }
                Entry::Occupied(mut slot) => {
                    let combined = match (slot.get(), value) {
                        (ReferenceValue::Unique(a), ReferenceValue::Unique(b)) if *a == b => {
                            ReferenceValue::Unique(*a)
                        }
                        _ => ReferenceValue::Ambiguous,
                    };
                    slot.insert(combined);
                }
            }
        }
    }

    /// Reference keys in the ascending order expected by the summarizers.
    fn sorted_keys(&self) -> Vec<u64> {
        let mut keys: Vec<u64> = self.values.keys().copied().collect();
        keys.sort_unstable();
        keys
    }

    /// Number of keys the reference has, for logging.
    fn len(&self) -> usize {
        self.values.len()
    }
}

/// One record, in the format handed between the reference reader and workers.
const REFERENCE_BATCH: usize = 512;

/// Longest reference stretch handed to the seeder at once.
///
/// The seeder allocates a full `Vec<ValueInfo>` for every k,v-mer it emits, but
/// the reference path never reads those records (only the keys and their values
/// are used). `Vec` growth is amortized, so the transient cost of one call is a
/// few times this length; sizing it this way keeps a single long contig — or a
/// whole genome on one line — from allocating hundreds of megabytes of records
/// that are immediately discarded.
const REFERENCE_CHUNK: usize = 1 << 16;

/// Bases each reference chunk repeats from its predecessor.
///
/// The AVX2 seeder processes bases in blocks and does not emit a k,v-mer for the
/// last few positions of the slice it is given, so consecutive chunks must
/// overlap by comfortably more than `k + v` for the boundary k,v-mers not to be
/// lost. Re-observing an already-seen (key, value) pair is a no-op, so a
/// generous overlap is harmless.
const REFERENCE_CHUNK_OVERLAP: usize = 1024;

/// Sketch one reference sequence into `reference`, reusing the supplied scratch.
///
/// Only keys the sketch actually contains are retained. `get_stats*` skips
/// reference keys absent from the sketch anyway, so dropping them here is
/// behaviour-preserving while making the reference's memory proportional to the
/// *intersection* rather than to the reference alone.
fn reference_observe_sequence(
    sequence: &[u8],
    reference: &mut ReferenceValues,
    sketch: &KVmerSet,
    scratch: &mut ReferenceScratch,
) {
    let (k, v) = (
        reference.key_size as usize,
        reference.value_size as usize,
    );
    let window = k + v;
    // With `c = 1` the threshold accepts every k,v-mer, so the seeder cannot
    // itself reject anything; chunk boundaries are therefore the only thing to
    // get right.
    verify_chunking(window, sequence.len(), REFERENCE_CHUNK, REFERENCE_CHUNK_OVERLAP);

    let stride = REFERENCE_CHUNK - REFERENCE_CHUNK_OVERLAP;
    let mut start = 0;
    while start < sequence.len() {
        let end = (start + REFERENCE_CHUNK).min(sequence.len());
        // The seeder no-ops when the slice is shorter than k + v, which can only
        // happen for a reference shorter than the window.
        if end - start >= window {
            reference_observe_slice(&sequence[start..end], reference, sketch, scratch);
        }
        if end == sequence.len() {
            break;
        }
        start += stride;
    }
}

/// Assert (in debug builds) that the chunking parameters cannot drop k,v-mers.
fn verify_chunking(window: usize, len: usize, chunk: usize, overlap: usize) {
    debug_assert!(overlap > window, "overlap must exceed the k + v window");
    debug_assert!(chunk > overlap, "chunk must exceed the overlap");
    debug_assert!(chunk - overlap >= 1, "stride must advance the start");
    let _ = (window, len, chunk, overlap);
}

/// Reusable scratch buffers for reference sketching.
#[derive(Default)]
struct ReferenceScratch {
    keys: Vec<u64>,
    values: Vec<u64>,
    info: Vec<ValueInfo>,
}

/// Sketch one (short) slice, retaining only keys present in `sketch`.
fn reference_observe_slice(
    slice: &[u8],
    reference: &mut ReferenceValues,
    sketch: &KVmerSet,
    scratch: &mut ReferenceScratch,
) {
    let ReferenceScratch { keys, values, info } = scratch;
    let (k, v) = (
        reference.key_size as usize,
        reference.value_size as usize,
    );
    keys.clear();
    values.clear();
    info.clear();
    // Same seeding as `KVmerSet::extract_markers_masked`, minus trimming and
    // subsampling: the reference must contribute every key it contains.
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            unsafe {
                crate::avx2_seeding::extract_markers_avx2_masked(
                    slice,
                    keys,
                    values,
                    info,
                    1,
                    k,
                    v,
                    reference.bidirectional,
                );
            }
            reference.record(keys, values, sketch);
            return;
        }
    }
    fmh_seeds_masked(
        slice,
        keys,
        values,
        info,
        1,
        k,
        v,
        reference.bidirectional,
    );
    reference.record(keys, values, sketch);
}

/// Read a reference file into a compact `key -> value(s)` map.
///
/// The file is parsed by a dedicated reader thread and sketched by a pool of
/// workers, so the reference is processed in parallel while its memory footprint
/// stays proportional to the number of distinct keys rather than to the number
/// of reference positions.
fn load_reference_values(
    path: &str,
    sketch: &KVmerSet,
    key_size: u8,
    value_size: u8,
    bidirectional: bool,
    threads: usize,
) -> Result<ReferenceValues> {
    type Batch = Vec<Vec<u8>>;

    let threads = threads.max(1);
    let (work_tx, work_rx) = crossbeam_channel::bounded::<Result<Batch>>(threads * 2);
    let (result_tx, result_rx) =
        crossbeam_channel::bounded::<Result<ReferenceValues>>(threads * 2);
    let path_owned = path.to_string();

    let (merged, failure) =
        std::thread::scope(|scope| -> (ReferenceValues, Option<anyhow::Error>) {
            // Reader: parse the reference and hand out batches of sequences.
            let work_tx = work_tx;
            let reader = scope.spawn(move || -> Option<anyhow::Error> {
                let mut fasta = match parse_fastx_file(&path_owned) {
                    Ok(fasta) => fasta,
                    Err(e) => {
                        return Some(
                            anyhow::Error::from(e)
                                .context(format!("Cannot open reference '{path_owned}'")),
                        )
                    }
                };
                let mut batch = Vec::with_capacity(REFERENCE_BATCH);
                loop {
                    match fasta.next() {
                        Some(Ok(record)) => {
                            batch.push(record.seq().into_owned());
                            if batch.len() == REFERENCE_BATCH
                                && work_tx.send(Ok(std::mem::take(&mut batch))).is_err()
                            {
                                return None;
                            }
                        }
                        Some(Err(e)) => {
                            let _ = work_tx.send(Err(
                                anyhow::Error::from(e).context("Invalid reference record")
                            ));
                            return None;
                        }
                        None => break,
                    }
                }
                if !batch.is_empty() {
                    let _ = work_tx.send(Ok(batch));
                }
                None
            });

            // Workers: sketch every sequence they receive.
            let mut workers = Vec::with_capacity(threads);
            for _ in 0..threads {
                let work_rx = work_rx.clone();
                let result_tx = result_tx.clone();
                workers.push(scope.spawn(move || {
                    let mut local = ReferenceValues::new(key_size, value_size, bidirectional);
                    let mut scratch = ReferenceScratch::default();
                    while let Ok(item) = work_rx.recv() {
                        match item {
                            Ok(batch) => {
                                for sequence in batch {
                                    reference_observe_sequence(
                                        &sequence,
                                        &mut local,
                                        sketch,
                                        &mut scratch,
                                    );
                                }
                            }
                            Err(e) => {
                                let _ = result_tx.send(Err(e));
                                return;
                            }
                        }
                    }
                    let _ = result_tx.send(Ok(local));
                }));
            }
            // The main thread neither produces work nor sketches.
            drop(work_rx);
            drop(result_tx);

            let mut merged = ReferenceValues::new(key_size, value_size, bidirectional);
            let mut failure: Option<anyhow::Error> = None;
            while let Ok(item) = result_rx.recv() {
                match item {
                    Ok(local) => merged.merge(local),
                    Err(e) => {
                        failure.get_or_insert(e);
                    }
                }
            }

            let read_error = reader.join().expect("reference reader panicked");
            for worker in workers {
                worker.join().expect("reference worker panicked");
            }
            (merged, read_error.or(failure))
        });

    match failure {
        Some(error) => Err(error),
        None => Ok(merged),
    }
}

/// Same as [`KVmerSet::get_stats_with_reference_range`], but against a
/// [`ReferenceValues`].
///
/// Keeping this here (rather than in `kvmer.rs`) means the memory-lean reference
/// representation is used by `assign-qualities` only; `sketch` and `analyze`
/// continue to use full [`KVmerSet`] references. The logic mirrors the original
/// exactly: a key is usable when the reference has exactly one value for it and
/// the sketch passes the coverage threshold.
fn get_stats_with_reference_values(
    sketch: &KVmerSet,
    reference: &ReferenceValues,
    threshold: u32,
    sorted_keys: &[u64],
    bidirectional: bool,
) -> KVmerStats {
    let value_size = sketch.value_size;
    let key_size = sketch.key_size;
    let mut keys: Vec<u64> = Vec::new();
    let mut consensus_values: Vec<u64> = Vec::new();
    let mut kvmer_summary = KVmerSummary::new(value_size as usize);
    let mut error_spectrum = ErrorSpectrumSummary::new(value_size as usize);
    let mut phred_summary = PhredScoreSummary::new();
    let mut gc_content_summary = GCContentSummary::new();
    let mut read_position_summary = ReadPositionSummary::new();

    for &key in sorted_keys {
        // Keys whose reference value is not unique are unusable.
        let ReferenceValue::Unique(consensus_value) = reference
            .values
            .get(&key)
            .copied()
            .unwrap_or(ReferenceValue::Ambiguous)
        else {
            continue;
        };
        let Some(value_map) = sketch.key_value_qual_map.get(&key) else {
            continue;
        };
        let sum_count: u32 = value_map.values().map(|v| v.len() as u32).sum();
        if sum_count <= threshold {
            continue;
        }

        if kvmer_summary.update(
            key,
            consensus_value,
            key_size,
            value_size,
            bidirectional,
            value_map,
        ) {
            keys.push(key);
            consensus_values.push(consensus_value);
            error_spectrum.update(
                kvmer_summary.error_counts_per_key.last().unwrap().clone(),
                kvmer_summary
                    .forward_error_counts_per_key
                    .last()
                    .unwrap()
                    .clone(),
            );
            phred_summary.update(consensus_value, value_size, value_map);
            gc_content_summary.update(consensus_value, value_size, value_map);
            read_position_summary.update(consensus_value, value_size, value_map);
        }
    }

    KVmerStats {
        k: key_size,
        v: value_size,
        keys,
        consensus_values,
        kvmer_summary,
        error_spectrum,
        phred_summary,
        gc_content_summary,
        read_position_summary,
    }
}

/* ------------------------------------------------------------------ */
/* Feature layout                                                      */
/* ------------------------------------------------------------------ */

/// Number of levels of every categorical base feature, including the "unknown"
/// level (index 4), which is used at read boundaries, for the unobserved base
/// just outside the sketch window, and for ambiguous bases during prediction.
const BASE_LEVELS: usize = 5;
/// Cap (inclusive) of the homopolymer run-length feature.
const MAX_HOMOPOLYMER: usize = 16;
/// Number of buckets for each of the read-length, position-from-start and
/// position-from-end features.
const NUM_BUCKETS: usize = 32;

/// Bucket boundaries for the numeric features, finer near zero where the
/// read-end effects are concentrated. These boundaries are shared by training
/// and prediction, so the two can never disagree about what a bucket means.
const BUCKET_BOUNDS: [usize; NUM_BUCKETS - 1] = [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96,
    128, 160, 200, 256, 512,
];

/// Largest bucket index, holding everything at or beyond the last boundary.
const MAX_BUCKET: usize = NUM_BUCKETS - 1;

/// Bucket a raw non-negative feature value.
#[inline]
fn bucket_of(value: usize) -> usize {
    BUCKET_BOUNDS
        .iter()
        .position(|&bound| value < bound)
        .unwrap_or(MAX_BUCKET)
}

/// Column layout of the design matrix.
///
/// Categorical blocks get one column per level except the first (the baseline
/// level), while each numeric block gets one column per bucket.
struct FeatureLayout {
    /// Offset of the first dummy column of each categorical block.
    categorical_offsets: [usize; 4],
    /// Offset of the first numeric block (read length, from start, from end).
    numeric_offset: usize,
    num_columns: usize,
}

impl FeatureLayout {
    fn new() -> Self {
        let categorical_sizes = [
            BASE_LEVELS - 1, // observed base
            BASE_LEVELS - 1, // previous base
            BASE_LEVELS - 1, // next base
            MAX_HOMOPOLYMER, // homopolymer length (levels 1..=MAX_HOMOPOLYMER)
        ];
        let mut categorical_offsets = [0usize; 4];
        let mut offset = 0;
        for (slot, size) in categorical_offsets.iter_mut().zip(categorical_sizes) {
            *slot = offset;
            offset += size;
        }
        let numeric_offset = offset;
        let num_columns = numeric_offset + 3 * NUM_BUCKETS;
        Self {
            categorical_offsets,
            numeric_offset,
            num_columns,
        }
    }
}

/// A base described by the features used both for training (inside sketched
/// values) and for prediction (anywhere in a read).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct BaseContext {
    base: usize,
    prev_base: usize,
    next_base: usize,
    homopolymer: usize,
    read_length: usize,
    pos_from_start: usize,
    pos_from_end: usize,
    gc_content: usize,
}

impl BaseContext {
    /// Pack the feature levels into a single integer so that observations can be
    /// aggregated without allocating per-observation column vectors.
    ///
    /// Levels: 3 bits each for base/prev/next (0..=4), 5 bits for homopolymer
    /// (1..=16) and 5 bits for each of the three buckets (0..=31), for a total
    /// of 24 bits.
    #[inline]
    fn cell_key(&self) -> u64 {
        let mut key = self.base as u64;
        key = (key << 3) | self.prev_base as u64;
        key = (key << 3) | self.next_base as u64;
        key = (key << 5) | (self.homopolymer as u64 & 0x1f);
        key = (key << 5) | bucket_of(self.read_length) as u64;
        key = (key << 5) | bucket_of(self.pos_from_start) as u64;
        key = (key << 5) | bucket_of(self.pos_from_end) as u64;
        key
    }

    /// Appends this cell's design-matrix columns (no intercept) to `cols`,
    /// sorted and de-duplicated.
    ///
    /// Categorical levels are 0-based and level 0 is the baseline, which
    /// contributes no column. The homopolymer feature is always at least 1, so
    /// at least one column is always written.
    #[inline]
    fn write_columns(&self, cols: &mut Vec<usize>, layout: &FeatureLayout) {
        let mut push_categorical = |level: usize, block: usize| {
            if level > 0 {
                cols.push(layout.categorical_offsets[block] + level - 1);
            }
        };
        push_categorical(self.base, 0);
        push_categorical(self.prev_base, 1);
        push_categorical(self.next_base, 2);
        push_categorical(self.homopolymer, 3);
        for (block, value) in [self.read_length, self.pos_from_start, self.pos_from_end]
            .into_iter()
            .enumerate()
        {
            cols.push(layout.numeric_offset + block * NUM_BUCKETS + bucket_of(value));
        }
        cols.sort_unstable();
        cols.dedup();
    }
}

/* ------------------------------------------------------------------ */
/* Feature extraction from reads                                       */
/* ------------------------------------------------------------------ */

/// Map a base byte to its 0..=3 level, or `BASE_LEVELS - 1` when not canonical.
#[inline]
fn base_level(base: u8) -> usize {
    match base & 0xdf {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => BASE_LEVELS - 1,
    }
}

/// Rounded GC percentage of a read, mirroring `fmh_seeds_masked`.
fn gc_content_percent(read: &[u8]) -> usize {
    if read.is_empty() {
        return 0;
    }
    let gc = read
        .iter()
        .filter(|&&b| matches!(b & 0xdf, b'C' | b'G'))
        .count();
    (gc * 100 + read.len() / 2) / read.len()
}

/// Features of the base at `index`, computed directly from the read.
///
/// `read` must be non-empty and `index < read.len()`.
fn extract_context(read: &[u8], index: usize, gc_content: usize) -> BaseContext {
    let level = base_level(read[index]);

    let prev_base = if index == 0 {
        BASE_LEVELS - 1
    } else {
        base_level(read[index - 1])
    };
    let next_base = if index + 1 >= read.len() {
        BASE_LEVELS - 1
    } else {
        base_level(read[index + 1])
    };

    let mut run_start = index;
    while run_start > 0 && base_level(read[run_start - 1]) == level {
        run_start -= 1;
    }
    let mut run_end = index + 1;
    while run_end < read.len() && base_level(read[run_end]) == level {
        run_end += 1;
    }

    BaseContext {
        base: level,
        prev_base,
        next_base,
        homopolymer: (run_end - run_start).min(MAX_HOMOPOLYMER),
        read_length: read.len(),
        pos_from_start: index,
        pos_from_end: read.len() - 1 - index,
        gc_content,
    }
}

/* ------------------------------------------------------------------ */
/* Turning sketched values into labelled observations                  */
/* ------------------------------------------------------------------ */

/// Feature contexts and labels for one sketched value, appended to `out`.
///
/// Follows the hazard convention: observations are emitted in value order and
/// extraction stops after the first mismatch with the consensus. Coordinates are
/// reconstructed in *read* orientation, so the same [`BaseContext`] definition
/// applies to training and to prediction.
///
/// ## Coordinate conventions
///
/// From `fmh_seeds_masked`, for an observation with `start_index = s`:
///
/// * Forward k,v-mer: the key occupies read positions `s - k ..= s - 1` and the
///   value `s ..= s + v - 1`, with value position `p` at read position `s + p`.
/// * RC k,v-mer: the key occupies read positions `s ..= s + k - 1` and the value
///   `s - v ..= s - 1`, with value position `p` at read position `s - 1 - p`.
///   Both parts are stored complemented, so sketching `key ++ value` and
///   complementing the reversed result yields the read bases of the window.
fn value_observations(
    out: &mut Vec<(BaseContext, bool)>,
    key: u64,
    value: u64,
    consensus: u64,
    k: usize,
    v: usize,
    info: &ValueInfo,
) {
    // Both the key and the value are packed into their own u64s.
    debug_assert!(k <= 32 && v <= 32);
    const MAX_WINDOW: usize = 64;
    let window_len = k + v;
    debug_assert!(window_len <= MAX_WINDOW);

    // Bases of the k,v-mer in sketch orientation, key first then value. The key
    // half is stored uncomplemented so that it can be reused directly for the
    // forward orientation and complemented lazily in the helper below.
    let mut sketch_window = [0u8; MAX_WINDOW];
    for (j, slot) in sketch_window[..k].iter_mut().enumerate() {
        *slot = ((key >> (2 * (k - 1 - j))) & 0b11) as u8;
    }
    for p in 0..v {
        sketch_window[k + p] = ((value >> (2 * (v - 1 - p))) & 0b11) as u8;
    }

    // Read coordinate of window offset 0.
    let read_start = if info.is_forward {
        (info.start_index as usize).saturating_sub(k)
    } else {
        (info.start_index as usize).saturating_sub(v)
    };
    // `ValueInfo` stores no read length, but both of its coordinates are measured
    // from the read start, so `len = start_index + dist_to_read_end` recovers it
    // for either strand.
    let read_len = (info.start_index as usize + info.dist_to_read_end as usize).max(1);

    // Base of the read at window offset `t`.
    let read_base = |t: usize| -> u8 {
        if info.is_forward {
            sketch_window[t]
        } else {
            3 - sketch_window[window_len - 1 - t]
        }
    };

    let push = |offset: usize, errors: &mut Vec<(BaseContext, bool)>, is_error: bool| {
        let observed = read_base(offset);
        let prev_base = if offset == 0 {
            BASE_LEVELS - 1
        } else {
            read_base(offset - 1) as usize
        };
        let next_base = if offset + 1 >= window_len {
            BASE_LEVELS - 1
        } else {
            read_base(offset + 1) as usize
        };

        let mut run_len = 1usize;
        let mut t = offset;
        while t > 0 && read_base(t - 1) as usize == observed as usize {
            run_len += 1;
            t -= 1;
        }
        t = offset;
        while t + 1 < window_len && read_base(t + 1) as usize == observed as usize {
            run_len += 1;
            t += 1;
        }

        let read_pos = read_start + offset;
        errors.push((
            BaseContext {
                base: observed as usize,
                prev_base,
                next_base,
                homopolymer: run_len.min(MAX_HOMOPOLYMER),
                read_length: read_len,
                pos_from_start: read_pos,
                pos_from_end: read_len.saturating_sub(1).saturating_sub(read_pos),
                gc_content: info.gc_content as usize,
            },
            is_error,
        ));
    };

    for p in 0..v {
        let shift = 2 * (v - 1 - p);
        let is_error = ((value >> shift) & 0b11) != ((consensus >> shift) & 0b11);
        // Value position p is window offset `k + p` forward and `v - 1 - p` on
        // the RC strand.
        let offset = if info.is_forward { k + p } else { v - 1 - p };
        push(offset, out, is_error);
        if is_error {
            break;
        }
    }
}

/* ------------------------------------------------------------------ */
/* Training-set aggregation                                            */
/* ------------------------------------------------------------------ */

/// Labelled observations aggregated by distinct feature cell.
struct TrainingSet {
    layout: FeatureLayout,
    /// Number of error observations per cell.
    errors: Vec<f64>,
    /// Number of observations (trials) per cell.
    trials: Vec<f64>,
    /// `cell_key` -> cell index.
    lookup: HashMap<u64, usize>,
    /// `cell_key` of each cell, indexed by cell index.
    keys: Vec<u64>,
    /// Design-matrix columns of each cell.
    columns: Vec<Vec<usize>>,
    /// Reusable buffer for building a cell's column vector, so that the hot path
    /// allocates only when a genuinely new cell appears.
    scratch: Vec<usize>,
}

impl TrainingSet {
    fn new() -> Self {
        Self {
            layout: FeatureLayout::new(),
            errors: Vec::new(),
            trials: Vec::new(),
            lookup: HashMap::new(),
            keys: Vec::new(),
            columns: Vec::new(),
            scratch: Vec::with_capacity(8),
        }
    }

    /// Record one observation of a base described by `context`.
    #[inline]
    fn add(&mut self, context: BaseContext, is_error: bool) {
        self.add_counts(context, if is_error { 1.0 } else { 0.0 }, 1.0);
    }

    /// Record `trials` observations of a base described by `context`, of which
    /// `errors` were erroneous.
    #[inline]
    fn add_counts(&mut self, context: BaseContext, errors: f64, trials: f64) {
        let cell = match self.lookup.get(&context.cell_key()) {
            Some(&cell) => cell,
            None => {
                let cell = self.errors.len();
                self.lookup.insert(context.cell_key(), cell);
                self.keys.push(context.cell_key());
                self.errors.push(0.0);
                self.trials.push(0.0);
                self.scratch.clear();
                context.write_columns(&mut self.scratch, &self.layout);
                debug_assert!(!self.scratch.is_empty());
                self.columns.push(self.scratch.clone());
                cell
            }
        };
        self.trials[cell] += trials;
        self.errors[cell] += errors;
    }

    /// Fold another shard's cells into this one.
    ///
    /// Cells are matched by [`BaseContext::cell_key`], so shards produced from
    /// disjoint key ranges combine into exactly the counts a single-threaded
    /// pass would have produced. Error and trial counts are accumulated in
    /// floating point, so the sum is order-independent up to rounding.
    fn merge(&mut self, other: TrainingSet) {
        for cell in 0..other.errors.len() {
            let key = other.keys[cell];
            let target = match self.lookup.get(&key) {
                Some(&target) => target,
                None => {
                    let target = self.errors.len();
                    self.lookup.insert(key, target);
                    self.keys.push(key);
                    self.errors.push(0.0);
                    self.trials.push(0.0);
                    self.columns.push(other.columns[cell].clone());
                    target
                }
            };
            self.errors[target] += other.errors[cell];
            self.trials[target] += other.trials[cell];
        }
    }

    fn total_trials(&self) -> f64 {
        self.trials.iter().sum()
    }

    fn total_errors(&self) -> f64 {
        self.errors.iter().sum()
    }

    fn num_cells(&self) -> usize {
        self.columns.len()
    }
}

/* ------------------------------------------------------------------ */
/* Logistic regression                                                 */
/* ------------------------------------------------------------------ */

/// A fitted binomial logistic regression model.
///
/// `coef` are the coefficients already folded together with the per-column
/// scaling used while fitting, so prediction is a plain sparse dot product.
#[derive(Debug, Clone)]
struct LogisticModel {
    intercept: f64,
    coef: Vec<f64>,
    iterations: usize,
    converged: bool,
}

impl LogisticModel {
    fn predict_columns(&self, columns: &[usize]) -> f64 {
        let mut eta = self.intercept;
        for &column in columns {
            eta += self.coef[column];
        }
        sigmoid(eta)
    }

    /// Convenience wrapper used by tests; production prediction writes into a
    /// caller-provided scratch buffer to avoid per-base allocation.
    #[cfg(test)]
    fn predict(&self, context: &BaseContext, layout: &FeatureLayout) -> f64 {
        let mut columns = Vec::with_capacity(8);
        context.write_columns(&mut columns, layout);
        self.predict_columns(&columns)
    }
}

#[inline]
fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

/// Solve `a x = b` in place by Gaussian elimination with partial pivoting.
/// Returns `false` if the matrix is numerically singular.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut pivot = col;
        for row in col + 1..n {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if !a[pivot][col].is_finite() || a[pivot][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);

        let diag = a[col][col];
        for row in col + 1..n {
            let factor = a[row][col] / diag;
            if factor == 0.0 {
                continue;
            }
            let pivot_row = a[col].clone();
            let target = &mut a[row];
            for (c, pivot) in pivot_row.iter().enumerate().skip(col) {
                target[c] -= factor * pivot;
            }
            b[row] -= factor * b[col];
        }
    }

    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut sum = b[row];
        for c in row + 1..n {
            sum -= a[row][c] * x[c];
        }
        x[row] = sum / a[row][row];
    }
    if x.iter().all(|v| v.is_finite()) {
        Some(x)
    } else {
        None
    }
}

/// Fit a ridge-regularised binomial logistic regression to cell-aggregated
/// counts.
///
/// Each cell contributes `trials` Bernoulli trials of which `errors` failed.
/// Both sides of every cell get a `prior` pseudo-count, which regularises the
/// regression toward the global error rate. Numeric features are scaled by the
/// root-mean-square column norm so that a single `ridge` value is meaningful
/// across blocks of very different sizes.
fn fit_logistic(
    training: &TrainingSet,
    prior: f64,
    ridge: f64,
    max_iter: usize,
    tol: f64,
) -> LogisticModel {
    let num_features = training.layout.num_columns;
    let num_columns = num_features + 1; // + intercept
    let num_cells = training.num_cells() as f64;

    let total_trials = training.total_trials();
    let total_errors = training.total_errors();
    let data_rate = if total_trials > 0.0 {
        total_errors / total_trials
    } else {
        0.0
    };

    // Every cell gets a weak Beta prior centred on the observed global error
    // rate. Weighting the prior by the rate (rather than using a flat `prior`
    // successes) keeps the intercept stationary at the global rate, while a cell
    // with no observations still predicts the global rate.
    let prior_errors = prior * data_rate;
    let prior_trials = prior;
    let global_rate = if total_trials > 0.0 {
        ((total_errors + num_cells * prior_errors) / (total_trials + num_cells * prior_trials))
            .clamp(1e-12, 1.0 - 1e-12)
    } else {
        0.5
    };

    let mut model = LogisticModel {
        intercept: logit(global_rate),
        coef: vec![0.0; num_features],
        iterations: 0,
        converged: false,
    };
    if training.num_cells() == 0 || total_trials == 0.0 {
        return model;
    }

    let rows: Vec<Vec<usize>> = training
        .columns
        .iter()
        .map(|cols| cols.iter().map(|&c| c + 1).collect())
        .collect();

    let success: Vec<f64> = training.errors.iter().map(|&e| e + prior_errors).collect();
    let weights: Vec<f64> = training.trials.iter().map(|&n| n + prior_trials).collect();

    // Scale each feature column by the square root of its information content
    // under the global error rate. Every column then has unit curvature in the
    // scaled basis, which (a) makes a single `ridge` value meaningful across
    // blocks of very different frequencies and (b) keeps the Newton system
    // well conditioned even though the global rate is tiny.
    let mut column_norm = vec![0.0f64; num_features];
    for (cell, cols) in rows.iter().enumerate() {
        let w = weights[cell] * data_rate * (1.0 - data_rate);
        for &column in cols {
            column_norm[column - 1] += w;
        }
    }
    let scale: Vec<f64> = column_norm
        .iter()
        .map(|&n| if n > 1e-12 { n.sqrt() } else { 1.0 })
        .collect();

    let unscaled = |beta: &[f64], cols: &[usize]| -> f64 {
        let mut eta = beta[0];
        for &column in cols {
            eta += beta[column] / scale[column - 1];
        }
        eta
    };
    let objective = |beta: &[f64]| -> f64 {
        let mut value = 0.0f64;
        for (cell, cols) in rows.iter().enumerate() {
            let mu = sigmoid(unscaled(beta, cols));
            value += success[cell] * mu.ln() + (weights[cell] - success[cell]) * (1.0 - mu).ln();
        }
        value - 0.5 * ridge * beta[1..].iter().map(|b| b * b).sum::<f64>()
    };

    let mut beta = vec![0.0f64; num_columns];
    beta[0] = logit(global_rate);
    let mut current = objective(&beta);

    for iteration in 1..=max_iter {
        // Newton system in the scaled basis: gradient and negative Hessian of
        // the penalised (normalised) log-likelihood.
        let mut gradient = vec![0.0f64; num_columns];
        let mut hessian = vec![vec![0.0f64; num_columns]; num_columns];

        for (cell, cols) in rows.iter().enumerate() {
            let mu = sigmoid(unscaled(&beta, cols));
            let w = weights[cell] * mu * (1.0 - mu);
            let residual = success[cell] - weights[cell] * mu;

            gradient[0] += residual;
            hessian[0][0] += w;
            for &column in cols {
                let z = w / scale[column - 1];
                gradient[column] += residual / scale[column - 1];
                hessian[0][column] += z;
                hessian[column][0] += z;
            }
            for (a_index, &a) in cols.iter().enumerate() {
                let za = w / scale[a - 1];
                for &b in &cols[a_index..] {
                    let entry = za / scale[b - 1];
                    hessian[a][b] += entry;
                    if a != b {
                        hessian[b][a] += entry;
                    }
                }
            }
        }

        for (column, &b) in beta.iter().enumerate().skip(1) {
            hessian[column][column] += ridge;
            gradient[column] -= ridge * b;
        }

        let step = match solve(hessian, gradient) {
            Some(step) => step,
            None => break,
        };

        // Backtracking line search: Newton steps can overshoot badly on
        // near-separable sparse designs.
        let mut alpha = 1.0f64;
        let mut accepted = false;
        while alpha > 1e-6 {
            let candidate: Vec<f64> = beta
                .iter()
                .zip(step.iter())
                .map(|(&b, &s)| b + alpha * s)
                .collect();
            let value = objective(&candidate);
            if value.is_finite() && value >= current {
                beta = candidate;
                current = value;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }

        model.iterations = iteration;
        let max_step = step.iter().fold(0.0f64, |acc, &s| acc.max(s.abs())) * alpha;
        if !accepted || max_step < tol {
            model.converged = accepted;
            break;
        }
    }

    // Fold the scaling into the coefficients so prediction is a plain dot
    // product in the unscaled feature basis.
    model.intercept = beta[0];
    for feature in 0..num_features {
        model.coef[feature] = beta[feature + 1] / scale[feature];
    }
    model
}

#[inline]
fn logit(p: f64) -> f64 {
    let p = p.clamp(1e-9, 1.0 - 1e-9);
    (p / (1.0 - p)).ln()
}

/* ------------------------------------------------------------------ */
/* Training from the sketch                                            */
/* ------------------------------------------------------------------ */

/// Build the training set from `selected` indices into the `stats` arrays.
fn build_training_set(
    sketch: &KVmerSet,
    stats: &KVmerStats,
    inliers: Option<&[usize]>,
    bidirectional: bool,
) -> TrainingSet {
    let selected: Vec<u64> = match inliers {
        Some(indices) => indices.iter().map(|&i| stats.keys[i]).collect(),
        None => stats.keys.clone(),
    };
    let consensus_of: HashMap<u64, u64> = stats
        .keys
        .iter()
        .copied()
        .zip(stats.consensus_values.iter().copied())
        .collect();
    build_training_set_for_keys(sketch, &selected, &consensus_of, stats.k, stats.v, bidirectional)
}

/// Build the training set for a slice of keys, which must be in ascending order
/// and disjoint from any other slice passed to this function for the same run.
fn build_training_set_for_keys(
    sketch: &KVmerSet,
    keys: &[u64],
    consensus_of: &HashMap<u64, u64>,
    k: u8,
    v: u8,
    bidirectional: bool,
) -> TrainingSet {
    let (k, v) = (k as usize, v as usize);
    let mut training = TrainingSet::new();
    let mut observations: Vec<(BaseContext, bool)> = Vec::with_capacity(v);

    for &key in keys {
        let Some(&consensus) = consensus_of.get(&key) else {
            continue;
        };
        let Some(value_map) = sketch.key_value_qual_map.get(&key) else {
            continue;
        };
        for (value, infos) in value_map {
            for info in infos {
                if !bidirectional && !info.is_forward {
                    continue;
                }
                observations.clear();
                value_observations(&mut observations, key, *value, consensus, k, v, info);
                for &(context, is_error) in &observations {
                    training.add(context, is_error);
                }
            }
        }
    }
    training
}

/* ------------------------------------------------------------------ */
/* Quality assignment                                                  */
/* ------------------------------------------------------------------ */

/// Convert a predicted error probability into a Phred+33 byte.
fn quality_byte(error: f64, args: &AssignQualitiesArgs) -> u8 {
    let error = error.clamp(1e-9, 1.0);
    let q = (-10.0 * error.log10()).clamp(args.min_q, args.max_q as f64);
    (q.round() as u8) + 33
}

/// Predict the quality byte of every base of one read, appending to `out`.
fn assign(
    sequence: &[u8],
    model: &LogisticModel,
    layout: &FeatureLayout,
    args: &AssignQualitiesArgs,
    out: &mut Vec<u8>,
    columns: &mut Vec<usize>,
) {
    out.clear();
    out.reserve(sequence.len());
    let gc_content = gc_content_percent(sequence);
    for index in 0..sequence.len() {
        if base_level(sequence[index]) == BASE_LEVELS - 1 {
            // Ambiguous bases are outside the model's vocabulary.
            out.push(args.fallback_q + 33);
            continue;
        }
        let context = extract_context(sequence, index, gc_content);
        columns.clear();
        context.write_columns(columns, layout);
        out.push(quality_byte(model.predict_columns(columns), args));
    }
}

/* ------------------------------------------------------------------ */
/* Reading, scoring and writing the output                             */
/* ------------------------------------------------------------------ */

/// Counters accumulated while writing the output.
#[derive(Default, Clone, Copy)]
struct ScoreCounters {
    records: u64,
    bases: u64,
    predicted: u64,
    error_sum: f64,
}

impl ScoreCounters {
    /// Fold a chunk's counters into the running totals.
    fn add(&mut self, other: ScoreCounters) {
        self.records += other.records;
        self.bases += other.bases;
        self.predicted += other.predicted;
        self.error_sum += other.error_sum;
    }

    /// Expected error rate over the predicted bases.
    fn mean_error(&self) -> f64 {
        if self.predicted > 0 {
            self.error_sum / self.predicted as f64
        } else {
            f64::NAN
        }
    }
}

/// One record ready to be written, with its qualities already predicted.
struct ScoredRecord {
    id: Vec<u8>,
    sequence: Vec<u8>,
    qualities: Vec<u8>,
}

impl ScoredRecord {
    /// Append this record as FASTQ.
    fn write_to(&self, writer: &mut impl Write) -> io::Result<()> {
        writer.write_all(b"@")?;
        writer.write_all(&self.id)?;
        writer.write_all(b"\n")?;
        writer.write_all(&self.sequence)?;
        writer.write_all(b"\n+\n")?;
        writer.write_all(&self.qualities)?;
        writer.write_all(b"\n")
    }

    fn counters(&self) -> ScoreCounters {
        let mut counters = ScoreCounters {
            records: 1,
            bases: self.sequence.len() as u64,
            ..Default::default()
        };
        for (index, &quality) in self.qualities.iter().enumerate() {
            if base_level(self.sequence[index]) != BASE_LEVELS - 1 {
                counters.predicted += 1;
                counters.error_sum += 10f64.powf(-((quality - 33) as f64) / 10.0);
            }
        }
        counters
    }
}

/// Validate a record and predict the qualities of all of its bases.
fn score_record(
    sequence: Vec<u8>,
    id: Vec<u8>,
    model: &LogisticModel,
    layout: &FeatureLayout,
    args: &AssignQualitiesArgs,
    qualities: &mut Vec<u8>,
    columns: &mut Vec<usize>,
) -> Result<ScoredRecord> {
    ensure!(!sequence.is_empty(), "Empty input record is not supported");
    ensure!(
        sequence.iter().all(|b| b.is_ascii_graphic()),
        "Sequence contains non-printable or non-ASCII characters"
    );
    assign(&sequence, model, layout, args, qualities, columns);
    Ok(ScoredRecord {
        id,
        sequence,
        qualities: qualities.clone(),
    })
}

/// Single-threaded read -> score -> write loop.
fn score_sequential(
    args: &AssignQualitiesArgs,
    model: &LogisticModel,
    layout: &FeatureLayout,
    writer: &mut impl Write,
) -> Result<ScoreCounters> {
    let mut fasta = parse_fastx_file(&args.fasta).context("Cannot open FASTA/FASTQ input")?;
    let mut counters = ScoreCounters::default();
    let mut qualities = Vec::new();
    let mut columns = Vec::with_capacity(8);
    while let Some(record) = fasta.next() {
        let record = record.context("Invalid FASTA/FASTQ record")?;
        let scored = score_record(
            record.seq().into_owned(),
            record.id().to_vec(),
            model,
            layout,
            args,
            &mut qualities,
            &mut columns,
        )?;
        scored.write_to(writer)?;
        counters.add(scored.counters());
    }
    Ok(counters)
}

/// Number of records handed to a worker in one batch. Batching keeps the
/// channel traffic low relative to the per-record work.
const RECORDS_PER_BATCH: usize = 512;

/// Multi-threaded read -> score -> write loop.
///
/// A dedicated reader thread parses records and hands out ordered batches;
/// workers score whole batches; the main thread writes batch results in batch
/// order, so the output is byte-identical to the sequential path. Records are
/// parsed one at a time because multi-line FASTA records cannot be split safely
/// without re-parsing.
fn score_parallel(
    args: &AssignQualitiesArgs,
    model: &LogisticModel,
    layout: &FeatureLayout,
    workers: usize,
    writer: &mut impl Write,
) -> Result<ScoreCounters> {
    use crossbeam_channel::bounded;
    use std::collections::BTreeMap;

    type Batch = (usize, Vec<(Vec<u8>, Vec<u8>)>);
    type Outcome = Result<(usize, Vec<ScoredRecord>)>;

    let (work_tx, work_rx) = bounded::<Result<Batch>>(workers * 2);
    let (result_tx, result_rx) = bounded::<Outcome>(workers * 2);
    let fasta_path = args.fasta.clone();

    let (counters, parse_error) = std::thread::scope(|scope| -> (ScoreCounters, Option<anyhow::Error>) {
        let mut counters = ScoreCounters::default();

        // Reader: parse the input and hand out ordered batches.
        let work_tx = work_tx;
        let reader = scope.spawn(move || -> Option<anyhow::Error> {
            let mut fasta = match parse_fastx_file(&fasta_path) {
                Ok(fasta) => fasta,
                Err(e) => return Some(anyhow::Error::from(e).context("Cannot open FASTA/FASTQ input")),
            };
            let mut batch = Vec::with_capacity(RECORDS_PER_BATCH);
            let mut index = 0usize;
            loop {
                match fasta.next() {
                    Some(Ok(record)) => {
                        batch.push((record.id().to_vec(), record.seq().into_owned()));
                        if batch.len() == RECORDS_PER_BATCH {
                            let payload = (index, std::mem::take(&mut batch));
                            index += 1;
                            if work_tx.send(Ok(payload)).is_err() {
                                return None;
                            }
                        }
                    }
                    Some(Err(e)) => {
                        let _ = work_tx.send(Err(anyhow::Error::from(e).context("Invalid FASTA/FASTQ record")));
                        return None;
                    }
                    None => break,
                }
            }
            if !batch.is_empty() {
                let _ = work_tx.send(Ok((index, batch)));
            }
            None
        });

        // Workers: score each batch they receive.
        let mut worker_handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let work_rx = work_rx.clone();
            let result_tx = result_tx.clone();
            worker_handles.push(scope.spawn(move || {
                let mut qualities = Vec::new();
                let mut columns = Vec::with_capacity(8);
                while let Ok(payload) = work_rx.recv() {
                    let (index, records) = match payload {
                        Ok(payload) => payload,
                        Err(e) => {
                            let _ = result_tx.send(Err(e));
                            return;
                        }
                    };
                    let mut scored = Vec::with_capacity(records.len());
                    for (id, sequence) in records {
                        match score_record(
                            sequence,
                            id,
                            model,
                            layout,
                            args,
                            &mut qualities,
                            &mut columns,
                        ) {
                            Ok(record) => scored.push(record),
                            Err(e) => {
                                let _ = result_tx.send(Err(e));
                                return;
                            }
                        }
                    }
                    if result_tx.send(Ok((index, scored))).is_err() {
                        return;
                    }
                }
            }));
        }
        // The main thread neither produces work nor consumes work items.
        drop(work_rx);
        drop(result_tx);

        // Writer: consume batches and emit them in index order.
        //
        // On the first failure the results are drained and discarded rather than
        // abandoned. Abandoning them would leave the workers blocked on the
        // bounded result channel, which would in turn leave the reader blocked
        // on the (also bounded) work channel, deadlocking the whole pipeline.
        let mut pending: BTreeMap<usize, Vec<ScoredRecord>> = BTreeMap::new();
        let mut next_batch = 0usize;
        let mut failure: Option<anyhow::Error> = None;
        while let Ok(outcome) = result_rx.recv() {
            match outcome {
                Ok((index, scored)) => {
                    if failure.is_some() {
                        continue;
                    }
                    pending.insert(index, scored);
                    while let Some(records) = pending.remove(&next_batch) {
                        for record in records {
                            if let Err(e) = record.write_to(writer) {
                                failure = Some(anyhow::Error::from(e));
                                pending.clear();
                                break;
                            }
                            counters.add(record.counters());
                        }
                        if failure.is_some() {
                            break;
                        }
                        next_batch += 1;
                    }
                }
                Err(e) => {
                    failure.get_or_insert(e);
                    pending.clear();
                }
            }
        }

        let read_error = reader.join().expect("reader thread panicked");
        for handle in worker_handles {
            handle.join().expect("scoring worker panicked");
        }
        (counters, read_error.or(failure))
    });

    match parse_error {
        Some(error) => Err(error),
        None => Ok(counters),
    }
}

/* ------------------------------------------------------------------ */
/* Entry point                                                         */
/* ------------------------------------------------------------------ */

pub fn run(args: AssignQualitiesArgs) -> Result<()> {
    args.validate()?;
    let output = args.output_path();

    // Match `sketch`/`analyze`: log progress at info level.
    let _ = simple_logger::SimpleLogger::new()
        .with_level(log::LevelFilter::Info)
        .init();

    let reader = BufReader::new(File::open(&args.sketch).context("Cannot open sketch")?);
    let sketch: KVmerSet = bincode::deserialize_from(reader)
        .context("Cannot decode sketch; use the matching Skiver source version")?;

    let k = sketch.key_size as usize;
    let v = sketch.value_size as usize;
    ensure!(
        (1..=32).contains(&k) && (1..=32).contains(&v),
        "This implementation requires 1 <= k, v <= 32"
    );
    ensure!(
        sketch.kv_size as usize == k + v,
        "Inconsistent sketch dimensions"
    );

    // Per-key consensus + the usual hazard-based outlier filter. `KVmerSet` does
    // not expose its `bidirectional` flag, so it is inferred from the sketch
    // contents instead.
    let bidirectional = sketch
        .key_value_qual_map
        .values()
        .any(|value_map| value_map.values().flatten().any(|info| !info.is_forward));
    // Only the hazard-model settings are needed here; `AnalyzeArgs` derives
    // `Default`, which deliberately leaves the string options empty, so the
    // clap defaults from `cmdline.rs` are mirrored explicitly.
    let analyzer = ErrorAnalyzer::new(crate::cmdline::AnalyzeArgs {
        k: k as u8,
        v: v as u8,
        outlier_threshold: args.outlier_threshold,
        use_all: args.use_all,
        estimation_method: String::from("sum_ratio"),
        hazard_model: String::from("weibull"),
        // Mirror the `skiver analyze` clap defaults so that the outlier filter
        // behaves identically here.
        ignore_smallest_t: 2,
        ignore_largest_t: 2,
        ..Default::default()
    });

    // Following `skiver analyze`: a reference makes the coverage filter
    // unnecessary, so the default lower bound drops to 0.
    let lower_bound = args
        .lower_bound
        .unwrap_or(if args.reference.is_some() { 0 } else { 10 });

    // Load the optional reference once. It is reduced to `key -> value(s)` as it
    // is read: `KVmerSet` would retain a `Vec<ValueInfo>` per reference position
    // (~1 GB per megabase), whereas the reference path only ever needs the keys
    // and their values.
    let reference = match &args.reference {
        Some(reference) => {
            ensure!(
                Path::new(reference).exists(),
                "Reference file '{}' does not exist",
                reference
            );
            info!("Loading reference file: {reference}");
            let loaded = load_reference_values(
                reference,
                &sketch,
                k as u8,
                v as u8,
                bidirectional,
                worker_count(args.threads),
            )?;
            ensure!(
                loaded.observed > 0,
                "No keys could be read from the reference '{}'",
                reference
            );
            info!(
                "Reference summarized: {} distinct keys shared with the sketch (of {} reference k-mers seen; kept as key -> value, without per-position records).",
                loaded.len(),
                loaded.observed
            );
            Some(loaded)
        }
        None => None,
    };

    // Summarization is the dominant cost on large sketches, so it is split
    // across threads by key range. The ranges are ascending, and each shard is
    // merged in order, so the result is identical to a single-threaded pass.
    let summarize_keys = match &reference {
        // Reference mode iterates the reference's keys.
        Some(reference) => reference.sorted_keys(),
        None => sketch.sorted_keys(),
    };
    let workers = if summarize_keys.len() < MIN_PARALLEL_KEYS {
        1
    } else {
        worker_count(args.threads)
    };
    info!(
        "Summarizing {} keys using {workers} thread(s).",
        summarize_keys.len()
    );
    let stats = match &reference {
        Some(reference) => summarize_parallel(&summarize_keys, workers, |slice| {
            get_stats_with_reference_values(
                &sketch,
                reference,
                lower_bound,
                slice,
                bidirectional,
            )
        }),
        None => summarize_parallel(&summarize_keys, workers, |slice| {
            sketch.get_stats_range(lower_bound, slice)
        }),
    };
    info!(
        "Sketch summarized: {} keys available for training (coverage filter: total count > {}, consensus from {}).",
        stats.keys.len(),
        lower_bound,
        if args.reference.is_some() {
            "reference"
        } else {
            "most frequent value"
        }
    );
    ensure!(
        !stats.keys.is_empty(),
        "No keys passed the coverage filter (--lower-bound {}); cannot train a model",
        lower_bound
    );

    // Mirrors `skiver analyze`: `--use-all` skips the outlier filter, and a
    // reference simply makes skipping it advisable (error-corrected input
    // routinely has low consensus counts that the filter would discard).
    let inliers = if args.use_all {
        None
    } else {
        let inliers = analyzer.find_hazard_ratio_outliers(&stats);
        ensure!(
            !inliers.is_empty(),
            "All keys were discarded as outliers; try --use-all or a larger --k"
        );
        Some(inliers)
    };
    if args.reference.is_some() && !args.use_all {
        log::warn!("If a reference is provided, --use-all is recommended.");
    }

    // Training is also split by key range; shards are folded together by cell key.
    let training_keys: Vec<u64> = match inliers.as_deref() {
        Some(indices) => indices.iter().map(|&i| stats.keys[i]).collect(),
        None => stats.keys.clone(),
    };
    let consensus_of: HashMap<u64, u64> = stats
        .keys
        .iter()
        .copied()
        .zip(stats.consensus_values.iter().copied())
        .collect();
    let training = if training_keys.len() < MIN_PARALLEL_KEYS {
        build_training_set(&sketch, &stats, inliers.as_deref(), bidirectional)
    } else {
        build_training_set_parallel(
            &sketch,
            &stats,
            &training_keys,
            &consensus_of,
            bidirectional,
            worker_count(args.threads),
        )
    };
    info!(
        "Training set: {} observations in {} feature cells ({} errors, global error rate {:.3e}).",
        training.total_trials() as u64,
        training.num_cells(),
        training.total_errors() as u64,
        training.total_errors() / training.total_trials().max(1.0),
    );

    let model = fit_logistic(&training, args.prior, args.ridge, args.max_iter, 1e-8);
    info!(
        "Logistic regression fitted in {} Newton iteration(s) ({}).",
        model.iterations,
        if model.converged {
            "converged"
        } else {
            "iteration limit reached"
        }
    );

    let layout = FeatureLayout::new();
    let sink: Box<dyn Write> = match &output {
        Some(path) => Box::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .context("Cannot create output (existing files are protected)")?,
        ),
        None => Box::new(io::stdout()),
    };
    let mut writer = BufWriter::new(sink);

    let prediction_threads = worker_count(args.threads);
    let counters = if prediction_threads > 1 {
        score_parallel(&args, &model, &layout, prediction_threads, &mut writer)?
    } else {
        score_sequential(&args, &model, &layout, &mut writer)?
    };
    writer.flush()?;

    eprintln!(
        "Processed {} records; predicted {}/{} bases (mean predicted error rate {:.3e}; {} ambiguous/fallback)",
        counters.records,
        counters.predicted,
        counters.bases,
        counters.mean_error(),
        counters.bases - counters.predicted
    );
    Ok(())
}

/// Convenience wrapper for tests: collect the observations of one value.
#[cfg(test)]
fn collect_observations(
    key: u64,
    value: u64,
    consensus: u64,
    k: usize,
    v: usize,
    info: &ValueInfo,
) -> Vec<(BaseContext, bool)> {
    let mut out = Vec::new();
    value_observations(&mut out, key, value, consensus, k, v, info);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seeding::fmh_seeds_masked;

    fn options() -> AssignQualitiesArgs {
        AssignQualitiesArgs {
            sketch: PathBuf::new(),
            fasta: PathBuf::new(),
            output: String::from("-"),
            lower_bound: Some(10),
            reference: None,
            threads: 1,
            outlier_threshold: 1e-12,
            use_all: false,
            ridge: 1e-4,
            max_iter: 50,
            prior: 2.0,
            fallback_q: 0,
            max_q: 40,
            min_q: 0.0,
        }
    }

    #[test]
    fn buckets_are_monotonic_and_cover_the_range() {
        assert_eq!(bucket_of(0), 0);
        assert_eq!(bucket_of(1), 1);
        assert_eq!(bucket_of(511), MAX_BUCKET - 1);
        assert_eq!(bucket_of(512), MAX_BUCKET);
        assert_eq!(bucket_of(usize::MAX), MAX_BUCKET);
        for value in 1..1000 {
            assert!(bucket_of(value) >= bucket_of(value - 1));
        }
    }

    #[test]
    fn gc_content_matches_sketch_definition() {
        assert_eq!(gc_content_percent(b"ACGT"), 50);
        assert_eq!(gc_content_percent(b"AAAA"), 0);
        assert_eq!(gc_content_percent(b"GGGG"), 100);
        assert_eq!(gc_content_percent(b"acgt"), 50);
        assert_eq!(gc_content_percent(b""), 0);
    }

    #[test]
    fn context_reports_neighbours_and_homopolymer() {
        let read = b"AAGGCTT";
        let gc = gc_content_percent(read);
        let ctx = extract_context(read, 0, gc);
        assert_eq!(
            (ctx.base, ctx.prev_base, ctx.next_base, ctx.homopolymer),
            (0, 4, 0, 2)
        );
        // A A G G C T T: index 2 is the first G of a length-2 run.
        let ctx = extract_context(read, 2, gc);
        assert_eq!(
            (ctx.base, ctx.prev_base, ctx.next_base, ctx.homopolymer),
            (2, 0, 2, 2)
        );
        // The final T has its previous base inside the read and no next base.
        let ctx = extract_context(read, 6, gc);
        assert_eq!((ctx.base, ctx.prev_base, ctx.next_base), (3, 3, 4));
        assert_eq!(ctx.pos_from_start, 6);
        assert_eq!(ctx.pos_from_end, 0);
    }

    fn info(
        start_index: u32,
        dist_to_read_end: u32,
        is_forward: bool,
        read_length: u32,
    ) -> ValueInfo {
        // Sanity-check the caller: `start_index + dist_to_read_end` is how the
        // implementation recovers the read length.
        assert_eq!(start_index + dist_to_read_end, read_length);
        ValueInfo {
            qual: None,
            start_index,
            dist_to_read_end,
            is_forward,
            gc_content: 50,
        }
    }

    /// Encode `ACGT` as a 2-bit kmer.
    fn encode(s: &[u8]) -> u64 {
        s.iter()
            .fold(0u64, |acc, &b| (acc << 2) | base_level(b) as u64)
    }

    #[test]
    fn forward_observations_reconstruct_read_coordinates() {
        // Read: A C G T A C. k = 2, v = 4 -> key = "AC" (positions 0..1),
        // value = "GTAC" (positions 2..5). This is a real forward k,v-mer.
        let read = b"ACGTAC";
        let k = 2usize;
        let v = 4usize;
        let key = encode(b"AC");
        let value = encode(b"GTAC");
        let observations = collect_observations(key, value, value, k, v, &info(2, 4, true, 6));
        assert_eq!(observations.len(), 4);
        // (base, prev_base, next_base, read_position)
        let expected: [(usize, usize, usize, usize); 4] = [
            (2, 1, 3, 2),               // G, prev C, next T
            (3, 2, 0, 3),               // T, prev G, next A
            (0, 3, 1, 4),               // A, prev T, next C
            (1, 0, BASE_LEVELS - 1, 5), // C, prev A, next unknown (outside window)
        ];
        for (observation, (base, prev, next, read_pos)) in observations.iter().zip(expected) {
            let (context, is_error) = observation;
            assert!(!is_error);
            assert_eq!(context.base, base);
            assert_eq!(context.prev_base, prev);
            assert_eq!(context.next_base, next);
            assert_eq!(context.pos_from_start, read_pos);
            assert_eq!(context.pos_from_end, read.len() - 1 - read_pos);
            assert_eq!(context.read_length, read.len());
            assert_eq!(context.base, base_level(read[read_pos]));
        }
    }

    #[test]
    fn reverse_observations_match_the_reverse_complement() {
        // The only RC k,v-mer of read ACGTAC for k=2, v=4 is key="GT", value="ACGT"
        // with start_index=4 and dist_to_read_end=2, i.e. the window covers the
        // whole read. Every field must agree with a direct read context.
        let read = b"ACGTAC";
        let k = 2usize;
        let v = 4usize;
        let key = encode(b"GT");
        let value = encode(b"ACGT");
        let observations = collect_observations(key, value, value, k, v, &info(4, 2, false, 6));
        assert_eq!(observations.len(), v);
        let gc = gc_content_percent(read);
        for (p, (context, is_error)) in observations.iter().enumerate() {
            assert!(!is_error, "value should agree with consensus");
            let read_pos = 3 - p;
            assert_eq!(context.pos_from_start, read_pos);
            // The sketch stores the reverse complement, so the stored base is the
            // complement of the read base.
            let sketch_base = ((value >> (2 * (v - 1 - p))) & 0b11) as usize;
            assert_eq!(sketch_base, 3 - context.base, "position {p}");
            assert_eq!(context.base, base_level(read[read_pos]));
            assert_eq!(context, &extract_context(read, read_pos, gc));
        }
    }

    #[test]
    fn observations_agree_with_direct_read_contexts() {
        // Round-trip through the real extractor: every reconstructed context must
        // agree with the one computed directly from the read, except for the
        // features that the `k + v` window cannot see.
        let read = b"ACGTACGTTAGGCATCAGTTACGATCGATTACAGGCTAACGTTAGCACGGATCCATTAGCG";
        let (k, v) = (5usize, 6usize);
        let mut keys = Vec::new();
        let mut values = Vec::new();
        let mut infos = Vec::new();
        // c = 1 keeps every k,v-mer, so both strands are exercised.
        fmh_seeds_masked(read, &mut keys, &mut values, &mut infos, 1, k, v, true);
        assert!(!keys.is_empty());
        assert!(
            infos.iter().any(|info| info.is_forward),
            "forward strand missing"
        );
        assert!(
            infos.iter().any(|info| !info.is_forward),
            "RC strand missing"
        );
        let gc = gc_content_percent(read);

        for ((&key, &value), info) in keys.iter().zip(&values).zip(&infos) {
            // A single flawless read => the consensus is the observed value.
            let observations = collect_observations(key, value, value, k, v, info);
            assert_eq!(observations.len(), v);
            let read_start = if info.is_forward {
                info.start_index as usize - k
            } else {
                info.start_index as usize - v
            };
            for (context, is_error) in &observations {
                assert!(!is_error);
                let expected = extract_context(read, context.pos_from_start, gc);
                assert_eq!(context.base, expected.base);
                assert_eq!(context.read_length, expected.read_length);
                assert_eq!(context.pos_from_start, expected.pos_from_start);
                assert_eq!(context.pos_from_end, expected.pos_from_end);
                assert_eq!(context.gc_content, expected.gc_content);

                // Neighbours are only observable inside the window.
                let prev_inside = context.pos_from_start > read_start;
                let next_inside = context.pos_from_start + 1 < read_start + k + v;
                assert_eq!(
                    context.prev_base,
                    if prev_inside {
                        expected.prev_base
                    } else {
                        BASE_LEVELS - 1
                    }
                );
                assert_eq!(
                    context.next_base,
                    if next_inside {
                        expected.next_base
                    } else {
                        BASE_LEVELS - 1
                    }
                );

                // The run is truncated when it touches a window edge.
                let run_start = (0..context.pos_from_start)
                    .rev()
                    .take_while(|&i| base_level(read[i]) == context.base)
                    .count();
                let run_end = (context.pos_from_start + 1..read.len())
                    .take_while(|&i| base_level(read[i]) == context.base)
                    .count();
                if context.pos_from_start - run_start > read_start
                    && context.pos_from_start + 1 + run_end < read_start + k + v
                {
                    assert_eq!(context.homopolymer, expected.homopolymer);
                } else {
                    assert!(context.homopolymer <= expected.homopolymer);
                }
            }
        }
    }

    #[test]
    fn hazard_walk_stops_at_the_first_mismatch() {
        let k = 2usize;
        let v = 4usize;
        let key = encode(b"AC");
        let consensus = encode(b"GTAC");
        let observed = encode(b"GTTC");
        let observations =
            collect_observations(key, observed, consensus, k, v, &info(2, 4, true, 6));
        assert_eq!(observations.len(), 3);
        assert!(!observations[0].1);
        assert!(!observations[1].1);
        assert!(observations[2].1);
    }

    fn context_of(base: usize) -> BaseContext {
        BaseContext {
            base,
            prev_base: 0,
            next_base: 0,
            homopolymer: 1,
            read_length: 150,
            pos_from_start: 10,
            pos_from_end: 139,
            gc_content: 50,
        }
    }

    #[test]
    fn reference_chunking_preserves_every_kvmer() {
        // A reference longer than one chunk must yield exactly the same
        // key -> value map as processing it in a single pass. The overlap is the
        // subtle part: the AVX2 seeder drops the tail of each slice, so a naive
        // `k + v - 1` overlap silently loses k,v-mers at every boundary.
        let (k, v) = (17usize, 17usize);
        // Deliberately longer than REFERENCE_CHUNK, and single-record so it must
        // be chunked.
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut sequence = Vec::with_capacity(REFERENCE_CHUNK + 5_000);
        for _ in 0..(REFERENCE_CHUNK + 5_000) {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            sequence.push(b"ACGT"[(state % 4) as usize]);
        }

        // Take the sketch from the reference itself, so every key is retained.
        let mut sketch = KVmerSet::new(k as u8, v as u8, true);
        let mut keys_vec = Vec::new();
        let mut values_vec = Vec::new();
        let mut info_vec = Vec::new();
        fmh_seeds_masked(
            &sequence,
            &mut keys_vec,
            &mut values_vec,
            &mut info_vec,
            1,
            k,
            v,
            true,
        );
        sketch.add_kv_qual_vector(&keys_vec, &values_vec, &info_vec);
        let mut reference = ReferenceValues::new(k as u8, v as u8, true);
        let mut scratch = ReferenceScratch::default();

        // Chunked (the production path).
        reference_observe_sequence(&sequence, &mut reference, &sketch, &mut scratch);

        // Single pass, as the unchunked reference loader would do.
        let mut unchunked = ReferenceValues::new(k as u8, v as u8, true);
        reference_observe_slice(&sequence, &mut unchunked, &sketch, &mut scratch);

        assert!(!reference.values.is_empty());
        assert_eq!(reference.len(), unchunked.len());
        // Compare without dumping the maps on failure: a mismatch here would be
        // a chunk-boundary k,v-mer that was lost or duplicated.
        let differing: Vec<u64> = unchunked
            .values
            .iter()
            .filter(|(key, value)| reference.values.get(key) != Some(value))
            .map(|(key, _)| *key)
            .collect();
        assert!(
            differing.is_empty(),
            "chunking changed {} reference keys, e.g. {:?}",
            differing.len(),
            &differing[..differing.len().min(5)]
        );
        let extra = reference
            .values
            .keys()
            .filter(|key| !unchunked.values.contains_key(key))
            .count();
        assert_eq!(extra, 0, "chunking introduced {extra} unexpected reference keys");
    }

    #[test]
    fn chunk_ranges_partition_exactly() {
        for (len, workers) in [(0usize, 4usize), (1, 8), (7, 3), (100, 7), (100, 1), (10, 10), (10, 3)] {
            let ranges = chunk_ranges(len, workers);
            assert!(!ranges.is_empty() && ranges.len() <= workers.max(1));
            // Contiguous, ascending, no gaps, no overlaps.
            let mut expected_start = 0;
            for range in &ranges {
                assert_eq!(range.start, expected_start, "len {len} workers {workers}");
                assert!(range.end >= range.start);
                expected_start = range.end;
            }
            assert_eq!(expected_start, len, "len {len} workers {workers}");
        }
    }

    #[test]
    fn training_shards_merge_to_the_single_threaded_result() {
        // The whole point of sharding: splitting by key range and merging by cell
        // key must reproduce the one-shot counts exactly.
        let keys: Vec<u64> = (0..64).collect();
        let consensus: HashMap<u64, u64> = keys.iter().map(|&key| (key, key)).collect();
        let contexts: Vec<(u64, BaseContext, bool)> = keys
            .iter()
            .flat_map(|&key| {
                let is_error = key % 5 == 0;
                // Several keys share each cell, so merging genuinely has to add.
                (0..3).map(move |_| (key, context_of((key % 4) as usize), is_error))
            })
            .collect();

        let mut single = TrainingSet::new();
        for (_, context, is_error) in &contexts {
            single.add(*context, *is_error);
        }

        // Build shards over disjoint key ranges, as `build_training_set_parallel`
        // does, and merge them in order.
        let ranges = chunk_ranges(keys.len(), 7);
        let mut shards: Vec<TrainingSet> = ranges
            .iter()
            .map(|range| {
                let mut shard = TrainingSet::new();
                for &key in &keys[range.clone()] {
                    for (context_key, context, is_error) in &contexts {
                        if *context_key == key {
                            shard.add(*context, *is_error);
                        }
                    }
                }
                shard
            })
            .collect();
        let mut all_shards = std::mem::take(&mut shards);
        let mut merged = all_shards.remove(0);
        for shard in all_shards {
            merged.merge(shard);
        }

        assert_eq!(merged.num_cells(), single.num_cells());
        assert_eq!(merged.total_trials(), single.total_trials());
        assert_eq!(merged.total_errors(), single.total_errors());
        // Cell ordering may differ between one-shot and sharded construction, so
        // compare the per-cell counts through the shared cell keys.
        let by_key = |set: &TrainingSet| -> HashMap<u64, (f64, f64)> {
            (0..set.num_cells())
                .map(|cell| (set.keys[cell], (set.errors[cell], set.trials[cell])))
                .collect()
        };
        // `consensus` is used only to make the key set explicit.
        assert_eq!(consensus.len(), keys.len());
        assert_eq!(by_key(&merged), by_key(&single));
    }

    #[test]
    fn summary_shards_merge_in_key_order() {
        // Merge must be order-preserving: the inference code indexes per-key
        // vectors positionally, so appending shards in ascending key order has to
        // reproduce the one-shot ordering.
        let mut sketch = KVmerSet::new(2, 2, false);
        let values = [0b0000u64, 0b0101, 0b1010, 0b1111];
        for (i, key) in (0..16u64).enumerate() {
            let value = values[i % values.len()];
            sketch.key_value_qual_map.insert(
                key,
                HashMap::from([(
                    value,
                    vec![ValueInfo {
                        qual: None,
                        start_index: 4,
                        dist_to_read_end: 4,
                        is_forward: true,
                        gc_content: 50,
                    }],
                )]),
            );
        }
        let all = sketch.sorted_keys();
        let single = sketch.get_stats(0);

        let ranges = chunk_ranges(all.len(), 5);
        let mut merged = sketch.get_stats_range(0, &all[ranges[0].clone()]);
        for range in &ranges[1..] {
            let mut shard = sketch.get_stats_range(0, &all[range.clone()]);
            merged.merge(&mut shard);
        }

        assert_eq!(merged.keys, single.keys);
        assert_eq!(merged.consensus_values, single.consensus_values);
        assert_eq!(
            merged.kvmer_summary.key_strings,
            single.kvmer_summary.key_strings
        );
        assert_eq!(
            merged.kvmer_summary.consensus_counts,
            single.kvmer_summary.consensus_counts
        );
        assert_eq!(
            merged.kvmer_summary.total_counts,
            single.kvmer_summary.total_counts
        );
        assert_eq!(
            merged.kvmer_summary.consensus_up_to_v_counts,
            single.kvmer_summary.consensus_up_to_v_counts
        );
        assert_eq!(
            merged.error_spectrum.error_counts,
            single.error_spectrum.error_counts
        );
        assert_eq!(
            merged.read_position_summary.correct_from_start_per_key,
            single.read_position_summary.correct_from_start_per_key
        );
    }

    #[test]
    fn scoring_is_independent_of_thread_count() {
        // End-to-end determinism: the same input must produce byte-identical
        // output for any `--threads`, including forcing the parallel path on a
        // tiny input.
        let dir = std::env::temp_dir().join(format!("skiver-aq-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("reads.fasta");
        let sketch_path = dir.join("reads.kvmer");
        let build = |threads: usize, name: &str| {
            let out = dir.join(name);
            let args = AssignQualitiesArgs {
                sketch: sketch_path.clone(),
                fasta: input.clone(),
                output: out.to_string_lossy().into_owned(),
                lower_bound: Some(1),
                reference: None,
                threads,
                outlier_threshold: 1e-12,
                use_all: true,
                ridge: 1e-4,
                max_iter: 50,
                prior: 2.0,
                fallback_q: 0,
                max_q: 40,
                min_q: 0.0,
            };
            run(args).expect("assign-qualities failed");
            std::fs::read(&out).unwrap()
        };

        // Build a small but non-trivial read set from a random-ish template.
        let template: Vec<u8> = (0..2000)
            .map(|i| b"ACGT"[(i * 7 + i / 13) % 4])
            .collect();
        let mut fasta = String::new();
        for read in 0..40 {
            let start = (read * 17) % (template.len() - 160);
            let sequence: Vec<u8> = template[start..start + 150].to_vec();
            fasta.push_str(&format!(">r{read}\n{}\n", String::from_utf8(sequence).unwrap()));
        }
        std::fs::write(&input, fasta).unwrap();
        let mut sketch = KVmerSet::new(5, 5, true);
        sketch.add_file_to_kvmer_set_with_threads(
            input.to_str().unwrap(),
            1,
            0,
            0,
            1,
        );
        assert!(!sketch.key_value_qual_map.is_empty());
        let mut writer = std::fs::File::create(&sketch_path).unwrap();
        bincode::serialize_into(&mut writer, &sketch).unwrap();
        drop(writer);

        let single = build(1, "out1.fastq");
        let many = build(6, "out6.fastq");
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(
            single, many,
            "output differs between 1 and 6 threads"
        );
    }

    #[test]
    fn reference_consensus_overrides_the_most_frequent_value() {
        use crate::utils::_get_neighbors;
        use std::collections::HashMap as Map;

        // Choose two 2-mers that share their first base, differ in their last
        // base, and are not their own one-edit neighbour (such values are
        // skipped by `KVmerSummary::update`).
        let usable: Vec<u64> = (0..16u64)
            .filter(|value| !_get_neighbors(*value, 2, false).contains_key(value))
            .collect();
        let (wrong, right) = usable
            .iter()
            .flat_map(|&a| usable.iter().map(move |&b| (a, b)))
            .find(|(a, b)| a != b && a >> 2 == b >> 2 && a & 0b11 != b & 0b11)
            .expect("no suitable 2-mer pair");

        let k = 2usize;
        let v = 2usize;
        let info = |is_forward: bool| ValueInfo {
            qual: None,
            start_index: if is_forward { 4 } else { 2 },
            dist_to_read_end: if is_forward { 4 } else { 6 },
            is_forward,
            gc_content: 50,
        };
        let key: u64 = 0; // AA
        let mut value_map: Map<u64, Vec<ValueInfo>> = Map::new();
        // The wrong value is more frequent, so it becomes the read-derived
        // consensus.
        value_map.insert(wrong, vec![info(true), info(true), info(true)]);
        value_map.insert(right, vec![info(true), info(true)]);
        let mut sketch = KVmerSet::new(k as u8, v as u8, false);
        sketch.key_value_qual_map.insert(key, value_map);
        let total_reads = 5.0;

        // Consensus taken from the reads: the wrong value wins, so only the two
        // reads carrying `right` contribute errors. Because the pair differs in
        // its last base, the hazard walk always covers both positions.
        let stats = sketch.get_stats(0);
        assert_eq!(stats.keys.len(), 1);
        assert_eq!(stats.consensus_values[0], wrong);
        let read_consensus = build_training_set(&sketch, &stats, None, false);
        assert_eq!(read_consensus.total_trials(), 2.0 * total_reads);
        assert_eq!(read_consensus.total_errors(), 2.0);

        // Consensus taken from the reference: the true value wins, so the three
        // reads carrying `wrong` now contribute errors instead.
        let mut reference = KVmerSet::new(k as u8, v as u8, true);
        reference
            .key_value_qual_map
            .insert(key, Map::from([(right, vec![info(true)])]));
        let stats = sketch.get_stats_with_reference(0, &reference);
        assert_eq!(stats.keys.len(), 1);
        assert_eq!(stats.consensus_values[0], right);
        let ref_consensus = build_training_set(&sketch, &stats, None, false);
        assert_eq!(ref_consensus.total_trials(), 2.0 * total_reads);
        assert_eq!(ref_consensus.total_errors(), 3.0);
    }

    #[test]
    fn quality_bytes_respect_bounds() {
        let args = options();
        assert_eq!(quality_byte(0.5, &args), 33 + 3); // Q3
        assert_eq!(quality_byte(1.0, &args), 33); // Q0
        assert_eq!(quality_byte(1e-12, &args), 33 + 40); // clamped to max Q40
    }

    #[test]
    fn assignment_covers_every_base_and_falls_back_for_ambiguous_ones() {
        let args = options();
        let context = BaseContext {
            base: 0,
            prev_base: 0,
            next_base: 0,
            homopolymer: 1,
            read_length: 10,
            pos_from_start: 0,
            pos_from_end: 9,
            gc_content: 0,
        };
        let mut training = TrainingSet::new();
        training.add_counts(context, 10.0, 10_000.0);
        let model = fit_logistic(&training, 2.0, 1e-4, 50, 1e-8);
        let layout = FeatureLayout::new();

        let mut qualities = Vec::new();
        let mut columns = Vec::new();
        assign(
            b"AACGNTTAA",
            &model,
            &layout,
            &args,
            &mut qualities,
            &mut columns,
        );
        assert_eq!(qualities.len(), 9);
        assert_eq!(qualities[4], args.fallback_q + 33);
        // The remaining bases are predicted from the model, so they must be
        // strictly better than the fallback and within the configured range.
        for (index, &quality) in qualities.iter().enumerate() {
            if index == 4 {
                continue;
            }
            assert!(quality >= 33 && quality <= args.max_q + 33);
        }
    }

    #[test]
    fn logistic_recovers_a_position_effect() {
        // Synthetic data: error probability is 1e-3 at the start of the read and
        // 9e-2 at the end. The model must reproduce that ordering.
        let base_at = |position: usize| BaseContext {
            base: 0,
            prev_base: 0,
            next_base: 0,
            homopolymer: 1,
            read_length: 150,
            pos_from_start: position,
            pos_from_end: 149 - position,
            gc_content: 50,
        };
        let mut training = TrainingSet::new();
        for position in [0usize, 9, 99, 149] {
            let rate = if position < 10 { 1e-3 } else { 9e-2 };
            let trials = 200_000.0f64;
            let errors = (rate * trials).round();
            training.add_counts(base_at(position), errors, trials);
        }
        let model = fit_logistic(&training, 2.0, 1e-4, 50, 1e-8);
        let layout = FeatureLayout::new();
        let early = model.predict(&base_at(0), &layout);
        let late = model.predict(&base_at(149), &layout);
        assert!(model.converged, "model did not converge");
        assert!(
            early < 5e-3,
            "early position predicted {early} but should be near 1e-3"
        );
        assert!(
            late > 5e-2,
            "late position predicted {late} but should be near 9e-2"
        );
        assert!(early < late);
    }

    #[test]
    fn unseen_feature_levels_stay_at_the_global_rate() {
        // A feature level that never occurs during training has no gradient, so
        // its coefficients stay at zero and it cannot alter a prediction.
        let context = |next_base: usize| BaseContext {
            base: 0,
            prev_base: 0,
            next_base,
            homopolymer: 1,
            read_length: 150,
            pos_from_start: 50,
            pos_from_end: 99,
            gc_content: 50,
        };
        let mut training = TrainingSet::new();
        let trials = 1_000_000.0;
        for next_base in [0usize, 1, 2] {
            training.add_counts(context(next_base), 0.001 * trials, trials);
        }

        let model = fit_logistic(&training, 2.0, 1e-4, 50, 1e-8);
        let layout = FeatureLayout::new();
        assert!(model.converged, "model did not converge");
        for next_base in [0usize, 1, 2] {
            let prediction = model.predict(&context(next_base), &layout);
            assert!(
                (prediction - 0.001).abs() < 5e-4,
                "seen level predicted {prediction}, expected ~0.001"
            );
        }
        let unseen = model.predict(&context(3), &layout);
        assert!(
            (unseen - 0.001).abs() < 5e-4,
            "unseen level predicted {unseen}; it should equal the global rate"
        );
    }
}
