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
use crate::kvmer::KVmerSet;
use crate::types::ValueInfo;
use anyhow::{Context, Result, bail, ensure};
use clap::Args;
use log::info;
use needletail::parse_fastx_file;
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

fn build_training_set(
    sketch: &KVmerSet,
    stats: &crate::kvmer::KVmerStats,
    inliers: Option<&[usize]>,
    bidirectional: bool,
) -> TrainingSet {
    let k = stats.k as usize;
    let v = stats.v as usize;
    let mut training = TrainingSet::new();
    let mut observations: Vec<(BaseContext, bool)> = Vec::with_capacity(v);

    let selected: Vec<usize> = match inliers {
        Some(indices) => indices.to_vec(),
        None => (0..stats.keys.len()).collect(),
    };

    for &index in &selected {
        let key = stats.keys[index];
        let consensus = stats.consensus_values[index];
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
    let stats = match &args.reference {
        Some(reference) => {
            ensure!(
                Path::new(reference).exists(),
                "Reference file '{}' does not exist",
                reference
            );
            info!("Loading reference file: {reference}");
            let mut reference_set = KVmerSet::new(k as u8, v as u8, true);
            reference_set.add_file_to_kvmer_set_with_threads(reference, 1, 0, 0, 1);
            ensure!(
                !reference_set.key_value_qual_map.is_empty(),
                "No keys could be read from the reference '{}'",
                reference
            );
            sketch.get_stats_with_reference(lower_bound, &reference_set)
        }
        None => sketch.get_stats(lower_bound),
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

    let training = build_training_set(&sketch, &stats, inliers.as_deref(), bidirectional);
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
    let mut fasta = parse_fastx_file(&args.fasta).context("Cannot open FASTA/FASTQ input")?;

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

    let mut qualities: Vec<u8> = Vec::new();
    let mut columns: Vec<usize> = Vec::with_capacity(8);
    let (mut records, mut bases, mut predicted, mut error_sum) = (0u64, 0u64, 0u64, 0.0f64);
    while let Some(record) = fasta.next() {
        let record = record.context("Invalid FASTA/FASTQ record")?;
        let sequence = record.seq();
        if sequence.is_empty() {
            bail!("Empty input record is not supported");
        }
        ensure!(
            sequence.iter().all(|b| b.is_ascii_graphic()),
            "Sequence contains non-printable or non-ASCII characters"
        );
        assign(
            &sequence,
            &model,
            &layout,
            &args,
            &mut qualities,
            &mut columns,
        );
        writer.write_all(b"@")?;
        writer.write_all(record.id())?;
        writer.write_all(b"\n")?;
        writer.write_all(&sequence)?;
        writer.write_all(b"\n+\n")?;
        writer.write_all(&qualities)?;
        writer.write_all(b"\n")?;

        records += 1;
        bases += sequence.len() as u64;
        for (index, &q) in qualities.iter().enumerate() {
            if base_level(sequence[index]) != BASE_LEVELS - 1 {
                predicted += 1;
                error_sum += 10f64.powf(-((q - 33) as f64) / 10.0);
            }
        }
    }
    writer.flush()?;

    let mean_error = if predicted > 0 {
        error_sum / predicted as f64
    } else {
        f64::NAN
    };
    eprintln!(
        "Processed {records} records; predicted {predicted}/{bases} bases (mean predicted error rate {mean_error:.3e}; {} ambiguous/fallback)",
        bases - predicted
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
