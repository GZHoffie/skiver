
<p align="center">
  <img src="./figures/misc/logo.png" alt="Logo" width="300"/>
</p>

# Skiver: Reference-free quality control of (meta)genomic sequencing datasets using (*k*, *v*)-mer sketches

Skiver is a tool that aims to perform quality control for a set of reads, estimating the sequencing error rates/types, without relying on the quality scores or the need for a reference genome. It works the best for metagenomic samples where at least one genome has high coverage (>20 $\times$).

## Installation

We provide several ways of installing skiver CLI.

### Conda install

![](https://anaconda.org/bioconda/skiver/badges/version.svg) ![](https://anaconda.org/bioconda/skiver/badges/platforms.svg) ![](https://anaconda.org/bioconda/skiver/badges/downloads.svg)

```bash
conda install -c bioconda skiver
```

### Download executable

Simply download the executable from the latest release, via the following

```bash
wget https://github.com/GZHoffie/skiver/releases/latest/download/skiver
chmod +x ./skiver
./skiver
```

### Build from source

Alternatively, build skiver from the source code. Install [rust](https://rust-lang.org/tools/install/), and build using

```bash
git clone https://github.com/GZHoffie/skiver.git
cd skiver

# If default rust install directory is ~/.cargo
cargo install --path . --root ~/.cargo
```

## Quick start

Basic commands:

```bash
# sketch the read files + analyze
skiver sketch [sequence_file_1] [sequence_file_2] ... -o sequences.kvmer
skiver analyze sequences.kvmer -o output_prefix

# Alternatively, analyze the files directly
skiver analyze [sequence_file_1] [sequence_file_2] ... -o output_prefix

# If a reference genome is provided
# Add `--use-all` to disable the iterative outlier filter
skiver analyze [sequence_file_1] [sequence_file_2] ... -r [reference_file] --use-all -o output_prefix
```

The input sequence files can be represented using regex. Gzipped files are also accepted.

## Assigning quality scores

`skiver assign-qualities` uses an existing sketch to predict a Phred quality score for every base of a read set, writing a FASTQ file:

```bash
skiver assign-qualities -s sequences.kvmer -f reads.fastq -o reads.recalibrated.fastq
```

Instead of covering every base with the exact (*k*, *v*)-mer context that witnessed it, the command fits a per-base error-rate model to the consensus-supported bases of the sketch and then predicts the error rate of every base of the input:

1. Every sketched key gets a consensus value, and the same iterative outlier filter used by `skiver analyze` discards unreliable keys.
2. Each base inside a consensus-supported value becomes a labelled `correct`/`error` observation. Errors are attributed with skiver's usual *hazard* convention: a value is scanned against its consensus and the scan stops at the first mismatch.
3. A ridge-regularised logistic regression is fitted to those observations, using only features that can be measured on the read itself — position in the read, read length, the observed base, the previous and next observed base, homopolymer run length, and the GC content of the read.
4. The fitted model predicts `P(error)` for every base; the Phred score is `-10 log10(P(error))`, clamped to `[--min-q, --max-q]`.

Because none of the predictors requires knowing the consensus base, arbitrary reads can be scored, including contexts the sketch has never seen. Existing quality scores in the input are ignored.

Notable options: `--lower-bound`, `--use-all` and `--reference` control which sketch keys train the model, `--ridge` and `--prior` control how strongly predictions are shrunk toward the global error rate, and `--fallback-q` sets the score used for ambiguous bases.

The command is multi-threaded: `-t/--threads` (default 0, meaning all available CPUs) parallelizes sketch summarization, training-set construction, reference loading and quality prediction. Output is deterministic and does not depend on the thread count. The output can additionally be gzip-compressed; see [Compressing the output](#compressing-the-output).

Input is parsed with `needletail` (as in `skiver analyze`); gzip input is decompressed single-threaded by `flate2` rather than by `rapidgzip`. Scoring overlaps with reading in batches, so this does not limit throughput in practice — scaling is close to linear up to the core count.

### Compressing the output

A recalibrated FASTQ is about as large as the input, so the output can be written gzip-compressed with `-z/--gzip`:

```bash
skiver assign-qualities -s sequences.kvmer -f reads.fastq --gzip -o reads.recalibrated.fastq.gz
```

An output path ending in `.gz` selects compression even without `--gzip`, so `-o reads.recalibrated.fastq.gz` cannot silently produce an uncompressed file. `-o -` (stdout) works in both modes, so the result can be piped or concatenated straight into another tool.

The file is a normal `.gz` — `gunzip`, `zcat`, `pigz`, `samtools`, `pysam` and Python's `gzip` all read it unchanged. Internally it is written as a sequence of 4 MiB gzip members, which are compressed in parallel and emitted in input order:

| option | default | meaning |
| --- | --- | --- |
| `-z`, `--gzip` | off | compress the output (a `.gz` output path implies it) |
| `--gzip-level` | 6 | 1–12; 9 is the best ratio standard `gzip` reaches, 10–12 (libdeflate only) go further at much lower speed |
| `--gzip-threads` | 0 | compression threads; 0 means three quarters of `--threads` (as in `sketch`) |

Compression is backed by [libdeflate](https://github.com/ebiggers/libdeflate), which compresses FASTQ about 1.6× faster than `flate2`'s backends at level 6 and about 3× faster at level 9 for the same ratio. A single-threaded reader is unaffected: it decompresses members back to back.

Because scoring and compression overlap, they share the `--threads` budget. As in `sketch`, `--gzip-threads` defaults to three quarters of it and scoring gets the remainder:

| `--threads` | compression | scoring |
| --- | --- | --- |
| 1 | 0 (compressed inline, no threads started) | 1 |
| 2 | 1 | 1 |
| 4 | 3 | 1 |
| 8 | 6 | 2 |
| 11 | 8 | 3 |
| 12 | 9 | 3 |
| 16 | 12 | 4 |

`--threads` is a budget for one stage rather than a process-wide cap — the same convention `sketch` uses for its gzip decoder — so the earlier stages (sketch loading, reference loading, summarization, training) use the whole budget, since nothing is compressing while they run. An explicit `--gzip-threads` is honoured as written, so `-t 11 --gzip-threads 11` gives 11 compressors and 1 scorer. Without `--gzip` nothing is taken out of the budget and all `--threads` go to scoring, exactly as before.

On a 125 MB read set (12 cores) the default level 6 added ~2.8 s to a 6.7 s run; level 12, which takes ~26 s single-threaded, took 14.4 s with the default split and 13.3 s at `-t 16`. If a run is compression-bound, raising `--threads` is the cheapest fix, since scoring has little left to do by the time the writer is saturated.

The bytes written are independent of the thread counts: the same input gives the same `.gz` file whatever `--threads` and `--gzip-threads` are set to.

> **Not BGZF.** BGZF is the same "concatenated members" idea with an extra per-member header field for random access. `assign-qualities` writes a stream meant to be piped or concatenated rather than seeked into, so plain members are used — they keep the file readable by tools that do not implement BGZF. Also note the two trade-offs of splitting the stream at all: members are independent, so a single long-range match across a member boundary is not exploited (4 MiB members cost ~0.1% of ratio versus one continuous stream, BGZF's 64 KiB would cost ~5%), and a *truncated* file can be read only up to its last complete member.

The gzip output support is behind the `gzip-output` Cargo feature (enabled by default). Building with `--no-default-features` or without it leaves `assign-qualities` writing plain FASTQ and the three output options above absent.

> **Reference memory:** the reference is *not* loaded as a full (k,v)-mer set (which would cost roughly 1 GB of RAM per megabase of reference). It is reduced on the fly to `key -> value(s)` and only for keys the sketch contains, so memory tracks the overlap between the reference and the sketch rather than the size of the reference — a 60 Mbp reference needs a few hundred megabytes rather than tens of gigabytes. `skiver sketch` and `skiver analyze` still use full (k,v)-mer references.

### Assigning qualities to error-corrected reads

By default the consensus of each key is the *most frequent* value observed in the reads. For **error-corrected** input this can be misleading: a systematic correction (for example a collapsed homopolymer) can make the corrected — and therefore wrong — base the most abundant one, which drives the estimated error rate towards zero.

Supplying a reference defines the consensus from the reference instead, and `--use-all` skips the outlier filter (mirroring `skiver analyze`):

```bash
skiver assign-qualities -s reads.kvmer -f corrected.fasta -r reference.fasta --use-all -o corrected.fastq
```

As in `skiver analyze`, `--lower-bound` defaults to 0 when a reference is given (and to 10 otherwise), and a warning is emitted if a reference is supplied without `--use-all`, since the Binomial outlier filter tends to discard exactly the low-consensus keys that error-corrected input produces.

For the full set of available options, use the help function,


```bash
skiver sketch -h
skiver analyze -h
skiver assign-qualities -h
```

## `skiver` App

We provide an all-in-one app for analyzing and visualizing the information in sequencing datasets. Please refer to [this guide](./docs/install_skiver_app.md) for detailed steps to run the app on your system.

<p align="center">
  <img src="figures/skiver-app/skiver_app_main_menu.png" width="90%" />
  <img src="figures/skiver-app/skiver_app_analysis.png" width="90%" />
</p>

Please see the [latest release](https://github.com/GZHoffie/skiver/releases) page for download links. Currently, Windows and Ubuntu are supported.

### Interpreting the results

See [this guide](./docs/result_interpretation.md) for a detailed documentation of what each output file contains.

## Example

We provide scripts in `./scripts` for easy visualization of skiver's output. Below is an example of analysis using [*B. Subtilis* isolate reads from Loman Lab](https://lomanlab.github.io/mockcommunity/).

```bash
# Download the reads with SRA toolkit. If not installed, install with
# `conda install -c bioconda sra-tools`
# This read set takes ~3GB space, ~10 min to download
prefetch SRR7498042
fasterq-dump SRR7498042 # In some versions, need to run `fastq-dump SRR7498042` instead

# Create the (k,v)-mer sketch of the data in the example/ folder
mkdir -p example
skiver sketch SRR7498042.fastq -o example/SRR7498042.kvmer

# Run skiver analyze, with all the verbose output
skiver analyze example/SRR7498042.kvmer -o example/SRR7498042

# visualize the output in the figures/ folder
mkdir -p figures
python scripts/plot_all.py example/SRR7498042 -o figures/SRR7498042
```

This creates the verbose output in [`example/SRR7498042.*.csv`](example/), and visualize the output in [`figures/SRR7498042_*.png`](figures/).

`skiver analyze` also generates six summary figures as vector PDFs using
the Rust [`kuva` package](https://github.com/Psy-Fer/kuva). It writes `example/SRR7498042.plot_*.pdf` files alongside the CSV reports.

Apart from `plot_all.py`, you can also use the individual scripts and adjust the parameters like the following.

- **Visualizing hazard rate and survival rate estimates**

  ```bash
  python scripts/plot_hazard_survival_rate.py example/SRR7498042.hazard_rate.csv example/SRR7498042.summary_error_rate.csv figures/SRR7498042_hazard_survival.png -t 1 -T 100 > survival_rate_estimates.csv
  ```

  This command outputs the plot `hazard_survival_rate.png`, along with the estimated survival rates in `survival_rate_estimates.csv`, with the range of `t` specified using `-t` and `-T`.

  <p align="center">
    <img src="./figures/SRR7498042_hazard_survival.png"/>
  </p>

- **Visualizing error spectrum**

  ```bash
  python scripts/plot_spectrum.py example/SRR7498042.summary_error_spectrum.csv figures/SRR7498042_spectrum.png --normalize
  ```

  will plot the error spectrum in `figures/spectrum.png`. If `--normalize` is set, the error spectrum is normalized such that the frequencies sum to 1. Otherwise, they sum up to the estimated per-base error rate. The output image looks like this.

  
  <p align="center">
    <img src="./figures/SRR7498042_spectrum.png"/>
  </p>

  On the top subplots, the error rates are calculated by accounting for both the forward and reverse complement of the reads. On the bottom, only the forward strand is included.

- **Visualizing single base substitution (SBS) spectrum**

  ```bash
  python scripts/plot_sbs96_spectrum.py example/SRR7498042.summary_error_spectrum.csv figures/SRR7498042_sbs96_spectrum.png
  ```

  will plot the [SBS96](https://cancer.sanger.ac.uk/signatures/sbs/sbs96/) spectrum.

  <p align="center">
    <img src="./figures/SRR7498042_sbs96_spectrum.png"/>
  </p>

- **Visualizing single base substitution (SBS) spectrum**

  ```bash
  python scripts/plot_error_spectrum_dependence_on_t.py example/SRR7498042.summary_error_spectrum_dependence_on_v.csv figures/SRR7498042_error_spectrum_dep_t.png
  ```

  will plot how the composition of error rate change with *t*. If our assumption is valid, the composition should not vary too much across *t*.

  <p align="center">
    <img src="./figures/SRR7498042_error_spectrum_dep_t.png"/>
  </p>

- **Visualizing coverage**

  ```bash
  python scripts/plot_coverage.py example/SRR7498042.kvmer.csv example/SRR7498042.summary_error_rate.csv figures/SRR7498042_coverage.png
  ```

  will plot the estimated **true** coverage of the analyzed file. The true coverage is estimated by the multiplicities of the key from the sketched (k,v)-mers, divided by $\hat{S}(k)$.

  <p align="center">
    <img src="./figures/SRR7498042_coverage.png"/>
  </p> 

- **Quality score calibration**

  ```bash
  python ./scripts/plot_qscore_calibration.py example/SRR7498042.summary_phred.csv figures/SRR7498042_qscore_calibration.png
  ```

  will plot the theoretical and empirical error rates of the Phred scores in log scale (if included the `--log` option), along with a histogram of the Phred scores.

   <p align="center">
    <img src="./figures/SRR7498042_qscore_calibration.png"/>
  </p> 

- **Dependence of error rate on position in the read**

  ```bash
  python ./scripts/plot_read_position.py example/SRR7498042.summary_read_position.csv figures/SRR7498042_read_position.png
  ```

  will plot the estimated error rate at the positions close to the two ends of the read, which can help to decide how many bases to trim at each end.

   <p align="center">
    <img src="./figures/SRR7498042_read_position.png"/>
  </p> 

- **Dependence of error rate on GC-content of the read**

  ```bash
  python ./scripts/plot_gc_content.py example/SRR7498042.summary_gc_content.csv figures/SRR7498042_gc_content.png
  ```

  will plot the empirical error rate observed in sketched (*k*, *v*)-mers with respect to the GC-content of the read where they come from.

   <p align="center">
    <img src="./figures/SRR7498042_gc_content.png"/>
  </p> 
  

## Contribution

This is my first project in rust and this project is in early stages of development. All contributions, suggestions, and feature requests are welcomed!

I document some key design choices as well as known limitations of skiver in [this documentation](./docs/design_choices.md) for future reference and directions for improvements.

## Citation

Gu, Z., Sharma, P., Wong, L., & Nagarajan, N. (2026). [Skiver: Reference-free quality control of metagenomic sequencing datasets using (*k*, *v*)-mer Sketches](https://www.biorxiv.org/content/10.64898/2026.02.12.705514v2). *bioRxiv*, 2026-06.
