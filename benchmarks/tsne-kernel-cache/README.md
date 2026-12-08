# Caching the two t-SNE kernel spectra

The rounded-width cache saved about four seconds per full fit, winning every
timing pair. Both datasets finished with about 0.84% higher direct KL and
very similar pixel-neighbor overlap on the tested start. These results favor
keeping unrounded Parseval as the default and treating the rounded cache as a
speed–accuracy choice.

## Full fits

| Dataset | Parseval median | Rounded median | Median paired saving | Range of paired savings |
| --- | ---: | ---: | ---: | ---: |
| MNIST | 26.13 s | 21.97 s | 4.17 s (16.0%) | 3.74–4.27 s |
| Fashion-MNIST | 25.19 s | 21.30 s | 3.84 s (15.2%) | 3.78–4.07 s |

The full-fit comparison includes both rounding and caching. Pairwise savings
and percentage reductions are computed before taking the median. The
exact-width controls took 25.93 s and 25.07 s respectively in single runs
and reproduced the published fit coordinates bit for bit. [Individual times](timings.csv)

| Dataset | Direct KL, Parseval → rounded | Pixel-neighbor overlap@15, Parseval → rounded |
| --- | ---: | ---: |
| MNIST | 2.95594 → 2.98069 | 35.475% → 35.455% |
| Fashion-MNIST | 2.80572 → 2.82916 | 33.278% → 33.266% |

The final KL uses a direct all-pairs normalizer. Overlap compares the exact 15
nearest neighbors in each final layout with the saved pixel-space neighbors
for all 70,000 images. Each dataset had one shared start. [Final scores](quality.csv)

The paired plots use the same colors, draw order, and coordinate limits.
The rounded layouts had a 3.7% smaller RMS radius on MNIST and a 4.2%
smaller radius on Fashion-MNIST.

## Spectrum reuse

Each 1,000-update fit requested the Cauchy spectrum 1,011 times and its
square 1,000 times. The published baseline transforms the kernel on every
request. In these fits a squared-spectrum hit also means the Cauchy spectrum
was already present for that gradient. Counts were identical across rounded
repeats. [Native counters](hits.csv)

| Cache | Cauchy hits | Squared hits | Fraction of all kernel FFTs saved |
| --- | ---: | ---: | ---: |
| Exact widths, either dataset | 10 | 0 | 0.5% |
| 64 levels, MNIST | 735 | 724 | 72.6% |
| 64 levels, Fashion-MNIST | 738 | 727 | 72.8% |

## Frozen-gradient accuracy

Percentages below use the norm of the direct gradient as the denominator
for each method's error. The last column compares the rounded result with
the published Parseval gradient and uses the latter's norm. The exact-width
cache reproduced published Z and forces bit for bit at all eight layouts.
Repeated evaluations on each rounded grid also agreed bit for bit.
[All checkpoint measurements](accuracy.csv)

| Dataset | Update | Parseval error | Rounded cache error | Rounded change from Parseval |
| --- | ---: | ---: | ---: | ---: |
| MNIST | 0 | <1e-9% | <1e-9% | <1e-9% |
| MNIST | 100 | 0.0070% | 0.0071% | 0.0102% |
| MNIST | 300 | 8.55% | 8.82% | 11.31% |
| MNIST | 1,000 | 39.36% | 40.72% | 49.96% |
| Fashion-MNIST | 0 | <1e-9% | <1e-9% | <1e-9% |
| Fashion-MNIST | 100 | 0.0070% | 0.0072% | 0.0099% |
| Fashion-MNIST | 300 | 8.26% | 8.49% | 11.65% |
| Fashion-MNIST | 1,000 | 38.75% | 40.20% | 58.35% |

At update 1,000, attraction and repulsion largely cancel. Relative to the
direct repulsive term alone, the final errors were 3.71% and 3.84% on MNIST,
and 3.19% and 3.31% on Fashion-MNIST, for Parseval and rounded respectively.

## What was compared

Enable the rounded cache with
`method = list("tsne", repulsion = "fft", fft_backend = "zufft", fft_kernel_cache = TRUE)`.
Omitting `fft_kernel_cache` uses unrounded Parseval.

The published Parseval implementation at `7771c5e` fills and transforms the
Cauchy kernel for every evaluation and its square for every gradient. The
fit-local cache keeps one grid's spectra, keyed by both padded
dimensions and the physical box width. A score-only call builds just the
Cauchy spectrum. Gradients reuse each spectrum independently. A change to
either dimension or the width invalidates both. Particle weights and charge
spectra are computed from the current coordinates on every evaluation.

The exact-width control uses the published grid arithmetic. The rounded
variant rounds the width up to the next of 64 logarithmic levels per octave,
as in ibUMAP. The resulting spacing grows by at most 1.09%. Grid occupancy,
quadratic interpolation weights, and both kernels use that same width. Each
workspace retains at most one additional packed spectrum. The original runs
selected rounded widths at workspace construction. The reproduction below
selects the same policy through the public method option.

## Accuracy and timing protocol

Each dataset used all 70,000 images, the same 45 saved non-self pixel
neighbors, perplexity 15, and the same two-dimensional PCA start as the
[Parseval experiment](../tsne-parseval/README.md). An untimed published
Parseval fit captured the starting coordinates and updates 100, 300, and 1,000.
Both builds replayed those layouts with identical sparse attraction. Direct
references summed all 2,449,965,000 unordered pairs for Z and both force
components at every point using the package's zero-opening-angle evaluator.
Gradient errors are relative Frobenius norms over the entire gradient.

Four alternating-order pairs of 1,000-update public fits ran sequentially
per dataset. An additional exact-width control fit checked bitwise coordinate
equality against the baseline. Timers cover the public fit with resident
neighbors and include affinity construction, periodic scores, and final
scoring. Graph hashes are checked after timing. Counter reads and independent
final scoring are outside the timers. All fits use four workers, the default
FFT interval of one, 12-fold exaggeration for 100 updates, and the openTSNE
learning-rate schedule. The host was an Apple M2 on AC power running R 4.6.2,
zufft 0.1.0 and Apple Clang 21 at `-O2`.

## Reproduction

From the repository root, install the package at `7771c5e` and the version
with the public cache option into separate libraries. Export their paths as `PARSEVAL_LIB` and
`CACHE_LIB` respectively. Install zufft on the common R library path. The
scripts also use data.table and digest, plus RANN for exact 2D neighbor queries.
The following runs use the saved datasets under `MNIST_DATA_DIR` (default
`~/dev/datasets`). The prepare step can be skipped when its inputs are present.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for dataset in mnist fashion
do
  Rscript --vanilla benchmarks/tsne-parseval/prepare.R "$dataset"
  R_LIBS="$PARSEVAL_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-parseval/fit.R "$dataset" parseval capture benchmarks/tsne-kernel-cache/cache
  R_LIBS="$PARSEVAL_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-kernel-cache/check.R "$dataset" parseval
  R_LIBS="$CACHE_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-kernel-cache/check.R "$dataset" cached
done
Rscript --vanilla benchmarks/tsne-kernel-cache/compare.R
R_LIBS="$PARSEVAL_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-kernel-cache/quality.R
```

To render the saved embeddings with ggplot2 and ragg, run
`Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R`. Each dataset's cache
directory receives a side-by-side `final-comparison.png`.

For a small package-level check without datasets, run the rectangular-grid
cache regression test against the installed package with the cache option.

```sh
R_LIBS="$CACHE_LIB:${R_LIBS:-}" Rscript --vanilla -e 'testthat::test_dir("smallvis/tests/testthat", package="smallvis", load_package="installed", filter="fft_tsne")'
```

The CSV files beside this report are the benchmark results. Large inputs,
coordinates and intermediate results stay in the ignored `cache/` directories.
