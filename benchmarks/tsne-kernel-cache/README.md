# Benchmark the rounded t-SNE kernel cache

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
