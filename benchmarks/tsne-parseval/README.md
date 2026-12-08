# Benchmark spatial and Parseval t-SNE normalization

Run from the repository root with zufft installed on the R library path.
The baseline package source is the `smallvis/` directory at `2e8927e`.
Install it and the candidate in separate libraries using the same toolchain.
`GATHER_LIB` and `PARSEVAL_LIB` name the absolute installation directories.
The dataset root defaults to `~/dev/datasets` and can be selected with
`MNIST_DATA_DIR`.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for dataset in mnist fashion
do
  Rscript --vanilla benchmarks/tsne-parseval/prepare.R "$dataset"
  R_LIBS="$GATHER_LIB:${R_LIBS:-}" Rscript --vanilla benchmarks/tsne-parseval/fit.R "$dataset" gather capture
done
Rscript --vanilla benchmarks/tsne-parseval/compare.R
```

The local `cache/` contains the inputs, reference graphs and coordinates.
The driver writes the per-checkpoint comparisons to `agreement.csv` and
the individual full-fit times and final objectives to `timings.csv`.
