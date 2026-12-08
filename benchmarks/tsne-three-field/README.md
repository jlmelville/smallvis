# Benchmark three-field t-SNE normalization

Install smallvis and zufft on the R library path. Prepare the layouts and direct references using the [kernel-cache benchmark](../tsne-kernel-cache/README.md). From the repository root, run

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla benchmarks/tsne-three-field/check.R
Rscript --vanilla benchmarks/tsne-three-field/compare.R
Rscript --vanilla benchmarks/tsne-kernel-cache/quality.R benchmarks/tsne-three-field three_field
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --three-field
```

The plot command writes `final-comparison.png` in each dataset's cache
directory, with shared limits, colors and drawing order for the two panels.

For the final-grid field and score timings, run the two variants in alternating
order, after the full fits. Each entry is a batch of ten evaluations after a
warm-up. The driver writes each batch to the cache directory.

```sh
for pair in 1 2 3 4
do
  for position in 1 2
  do
    if [ $(((pair + position) % 2)) -eq 0 ]; then
      variant=parseval
    else
      variant=three_field
    fi
    Rscript --vanilla benchmarks/tsne-three-field/field.R "$variant" "$pair"
  done
done
Rscript --vanilla -e 'd <- "benchmarks/tsne-three-field"; files <- list.files(file.path(d, "cache"), "^field-.*[.]csv$", full.names=TRUE); write.csv(do.call(rbind, lapply(files, read.csv)), file.path(d, "field-times.csv"), row.names=FALSE)'
```

For rounded kernel caching, install revision `6341627` and run

```sh
Rscript --vanilla benchmarks/tsne-three-field/check.R --rounded
Rscript --vanilla benchmarks/tsne-three-field/compare.R --rounded
Rscript --vanilla benchmarks/tsne-kernel-cache/quality.R benchmarks/tsne-three-field/rounded-cache rounded_three_field rounded64
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --three-field --rounded
```

To reproduce the field and score timings, use the same alternating loop
as above with variants `rounded64` and `rounded_three_field`. Set the
aggregation directory to `benchmarks/tsne-three-field/rounded-cache`.
