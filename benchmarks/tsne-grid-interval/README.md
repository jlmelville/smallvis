# Benchmark t-SNE grid intervals

Replay intervals 1, 1.25 and 1.5 on frozen layouts, then compare the selected
coarser interval with the default in full fits. Prepare the references using the
[kernel-cache benchmark](../tsne-kernel-cache/README.md). Its saved inputs
come from the [Parseval benchmark](../tsne-parseval/README.md).
Use an `R_LIBS` path with the selected smallvis installation first and zufft
available. Plotting requires ggplot2, ragg and the saved class labels.
Independent quality scoring uses RANN.

Run from the repository root. The scoring and plotting examples assume that
`fits.R` selected 1.25. Substitute its chosen interval if it differs. For a smoke test, pass
`--smoke` to `replay.R` to check all intervals on the MNIST update-300 layout.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla benchmarks/tsne-grid-interval/replay.R
Rscript --vanilla benchmarks/tsne-grid-interval/fits.R
Rscript --vanilla benchmarks/tsne-kernel-cache/quality.R benchmarks/tsne-grid-interval grid-1.25
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --compare tsne-grid-interval parseval grid-1.25 'Default · interval 1' 'Coarser · interval 1.25'
```

The fitting script launches fresh R processes in alternating order and
verifies the affinity graph hash and completion of 1,000 updates. Timings
include affinity construction, optimization and scoring every 100 updates.
The independent KL calculation uses a direct all-pairs normalizer.
Overlap@15 is the average fraction of each image's 15 original pixel-space
neighbors recovered by exact nearest-neighbor search in the map, excluding
self. These metrics and plots use the first fit of each deterministic arm.
