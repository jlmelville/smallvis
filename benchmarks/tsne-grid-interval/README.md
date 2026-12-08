# Comparing t-SNE zufft grid intervals

This benchmark varies `grid_interval` in unrounded Parseval t-SNE on MNIST
and Fashion-MNIST. Each dataset has 70,000 images and one saved initialization.
All runs use the same affinity graph within a dataset, four FFT workers,
perplexity 15 and 1,000 updates. Kernel-spectrum caching is off.

## Full fits and final maps

Interval 1.25 finished faster in all eight timing pairs. The median paired
saving was 6.31 seconds on MNIST and 5.24 seconds on Fashion-MNIST. Direct
KL moved by less than 0.001 on either dataset. These timing repeats use
one start per dataset, so they establish timing repeatability for these
maps and do not measure quality variation across starts.

| Dataset | Median fit, interval 1 → 1.25 | Median paired saving | Direct KL, 1 → 1.25 | Pixel overlap@15, 1 → 1.25 |
| --- | ---: | ---: | ---: | ---: |
| MNIST | 26.24 → 19.79 s | 6.31 s (24.0%) | 2.955938 → 2.956868 | 35.4753% → 35.4549% |
| Fashion-MNIST | 25.22 → 19.98 s | 5.24 s (20.8%) | 2.805721 → 2.805174 | 33.2784% → 33.2785% |

Paired savings ranged from 5.99 to 6.58 s on MNIST and 4.53 to 6.93 s
on Fashion-MNIST. The default maps reproduced the archived coordinates
exactly. With 1.25, MNIST's RMS radius decreased by 0.16% and Fashion-MNIST's
increased by 0.09%. The digit regions retain the same arrangement, and the
shirts, coats and pullovers still mix on the same side of the Fashion-MNIST
map. Each pair of plots uses common axes, class colors and point order.
[Paired fits](timings.csv) · [Independent scores](quality.csv)

## Frozen gradients

Each cell gives median **complete gradient time in ms / relative gradient
error in percent**. Error is the Frobenius norm of the difference from the
direct all-pairs gradient, divided by the direct gradient norm. Timings
include grid preparation, repulsion, normalization, sparse attraction and
gradient assembly. Each median covers six batches of six warmed evaluations.
Each interval occupied each timing position twice.

| Dataset | Update | Interval 1 | Interval 1.25 | Interval 1.5 |
| --- | ---: | ---: | ---: | ---: |
| MNIST | 0 | 5.6 / <0.000001% | 5.5 / <0.000001% | 5.6 / <0.000001% |
| MNIST | 100 | 5.7 / 0.007% | 5.7 / 0.007% | 5.7 / 0.007% |
| MNIST | 300 | 11.8 / 8.55% | 10.3 / 14.29% | 8.0 / 32.84% |
| MNIST | 1,000 | 38.0 / 39.36% | 26.7 / 75.76% | 19.1 / 126.28% |
| Fashion-MNIST | 0 | 6.0 / <0.000001% | 6.1 / <0.000001% | 5.9 / <0.000001% |
| Fashion-MNIST | 100 | 6.1 / 0.007% | 6.0 / 0.007% | 6.2 / 0.007% |
| Fashion-MNIST | 300 | 12.4 / 8.26% | 9.6 / 18.42% | 8.3 / 30.95% |
| Fashion-MNIST | 1,000 | 36.7 / 38.75% | 23.7 / 74.88% | 19.7 / 113.57% |

All three intervals reached the same minimum box count at updates 0 and
100. At update 1,000 the padded grids contained 2.46, 1.56 and 1.17 million
cells on MNIST and 2.19, 1.44 and 1.17 million on Fashion-MNIST. The
attractive and repulsive terms largely cancel at this stage. Relative to
the direct **repulsive** gradient alone, final errors were 3.71%, 7.15%
and 11.91% on MNIST and 3.19%, 6.16% and 9.34% on Fashion-MNIST.
[Grid dimensions and errors](replay.csv) · [Individual timing batches](batches.csv)

Both coarser settings reduced final gradient time on both datasets. We
selected 1.25 because it had the smaller worst-case final gradient error
across the two datasets. It also had lower error than 1.5 at update 300
on each dataset. The interval-1 replay reproduced the saved Parseval
normalizer, raw forces and gradients bit for bit at every checkpoint.

## Reproduce

Use the baseline smallvis package at `6341627` and zufft 0.1.0. Measurements
used an Apple M2 on AC power, R 4.6.2 and an Apple Clang release build
at `-O2`. Prepare the frozen layouts and references using the
[kernel-cache benchmark](../tsne-kernel-cache/README.md). Its saved inputs
come from the [Parseval benchmark](../tsne-parseval/README.md).
Use an `R_LIBS` path with the selected smallvis installation first and zufft
available. Plotting requires ggplot2, ragg and the saved class labels.
Independent quality scoring uses RANN.

Run these commands from the repository root. For a smoke test, pass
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
The small result tables live here. Coordinates and figures are under
the ignored `cache/` directory.
