# Three-field t-SNE normalization

Three-field normalization saved 2.40 seconds per MNIST fit and 2.03 seconds
per Fashion-MNIST fit, with lower wall time in every pair. The final
independently scored KL differed by less than 0.001 on both datasets.
The main tradeoffs were a less accurate normalizer and slower score-only calls.

| Dataset | Parseval median | Three-field median | Median paired saving | Direct final KL, Parseval → three-field | Pixel overlap@15 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MNIST | 26.00 s | 23.64 s | 2.40 s (9.3%) | 2.95594 → 2.95519 | 35.475% → 35.431% |
| Fashion-MNIST | 25.35 s | 23.26 s | 2.03 s (8.1%) | 2.80572 → 2.80509 | 33.278% → 33.312% |

Paired savings ranged from 1.75 to 2.52 seconds on MNIST and 1.90 to 2.45
seconds on Fashion-MNIST. Repetitions share one initialization per dataset.
[Individual fits](timings.csv) · [Independent scores](quality.csv)

Raw repulsive fields matched bit for bit on all eight frozen layouts. At
update 1,000 the Z overestimate on MNIST increased from 0.110% to 0.267%
and on Fashion-MNIST from 0.098% to 0.234%. Full-gradient errors relative
to direct all-pairs evaluation went from 39.36% to 39.53% and from 38.75%
to 38.93%, respectively. [All checkpoints](accuracy.csv)

On the final MNIST grid, median warm field evaluation took 35.45 ms with
Parseval and 31.35 ms with three fields. A score-only call took 9.75 and
30.45 ms, respectively. Fashion-MNIST field times were 35.60 and 30.45 ms,
and score-only times were 9.50 and 30.35 ms. Measurements used an Apple M2
on AC power with R 4.6.2, Apple Clang 21 at `-O2`, and zufft 0.1.0.
[Individual batches](field-times.csv)

## Estimator

The default zufft t-SNE gradient uses two kernels. Parseval computes the
normalizer from the Cauchy kernel. Three convolutions with the squared Cauchy
kernel produce the raw repulsive field. This experiment uses only the squared
kernel. Write its mass field as `A[i] = sum_j K[i,j]` and the raw force as
`R[i] = sum_j K[i,j] (y[i] - y[j])`. Symmetry gives the scalar
`Z = sum(A) + 2 * sum_i dot(y[i], R[i]) - N`. The implementation uses centered
coordinates. With interpolated pair weights this estimates Z differently
from interpolating the Cauchy kernel directly.

Relative to unrounded Parseval with source reuse, the gradient saves one
kernel fill and one forward FFT, reducing five forward transforms to four.
Both perform three inverse transforms. A three-field score-only call
computes the same three fields to return a consistent Z. Parseval can score
with two forward transforms and no inverses.

## Reproduce

Select the opt-in estimator with
`method = list("tsne", repulsion = "fft", fft_backend = "zufft", fft_normalization = "three-field")`.
Add `fft_kernel_cache = TRUE` to use the rounded grid. The unrounded timings
above used `ca01fa3` and its separate three-field prototype. The commands
below run both modes through the public option in one installed version.
Use an R library path containing that package and zufft.

The [kernel-cache benchmark](../tsne-kernel-cache/README.md) supplies the
identical 70,000-image inputs, Parseval trajectories and all-pairs references.
Here both methods use the original unrounded grid. The check first compares Z
to an explicitly constructed interpolated pair kernel on small rectangular
grids. It then compares the repulsive fields, normalized gradients and Z at
updates 0, 100, 300 and 1,000 on each dataset. Full-fit timings use four
alternating pairs per dataset in fresh processes, one shared start, four
workers, 1,000 updates and a score every 100 updates. Timing includes
affinity construction from saved neighbors, optimization and final scoring.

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

Small result tables live beside this report. Per-run files and final
coordinates are written under the ignored `cache/` directory.

## Rounded-cache comparison

With the rounded kernel cache enabled for both methods, three-field was faster
in all four pairs on each dataset. Each dataset used one shared initialization.

| Dataset | Cached Parseval median | Cached three-field median | Median paired saving | Direct final KL, Parseval → three-field | Pixel overlap@15 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MNIST | 21.93 s | 21.29 s | 0.62 s (2.8%) | 2.98069 → 2.98071 | 35.455% → 35.434% |
| Fashion-MNIST | 21.23 s | 20.75 s | 0.45 s (2.1%) | 2.82916 → 2.82955 | 33.266% → 33.264% |

The class regions have much the same shapes in the paired plots. On
Fashion-MNIST, shirts, coats and pullovers still overlap in the upper right.
[Fit timings](rounded-cache/timings.csv) · [Independent scores](rounded-cache/quality.csv)

Raw repulsion matched bit for bit at all eight frozen checkpoints. At update
1,000, switching normalizers raised the Z overestimate from 0.111% to 0.270%
on MNIST and from 0.105% to 0.249% on Fashion-MNIST. The total number of
kernel spectrum builds per fit fell from 552 to 263 on MNIST and from 546
to 279 on Fashion-MNIST.
[Frozen layouts](rounded-cache/accuracy.csv) · [Cache counts](rounded-cache/hits.csv)

On the final MNIST grid, median warm field evaluation fell from 25.20 to
23.75 ms. On Fashion-MNIST it fell from 25.20 to 24.35 ms. Score-only
evaluation rose from 5.15 ms to 23.45 and 24.55 ms respectively because
the three-field score computes the force fields. Fits here score every
100 updates. [Field and score timings](rounded-cache/field-times.csv)

Run the same comparison with caching enabled on both sides using these commands.

```sh
Rscript --vanilla benchmarks/tsne-three-field/check.R --rounded
Rscript --vanilla benchmarks/tsne-three-field/compare.R --rounded
Rscript --vanilla benchmarks/tsne-kernel-cache/quality.R benchmarks/tsne-three-field/rounded-cache rounded_three_field rounded64
Rscript --vanilla benchmarks/tsne-kernel-cache/plot.R --three-field --rounded
```

To reproduce the field and score timings, use the same alternating loop
as above with variants `rounded64` and `rounded_three_field`. Set the
aggregation directory to `benchmarks/tsne-three-field/rounded-cache`.
