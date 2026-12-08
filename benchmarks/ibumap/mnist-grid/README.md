# Single-bin and bilinear ibUMAP on saved MNIST

On all 70,000 images, bilinear interpolation at 81 boxes per axis reduced the error in the repulsive update at every checkpoint. The two final maps had similar neighborhood overlap and distance correlation. Their median layout times differed by 0.14 seconds.

| Native evaluator | Warm field, ms | Start error | Epoch 10 | Epoch 100 | Epoch 199 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Single-bin 162 | 3.58 | 8.11% | 37.55% | 36.39% | 18.45% |
| Bilinear 162 | 4.71 | 0.42% | 1.36% | 1.91% | 1.15% |
| Single-bin 81 | 2.08 | 16.00% | 74.19% | 70.62% | 35.33% |
| Bilinear 81 | 3.17 | 1.65% | 4.62% | 5.74% | 4.50% |

| 200-epoch layout | Median seconds (range) | Input neighbor overlap@15 | Pair-distance Spearman |
| --- | ---: | ---: | ---: |
| Single-bin 162 | 3.338 (3.313–3.384) | 11.868% | 0.30179 |
| Bilinear 81 | 3.198 (3.180–3.371) | 11.903% | 0.30123 |

### Measurements

The replay captured the spectral start and every complete update on the original `stats` FFT trajectory. Its final coordinates reproduced the saved seed-42 fit exactly. The baseline selected 162 boxes throughout. Physical bin width ranged from 0.0964 to 0.1949. The first update clipped 8,613 repulsive displacements. Every subsequent update stayed below the clip.

The four native evaluators shared the branch’s padded FFT, cached spectra, three source moments, width quantization, and one worker. Bilinear weights interpolate between adjacent bin centers on both axes and clamp at the outer centers. Spread and gather use identical weights. A tiny dense grid calculation checks both implementations.

Each error is a relative Frobenius norm over 256 fixed, seed-42 target rows. Each reference sums over all 70,000 sources. Both sides apply the optimizer’s learning rate, degree weight, and displacement clip. Epoch numbers count completed updates before the evaluated field. The field timing is the median across checkpoints and rotated blocks of 12 calls with a warm kernel spectrum. It includes bounds, width selection, scatter, transforms, gather, and return to R.

We selected the fastest evaluator that equaled or improved the baseline’s displacement error at each checkpoint. Bilinear 81 met this criterion in the initial three-checkpoint comparison and when we added the clipping-active first step. The full-fit experiment used the same graph and spectral start in four alternating-order timing pairs. Timing includes optimizer setup, attraction, and repulsion across 200 updates. Input preparation, trajectory capture, and quality scoring took place outside the timers. Bilinear 81 was faster in three pairs. Quality was measured on one deterministic start. Overlap uses all 70,000 exact 2D and pixel neighbor lists. Spearman uses 100,000 shared pairs.

### Reproduction

Run from the repository root with the experimental smallvis build and zufft on the R library path. The native smoke check needs only those two packages. The MNIST study also uses uwot, data.table and FNN, and the figures use ggplot2 and ragg. Set `MNIST_DATA_DIR` to the local directory containing `r/`, `nn/`, and `data/`. The default is `~/dev/datasets`.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla benchmarks/ibumap/mnist-grid/compare.R --smoke
Rscript --vanilla benchmarks/ibumap/mnist-grid/prepare.R
Rscript --vanilla benchmarks/ibumap/mnist-grid/compare.R
Rscript --vanilla benchmarks/ibumap/mnist-grid/plot.R
```

The scripts write the graph, start, row metadata, reference targets and pairs, all 201 coordinate frames, epoch diagnostics, raw and clipped errors, individual timing blocks, final coordinates, and plots to the ignored directory `benchmarks/ibumap/cache/mnist-grid/`. Run `compare.R --replay` to repeat the four frozen-coordinate comparisons from the saved trajectory.

To use the bilinear configuration in a fit, call `smallvis::ibumap(graph, init, fft_backend = "zufft-bilinear")`. The evaluator halves the adaptive box count per axis at each epoch, rounding down for odd counts. The public default and `fft_backend = "zufft"` both use single-bin interpolation.

### Fashion-MNIST

Pass `--fashion` to each of `prepare.R`, `compare.R`, and `plot.R` to repeat the two public zufft fits on the 70,000 saved Fashion-MNIST images. Outputs go to `benchmarks/ibumap/cache/fashion-grid/`. Both fits use the same saved 15-neighbor fuzzy graph, seed-42 spectral start, constant repulsion schedule, and 200 epochs. Preparation verifies the labels and sampled pixel distances. After checking the first neighbor index for every image, it sets the 12,145 nonzero cached self-distances to zero in memory.

| Layout | Median fit seconds (range) | Warm field, ms | Input neighbor overlap@15 | Pair-distance Spearman |
| --- | ---: | ---: | ---: | ---: |
| Single-bin 162 | 3.499 (3.451–3.639) | 3.58 | 12.9232% | 0.61223 |
| Bilinear 81 | 3.323 (3.303–3.419) | 3.17 | 12.9227% | 0.60981 |

All eight alternating-order timing pairs favored bilinear, with a median paired saving of 0.171 seconds. Each fit uses one worker and a fresh optimizer workspace. Scores use one shared start, all rows for overlap, and 100,000 shared image pairs for Spearman.

| Completed updates on the single-bin zufft trajectory | 0 | 10 | 100 | 199 |
| --- | ---: | ---: | ---: | ---: |
| Single-bin displacement error | 7.87% | 40.66% | 40.28% | 19.36% |
| Bilinear displacement error | 1.67% | 8.09% | 7.02% | 4.40% |

At each checkpoint both evaluators receive the same coordinates. The reference sums over every source image for 256 fixed target rows, then applies the same degree weight, learning rate, and displacement clip. The two full fits used 162 and 81 boxes per axis throughout. Repeated fits reproduced each mode’s final coordinates exactly.
