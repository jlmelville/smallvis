# CPU ibUMAP on all of MNIST

From the repository root, run

```sh
bash benchmarks/ibumap/run.sh
```

This builds the current smallvis checkout and runs three 200-epoch layouts on one pruned optimizer
graph and one spectral start. The figure is `benchmarks/ibumap/cache/results/mnist.png`. The raw
coordinates, in train-then-test row order, are `umap_learn.npy`, `ibumap_production.npy`, and
`smallvis_constant.npy` in the same directory. `comparison.csv` contains the scores and times.
`comparison.json` also records the graph and start SHA-256 hashes, settings, preparation and
evaluation times, library versions, and authors-to-port neighborhood overlap.

The launcher needs Bash, git, uv, R with the smallvis Imports installed, and build tools for R and
Python C++ extensions. Python runs the experiment and fixture generator. The R layout
uses the built-in `stats` FFT by default. For example, with smallvis installed, run
`smallvis::ibumap(graph, init, n_epochs = 200, repulsion_schedule = "constant")` in R.

To benchmark the specialized one-thread zufft evaluator, install the optional R package `zufft`
and run the same comparison with

```sh
bash benchmarks/ibumap/run.sh --zufft
```

This uses the same cached graph and start, and saves the report, coordinates, and figure under
`benchmarks/ibumap/cache/results/zufft/`. In R, select this path with `fft_backend = "zufft"`.
It deposits all three moments directly into the grid and reuses transform buffers across epochs.
For each mesh shape it retains kernel spectra at previously seen quantized widths, up to 64 MiB
or one spectrum for a larger mesh.

The [MNIST interpolation experiment](mnist-grid/README.md) compares single-bin and bilinear
repulsion at two grid resolutions against direct sums on saved coordinates.

## Fixed inputs and cache

The first run downloads the authors' pinned v0.1.0 source and four canonical MNIST IDX archives.
Their `image_benchmarks` scripts concatenate 60,000 training and 10,000 test images, flatten each
image to 784 pixels and scale to [0, 1]. Their mechanism preparation stage selects `mnist784` in
suite `50k_100k`. It uses the shared RNG at seed 42, 15 Euclidean neighbors and the
`legacy_box10_unoriented` spectral initialization. The launcher checks the 70,000-by-784 shape and
split order. Labels enter only the figure. [Upstream dataset preparation][]

Rerun the same command to reuse the saved inputs. Set `IBUMAP_CACHE` to use another cache location.
An existing pinned checkout can be linked at `$IBUMAP_CACHE/upstream`. Upstream checks the input
parameters and file hashes before reusing its fixed-input directory.

```text
upstream/experiments/mechanism/results/01_fixed_inputs/mnist784/neighbors_15/
```

All layouts receive `optimizer_graph_csr.npz` and `init_embedding.npy` from that directory. The
R bridge reads the original float32 values losslessly into doubles. The sparse index pointers and
indices also cross in binary. All layouts preserve the observation order and starting scale. The
cache, including the Python environment, R installation and generated outputs, is ignored by git.

To run the smallvis **event** schedule separately on those same inputs, use

```sh
bash benchmarks/ibumap/run.sh --event
```

This writes `smallvis_event.npy`, `event.csv`, and `event.json`. The three-panel figure uses the
paper's **constant** schedule for both ibUMAP implementations. v0.1.0 implements this schedule
unconditionally. [v0.2.0 schedule definitions][]

## Layout and evaluation

The two Python panels call the authors' mechanism entry points for A (ordinary online
umap-learn 0.5.12) and H (production CPU ibUMAP v0.1.0). All three use seed 42, min_dist 0.1,
spread 1, learning rate 1, repulsion strength 1, and negative sample rate 5. The harness passes
the authors' fitted curve parameters directly to R. [Upstream mechanism experiment][]

For H and the port, an active directed entry contributes one coordinate-clipped attraction at its
head. The high-degree damping factor is `min(1, sqrt(p99_degree / degree))` for positive degrees.
The field sums `K(s) * (y_i - y_j)` with `s` the squared distance and
`K(s) = min(4, 2 * gamma * b / ((0.001 + s) * (1 + a * s^b)))`. The constant head weight is
`m * degree / (2 * N)`. The event schedule substitutes the head's active outgoing count. The p=1
evaluator bins mass and the two coordinate moments, convolves them on a doubled square grid, and
gathers all three from each point's bin. Repulsive displacements are clipped in norm at `4 * alpha`.
Both forces use the pre-update coordinates. The learning rate changes after each update, so
epochs zero and one both use the initial rate.

Layout time starts with the pruned graph and coordinates in memory and includes each optimizer's
setup, including calendar construction. Python entry points are warmed on six points. All
layouts use one thread, including FFT and BLAS. Data I/O, graph construction, spectral
initialization, neighbor search for evaluation, and plotting are outside the timers. Times are
single-run wall times.

- Input overlap@15 is the mean fraction of each point's 15 nearest input neighbors retained
  among its 15 nearest layout neighbors. The input search is exhaustive Euclidean search over all
  70,000 images, in float64 batches of at most 256 queries. Its indices are cached by feature
  hash. Layout neighbors use exact 2D k-d trees. Every query excludes itself. Equidistant points
  at the cutoff follow the respective library's tie order.
- Distance Spearman correlates Euclidean distances in pixel and layout space for the same
  100,000 random pairs, sampled with replacement and distinct endpoints, using seed 42.
  `pairs.npy` stores their zero-based indices. Authors-to-port overlap uses the same overlap
  definition with their respective 2D neighbors.
- Each panel plots every observation with the same digit colors, marker size, opacity, seeded
  drawing order, axis limits and aspect ratio. For display the layouts are centered and rigidly
  aligned, allowing reflections. The transformation preserves distances and relative scale.
  The coordinate files retain the original optimizer outputs.

## Verification

Run the package checks from the repository root with

```sh
Rscript -e 'testthat::test_local("smallvis", filter = "ibumap|fft", stop_on_failure = TRUE)'
```

The six-point fixture has a duplicate, unequal degrees and a maximum weight below one. Each row
records one head before and after a production update. For the constant trace, `fixtures.py` calls
the mechanism's H optimizer at commit `8bbb73bbf50c3ac3bfa2146c1309c116a8dc45c5`. For event it
calls the v0.2.0 production optimizer with the explicit schedule on the identical graph and start.
It evaluates the authors' independent float64 direct sum, their p=1 FFT and their directed
attraction kernel on each frozen snapshot. Recreate the fixture files with the experiment
environment and the indicated source checkouts.

```sh
cd benchmarks/ibumap
cache/venv/bin/python fixtures.py cache/upstream constant
git clone --branch v0.2.0 --depth=1 https://github.com/Bachery/ibUMAP.git cache/upstream-event
cache/venv/bin/python fixtures.py cache/upstream-event event
```

The table gives the error bounds for each comparison.

| Quantity | Test tolerance | Basis |
| --- | ---: | --- |
| Raw direct field vs. independent sum | 2e-14 absolute per component | Double arithmetic on six points |
| Active counts | Exact | The count includes scheduled edges between coincident points |
| Attraction and per-head weight | 3e-7 and 5e-7 absolute | Upstream stores float32 results |
| Raw p=1 FFT vs. upstream p=1 | 1e-5 absolute per component | Float32 transforms and subtraction of first moments |
| All six successive layouts vs. production | 1e-4 absolute per coordinate | Roundoff accumulates through six nonlinear updates with clipping and damping |

At the initial coordinates the FFT-to-direct relative field error (Frobenius norm) is 9.06%.
Against upstream at the same snapshots, the largest FFT component difference measured across both
schedules was 3.70e-6. Both smallvis FFT paths use doubles and upstream uses single-precision FFTW.
Binning is piecewise constant, so a small coordinate change can also change bin membership later.
The tolerances apply to these small fixtures. [Method and equations][]

[Upstream dataset preparation]: https://github.com/Bachery/ibUMAP/tree/v0.1.0/scripts/datasets/image_benchmarks
[v0.2.0 schedule definitions]: https://github.com/Bachery/ibUMAP/blob/v0.2.0/src/ibumap/_repulsion_schedule.py
[Upstream mechanism experiment]: https://github.com/Bachery/ibUMAP/tree/v0.1.0/experiments/mechanism
[Method and equations]: https://arxiv.org/pdf/2610.01445v1
