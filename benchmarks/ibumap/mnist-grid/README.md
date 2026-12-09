# Single-bin and bilinear ibUMAP on MNIST and Fashion-MNIST

Compare four interpolation settings on saved layouts against direct sums, then fit single-bin and half-grid bilinear from the same graph and start.

Run from the repository root with smallvis and zufft on the R library path. The native smoke check needs only those two packages. The MNIST study also uses uwot, data.table and FNN, and the figures use ggplot2 and ragg. Set `MNIST_DATA_DIR` to the local directory containing `r/`, `nn/`, and `data/`. The default is `~/dev/datasets`.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla benchmarks/ibumap/mnist-grid/compare.R --smoke
Rscript --vanilla benchmarks/ibumap/mnist-grid/prepare.R
Rscript --vanilla benchmarks/ibumap/mnist-grid/compare.R
Rscript --vanilla benchmarks/ibumap/mnist-grid/plot.R
```

The scripts write the graph, start, row metadata, reference targets and pairs, all 201 coordinate frames, epoch diagnostics, raw and clipped errors, individual timing blocks, final coordinates, and plots to the ignored directory `benchmarks/ibumap/cache/mnist-grid/`. Run `compare.R --replay` to repeat the four frozen-coordinate comparisons from the saved trajectory.

To use the bilinear configuration in a fit, call `smallvis::smallvis(graph, inp_kernel = "precomputed", Y_init = init, method = list("ibumap", fft_backend = "zufft-bilinear"))`. The evaluator halves the adaptive box count per axis at each epoch, rounding down for odd counts. The public default and `fft_backend = "zufft"` both use single-bin interpolation.

Pass `--fashion` to each script for Fashion-MNIST. Its outputs go to `benchmarks/ibumap/cache/fashion-grid/`.
