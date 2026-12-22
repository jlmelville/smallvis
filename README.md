# smallvis

An R package for experimenting with dimensionality reduction using neighborhood embedding methods,
including t-SNE, LargeVis, and UMAP cost functions. It gives you control over input scaling, nearest
neighbors, initialization, and optimization so you can compare methods and try out ideas.

Most methods use quadratic time and memory and suit small datasets. Barnes-Hut and FFT repulsion
use sparse neighbor affinities for larger datasets in two dimensions. Both support t-SNE, SSNE,
HSSNE, dynamic HSSNE, SNeRV, reverse-KL SNE, t-distributed elastic embedding, LargeVis, UMAP,
t-UMAP, Jensen-Shannon SNE, Hellinger SNE, and chi-squared SNE. A mutual tree is also available
for t-SNE, TEE, JSSNE, HLSNE, CHSNE and UMAP. Select it for t-SNE with
`method = list("tsne", repulsion = "mutual")`. For hybrid t-SNE, set
`repulsion = "hybrid"` to choose between the mutual tree and the FFT grid at each full evaluation.
See [repulsion options](https://jlmelville.github.io/smallvis/package/reference/smallvis_repulsion.html)
for thresholds, memory limits and reuse settings.
For a large t-SNE fit with saved
neighbors and the optional zufft package installed, use
`method = list("tsne", repulsion = "fft", fft_backend = "zufft")`.

## Install

The R package lives in the `smallvis` subdirectory. To install it with its required dependencies, run

```r
install.packages("pak")
pak::pak("jlmelville/smallvis/smallvis")
```

Installation from source requires an R-compatible C++ toolchain, such as Rtools on Windows.

By default, progress plots use base R graphics unless [vizier](https://github.com/jlmelville/vizier)
is installed. To add it, run `pak::pak("jlmelville/vizier")`.

## Quick start

`smallvis()` uses the numeric columns of a data frame. This example initializes t-SNE with scaled
PCA coordinates and plots the final embedding.

```r
library(smallvis)

embedding <- smallvis(
  iris,
  Y_init = "spca",
  perplexity = 30,
  epoch_callback = FALSE,
  verbose = FALSE
)
plot(embedding, col = as.integer(iris$Species), pch = 19)
```

The default t-SNE learning rate (`eta = "openTSNE"`) is the number of observations
divided by four and by the current exaggeration factor. Set `eta = 500` for the
previous fixed rate.

By default, smallvis uses C++ where available (`use_cpp = TRUE`) and runs serially
(`n_threads = 0`). Set `use_cpp = FALSE` to use the earlier R implementations.
Small numerical differences can change the embedding even with the same seed.
For parallel execution, see the
[thread settings example](https://jlmelville.github.io/smallvis/package/articles/barnes-hut.html#accelerate-a-dense-calculation).

Set `ret_extra = TRUE` to return a list containing the embedding in `Y`, costs, and other diagnostics.
Use `smallvis_rep()` to select the lowest-cost embedding from repeated random starts, or
`smallvis_perpstep()` to optimize through a series of decreasing perplexities.

## Documentation

- [Package reference](https://jlmelville.github.io/smallvis/package/reference/index.html)
- [Getting started](https://jlmelville.github.io/smallvis/package/articles/usage.html)
- [Guides, theory, and experiments](https://jlmelville.github.io/smallvis/package/articles/index.html),
  including inputs, initialization, perplexity, methods, and optimization

## License

GPL version 2 or later. LargeVis-specific code is also available under
[Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0), and Barnes-Hut and UMAP-related code under
the BSD 3-clause license. See the [code origins and copyright notices](smallvis/inst/COPYRIGHTS).
