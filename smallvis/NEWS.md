# smallvis 0.0.2.9001

* Barnes-Hut fits now use a flat quadtree that stores only occupied cells.
  Independent gradient rows run in spatial order. Normalized gradients
  and scores retain their original summation order.

* With `opt` omitted, t-SNE now defaults to `eta = "openTSNE"` for all
  repulsion methods. The rate is `N / 4` divided by the current exaggeration
  factor. Set `eta = 500` for the previous rate. Other embedding methods
  and explicitly supplied optimizers keep their defaults.

* `smallvis()`, `smallvis_rep()` and `smallvis_perpstep()` now default to
  `use_cpp = TRUE`. Execution stays serial by default (`n_threads = 0`).
  Small numerical differences can change fitted coordinates and stopping
  times even with the same random seed. To select the previous R backend,
  specify `use_cpp = FALSE`.

* `use_cpp = TRUE` now accelerates dense Gaussian calibration for multiscale
  and intrinsic dimensionality perplexities on coordinate inputs. Native
  calibration also supports `ret_extra = "dint"` for a single perplexity
  or the perplexity selected by IDP.

* Failed dense native Gaussian calibrations now split a total weight of one
  among the selected neighbors, matching R. This can change raw affinities
  and fits that skip row normalization.

* `gmmds` computes shortest paths with Dijkstra's algorithm and can process
  multiple starting points in parallel with `n_threads`. Long paths that were
  previously treated as disconnected now retain their geodesic distances.
  `ballmmds` selects its radius using base R. Neither method needs Rfast,
  which has been removed from the package dependencies.

* `vizier` is now optional. The default callback chooses `vizier` if installed
  or base R graphics otherwise, once per call to `smallvis()`, `smallvis_rep()`
  or `smallvis_perpstep()`.

* Progress messages for repeats, perplexity steps and spectral initialization
  now follow the fit's `verbose` setting even when a global variable has
  the same name.

* Invalid epoch callbacks and missing data or unsuitable target perplexities
  in `smallvis_perpstep()` now give specific errors.

* Built-in optimizer names are case-insensitive, including the ibUMAP
  updates and the learning rate settings for delta-bar-delta.

* Built-in methods warn once if their constructor ignores an explicit
  `inp_kernel`, `nn` or `theta`. The warning covers all repeats or perplexity
  steps in a call.

* Fits reject non-finite inputs and report numerical failures before passing
  invalid coordinates to callbacks or comparing repeated fits.

* Elastic Embedding now computes attraction from squared distances even
  when the exponential weights underflow. Sammon gradients use the same
  weights as the stress, which can change fits with duplicate observations.

* `smmds` and `gmmds` respect nondefault `eps` values. `ballmmds` uses the
  requested distance implementation and thread count.

* Methods without exaggeration support reject non-unit factors. This fixes
  a case where requesting late exaggeration could keep extending a fit.

* Sparse UMAP and ibUMAP fits now use `n_threads` for the default smooth
  k-neighbor calibration after exact or approximate search as well as
  with supplied `neighbors`.

* FFT t-EE skips an unnecessary convolution when computing gradients.
  It still evaluates the full repulsive mass when reporting the cost.

* Hybrid t-SNE uses less memory to build Gaussian affinities from supplied
  `neighbors` with integer indices and double distances. It keeps the usual
  sparse probability matrix and calibration diagnostics.

* Hybrid t-SNE accepts `repulsion_reuse = TRUE` in the method list. After
  20 updates it refreshes full repulsion every second update during early
  exaggeration and every third update otherwise. Neighbor forces and scores
  stay current. The default is `FALSE`.

* Set `calibration = "newton"` to accelerate Gaussian or exponential
  perplexity calibration and UMAP smooth k-neighbor distance calibration.
  The default is `"bisection"`.

* Hybrid t-SNE accepts `rebuild_interval = 4` in the method list to refit
  the tree between rebuilds on consecutive tree gradients. The first tree
  gradient after an FFT gradient always rebuilds. The default of 1 rebuilds
  on every tree gradient.

* Ordinary FFT UMAP with `fft_backend = "zufft"` now spreads and gathers its
  nine interpolation weights per point in native code and reuses grid buffers
  between updates. Both UMAP repulsion weightings use the full close-pair
  correction.

* Zufft t-SNE uses the requested workers for interpolation weights and field
  gathers on layouts with at least 49,152 points.

* Zufft t-SNE accepts `fft_normalization = "three-field"` in the method list
  to derive its normalizer from the repulsive fields. The default is
  `"parseval"`. Either normalizer can use the kernel cache.

* For t-SNE with zufft, set `fft_kernel_cache = TRUE` in the method list to
  blend cached kernel spectra on the unrounded particle grid. The default
  uses exact-width Parseval normalization.

* Use `method = "ibumap"` in `smallvis()` for synchronous ibUMAP.
  It accepts feature data, saved neighbors, or a sparse fuzzy graph with
  `inp_kernel = "precomputed"`. Use `fft_backend = "zufft-bilinear"` in the
  method list for bilinear interpolation on half the adaptive grid.
  Set `kernel = "cauchy-odds"` in the same list for Cauchy-odds attraction
  and repulsion. Its default `negative_sample_rate` is 20. The standard
  ibUMAP kernel defaults to 5.
  Both ibUMAP optimizers accept `scale_grad`. For example,
  `opt = list("nag", eta = 1, mu = 0.9, scale_grad = 0.01)` scales the
  direction to RMS 0.01 before the scheduled learning rate and momentum.
* Ordinary UMAP accepts `negative_sample_rate` in the method list for
  degree-weighted repulsion with Python-style kernels. Exact, Barnes-Hut,
  FFT, and mutual-tree evaluation support it. Set `repulsion = "mutual"` for
  cell–cell evaluation with either UMAP force. Set `rebuild_interval = 4`
  to begin a four-update tree rebuild cycle after the first 100 updates.
  Set `refit_after` to change when that cycle begins. The default interval
  of 1 rebuilds the tree on every update.

* Built-in optimizers with a learning rate accept a function of the update number for `eta`.
  Nesterov (`"nag"`) also accepts a function for `mu`. Updates are numbered from 1.
* When you supply `opt`, put all optimizer settings in that list. The top-level learning rate,
  gains and momentum settings apply only when `opt` is omitted.

* `eta = "openTSNE"` sets the t-SNE learning rate to `N / (4 * exaggeration)` and updates it when
  exaggeration changes.
* All built-in gradient-only optimizers accept `scale_grad`. Use a positive number for the target
  root mean square of the gradient, or `TRUE` for unit RMS. For `ndbd`, `TRUE` previously meant
  unit Euclidean norm. To recover that behavior, use `scale_grad = 1 / sqrt(N * k)` with `N`
  observations and `k` embedding dimensions.
* `nag` now uses its momentum coefficient from the first update. For fixed positive momentum this
  gives the long first step at the gradient evaluation point, as in Lambert et al.'s optimizer.
  Use `opt = list("nag", first_step = "short")` for the previous ordinary gradient step.
