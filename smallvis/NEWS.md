# smallvis 0.0.2.9001

* Zufft t-SNE uses the requested workers for interpolation weights and field
  gathers on layouts with at least 49,152 points.

* `ibumap()` accepts `n_threads` for scheduled attraction and both zufft FFT
  modes. It uses one worker by default.

* Zufft t-SNE accepts `fft_normalization = "three-field"` in the method list
  to derive its normalizer from the repulsive fields. The default is
  `"parseval"`. Either normalizer can use the rounded kernel cache.

* For t-SNE with zufft, set `fft_kernel_cache = TRUE` in the method list to
  reuse kernel spectra across updates on a rounded grid. The default uses
  unrounded Parseval normalization. Rounding can change the final embedding.

* `ibumap()` embeds a supplied fuzzy graph from fixed coordinates with the CPU ibUMAP optimizer.
  Use `fft_backend = "zufft-bilinear"` for bilinear interpolation on half the adaptive
  number of boxes per axis. The default uses single-bin interpolation.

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
