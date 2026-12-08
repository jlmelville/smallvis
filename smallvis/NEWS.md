# smallvis 0.0.2.9001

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
