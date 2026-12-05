# Changelog

## smallvis 0.0.2.9001

- `eta = "openTSNE"` sets the t-SNE learning rate to
  `N / (4 * exaggeration)` and updates it when exaggeration changes.
- All built-in gradient-only optimizers accept `scale_grad`. Use a
  positive number for the target root mean square of the gradient, or
  `TRUE` for unit RMS. For `ndbd`, `TRUE` previously meant unit
  Euclidean norm. To recover that behavior, use
  `scale_grad = 1 / sqrt(N * k)` with `N` observations and `k` embedding
  dimensions.
- `nag` now uses its momentum coefficient from the first update. For
  fixed positive momentum this gives the long first step at the gradient
  evaluation point, as in Lambert et al.’s optimizer. Use
  `opt = list("nag", first_step = "short")` for the previous ordinary
  gradient step.
