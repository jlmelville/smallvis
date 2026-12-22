# Choosing an optimizer

Supply `opt` to
[`smallvis`](https://jlmelville.github.io/smallvis/package/reference/smallvis.md)
as a list starting with the optimizer name, followed by named options.
For example, `list("adam", eta = 0.05)` uses Adam with a fixed learning
rate. Names such as `"nag"` always select the smallvis implementation.

## Details

For built-in gradient-only optimizers with a learning rate, `eta` in
this list can be a number, `"openTSNE"`, or a function of the update
number (starting at 1). The function must return one finite,
non-negative learning rate. For example,
`function(i) if (i <= 100) 1/12 else 1` uses the lower rate for the
first 100 updates.

All built-in gradient-only optimizers accept `scale_grad` in this list.
Its default, `FALSE`, uses the raw gradient. `TRUE` scales the gradient
to unit root mean square (RMS). A positive number gives the target RMS,
e.g., `scale_grad = 0.01` for Lambert et al.'s scaling. The RMS is taken
over all points and embedding dimensions at each update. Scaling
precedes gains, momentum and adaptive moments. A zero gradient stays
zero. Gradient diagnostics and `g2tol` use the raw gradient.

Optimizers and their parameters include:

- `"adagrad"` Adagrad.

  - `eta` Initial learning rate.

  - `eps` Epsilon.

- `"adadelta"` Adadelta.

  - `rho` Momentum-like term.

  - `eps` Epsilon.

- `"rmsprop"` RMSProp.

  - `eta` Initial learning rate.

  - `rho` Momentum-like term.

  - `eps` Epsilon.

- `"dbd"`, `"ndbd"` Delta-bar-delta with classical or Nesterov momentum,
  respectively.

  - `eta` Initial learning rate.

  - `momentum` Momentum before iteration given by `mom_switch_iter`.

  - `final_momentum` Momentum after iteration given by
    `mom_switch_iter`.

  - `mom_switch_iter` Switch from `momentum` to `final_momentum` at this
    iteration.

  - `min_gain` Minimum per-coordinate gain.

  Set these options inside the `opt` list.

- `"adam"` Adam.

  - `eta` Initial learning rate.

  - `beta1` Momentum-like term.

  - `beta2` Momentum-like term for variance decay.

  - `eps` Epsilon.

- `"adamax"` Adamax.

  - `eta` Initial learning rate.

  - `beta1` Momentum-like term.

  - `beta2` Momentum-like term for variance decay.

  - `eps` Epsilon.

- `"nadam"` Adam with Nesterov momentum.

  - `eta` Initial learning rate.

  - `beta1` Momentum-like term.

  - `beta2` Momentum-like term for variance decay.

  - `eps` Epsilon.

- `"steepd"` Steepest descent with fixed step size.

  - `eta` Step size.

- `"nag"` Nesterov momentum evaluated at the current coordinates.

  - `eta` Learning rate.

  - `mu` Momentum coefficient or a function of the update number
    (starting at 1) returning one finite numeric coefficient. For
    example, `function(i) if (i <= 250) 0.9 else 0.995` changes momentum
    on update 251 and retains the accumulated momentum.

  - `first_step` The default, `"long"`, applies the momentum coefficient
    from the start. For fixed momentum \\\mu\\, the first displacement
    is \\1 + \mu\\ times the gradient step, matching the next gradient
    evaluation in lookahead Nesterov with zero initial velocity.
    `"short"` sets the momentum coefficient to zero on the first update,
    giving an ordinary gradient step.

- `"mom"` Classical momentum with fixed step size.

  - `eta` Step size.

  - `mu` Momentum.

Note that the majority of these are intended for use in stochastic
gradient descent for deep learning. For `method = "tsne"`, you probably
are better to stick with the default delta-bar-delta method. For other
methods, one of these methods may provide greater stability.

## Optimizers from mize

Optimization methods from the mize package,
<https://cran.r-project.org/package=mize>, can also be used, with the
same format: provide the name of the optimizer as the first element of
the list, followed by named pairs of arguments. Some possible settings
are:

- `"BFGS"` The Broyden-Fletcher-Goldfarb-Shanno quasi-Newton method.
  Best used with small datasets.

- `"L-BFGS"` The limited-memory BFGS, a good default choice if the
  standard delta-bar-delta optimizer fails to converge.

- `"SPECD"` A non-sparse version of the spectral direction method of
  Vladymyrov and Carreira-Perpinan (2012). Suitable only for methods
  which generate a normalized input affinity matrix (like t-SNE). Due to
  its non-sparse formulation, this is even more time-consuming to use
  than BFGS in its current state.

One line search can evaluate the objective and gradient several times.
When comparing optimizers, check `opt$counts` in the result with
`ret_extra = TRUE`. Use `max_gr` in the optimizer list to limit gradient
evaluations, or `step_tol` to stop on a small step.

Function-based optimizers require a matching objective and gradient. For
UMAP, t-UMAP, LargeVis, and USNE, set method option `gr_eps = 0`; their
default stabilized forces require a gradient-only optimizer. Early and
late exaggeration also require a gradient-only optimizer. Exact t-SNE
with `method = list("tsne", normalize = FALSE)` also requires a
gradient-only optimizer. The reported KL value is a diagnostic for this
configuration because the forces scale attraction independently.
Pseudo-separable t-SNE (`"pstsne"`) requires a gradient-only optimizer
because its approximate forces do not differentiate its reported
objective. Dynamic HSSNE (`"dhssne"`) also requires a gradient-only
optimizer: alpha changes invalidate the objective data retained by
function-based optimizers between steps. Use `"hssne"` for fixed-alpha
line searches. With `gr_eps = 0`, USNE assigns zero force to coincident
pairs only when its fitted kernel exponent `b > 0.5`; otherwise the
kernel is not differentiable at coincidence and an error is reported.

## Examples

``` r
# Start both optimizers from the same coordinates.
X <- as.matrix(iris[1:30, 1:4])
Y <- cbind(sin(1:30), cos(1:30)) / 10
run <- function(opt) {
  smallvis(
    X, perplexity = 5, Y_init = Y, max_iter = 10, opt = opt,
    epoch_callback = FALSE, verbose = FALSE, ret_extra = TRUE
  )
}
adam <- run(list("adam", eta = function(i) 0.05 / sqrt(i)))
lbfgs <- run(list("L-BFGS", max_gr = 30))
c(adam = sum(adam$costs), lbfgs = sum(lbfgs$costs))
#>      adam     lbfgs 
#> 1.4731214 0.6691538 
lbfgs$opt$counts
#> $fn
#> [1] 13
#> 
#> $gr
#> [1] 13
#> 
#> $hs
#> [1] 0
#> 
#> $hi
#> [1] 0
#> 
```
