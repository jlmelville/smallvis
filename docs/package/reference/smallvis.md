# Dimensionality Reduction via Neighbor Embedding

Carry out dimensionality reduction of a (small) dataset using one of a
variety of neighbor embedding methods.

Choose the objective with `method` and the optimizer with `opt`. For
example, `method = list("tsne", repulsion = "fft")` changes how t-SNE
computes repulsion. The default is an all-pairs calculation.

|               |                                         |
|---------------|-----------------------------------------|
| **Repulsion** | **Calculation for t-SNE**               |
| `"exact"`     | All pairs                               |
| `"bh"`        | Barnes-Hut tree                         |
| `"fft"`       | Interpolation on a grid                 |
| `"mutual"`    | Pairs of tree cells                     |
| `"hybrid"`    | FFT or mutual tree, chosen by grid size |

The four approximations use two output dimensions. They also change the
default input kernel. To compare them on the same neighbors and starting
coordinates, see the example in
[`smallvis_repulsion`](https://jlmelville.github.io/smallvis/package/reference/smallvis_repulsion.md).
That topic lists supported methods, memory limits and reuse options.

See
[`smallvis_methods`](https://jlmelville.github.io/smallvis/package/reference/smallvis_methods.md)
for method options and a custom objective with a gradient check. See
[`smallvis_optimizers`](https://jlmelville.github.io/smallvis/package/reference/smallvis_optimizers.md)
for learning rate schedules and optimizers from mize.

## Usage

``` r
smallvis(
  X,
  k = 2,
  scale = "absmax",
  Y_init = "rand",
  Y_init_sdev = NULL,
  perplexity = 30,
  max_iter = 1000,
  pca = FALSE,
  initial_dims = 50,
  method = "tsne",
  epoch_callback = TRUE,
  epoch = max(1, base::round(max_iter/10)),
  min_cost = 0,
  tol = 1e-07,
  g2tol = NULL,
  momentum = 0.5,
  final_momentum = 0.8,
  mom_switch_iter = stop_lying_iter + 150,
  eta = 500,
  min_gain = 0.01,
  opt = list("dbd"),
  exaggeration_factor = 1,
  stop_lying_iter = max(1, floor(max_iter/10)),
  late_exaggeration_factor = 1,
  start_late_lying_iter = max_iter - max(1, floor(max_iter/10)),
  iter0_cost = FALSE,
  ee_mon_epoch = NULL,
  ee_mon_wait = 15,
  ee_mon_buffer = 2,
  tol_wait = 15,
  ret_extra = FALSE,
  n_threads = 0,
  use_cpp = FALSE,
  bh = FALSE,
  theta = 0.5,
  eps = .Machine$double.eps,
  inp_kernel = NULL,
  nn = NULL,
  verbose = TRUE,
  neighbors = NULL,
  calibration = c("bisection", "newton")
)
```

## Arguments

- X:

  Input coordinates or distances. Numeric values must be finite.

- k:

  Number of output dimensions for the embedding. Barnes-Hut and FFT
  repulsion require `k = 2`.

- scale:

  If `TRUE`, scale each column to zero mean and unit variance.
  Alternatively, you may specify one of the following strings:
  `"range"`, which range scales the matrix elements between 0 and 1;
  `"absmax"`, here the columns are mean centered and then the elements
  divided by absolute maximum value; `"scale"` does the same as using
  `TRUE`. To use the input data as-is, use `FALSE`, `NULL` or `"none"`.
  Normalizing an all-constant input produces an informative error.

- Y_init:

  How to initialize the output coordinates. See the 'Output
  initialization' section.

- Y_init_sdev:

  If non-`NULL`, scales each dimension of the initialized coordinates
  (including any user-supplied matrix) to this standard deviation. Each
  dimension must have nonzero variance before rescaling. See 'Output
  initialization' section.

- perplexity:

  The target perplexity for parameterizing the input probabilities. For
  method `"umap"`, controls the neighborhood size for parameterizing the
  smoothed k-nearest neighbor distances. With this kernel, values must
  be between 2 and the number of observations. One slot is reserved for
  self: the directed graph uses `floor(perplexity) - 1` non-self
  neighbors before symmetrization. A fractional value retains its
  continuous calibration target. See also the 'Intrinsic dimensionality
  perplexity' and 'Multiscale perplexities' sections. Gaussian
  calibration requires each target to be finite and between 1 and the
  number of observations minus 1. Failed native calibrations use
  fallback affinities and report their count in a warning.

- max_iter:

  Maximum number of iterations, a nonnegative integer. Use zero to
  return the initial coordinates without optimizing.

- pca:

  If `TRUE`, apply PCA to reduce the dimensionality of `X` before any
  perplexity calibration, but after apply any scaling and filtering. The
  number of principal components to keep is specified by `initial_dims`.
  You may alternatively set this value to `"whiten"`, in which case `X`
  is also whitened, i.e. the principal components are scaled by the
  inverse of the square root of the equivalent eigenvalues, so that the
  variance of component is 1.

- initial_dims:

  If carrying out PCA or whitening, the number of principal components
  to keep. PCA runs when this is no greater than
  `min(nrow(X) - 1, ncol(X))` after scaling and filtering. Otherwise
  input preprocessing is skipped.

- method:

  A neighbor embedding method. See
  [`smallvis_methods`](https://jlmelville.github.io/smallvis/package/reference/smallvis_methods.md)
  for options. A string or a list starting with that string uses the
  same constructor and shared controls. Named options in the list
  override the corresponding top-level values. Built-in methods warn
  once per call if the selected constructor does not accept an
  explicitly supplied, non-`NULL` `inp_kernel`, `nn` or `theta`. Invalid
  combinations can still be errors. Constructor-specific defaults apply
  to other method options. A custom constructor function receives
  perplexity and any explicitly supplied shared controls present in its
  formals.

- epoch_callback:

  Function to call after each epoch. See the "Visualization callback"
  section. By default the current set of coordinates will be plotted.
  Set to `FALSE` or `NULL` to turn this off.

- epoch:

  After every `epoch` number of steps, calculates and displays the cost
  value and calls `epoch_callback`, if supplied.

- min_cost:

  If the cost falls below this value, the optimization will stop early.

- tol:

  If the relative tolerance, averaged over the number of iterations
  between successive cost values calculations, falls below this value,
  the optimization will stop early. If there is another stage in the
  optimization to come then the next stage begins immediately.
  Otherwise, the optimization finishes. For `tol_wait` iterations after
  early exaggeration finished, early stopping will not occur.

- g2tol:

  If the 2-norm (i.e the magnitude) of the gradient vector falls below
  this value, stop early. This is off by default and the `tol` parameter
  is probably more reliable, but for some combinations of parameters,
  you may see the cost value plateauing and apparently the tolerance
  value falling below `tol` but termination not occurring: this means
  that the cost function is very slightly increasing. This is probably a
  numerical precision issue rather than divergence occuring, so in this
  case, use the gradient norm to stop early.

- momentum:

  Initial momentum for the default delta-bar-delta optimizer.

- final_momentum:

  Momentum after the switch. Starting late exaggeration leaves the
  current momentum unchanged.

- mom_switch_iter:

  The default delta-bar-delta optimizer changes to `final_momentum`
  after this update. If early exaggeration ends ahead of schedule, the
  delay between the two switches stays the same. For example, with
  `stop_lying_iter = 100` and `mom_switch_iter = 250`, a stopping
  criterion met at update 50 ends exaggeration after update 51. Momentum
  changes after update 201, 150 updates later. A switch specified in the
  `opt` list stays fixed.

- eta:

  Learning rate for delta-bar-delta. A positive number gives a fixed
  rate. `"optsne"` fixes it at the number of observations divided by
  `exaggeration_factor`. `"openTSNE"` uses \\N/(4\alpha)\\, where \\N\\
  is the number of observations and \\\alpha\\ is the current
  exaggeration factor (1 outside exaggeration). The 4 accounts for the
  factor of 4 in the smallvis t-SNE gradient.

- min_gain:

  Minimum per-coordinate gain for delta-bar-delta.

- opt:

  Optional optimizer specification. Optimizer names are
  case-insensitive. Built-in names such as `"nag"` and `"dbd"` always
  select the smallvis implementation. When omitted, delta-bar-delta uses
  the top-level `eta`, `momentum`, `final_momentum`, `mom_switch_iter`
  and `min_gain`. When supplying `opt`, set optimizer parameters in the
  list, including for `"dbd"`. Omitted list entries use that optimizer's
  defaults. See
  [`smallvis_optimizers`](https://jlmelville.github.io/smallvis/package/reference/smallvis_optimizers.md).

- exaggeration_factor:

  Numerical value to multiply input probabilities by during early
  exaggeration. Values from 4 to 12 are common for random starts.
  Methods without an exaggeration function, including metric MDS and
  Elastic Embedding, require both exaggeration factors to be 1.

- stop_lying_iter:

  Iteration at which early exaggeration is turned off.

- late_exaggeration_factor:

  Numerical value to multiply input probabilities by, during the late
  exaggeration phase (Linderman and co-workers, 2017). Smaller values
  than used with `exaggeration_factor` seem better here (e.g. around
  1.5-2).

- start_late_lying_iter:

  Apply `late_exaggeration_factor` after this update. With
  `max_iter = 1000` and `start_late_lying_iter = 900`, the last 100
  updates use late exaggeration. If the main stage meets a stopping
  criterion earlier, the switch moves to the end of the next update and
  the budget for late exaggeration stays at 100 updates.

- iter0_cost:

  If `TRUE` and the method has an objective, calculate the initial cost
  when logging progress (`verbose = TRUE`) or returning extra results
  (`ret_extra`).

- ee_mon_epoch:

  If non-`NULL`, then this is the number of iterations between epochs
  during early exaggeration, and which overrides the value provided by
  `epoch`. In this mode, the early exaggeration monitoring of the
  average relative rate of change in the cost as used in the opt-SNE
  method (Belkina and co-workers, 2018) is used and the `tol` parameter
  is ignored.

- ee_mon_wait:

  If `ee_mon_epoch` is non-`NULL`, then wait this number of iterations
  before monitoring the relative rate of change of the cost function
  during early exaggeration.

- ee_mon_buffer:

  If `ee_mon_epoch` is non-`NULL`, then ignore this number of occurences
  of the relative rate of change of the cost function decreasing, which
  would otherwise signal termination of the early exaggeration stage.
  This is to prevent erroneous termination of early exaggeration under
  conditions when the cost can fluctuate noisily.

- tol_wait:

  Wait this number of iterations during standard optimization (i.e.
  after early exaggeration, if any), before applying the relative
  tolerance early stopping criterion controlled by `tol`.

- ret_extra:

  If `TRUE`, return value is a list containing additional values
  associated with the embedding; otherwise just the output coordinates.
  You may also provide a vector of names of potentially large or
  expensive-to-calculate values to return, which will be returned in
  addition to those value which are returned when this value is `TRUE`.
  See the `Value` section for details.

- n_threads:

  Nonnegative integer number of worker threads. Default is 0, which
  means no multi-threading. Mainly affects the calculation of things
  like distance matrices and perplexity calibration if you set
  `use_cpp = TRUE`. The thread count also applies to neighbor search,
  Barnes-Hut forces, and FFT sparse edge calculations.

- use_cpp:

  If `TRUE` use multi-threaded C++ code for some calculations. Default
  is `FALSE`. This won't speed up all steps and you will want to use
  this in conjunction with `n_threads`. The specialized gradient and
  Student-weight kernels require two output dimensions. Other dimensions
  use the general R calculations for those steps.

- bh:

  If `TRUE`, approximate repulsive interactions with Barnes-Hut (van der
  Maaten, 2014). Available for `"tsne"`, `"ssne"`, `"hssne"`,
  `"dhssne"`, `"snerv"`, `"rklsne"`, `"tee"`, `"largevis"`, `"umap"`,
  `"tumap"`, `"jssne"`, `"hlsne"`, and `"chsne"` in two dimensions.
  SSNE, HSSNE, dynamic HSSNE, SNeRV, reverse-KL SNE, TEE, LargeVis,
  t-UMAP, Jensen-Shannon SNE, Hellinger SNE, and chi-squared SNE use
  `inp_kernel = "nngaussian"` by default and also accept `"knn"`. For
  UMAP, the input kernel is `"skd"` (smooth kNN affinities). t-UMAP also
  accepts `"skd"`. These modes use approximate neighbor search by
  default. Use `nn = "exact"` for exact neighbor lookup.

- theta:

  Tree opening threshold. The default is `0.5` for Barnes-Hut and
  mutual-tree UMAP, and `0.35` for other mutual trees. Smaller values
  open more cells. Zero evaluates the repulsive sum exactly for the
  chosen input affinities. Set this directly or in the `method` list.

- eps:

  Set epsilon for avoiding division-by-zero errors. Default is
  `.Machine$double.eps`, but if you see inconsistent convergence results
  with optimizer that should be reducing the cost each iteration, then
  try setting this to a larger value, e.g. between `1e-3 - 1e-9`. For
  Barnes-Hut, mutual-tree, hybrid, and FFT t-SNE, epsilon is added to
  the sum of non-self Student weights in both the cost and gradient. The
  Barnes-Hut tree uses only the coordinates. When floating-point
  precision limits subdivision, a terminal leaf stores distinct
  coordinates as separate groups. Barnes-Hut SSNE uses unfloored
  Gaussian output affinities and ignores `eps`. Barnes-Hut and FFT SNeRV
  and reverse-KL SNE use a positive `eps` to floor the input affinities
  and leave the output affinities unfloored. Barnes-Hut UMAP and t-UMAP
  and all three approximate Jensen-Shannon SNE methods require a
  positive epsilon.

- inp_kernel:

  UMAP and ibUMAP accept `"precomputed"` for a sparse fuzzy membership
  graph (see
  [`smallvis_repulsion`](https://jlmelville.github.io/smallvis/package/reference/smallvis_repulsion.md)).
  For t-SNE-like methods, determines how the input similarities are
  calculated. Possible values are:

  - `"gaussian"` Gaussian kernel using the target `perplexity`.

  - `"nngaussian"` Gaussian kernel using the target `perplexity` but
    similarities beyond the nearest neighbors of each observation are
    set to zero. The number of nearest neighbors is three times the
    `perplexity`, rounded down.

  - `"knn"` Give each of the `perplexity` nearest neighbors equal weight
    before symmetrization.

  - `"skd"` Smooth nearest neighbor distances as in UMAP.

  - `"exp"` Use distances in place of squared distances in the
    exponential kernel.

  - `"sigma"` Use `perplexity` as a fixed bandwidth.

- nn:

  Method for finding neighbors for t-SNE and Barnes-Hut neighbor input
  kernels. Possible values are:

  - `"exact"` Exact nearest neighbors.

  - `"approximate"` Approximate nearest neighbors.

  Approximate nearest neighbors are faster for large datasets and
  usually the small loss in accuracy is not a problem. The default is
  `NULL`, where each method gets to choose the best method for its
  needs. Precomputed distance inputs use exact neighbor lookup.

- verbose:

  If `TRUE`, log progress messages to the console.

- neighbors:

  Optional list of precomputed nearest neighbors for methods using the
  `"knn"`, `"nngaussian"`, or `"skd"` input kernel. Supply equally sized
  matrices `idx` (one-based row indices) and `dist` (finite,
  nonnegative, unsquared distances). Match the row order of `X` and list
  non-self neighbors in distance order, with no duplicate indices. A
  self entry is optional and is skipped. Leave `nn` unset. Supply a
  single numeric perplexity (a whole number for `"knn"`). Each row needs
  `perplexity` non-self neighbors for `"knn"`, or
  `floor(3 * perplexity)` for `"nngaussian"`, capped at the number of
  other observations. For `"skd"`, the neighborhood size includes self,
  so each row needs `floor(perplexity) - 1` non-self neighbors. The
  supplied graph defines the input affinities regardless of scaling or
  PCA.

- calibration:

  Search used to fit input perplexities and UMAP smooth k-neighbor
  distances. The default, `"bisection"`, reproduces the original search.
  `"newton"` uses derivative-based steps with a bisection safeguard and
  the same accuracy target. Slight differences in affinity weights can
  lead to different embedding trajectories.

## Value

If `ret_extra` is `FALSE`, the embedded output coordinates as a matrix.
Otherwise, a list with the following items:

- `Y` Matrix containing the embedded output coordinates.

- `N` Number of objects.

- `origD` Dimensionality of the input data.

- `scale` Scaling applied to input data, as specified by the `scale`
  parameter.

- `Y_init` Initialization type of the output coordinates, as specified
  by the `Y_init` parameter, or if a matrix was used, this will contain
  the string `"matrix"`.

- `iter` Number of iterations the optimization carried out.

- `time_secs` Time taken for the embedding, in seconds.

- `perplexity` Target perplexity of the input probabilities, as
  specified by the `perplexity` parameter.

- `costs` Contributions to the objective evaluated at the returned
  coordinates, after removing exaggeration. Their sum is the final
  objective. ASNE and its bandwidth variants report one conditional KL
  divergence per row. Other dense methods generally group pairwise terms
  by column. Barnes-Hut and FFT methods return a single scalar
  objective.

- `itercosts` Objective values recorded at epochs. This history can be
  empty if an optimizer stops before the first epoch. Values recorded
  during exaggeration need not match the final unexaggerated objective.

- `opt` List containing optimization parameters. For the default
  delta-bar-delta method, `mom_switch_iter`, `momentum`,
  `final_momentum` and `eta`. Otherwise, the contents of the `opt`
  parameter argument.

- `exaggeration_factor` Multiplier of the input probabilities during the
  early exaggeration phase.

- `stop_lying_iter` Iteration at which early exaggeration is stopped,
  including any adjustment for early stopping.

- `late_exaggeration_factor` Multiplier of the input probabilities
  during the late exaggeration phase.

- `start_late_lying_iter` Iteration at which late exaggeration is
  applied, if the optimization reached that stage.

- `pca_dims` If PCA was carried out to reduce the initial dimensionality
  of the input, the number of components retained, as specified by the
  `initial_dims` parameter.

- `whiten_dims` If PCA whitening was carried out to reduce the
  dimensionality of the input, the number of components retained, as
  specified by the `initial_dims` parameter.

- `G2norm` The 2-norm of the gradient on the final iteration. A rough
  measure of convergence.

Additionally, if you set `ret_extra` to a vector of names, these will be
returned in addition to the values given above. The available optional
values are:

- `X` The input data, after filtering and scaling.

- `P` The input probabilities.

- `Q` The output probabilities.

- `DX` Input distance matrix. The same as `X` when the input data is
  already a distance matrix.

- `DY` Output coordinate distance matrix.

- `termination_reason` A single string explaining why the fit ended.
  Possible values are `"initialization_only"` when no iterations ran,
  `"max_iter"` for the iteration limit, `"min_cost"` for the objective
  cutoff, `"tol"` for relative objective tolerance, `"g2tol"` for
  gradient norm tolerance, and `"optimizer"` when the optimizer reported
  termination. When multiple epoch criteria end the fit, the first of
  `"min_cost"`, `"tol"`, and `"g2tol"` applies. A criterion that only
  advances to another optimization stage does not set the termination
  reason.

The following additional optional values are available only if the
SNE-style perplexity calibration was used as part of the embedding
method:

- `perplexity_fallback_rows` Sorted one-based row indices in the
  original input whose calibration used fallback affinities. An empty
  integer vector means calibration ran and no row fell back. Multiscale
  calibration reports the union across scales. Intrinsic dimensionality
  perplexity selection reports rows from the selected calibration. The
  field is omitted for kernels that do not run SNE-style perplexity
  calibration.

- `V` Input affinities (un-normalized weights used to generate `P`).

- `beta` Gaussian kernel precisions. For the bandwidth \\\sigma\\
  reported during calibration, \\\beta = 1 / \sigma^2\\.

- `dint` Intrinsic dimensionalities associated with the input
  affinities. Only available if the gaussian kernel was used.

- `adegin` In-degree (column sums) from the un-normalized,
  un-symmetrized affinity matrix.

- `adegout` Out-degree (row sums) from the un-normalized, un-symmetrized
  affinity matrix.

- `adegc` Degree centrality (average of in-degree and out-degree) from
  the un-normalized, un-symmetrized affinity matrix.

- `pdeg` Degree values from the probability matrix. This is always the
  column sums of the P matrix: For row-normalized P matrices, rows sum
  to one, so aren't informative and for symmetrized P matrices, the
  column sum and row sums are identical.

## Output initialization

For initializing the output coordinates, set the `Y_init` parameter to
one of the following:

- A matrix: which must have dimensions `n` by `k`, where `n` is the
  number of rows in `X`.

- `"rand"`: initialize from a Gaussian distribution with mean 0 and
  standard deviation 1e-4, the default used by t-SNE. The standard
  deviation can be controlled with `Y_init_sdev` (see below).

- `"pca"`: use the first `k` scores of the PCA: columns are centered,
  but no scaling beyond that which is applied by the `scale` parameter
  is carried out.

- `"spca"`: uses the PCA scores and then scales each score to a standard
  deviation of 1e-4, similar to the method advocated by Kobak and
  Berens, 2018. The standard deviation can be controlled with
  `Y_init_sdev` (see below).

- `"laplacian"`: initialize from Laplacian Eigenmap (Belkin and Niyogi,
  2002). The affinity matrix used as input is the result of the
  perplexity or smoothed k-nearest neighbor distance calibration. Either
  normalized or un-normalized input data will be used, with
  un-normalized values used if both are available (although this
  shouldn't make a difference). This initialization method cannot be
  used if the chosen embedding `method` does not calculate a suitable
  input matrix. If the input matrix is present but isn't symmetric (e.g.
  `method` choices such as `"jse"`, `"nerv"` and `"asne"`) then the
  initialization will proceed, but the results may not be reliable. If
  the [RSpectra](https://cran.r-project.org/package=RSpectra) package is
  available, this will be used, otherwise the
  [`eigen`](https://rdrr.io/r/base/eigen.html) function is used, which
  is much slower. Using RSpectra is highly recommended.

- `"normlaplacian"`: initialize from the eigenvectors of the normalized
  Laplacian. This is a similar procedure to using Laplacian Eigenmaps,
  but with a slightly different Laplacian and is the same initialization
  procedure as carried out by UMAP (as of version 0.2.1). The same
  limitations apply as for `Y_init = "laplacian"`, including the
  recommendation to install the RSpectra package.

As spectral methods, using `"laplacian"` or `"normlaplacian"` is similar
to turning off the repulsive interactions in many cost functions related
to t-SNE (see Carreira-Perpinan, 2010, and Linderman and Steinerberger,
2017): it may therefore unnecessary to use the `exaggeration_factor`
setting.

The `Y_init_sdev` parameter, if provided, will scale the input
coordinates such that the standard deviation of each dimension is the
provided value. The default is to do no scaling, except for
`Y_init = "spca"` and `Y_init = "rand"` where a scaling to a standard
deviation of `1e-4` is used, as in t-SNE initialization.
`Y_init = "spca"` is effectively an alias for
`Y_init = "pca", Y_init_sdev = 1e-4`.

Depending on the embedding method, a particular initialization method
may result in initial coordinates with too small or large inter-point
distances, which can result in too large or small gradients,
respectively. In turn this will lead to difficulties in optimization.
Shrinking the initial embedding by rescaling can help under these
circumstances. `Y_init= "spca"` is a good default place to start.

## Visualization callback

With `epoch_callback = TRUE`, smallvis plots the coordinates using
vizier if installed and base R graphics otherwise. The plotter is chosen
once per call, including across repeats or perplexity steps. For vizier
plots, run `pak::pak("jlmelville/vizier")`.

A custom `epoch_callback` takes one to five arguments. It receives, in
order, the coordinates `Y`, iteration number, cost, method object and
optimizer. Only the first argument is required. A trailing `...` counts
as one argument, so `function(Y, ...)` receives the coordinates and
iteration number. The return value is ignored.

At iteration zero the cost is `NA` unless `iter0_cost` is enabled and
the initial cost is computed. Methods without an objective report `NA`
throughout. Explicitly set `epoch_callback` to `NULL` or `FALSE` to turn
this off.

## Intrinsic dimensionality perplexity

Instead of using a numeric value for the `perplexity` argument, you may
also set this argument to `"idp"` (Intrinsic Dimensionality Perplexity),
and the perplexity associated with the estimate of the intrinsic
dimensionality of the dataset will be used. This method is only
available for methods that use the Gaussian input kernel. To find the
IDP, candidate values of perplexities in increasing powers of 2 up to
128 are used by default. To use a custom set of perplexities, provide a
list to the `perplexity` argument, with the first item being `"idp"` and
the second item being a vector of perplexities, e.g.
`perplexity = "idp"` for default behavior or
`perplexity = list("idp", c(10, 20, 30))` to use the perplexity out of
10, 20, 30 that estimates the intrinsic dimensionality the best.
Perplexities are evaluated in the order provided, and the search will
terminate early if the estimate of intrinsic dimensionality is judged to
be getting worse. It is recommended to provide the candidate
perplexities in increasing order. For more details on IDP, see
<https://jlmelville.github.io/smallvis/package/articles/idp.html>.

## Multiscale perplexities

Another technique to combine multiple perplexities is to use the
multiscale approach given by de Bodt and co-workers (2018). As with IDP,
a series of candidate perplexities are used, but all the affinity
matrices are used to create an average matrix which is used as the final
probability matrix. To use this method, set `perplexity = "multiscale"`.
Default and custom list of perplexities to use can be provided in the
same way as with IDP. Weighted t-SNE and SSNE use degree centralities of
the averaged probability matrix. The unnormalized t-SNE variants
`"tsneu"` and `"pstsne"` use its symmetric affinities scaled by the
number of observations.

A multiscale mixture has no single calibrated input bandwidth. The
methods `"btsne"`, `"bssne"`, `"basne"`, and `"btasne"` therefore
require an explicit method option `beta` with multiscale perplexities.
Method `"bnerv"` requires automatic bandwidth transfer and does not
support multiscale perplexities.

Note that previous work by this group described a slightly more complex
approach where the number of individual perplexity results are
introduced into the average sequentially over the course of the
optimization, and the output probabilities are also generated by an
averaging. Although also referred to as "multiscale", these variations
are not implemented. Also, extra data associated with a specific
perplexity (e.g. input bandwidths, raw affinity degree centralities,
intrinsic dimensionality) will not be returned. Degree centrality of the
averaged P matrix is available as `"pdeg"`.

## References

Linderman, G. C., Rachh, M., Hoskins, J. G., Steinerberger, S., &
Kluger, Y. (2019). Fast interpolation-based t-SNE for improved
visualization of single-cell RNA-seq data. *Nature Methods*, 16,
243–245.
[doi:10.1038/s41592-018-0308-4](https://doi.org/10.1038/s41592-018-0308-4)

Belkin, M., & Niyogi, P. (2002). Laplacian eigenmaps and spectral
techniques for embedding and clustering. In *Advances in neural
information processing systems* (pp. 585-591).
<http://papers.nips.cc/paper/1961-laplacian-eigenmaps-and-spectral-techniques-for-embedding-and-clustering.pdf>

Belkina, A. C., Ciccolella, C. O., Anno, R., Spidlen, J., Halpert, R., &
Snyder-Cappione, J. (2018). Automated optimal parameters for
T-distributed stochastic neighbor embedding improve visualization and
allow analysis of large datasets. *bioRxiv*, 451690.
<https://www.biorxiv.org/content/10.1101/451690v2.abstract>

De Bodt, C., Mulders, D., Verleysen, M., & Lee, J. A. (2018).
Perplexity-free t-SNE and twice Student tt-SNE. In *European Symposium
on Artificial Neural Networks, Computational Intelligence and Machine
Learning (ESANN 2018)* (pp. 123-128).
<http://hdl.handle.net/2078.1/200844>

Borg, I., & Groenen, P. J. (2005). *Modern multidimensional scaling:
Theory and applications.* Springer Science & Business Media.

Carreira-Perpinan, M. A. (2010, June). The Elastic Embedding Algorithm
for Dimensionality Reduction. In *Proceedings of the 27th International
Conference on Machine Learning (ICML-10)* (pp. 167-174).

Cook, J., Sutskever, I., Mnih, A., & Hinton, G. E. (2007). Visualizing
similarity data with a mixture of maps. In *International Conference on
Artificial Intelligence and Statistics* (pp. 67-74).

Hinton, G. E., & Roweis, S. T. (2002). Stochastic neighbor embedding. In
*Advances in neural information processing systems* (pp. 833-840).

Im, D. J., Verma, N., & Branson, K. (2018). Stochastic Neighbor
Embedding under f-divergences. *arXiv preprint* *arXiv*:1811.01247.
<https://arxiv.org/abs/1811.01247>

Kobak, D., & Berens, P. (2018). The art of using t-SNE for single-cell
transcriptomics. *bioRxiv*, 453449. <https://doi.org/10.1101/453449>

Lee, J. A., Renard, E., Bernard, G., Dupont, P., & Verleysen, M. (2013).
Type 1 and 2 mixtures of Kullback-Leibler divergences as cost functions
in dimensionality reduction based on similarity preservation.
*Neurocomputing*, *112*, 92-108.

Linderman, G. C., & Steinerberger, S. (2017). Clustering with t-SNE,
provably. *arXiv preprint* *arXiv*:1706.02582.
<https://arxiv.org/abs/1706.02582>

Linderman, G. C., Rachh, M., Hoskins, J. G., Steinerberger, S., &
Kluger, Y. (2017). Efficient Algorithms for t-distributed Stochastic
Neighborhood Embedding. *arXiv preprint* *arXiv*:1712.09005.
<https://arxiv.org/abs/1712.09005>

McInnes, L., & Healey, J. (2018). UMAP: Uniform Manifold Approximation
and Projection for Dimension Reduction *arXiv preprint*
*arXiv*:1802.03426. <https://arxiv.org/abs/1802.03426>

Narayan, K. S., Punjani, A., & Abbeel, P. (2015, June). Alpha-Beta
Divergences Discover Micro and Macro Structures in Data. In *Proceedings
of the 32nd International Conference on Machine Learning (ICML-14)* (pp
796-804).
[http://proceedings.mlr.press/v37/narayan15.html](http://proceedings.mlr.press/v37/narayan15.md)

Schubert, E., & Gertz, M. (2017, October). Intrinsic t-stochastic
neighbor embedding for visualization and outlier detection. In
*International Conference on Similarity Search and Applications* (pp.
188-203). Springer, Cham. <https://doi.org/10.1007/978-3-319-68474-1_13>

Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016, April). Visualizing
large-scale and high-dimensional data. In *Proceedings of the 25th
International Conference on World Wide Web* (pp. 287-297). International
World Wide Web Conferences Steering Committee.
<https://arxiv.org/abs/1602.00370>

Tenenbaum, J. B., De Silva, V., & Langford, J. C. (2000). A global
geometric framework for nonlinear dimensionality reduction. *Science*,
*290*(5500), 2319-2323.
<https://dx.doi.org/10.1126/science.290.5500.2319>

Van der Maaten, L., & Hinton, G. (2008). Visualizing data using t-SNE.
*Journal of Machine Learning Research*, *9* (2579-2605).
[http://www.jmlr.org/papers/v9/vandermaaten08a.html](http://www.jmlr.org/papers/v9/vandermaaten08a.md)

Van der Maaten, L. (2014). Accelerating t-SNE using tree-based
algorithms. *Journal of Machine Learning Research*, *15*(1) (3221-3245).
<https://jmlr.org/papers/v15/vandermaaten14a.html>

Venna, J., Peltonen, J., Nybo, K., Aidos, H., & Kaski, S. (2010).
Information retrieval perspective to nonlinear dimensionality reduction
for data visualization. *Journal of Machine Learning Research*, *11*,
451-490.

Vladymyrov, M., & Carreira-Perpinan, M. A. (2012). Partial-Hessian
Strategies for Fast Learning of Nonlinear Embeddings. In *Proceedings of
the 29th International Conference on Machine Learning (ICML-12)* (pp.
345-352).

Yang, Z., King, I., Xu, Z., & Oja, E. (2009). Heavy-tailed symmetric
stochastic neighbor embedding. In *Advances in neural information
processing systems* (pp. 2169-2177).

Yang, Z., Peltonen, J., & Kaski, S. (2014). Optimization equivalence of
divergences improves neighbor embedding. In *Proceedings of the 31st
International Conference on Machine Learning (ICML-14)* (pp. 460-468).

Yang, Z., Peltonen, J., & Kaski, S. (2015). Majorization-Minimization
for Manifold Embedding. In *Proceedings of the 18th International
Conference on Artificial Intelligence and Statistics (AISTATS 2015)*
(pp. 1088-1097).

Zhou, Y., & Sharpee, T. (2018). Using global t-SNE to preserve
inter-cluster data structure. *bioRxiv*, 331611.
<https://doi.org/10.1101/331611>

## Examples

``` r
embedding <- smallvis(
  iris, Y_init = "spca", perplexity = 30, max_iter = 250,
  epoch_callback = FALSE, n_threads = 1, verbose = FALSE
)
plot(embedding, col = as.integer(iris$Species), pch = 19)


if (FALSE) { # \dontrun{

# tsne is the default. verbose = TRUE logs progress to console
# Plots progress with vizier if installed, or with base R graphics.
tsne_iris <- smallvis(iris, perplexity = 50, verbose = TRUE)

# Can use a custom epoch_callback for visualization
colors = grDevices::rainbow(length(unique(iris$Species)))
names(colors) = unique(iris$Species)
ecb = function(x, y) {
  plot(x, t = 'n')
  text(x, labels = iris$Species, col = colors[iris$Species])
}
tsne_iris <- smallvis(iris, epoch_callback = ecb, perplexity = 50, verbose = TRUE)

# To turn off visualization entirely:
tsne_iris <- smallvis(iris, epoch_callback = FALSE, perplexity = 50, verbose = TRUE)

# Try the LargeVis cost function, using its default parameters:
largevis_iris <- smallvis(iris, method = "largevis", epoch_callback = ecb,
                          perplexity = 50, verbose = TRUE)

# Use a list with the method parameter for more control over LargeVis
largevis_iris <- smallvis(iris, method = list("largevis", gamma = 1),
                          epoch_callback = ecb, perplexity = 50, verbose = TRUE)

# Use the UMAP cost function and input weights (perplexity here refers to the
# smoothed number of nearest neighbors)
umap_iris <- smallvis(iris, method = "umap", eta = 0.1,
                      epoch_callback = ecb, perplexity = 50, verbose = TRUE)

# Can also control extra UMAP parameters via a list
umap_iris <- smallvis(iris, method = list("umap", gr_eps = 0.01), eta = 0.01,
                      epoch_callback = ecb, perplexity = 50, verbose = TRUE)

# Make embedding deterministic by initializing with scaled PCA scores
tsne_iris_spca <- smallvis(iris, epoch_callback = ecb, perplexity = 50, Y_init = "spca",
                           exaggeration_factor = 4)

# Or use Laplacian Eigenmap for initialization (no exaggeration needed)
tsne_iris_lap <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
                          Y_init = "laplacian")

# Return extra details about the embedding
tsne_iris_extra <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
                            Y_init = "spca", ret_extra = TRUE)

# Return even more details (which can be slow to calculate or take up a lot of memory)
tsne_iris_xextra <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
                             Y_init = "spca", ret_extra = c("P", "Q", "X", "DX", "DY"))

# Reduce initial dimensionality to 3 via PCA
# (But you would normally do this with a much larger dataset)
tsne_iris_pca <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
                          pca = TRUE, initial_dims = 3)

# Or use PCA whitening, so all columns of X have variance = 1
tsne_iris_whiten <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
                             pca = "whiten", initial_dims = 3)

# Classical momentum optimization instead of delta-bar-delta
umap_iris_mom <- smallvis(iris, scale = FALSE, opt = list("mom", eta = 1e-2, mu = 0.8),
                          method = "umap", Y_init = "spca")

# L-BFGS optimization via the mize package
umap_iris_lbfgs <- smallvis(iris, scale = FALSE, opt = list("l-bfgs", c1 = 1e-4, c2 = 0.9),
                            method = list("umap", gr_eps = 0),
                            Y_init = "spca", max_iter = 300)
# L-BFGS controlling maximum number of gradient evaluations and a further stopping
# criterion for when the step size gets too small
umap_iris_lbfgs <- smallvis(iris, scale = FALSE, opt = list("l-bfgs", max_gr = 1000,
                            step_tol = 1e-6), method = list("umap", gr_eps = 0),
                            Y_init = "spca", max_iter = 300)
## Example using distance matrix
# Use gmmds: metric MDS using geodesic distances estimated from kNN distances
# k is set via the perplexity argument. Use an epoch callback to get useful color
# in the visualization
iris_gmmds <- smallvis(dist(iris[, -5]),
                       epoch_callback = function(Y) { plot(Y, col = iris$Species) },
                       method = "gmmds", max_iter = 200, perplexity = 8, eta = 1e-4,
                       Y_init = "spca")
# The above should give equivalent results to the following version,
# which uses the original data rather than a distance matrix.
iris_gmmds <- smallvis(iris, method = "gmmds", max_iter = 400, perplexity = 8, eta = 1e-4,
                       Y_init = "spca")

# Let smallvis choose an appropriate perplexity for you using the
# Intrinsic Dimensionality Perplexity
tsne_iris_idp <- smallvis(iris, epoch_callback = ecb, perplexity = "idp", Y_init = "spca",
                           exaggeration_factor = 4)

# Use your own IDP candidate perplexities by supplying a vector
tsne_iris_idp <- smallvis(iris, epoch_callback = ecb, perplexity = list("idp", 3:12),
                          Y_init = "spca", exaggeration_factor = 4)

# Early Exaggeration
tsne_early_ex <- smallvis(iris, exaggeration_factor = 4, stop_lying_iter = 100)

# DBD with the openTSNE learning rate through both phases
smallvis(iris, eta = "openTSNE", exaggeration_factor = 12,
         stop_lying_iter = 250, mom_switch_iter = 250,
         epoch_callback = FALSE)

# Lambert's optimizer, with its original unexaggerated objective
smallvis(iris, opt = list("nag", eta = 1, mu = 0.995, scale_grad = 0.01),
         epoch_callback = FALSE)

# Also late exaggeration to improve cluster separation
tsne_late_ex <- smallvis(iris, exaggeration_factor = 4, stop_lying_iter = 100,
                         late_exaggeration_factor = 1.5, start_late_lying_iter = 900)

# FFT t-SNE with the default FFT backend
fft_iris <- smallvis(iris, method = list("tsne", repulsion = "fft"))

# Settings for a large fit with saved neighbors and zufft installed
# smallvis(X, neighbors = nn,
#          method = list("tsne", repulsion = "fft",
#                        fft_backend = "zufft"),
#          n_threads = 4, Y_init = "spca", eta = "optsne",
#          exaggeration_factor = 12, stop_lying_iter = 250, max_iter = 500)

# Barnes-Hut, approximate nearest neighbors, multi-threading settings
# recommended for large datasets
bhtsne_iris <- smallvis(iris, bh = TRUE, n_threads = 4, perplexity = 30,
                        nn = "approximate", inp_kernel = "knn",
                        exaggeration_factor = 12, stop_lying_iter = 250,
                        Y_init = "spca")
} # }
```
