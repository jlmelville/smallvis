#' Embedding methods and their options
#'
#' Choose a built-in objective for \code{\link{smallvis}} or supply your
#' own. For tree and FFT options see \code{\link{smallvis_repulsion}}.
#'
#' @name smallvis_methods
#' @details
#' Some choices for \code{method} are listed below.
#' \itemize{
#'   \item \code{"tsne"} t-Distributed Stochastic Neighbor Embedding
#'   (van der Maaten and Hinton, 2008).
#'   \item Barnes-Hut t-SNE (van der Maaten, 2014), selected with
#'   \code{method = "tsne", bh = TRUE}.
#'   \item FFT t-SNE (Linderman et al., 2019), selected with
#'   \code{method = list("tsne", repulsion = "fft")}.
#'   \item \code{"largevis"} the cost function of the LargeVis algorithm
#'   (Tang et al, 2016). Input affinities are calculated and symmetrized using
#'   the same perplexity calibration method as t-SNE. Use
#'   \code{normalize = FALSE} to leave them unnormalized.
#'   \item \code{"umap"} the cost function of the UMAP method (McInnes, 2017).
#'   UMAP uses unnormalized input weights, which are calibrated via
#'   smoothed k-nearest-neighbor distances,
#'   rather than perplexity (the procedure is similar, however). The value
#'   of k is controlled by the \code{perplexity} parameter.
#'   \item \code{"ibumap"} synchronous ibUMAP in two dimensions. It uses
#'   scheduled positive edges and, by default, a capped, degree-weighted repulsive field
#'   (Chen et al., \url{https://arxiv.org/abs/2610.01445v1}).
#'   Defaults are 15 neighbors, a normalized Laplacian start scaled to unit
#'   standard deviation, and 200 updates starting at learning rate 1.
#'   \item \code{"tumap"} Like UMAP, except the output weight function is the
#'   t-distribution with one degree of freedom, like t-SNE and LargeVis. This
#'   simplifies the gradient calculation compared to UMAP, so it runs faster.
#'   \item \code{"mmds"} Metric Multidimensional Scaling (Borg and Groenen,
#'   2005), which minimizes stress, the sum of squared differences between
#'   input and output distances.
#'   \item \code{"sammon"} Sammon mapping weights each squared difference by
#'   \code{1 / (d + eps)}, where \code{d} is the input distance. At least one input
#'   distance must be positive. Duplicate points require positive \code{eps}
#'   and receive large weights when it is small. If optimization diverges,
#'   try starting duplicates together or increasing \code{eps}.
#'   \item \code{"gmmds"} Replaces the input Euclidean distances in
#'   \code{"mmds"} with geodesic distances calculated using k-nearest-neighbors,
#'   in the style of ISOMAP (Tenenbaum and co-workers, 2000). The value of
#'   k is set by the \code{perplexity} parameter or method option \code{k}.
#'   It counts non-self neighbors and may be any integer from 1 to the number
#'   of observations minus 1. The graph includes an undirected edge when either
#'   observation selects the other. Tied neighbor identities may differ between
#'   coordinate and distance input. Dijkstra's algorithm finds shortest paths
#'   from each observation. For disconnected pairs, the original input
#'   distance is used.
#'   \item \code{"asne"} The original asymmetric Stochastic Neighbor Embedding
#'   method of Roweis and Hinton (2002).
#'   \item \code{"ssne"} The symmetric SNE method of Cook and co-workers (2007).
#'   \item \code{"hssne"} The heavy-tailed symmetric SNE method of Yang and
#'   co-workers (2009).
#'   \item \code{"wtsne"} The weighted t-SNE Method of Yang and co-workers
#'   (2014). The importance matrix used is the degree centrality (column sums)
#'   of the normalized input weight matrix.
#'   \item \code{"ee"} The Elastic Embedding method of Carreira-Perpinan (2010).
#'   \item \code{"tee"} A t-distributed version of Elastic Embedding (see the
#'   documentation at \url{https://jlmelville.github.io/smallvis/package/articles/tee.html} for a
#'   description).
#'   \item \code{"nerv"} The Neighbor Retrieval Visualizer method of Venna
#'   and co-workers (2010). This version differs from the presentation in Venna
#'   and co-workers (2010), in that it does not use the precision values
#'   determined from the perplexity calibration in the output kernel functon,
#'   which seems to reflect its presentation in later publications, see e.g.
#'   Yang and co-workers (2014). If you really want the version from Venna and
#'   co-workers, use method \code{"bnerv"}.
#'   \item \code{"snerv"} Symmetric NeRV with globally normalized Gaussian
#'   output affinities.
#'   \item \code{"jse"} The Jensen-Shannon Embedding method of Lee and
#'   co-workers (2013).
#'   \item \code{"absne"} The alpha-beta SNE method of Narayan and co-workers
#'   (2015).
#'   \item \code{"chsne"} The chi-squared divergence version of t-SNE
#'   (Im and co-workers, 2018).
#'   \item \code{"hlsne"} The Hellinger distance divergence version of t-SNE
#'   (Im and co-workers, 2018).
#'   \item \code{"rklsne"} The reverse Kullback-Leibler divergence version of
#'   t-SNE (Im and co-workers, 2018).
#'   \item \code{"jssne"} The Jensen-Shannon divergence version of t-SNE (Im and
#'   co-workers, 2018).
#'   \item \code{"gsne"}, The global SNE (g-SNE) method of Zhou and Sharpee
#'   (2018).
#' }
#'
#' @section Method-specific options:
#' For example, \code{method = list("umap", min_dist = 0.1)} changes
#' the minimum distance while keeping the other UMAP defaults.
#' Use the method name first and name each option that follows.
#'
#' For input kernels see \code{inp_kernel} in \code{\link{smallvis}}.
#' For methods that accept \code{symmetrize}, common choices are
#' \code{"symmetric"} for arithmetic averaging as in t-SNE,
#' \code{"fuzzy"} for fuzzy set union as in UMAP, and \code{"mutual"}
#' for mutual nearest neighbors (Schubert and Gertz, 2017).
#'
#' \itemize{
#'    \item \code{"LargeVis"}
#'    \itemize{
#'    \item{\code{gamma}} Weighting term for the repulsive versus attractive
#'     forces. Default is \code{1}. The implementation by the creators of
#'     LargeVis uses a default \code{gamma = 7}, but note that this is for
#'     stochastic gradient descent with limited sampling of the repulsive
#'     contributions so it's unlikely to be a good choice with the
#'     implementation used in this package.
#'    \item{\code{gr_eps}} Epsilon used in the gradient to prevent
#'     division by zero. Default is \code{0.1}.
#'    }
#'    \item \code{"UMAP"}
#'    \itemize{
#'    \item{\code{gr_eps}} Epsilon used in the gradient to prevent
#'     division by zero. Default is \code{0.1}.
#'    \item{\code{spread}} Parameter controlling the output kernel function.
#'     Controls the length over which the output kernel decays from 1 to 0.
#'     Default is \code{1}.
#'    \item{\code{min_dist}} Parameter controlling the output kernel function.
#'     According to the UMAP documentation, controls "how tightly the embedding
#'     is allowed compress points together. Larger values ensure embedded
#'     points are more evenly distributed, while smaller values allow the
#'     algorithm to optimise more accurately with regard to local structure.
#'     Sensible values are in the range 0.001 to 0.5". Default is \code{0.001}.
#'    \item{\code{negative_sample_rate}} A nonnegative rate (e.g. 5) selects the
#'     expected negative-sampling update. For head i the weight on uniform
#'     repulsion from all points is rate times its weighted degree divided by
#'     twice the number of observations. Positive edges move both endpoints.
#'     Uses Python UMAP's radial attraction and its 0.001-stabilized repulsion
#'     before clipping. Updates are synchronous and have no per-draw clipping.
#'     Applies to exact, Barnes-Hut, FFT and mutual-tree repulsion. The default NULL uses
#'     the fuzzy cross-entropy formulation with its usual gr_eps.
#'    }
#'    \item \code{"ibumap"}
#'    \itemize{
#'    \item{\code{kernel}} The output kernel. \code{"umap"} (default) uses
#'    the ibUMAP forces. \code{"cauchy-odds"} uses Cauchy odds \code{1/(1+s)}
#'    for squared distance \code{s}, giving affinity \code{1/(2+s)}.
#'    Both the attractive and repulsive forces use this affinity.
#'    \item{\code{repulsion}} \code{"fft"} (default) or \code{"exact"}.
#'    \item{\code{fft_backend}} \code{"stats"} (default), \code{"fftwtools"},
#'    or \code{"zufft"} for single-bin interpolation. \code{"zufft-bilinear"}
#'    interpolates on half the adaptive box count per axis.
#'    \item{\code{repulsion_schedule}} \code{"constant"} weights each head by
#'    its pruned graph degree. \code{"event"} uses the current positive event count.
#'    \item{\code{negative_sample_rate}} Effective number of negatives. Defaults
#'    to 5 for \code{"umap"} and 20 for \code{"cauchy-odds"}.
#'    \item{\code{repulsion_strength}} Repulsive kernel multiplier (default 1).
#'    The \code{"umap"} kernel caps the resulting coefficient at 4.
#'    \item{\code{a}, \code{b}} Positive curve parameters for \code{kernel = "umap"}.
#'    Defaults correspond to spread 1 and minimum distance 0.1.
#'    }
#'    ibUMAP uses a linearly decaying learning rate. Select \code{opt = "steepd"}
#'    (default) or supply e.g. \code{opt = list("nag", eta = 0.1, mu = 0.9)}.
#'    With either optimizer, \code{scale_grad} sets the RMS of the combined,
#'    clipped direction before applying the learning rate and any momentum.
#'    Its output preserves the coordinate frame of the final update.
#'    Both ibUMAP and ordinary UMAP with a negative sample rate omit scalar
#'    costs. Their epoch callbacks receive NA for cost.
#'    \item \code{"tUMAP"}
#'    \itemize{
#'    \item{\code{gr_eps}} Epsilon used in the gradient to prevent
#'     division by zero. Default is \code{0.1}.
#'    }
#'    \item \code{"HSSNE"}
#'    \itemize{
#'    \item{\code{alpha}} Heavy-tailedness parameter, a nonnegative numeric scalar.
#'    Increasing this value increases the amount of stretching that occurs in
#'    the output weighting function. A value of 0 performs like method
#'    \code{"SSNE"}, and a value of 1 performs like method \code{"TSNE"}.
#'    The exact Gaussian calculation at zero scores unfloored output
#'    probabilities in log space.
#'    Default is \code{0.5}.
#'    }
#'    \item \code{"EE"}
#'    \itemize{
#'    \item{\code{lambda}} Weighting term for the repulsive versus attractive
#'     forces. Default is \code{100}.
#'    }
#'    \item \code{"tEE"}
#'    \itemize{
#'    \item{\code{lambda}} Finite positive repulsion weight. Default is
#'     \code{0.01}. The cost is the I-divergence from the input weights to
#'     \code{lambda} times the output weights, divided by the sum of the
#'     input weights.
#'    }
#'    \item \code{"NeRV"}
#'    \itemize{
#'    \item{\code{lambda}} Weighting term for relative cost of false positive
#'    versus false negatives (in terms of output distances). Should be a value
#'    between 0 and 1. Setting to 1 performs like method \code{"ASNE"}. Default
#'    is \code{0.9} based on work in Yang and co-workers (2015).
#'    }
#'    \item \code{"SNeRV"}
#'    \itemize{
#'    \item{\code{lambda}} Weight on the forward KL term, between 0 and 1.
#'    Default is \code{0.9}.
#'    }
#'    \item \code{"JSE"}
#'    \itemize{
#'    \item{\code{kappa}} Weighting term for the combination of KL divergences
#'    used in the JSE cost function. Should be a value between 0 and 1. Setting
#'    to 0 performs like method \code{"ASNE"}. Setting to 1 performs like
#'    method \code{"NeRV"} with its \code{lambda} parameter set to \code{0}.
#'    Yes, that's confusing. The default is \code{0.5}.
#'    }
#'    \item \code{"ABSNE"}
#'    \itemize{
#'    \item{\code{alpha}} Alpha value for the alpha-beta divergence. Set
#'    \code{alpha < 1} to produce more smaller, finer-grained clusters, and
#'    \code{alpha > 1} to produce fewer, larger clusters, with more emphasis
#'    on global structure. Default is \code{1.0}, to give t-SNE-like behavior.
#'    \item{\code{lambda}} Sum of alpha + beta, where beta is the beta value
#'    for the alpha-beta divergence. Set \code{lambda < 1} to increase cluster
#'    separation, and \code{lambda > 1} to decrease cluster separation.
#'    Default is \code{1.0}, to give t-SNE-like behavior.
#'    }
#'    \item \code{"gsne"}
#'    \itemize{
#'    \item{\code{lambda}} Weighting factor to put increasing emphasis on
#'    preserving global similarities. Set to \code{0} to get t-SNE (no
#'    extra emphasis on global structure), and to \code{1.0} to get equal
#'    weighting between the local and global divergences. Default is \code{1.0}.
#'    }
#' }
#'
#' @section Writing a method:
#' Pass the constructor itself as \code{method}. It returns a list of
#' functions and data. The example fits two input columns so you can check
#' the gradient against a central difference and see whether a few steps
#' reduce the loss.
#'
#' \describe{
#'   \item{Initialization}{Set \code{ndim} if the method requires a particular
#'   output dimension. The optional \code{init(cost, X, max_iter, verbose,
#'   ret_extra)} receives the preprocessed input and returns the updated
#'   list. Use \code{...} for arguments you can ignore.}
#'   \item{Gradient and loss}{Return the updated list from \code{gr(cost, Y)}
#'   with the gradient in \code{cost$G}, the same shape as \code{Y}.
#'   In \code{pfn(cost, Y)}, put the loss or its contributions in
#'   \code{cost$pcost} and return the list. The objective is their sum.
#'   Supply \code{pfn} for scoring, ranking repeats and line searches.
#'   Set \code{gradient_only = TRUE} if the gradient is an approximation
#'   that does not differentiate the reported loss.}
#'   \item{Input weights}{The optional \code{exaggerate(cost, factor)}
#'   multiplies the weights by the supplied factor and returns the list.
#'   The reciprocal factor undoes the change. Use \code{cache_input(cost)}
#'   to return the list with input summaries refreshed after initialization
#'   and each change of exaggeration.}
#'   \item{Output weights}{If the loss and gradient share calculations,
#'   have both call \code{update(cost, Y)} to refresh the list as needed.
#'   Set \code{sentinel} to the name of a cached field. The runner clears
#'   that field to signal that the coordinates may have changed. Check it
#'   before reusing the cache. Clear it yourself when changing any other
#'   quantity the calculation depends on.}
#'   \item{Epochs and results}{The optional \code{epoch(opt, cost, iter, fn_val)}
#'   can return a list containing updated \code{opt} or \code{cost} entries.
#'   To support named extra results, supply \code{export(cost, val)}.
#'   It receives a lower-case name and returns the value or \code{NULL}.}
#' }
#'
#' @examples
#' # Fit the first two centered input columns by least squares.
#' target_fit <- function() {
#'   list(
#'     ndim = 2,
#'     init = function(cost, X, ...) {
#'       cost$target <- scale(X[, 1:2], scale = FALSE)
#'       cost
#'     },
#'     pfn = function(cost, Y) {
#'       cost$pcost <- rowSums((Y - cost$target)^2) / 2
#'       cost
#'     },
#'     gr = function(cost, Y) {
#'       cost$G <- Y - cost$target
#'       cost
#'     }
#'   )
#' }
#'
#' # Check the derivative in one direction before trying the optimizer.
#' X <- as.matrix(iris[1:12, 1:4])
#' Y <- matrix(0, nrow(X), 2)
#' direction <- cbind(sin(1:12), cos(1:12))
#' model <- target_fit()
#' model <- model$init(model, X)
#' loss <- function(y) sum(model$pfn(model, y)$pcost)
#' h <- 1e-5
#' plus <- loss(Y + h * direction)
#' minus <- loss(Y - h * direction)
#' numeric_deriv <- (plus - minus) / (2 * h)
#' analytic_deriv <- sum(model$gr(model, Y)$G * direction)
#' stopifnot(abs(numeric_deriv - analytic_deriv) < 1e-8)
#'
#' fit <- smallvis(
#'   X, method = target_fit, scale = FALSE, Y_init = Y,
#'   opt = list("steepd", eta = 0.5), max_iter = 5,
#'   epoch_callback = FALSE, verbose = FALSE, ret_extra = TRUE
#' )
#' stopifnot(sum(fit$costs) < loss(Y))
NULL
