#' Dimensionality Reduction via Neighbor Embedding
#'
#' Carry out dimensionality reduction of a (small) dataset using one of a
#' variety of neighbor embedding methods.
#'
#' Currently supported embedding methods, which can be used as an argument
#' to the \code{method} parameter are:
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
#'   \item \code{"umap"} the cost function the UMAP method (McInnes, 2017).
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
#'   coordinate and distance input.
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
#'   documentation at \url{https://jlmelville.github.io/smallvis/tee.html} for a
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
#' By default, these methods use dense input affinities and gradients.
#' For t-SNE, SSNE, HSSNE, dynamic HSSNE, SNeRV, TEE, LargeVis, UMAP, t-UMAP,
#' Jensen-Shannon SNE, Hellinger SNE, and chi-squared SNE, \code{bh = TRUE}
#' approximates repulsive interactions.
#' Neighbor input kernels can use approximate neighbor search.
#'
#' @section Method-specific options:
#'
#' Some of these methods require the use of extra parameters. To avoid
#' cluttering up the \code{smallvis} function interface, default values are
#' used. To control these, instead of passing a name to the \code{method}
#' parameter, pass a list. The first element is the name of the method you wish
#' to use. Subsequent elements must be named values specifying the parameters.
#'
#' Some parameters are available for all (nor nearly all) methods.
#'
#' \itemize{
#'    \item{\code{inp_kernel}} the input kernel function. Can be one of:
#'       \code{"gauss"} (the default), \code{"exp"} or \code{"knn"}.
#'       \code{"exp"} uses unsquared distances to calculate similarities and is
#'       not the usual literature function, but matches the implementation
#'       in the \pkg{tsne} package (and probably doesn't matter very much).
#'       \code{"knn"} uses the symmetric k-nearest neighbors graph with
#'       element (i, j) being set to one if i is one of j's k-nearest
#'       neighbors or vice versa. Other elements are set to zero. Note that no
#'       sparsification is carried out with this kernel, so there are no
#'       memory or performance improvements to be had with this setting.
#'       \code{"skd"} uses the smooth knn distances method as used by UMAP.
#'    \item{\code{symmetrize}} the type of symmetrization, used by symmetric
#'       methods only. Can be one of:
#'       \code{"symmetric"} symmetric nearest neighbor style, by arithmetic
#'       averaging, as in t-SNE.
#'       \code{"fuzzy"} symmetrization by fuzzy set union as used in UMAP.
#'       \code{"mutual"} mutual nearest neighbor style as suggested by Schubert
#'       and Gertz (2017).
#' }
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
#' The examples demonstrate how to use \code{method} with these optional
#' parameters.
#'
#' @section Repulsion methods:
#'
#' Use \code{method = list("tsne", repulsion = ...)} to select \code{"exact"}
#' (the default all-pairs calculation), \code{"bh"} (Barnes-Hut), or
#' \code{"fft"} (FFT interpolation). The selector also works with
#' \code{"tee"}, \code{"jssne"}, \code{"hlsne"}, \code{"chsne"},
#' \code{"hssne"}, \code{"dhssne"}, \code{"ssne"}, \code{"snerv"},
#' \code{"rklsne"}, \code{"largevis"}, \code{"tumap"}, and \code{"umap"}.
#'
#' For two-dimensional t-SNE, TEE, JSSNE, HLSNE, and CHSNE,
#' \code{repulsion = "mutual"} selects the hard mutual tree. It evaluates
#' each pair of cells once, using a second-order expansion for sufficiently
#' compact cells relative to the local Cauchy length scale. The threshold defaults to
#' \code{theta = 0.35}. Opening a cell pair can cause a small jump in the
#' approximate force as the coordinates move. With multiple workers, cell pairs are divided
#' among workers with private force and mass accumulators, then combined in a
#' fixed order. Tree construction and field propagation are serial.
#' \code{n_threads} also applies to neighbor calibration and sparse gradients.
#'
#' Two-dimensional UMAP also supports \code{repulsion = "mutual"}, with or
#' without \code{negative_sample_rate}. The default is \code{theta = 0.5}.
#' A cell pair is summarized when the sum of its radii is smaller than
#' \code{theta} times the distance between its centroids. Set \code{theta = 0}
#' for direct pairwise sums.
#'
#' For mutual-tree t-SNE, set \code{rebuild_interval = 4} in the method list
#' to rebuild on gradient updates 1, 5, 9, and so on. Between rebuilds, the
#' tree keeps its cell membership and recomputes each cell's geometry from
#' the current coordinates. This saves construction time but can change the
#' approximate forces and final embedding. Larger intervals can also slow
#' traversal when points move rapidly. The default of 1 rebuilds on every
#' gradient. Intervals greater than 1 require a gradient-only optimizer such
#' as \code{"dbd"}. Scores always use a fresh tree.
#'
#' Mutual-tree UMAP uses the same \code{rebuild_interval} (default 1).
#' Its \code{refit_after} option sets the number of initial gradient updates
#' that rebuild every time (default 100). For example, with
#' \code{refit_after = 100} and \code{rebuild_interval = 4}, updates 1 through
#' 100 each rebuild. The periodic cycle builds on updates 101, 105, and so
#' on, refitting the tree on the three intervening updates. Set
#' \code{refit_after = 0} to start the cycle on update 1.
#'
#' For two-dimensional t-SNE, \code{repulsion = "hybrid"} uses zufft when
#' the padded FFT grid has at most 14 cells per point and at most four
#' million cells in total. Otherwise it uses the mutual tree. Each full
#' repulsion evaluation and score uses the current coordinates to choose
#' the evaluator. The fit releases its FFT workspace when it switches to
#' the tree and can switch back if the grid shrinks. Without \pkg{zufft} it
#' uses the mutual tree throughout. Both evaluators honor \code{n_threads}.
#' The FFT stage accepts \code{grid_interval}, \code{fft_reuse},
#' \code{fft_kernel_cache}, and \code{fft_normalization}, and
#' the tree stage accepts \code{theta} (default 0.35) and
#' \code{rebuild_interval} (default 1). With \code{rebuild_interval = 4},
#' the fit rebuilds on tree gradients 1, 5, 9, and so on.
#' An FFT gradient ends that cycle. Scores use a fresh tree when routed to
#' the tree and leave the gradient schedule unchanged. Use a gradient-only
#' optimizer such as the default \code{"dbd"}.
#'
#' For faster approximate updates, use
#' \code{method = list("tsne", repulsion = "hybrid", repulsion_reuse = TRUE)}.
#' The default is \code{FALSE}. With reuse, the first 20 updates use full
#' repulsion. Starting on update 21, the fit refreshes it every second update
#' during early exaggeration and every third update otherwise. A change in
#' exaggeration starts a new cycle with a full evaluation. Between refreshes,
#' the fit recomputes attraction and the repulsion between neighbors linked
#' by nonzero input affinities. It holds the remaining repulsion and the
#' normalizing constant fixed. Only full tree gradients advance the rebuild
#' cycle. Scores still use the current coordinates. Reuse can change the
#' optimization path and the final embedding.
#'
#' \code{bh = TRUE} selects Barnes-Hut and conflicts with any other explicit
#' repulsion choice. With either tree, \code{theta = 0} directly sums all
#' repulsive interactions for the chosen input affinities.
#'
#' Repulsion controls the output calculation. Use \code{inp_kernel} and
#' \code{neighbors} to control the input affinities. Exact t-SNE defaults to
#' \code{"gaussian"}. The tree and FFT methods default to \code{"nngaussian"}
#' and approximate neighbor search, except UMAP, which uses \code{"skd"}.
#' To compare repulsion methods on the same affinities, set \code{inp_kernel}
#' and supply the same neighbors to each.
#'
#' With UMAP or ibUMAP, \code{inp_kernel = "precomputed"} takes a symmetric,
#' square sparse fuzzy membership matrix as \code{X}, with a zero diagonal
#' and weights in [0, 1]. Supply the same \code{Y_init} matrix to compare
#' layouts from identical graphs and starts.
#'
#' FFT requires two output dimensions and a gradient-only optimizer such as
#' the default \code{"dbd"}. Methods with a scalar objective report its approximation.
#' FFT sparse edge calculations run in native code and use \code{n_threads}.
#' SSNE, HSSNE, dynamic HSSNE, SNeRV, and reverse-KL SNE use exact repulsion
#' if the off-diagonal normalization is too small to resolve on the FFT grid.
#' LargeVis, t-UMAP, and UMAP smooth the kernel for the grid and add a direct
#' correction for nearby pairs. The correction can take longer in crowded
#' layouts.
#' The following options go in the \code{method} list:
#' \describe{
#'   \item{\code{fft_backend}}{\code{"stats"} (default) uses
#'   \code{\link[stats]{fft}}. \code{"fftwtools"} uses the optional
#'   \pkg{fftwtools} package. \code{"zufft"} uses real-valued transforms
#'   from the optional \pkg{zufft} package and uses \code{n_threads}
#'   to set the number of FFT workers, with a minimum of one. For t-SNE,
#'   smallvis spreads and interpolates the fields in compiled code and reuses
#'   the FFT buffers across iterations.}
#'   \item{\code{grid_interval}}{A finite positive target grid cell width in
#'   embedding units, default 1. The cell width is based on at least 50 cells
#'   across the full coordinate range. Each axis retains only the occupied
#'   range, with three interpolation nodes per axis in each cell. Increasing
#'   the interval can reduce grid work at the cost of accuracy. Each FFT axis
#'   is padded to a fast size without moving the interpolation nodes. With
#'   \code{repulsion = "fft"}, the fit stops before allocating a padded grid
#'   larger than four million cells.}
#'   \item{\code{fft_reuse}}{Whether to retain source transforms used by more
#'   than one kernel within an evaluation. With \code{NULL} (default), reuse
#'   is enabled for SNeRV, reverse-KL SNE, and t-SNE with
#'   \code{fft_backend = "zufft"}. The zufft t-SNE path reuses the unit-charge
#'   spectrum in its existing FFT buffers. Set \code{FALSE} to disable reuse,
#'   which can save memory on other FFT paths.}
#'   \item{\code{fft_kernel_cache}}{For zufft t-SNE, set \code{TRUE} to
#'   blend cached kernel spectra at the two log-spaced widths bracketing the
#'   grid width (64 levels per octave). The default, \code{FALSE}, computes
#'   spectra at the exact grid width.
#'   This option also applies to the FFT stage of hybrid t-SNE.}
#'   \item{\code{fft_normalization}}{For zufft t-SNE, \code{"parseval"}
#'   (default) estimates the normalizer from the Cauchy kernel spectrum.
#'   Set \code{"three-field"} to estimate it from the three squared-Cauchy
#'   fields used for repulsion. This saves a kernel transform on uncached
#'   gradient calls and can change the approximate gradient and final layout.
#'   Score-only calls also compute the three fields and can take longer.
#'   This option applies to the FFT stage of hybrid t-SNE as well.}
#' }
#'
#' @section Output initialization:
#'
#' For initializing the output coordinates, set the \code{Y_init} parameter
#' to one of the following:
#'
#' \itemize{
#'   \item{A matrix}: which must have dimensions \code{n} by \code{k}, where
#'   \code{n} is the number of rows in \code{X}.
#'   \item{\code{"rand"}}: initialize from a Gaussian distribution with mean 0
#'   and standard deviation 1e-4, the default used by t-SNE. The standard
#'   deviation can be controlled with \code{Y_init_sdev} (see below).
#'   \item{\code{"pca"}}: use the first \code{k} scores of the
#'   PCA: columns are centered, but no scaling beyond that which is applied by
#'   the \code{scale} parameter is carried out.
#'   \item{\code{"spca"}}: uses the PCA scores and then scales each score to a
#'   standard deviation of 1e-4, similar to the method advocated by Kobak and
#'   Berens, 2018. The standard deviation can be controlled with
#'   \code{Y_init_sdev} (see below).
#'   \item{\code{"laplacian"}}: initialize from Laplacian Eigenmap (Belkin and
#'   Niyogi, 2002). The affinity matrix used as input is the result of the
#'   perplexity or smoothed k-nearest neighbor distance calibration. Either
#'   normalized or un-normalized input data will be used, with un-normalized
#'   values used if both are available (although this shouldn't make a
#'   difference). This initialization method cannot be used if the chosen
#'   embedding \code{method} does not calculate a suitable input matrix. If the
#'   input matrix is present but isn't symmetric (e.g. \code{method} choices
#'   such as \code{"jse"}, \code{"nerv"} and \code{"asne"}) then the
#'   initialization will proceed, but the results may not be reliable. If the
#'   \href{https://cran.r-project.org/package=RSpectra}{RSpectra} package is
#'   available, this will be used, otherwise the \code{\link[base]{eigen}}
#'   function is used, which is much slower. Using RSpectra is highly
#'   recommended.
#'   \item{\code{"normlaplacian"}}: initialize from the eigenvectors of the
#'   normalized Laplacian. This is a similar procedure to using Laplacian
#'   Eigenmaps, but with a slightly different Laplacian and is the same
#'   initialization procedure as carried out by UMAP (as of version 0.2.1). The
#'   same limitations apply as for \code{Y_init = "laplacian"}, including the
#'   recommendation to install the RSpectra package.
#' }
#'
#' As spectral methods, using \code{"laplacian"} or \code{"normlaplacian"} is
#' similar to turning off the repulsive interactions in many cost functions
#' related to t-SNE (see Carreira-Perpinan, 2010, and Linderman and
#' Steinerberger, 2017): it may therefore unnecessary to use the
#' \code{exaggeration_factor} setting.
#'
#' The \code{Y_init_sdev} parameter, if provided, will scale the input
#' coordinates such that the standard deviation of each dimension is the
#' provided value. The default is to do no scaling, except for
#' \code{Y_init = "spca"} and \code{Y_init = "rand"} where a scaling to a
#' standard deviation of \code{1e-4} is used, as in t-SNE initialization.
#' \code{Y_init = "spca"} is effectively an alias for \code{Y_init = "pca",
#' Y_init_sdev = 1e-4}.
#'
#' Depending on the embedding method, a particular initialization method may
#' result in initial coordinates with too small or large inter-point distances,
#' which can result in too large or small gradients, respectively. In turn this
#' will lead to difficulties in optimization. Shrinking the initial embedding by
#' rescaling can help under these circumstances. \code{Y_init= "spca"} is a
#' good default place to start.
#'
#' @section Visualization callback:
#'
#' During the optimization, the vizier package
#' (\url{https://www.github.com/jlmelville/vizier}) is used for visualization.
#' A custom \code{epoch_callback} takes one to five arguments. It receives,
#' in order, the coordinates \code{Y}, iteration number, cost, method object
#' and optimizer. Only the first argument is required. A trailing \code{...}
#' counts as one argument, so \code{function(Y, ...)} receives the coordinates
#' and iteration number. The return value is ignored.
#'
#' At iteration zero the cost is \code{NA} unless \code{iter0_cost} is enabled
#' and the initial cost is computed. Methods without an objective report
#' \code{NA} throughout.
#' Explicitly set \code{epoch_callback} to \code{NULL} or \code{FALSE} to turn
#' this off.
#'
#' @section Intrinsic dimensionality perplexity:
#'
#' Instead of using a numeric value for the \code{perplexity} argument, you may
#' also set this argument to \code{"idp"} (Intrinsic Dimensionality Perplexity),
#' and the perplexity associated with the estimate of the intrinsic
#' dimensionality of the dataset will be used. This method is only available for
#' methods that use the Gaussian input kernel. To find the IDP, candidate values
#' of perplexities in increasing powers of 2 up to 128 are used by default. To
#' use a custom set of perplexities, provide a list to the \code{perplexity}
#' argument, with the first item being \code{"idp"} and the second item being a
#' vector of perplexities, e.g. \code{perplexity = "idp"} for default behavior
#' or \code{perplexity = list("idp", c(10, 20, 30))} to use the perplexity out
#' of 10, 20, 30 that estimates the intrinsic dimensionality the best.
#' Perplexities are evaluated in the order provided, and the search will
#' terminate early if the estimate of intrinsic dimensionality is judged to be
#' getting worse. It is recommended to provide the candidate perplexities in
#' increasing order. For more details on IDP, see
#' \url{https://jlmelville.github.io/smallvis/idp.html}.
#'
#' @section Multiscale perplexities:
#'
#' Another technique to combine multiple perplexities is to use the multiscale
#' approach given by de Bodt and co-workers (2018). As with IDP, a series of
#' candidate perplexities are used, but all the affinity matrices are used to
#' create an average matrix which is used as the final probability matrix.
#' To use this method, set \code{perplexity = "multiscale"}. Default and custom
#' list of perplexities to use can be provided in the same way as with IDP.
#' Weighted t-SNE and SSNE use degree centralities of the averaged probability
#' matrix. The unnormalized t-SNE variants \code{"tsneu"} and \code{"pstsne"}
#' use its symmetric affinities scaled by the number of observations.
#'
#' A multiscale mixture has no single calibrated input bandwidth. The methods
#' \code{"btsne"}, \code{"bssne"}, \code{"basne"}, and \code{"btasne"}
#' therefore require an explicit method option \code{beta} with multiscale
#' perplexities. Method \code{"bnerv"} requires automatic bandwidth transfer
#' and does not support multiscale perplexities.
#'
#' Note that previous work by this group described a slightly more complex
#' approach where the number of individual perplexity results are introduced
#' into the average sequentially over the course of the optimization, and
#' the output probabilities are also generated by an averaging. Although also
#' referred to as "multiscale", these variations are not implemented. Also,
#' extra data associated with a specific perplexity (e.g. input bandwidths, raw
#' affinity degree centralities, intrinsic dimensionality) will not be returned.
#' Degree centrality of the averaged P matrix is available as \code{"pdeg"}.
#'
#' @section Alternative optimizers:
#'
#' Instead of the delta-bar-delta optimizer used in t-SNE, other optimizers can
#' be used, by passing a list to the \code{opt} parameter. The first item
#' is the name of the optimizer. Subsequent items should be named values of
#' the parameters specific to that optimizer.
#'
#' For built-in gradient-only optimizers with a learning rate, \code{eta}
#' in this list can be a number, \code{"openTSNE"}, or a function of the
#' update number (starting at 1). The function must return one finite,
#' non-negative learning rate. For example, \code{function(i) if (i <= 100)
#' 1/12 else 1} uses the lower rate for the first 100 updates.
#'
#' All built-in gradient-only optimizers accept \code{scale_grad} in this
#' list. Its default, \code{FALSE}, uses the raw gradient. \code{TRUE} scales
#' the gradient to unit root mean square (RMS). A positive number gives the
#' target RMS, e.g., \code{scale_grad = 0.01} for Lambert et al.'s scaling.
#' The RMS is taken over all points and embedding dimensions at each update.
#' Scaling precedes gains, momentum and adaptive moments. A zero gradient
#' stays zero. Gradient diagnostics and \code{g2tol} use the raw gradient.
#'
#' Optimizers and their parameters include:
#'
#' \itemize{
#'   \item{\code{"adagrad"}} Adagrad.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"adadelta"}} Adadelta.
#'   \itemize{
#'     \item{\code{rho}} Momentum-like term.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"rmsprop"}} RMSProp.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{rho}} Momentum-like term.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"ndbd"}} Delta-bar-delta with Nesterov momentum.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{momentum}} Momentum before iteration given by
#'       \code{mom_switch_iter}.
#'     \item{\code{final_momentum}} Momentum after iteration given by
#'       \code{mom_switch_iter}.
#'     \item{\code{mom_switch_iter}} Switch from \code{momentum} to
#'       \code{final_momentum} at this iteration.
#'     \item{\code{min_gain}} Minimum step size.
#'   }
#'   Arguments to \code{smallvis} that apply to the default delta-bar-delta
#'   optimizer can also be used to set these arguments.
#'   \item{\code{"adam"}} Adam.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{beta1}} Momentum-like term.
#'     \item{\code{beta2}} Momentum-like term for variance decay.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"adamax"}} Adamax.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{beta1}} Momentum-like term.
#'     \item{\code{beta2}} Momentum-like term for variance decay.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"nadam"}} Adam with Nesterov momentum.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{beta1}} Momentum-like term.
#'     \item{\code{beta2}} Momentum-like term for variance decay.
#'     \item{\code{eps}} Epsilon.
#'   }
#'   \item{\code{"steepd"}} Steepest descent with fixed step size.
#'   \itemize{
#'     \item{\code{eta}} Step size.
#'   }
#'   \item{\code{"nag"}} Nesterov momentum evaluated at the current coordinates.
#'   \itemize{
#'     \item{\code{eta}} Learning rate.
#'     \item{\code{mu}} Momentum coefficient or a function of the update
#'       number (starting at 1) returning one finite numeric coefficient.
#'       For example, \code{function(i) if (i <= 250) 0.9 else 0.995}
#'       changes momentum on update 251 and retains the accumulated momentum.
#'     \item{\code{first_step}} The default, \code{"long"}, applies the
#'       momentum coefficient from the start. For fixed momentum \eqn{\mu},
#'       the first displacement is \eqn{1 + \mu} times the gradient step,
#'       matching the next gradient evaluation in lookahead Nesterov with
#'       zero initial velocity. \code{"short"} sets the momentum coefficient
#'       to zero on the first update, giving an ordinary gradient step.
#'   }
#'   \item{\code{"mom"}} Classical momentum with fixed step size.
#'   \itemize{
#'     \item{\code{eta}} Step size.
#'     \item{\code{mu}} Momentum.
#'   }
#' }
#'
#' Note that the majority of these are intended for use in stochastic gradient
#' descent for deep learning. For \code{method = "tsne"}, you probably are better
#' to stick with the default delta-bar-delta method. For other methods, one of
#' these methods may provide greater stability.
#'
#' Alternatively, optimization methods from the mize package,
#' \url{https://cran.r-project.org/package=mize}, can also be used, with the
#' same format: provide the name of the optimizer as the first element of the
#' list, followed by named pairs of arguments. Some possible settings are:
#'
#' \itemize{
#'   \item{\code{"BFGS"}} The Broyden-Fletcher-Goldfarb-Shanno quasi-Newton
#'   method. Best used with small datasets.
#'   \item{\code{"L-BFGS"}} The limited-memory BFGS, a good default choice
#'   if the standard delta-bar-delta optimizer fails to converge.
#'   \item{\code{"SPECD"}} A non-sparse version of the spectral direction
#'   method of Vladymyrov and Carreira-Perpinan (2012). Suitable only for
#'   methods which generate a normalized input affinity matrix (like t-SNE).
#'   Due to its non-sparse forumulation, this is even more time-consuming to use
#'   than BFGS in its current state.
#' }
#'
#' Because these optimizers can carry out multiple gradient and function
#' evaluations per iteration (compared to the default which only calculates
#' one gradient calculation), you may wish to set the \code{"step_tol"}
#' (minimum step size) and/or \code{"max_gr"} (maximum number of gradient
#' evaluation) settings in the list to keep the number of calculations these
#' optimization methods use comparable to the default settings.
#'
#' Function-based optimizers require a matching objective and gradient.
#' For UMAP, t-UMAP, LargeVis, and USNE, set method option \code{gr_eps = 0};
#' their default stabilized forces require a gradient-only optimizer. Early
#' and late exaggeration also require a gradient-only optimizer.
#' Exact t-SNE with \code{method = list("tsne", normalize = FALSE)} also
#' requires a gradient-only optimizer. The reported KL value is a diagnostic
#' for this configuration because the forces scale attraction independently.
#' Pseudo-separable t-SNE (\code{"pstsne"}) requires a gradient-only optimizer
#' because its approximate forces do not differentiate its reported objective.
#' Dynamic HSSNE (\code{"dhssne"}) also requires a gradient-only optimizer:
#' alpha changes invalidate the objective data retained by function-based
#' optimizers between steps. Use \code{"hssne"} for fixed-alpha line searches.
#' With \code{gr_eps = 0}, USNE assigns zero force to coincident pairs only
#' when its fitted kernel exponent \code{b > 0.5}; otherwise the kernel is
#' not differentiable at coincidence and an error is reported.
#'
#' See the examples for the use of alternative optimizers interface. For best
#' results, you may also consider using the \code{\link{smallvis_perpstep}}
#' function with these optimizers.
#'
#' @param X Input coordinates or distances. Numeric values must be finite.
#' @param k Number of output dimensions for the embedding. Barnes-Hut and
#'   FFT repulsion require \code{k = 2}.
#' @param scale If \code{TRUE}, scale each column to zero mean and unit
#'   variance. Alternatively, you may specify one of the following strings:
#'   \code{"range"}, which range scales the matrix elements between 0 and 1;
#'   \code{"absmax"}, here the columns are mean centered and then the elements
#'   divided by absolute maximum value; \code{"scale"} does the same as using
#'   \code{TRUE}. To use the input data as-is, use \code{FALSE}, \code{NULL}
#'   or \code{"none"}. Normalizing an all-constant input produces an
#'   informative error.
#' @param Y_init How to initialize the output coordinates. See
#'  the 'Output initialization' section.
#' @param Y_init_sdev If non-\code{NULL}, scales each dimension of the
#'   initialized coordinates (including any user-supplied matrix) to this
#'   standard deviation. Each dimension must have nonzero variance before
#'   rescaling. See 'Output initialization' section.
#' @param perplexity The target perplexity for parameterizing the input
#'   probabilities. For method \code{"umap"}, controls the neighborhood size
#'   for parameterizing the smoothed k-nearest neighbor distances. With this
#'   kernel, values must be between 2 and the number of observations. One slot
#'   is reserved for self: the directed graph uses
#'   \code{floor(perplexity) - 1} non-self neighbors before symmetrization.
#'   A fractional value retains its continuous calibration target. See also the
#'   'Intrinsic dimensionality perplexity' and 'Multiscale perplexities'
#'   sections. Gaussian calibration requires each target to be finite and
#'   between 1 and the number of observations minus 1. Failed native
#'   calibrations use fallback affinities and report their count in a warning.
#' @param calibration Search used to fit input perplexities and UMAP smooth
#'   k-neighbor distances. The default, \code{"bisection"}, reproduces the
#'   original search. \code{"newton"} uses derivative-based steps with a
#'   bisection safeguard and the same accuracy target. Slight differences in
#'   affinity weights can lead to different embedding trajectories.
#' @param max_iter Maximum number of iterations, a nonnegative integer.
#'   Use zero to return the initial coordinates without optimizing.
#' @param pca If \code{TRUE}, apply PCA to reduce the dimensionality of
#'   \code{X} before any perplexity calibration, but after apply any scaling
#'   and filtering. The number of principal components to keep is specified by
#'   \code{initial_dims}. You may alternatively set this value to
#'   \code{"whiten"}, in which case \code{X} is also whitened, i.e. the
#'   principal components are scaled by the inverse of the square root of the
#'   equivalent eigenvalues, so that the variance of component is 1.
#' @param initial_dims If carrying out PCA or whitening, the number of
#'   principal components to keep. PCA runs when this is no greater than
#'   \code{min(nrow(X) - 1, ncol(X))} after scaling and filtering.
#'   Otherwise input preprocessing is skipped.
#' @param method A neighbor embedding method. See "Details" and
#'   "Method-specific options" for greater control. A string or a list starting
#'   with that string uses the same constructor and shared controls. Named
#'   options in the list override the corresponding top-level values.
#'   Built-in methods warn once per call if the selected constructor does
#'   not accept an explicitly supplied, non-\code{NULL} \code{inp_kernel},
#'   \code{nn} or \code{theta}. Invalid combinations can still be errors.
#'   Constructor-specific defaults apply to other method options. A custom
#'   constructor function receives perplexity and any explicitly supplied
#'   shared controls present in its formals.
#' @param min_cost If the cost falls below this value, the optimization will
#'   stop early.
#' @param tol If the relative tolerance, averaged over the number of iterations
#'   between successive cost values calculations, falls below this value, the
#'   optimization will stop early. If there is another stage in the optimization
#'   to come then the next stage begins immediately. Otherwise, the optimization
#'   finishes. For \code{tol_wait} iterations after early exaggeration finished,
#'   early stopping will not occur.
#' @param g2tol If the 2-norm (i.e the magnitude) of the gradient vector falls
#'   below this value, stop early. This is off by default and the \code{tol}
#'   parameter is probably more reliable, but for some combinations of
#'   parameters, you may see the cost value plateauing and apparently the
#'   tolerance value falling below \code{tol} but termination not occurring:
#'   this means that the cost function is very slightly increasing. This is
#'   probably a numerical precision issue rather than divergence occuring, so in
#'   this case, use the gradient norm to stop early.
#' @param epoch_callback Function to call after each epoch. See the
#'   "Visualization callback" section. By default the current set of
#'   coordinates will be plotted. Set to\code{FALSE} or \code{NULL} to turn
#'   this off.
#' @param epoch After every \code{epoch} number of steps, calculates and
#'   displays the cost value and calls \code{epoch_callback}, if supplied.
#' @param momentum Initial momentum for the default delta-bar-delta optimizer.
#' @param final_momentum Final momentum value. If
#'   \code{late_exaggeration_factor > 1}, then during late exaggeration, the
#'   momentum is switched back to \code{momentum} from this value.
#' @param mom_switch_iter Iteration at which the momentum will switch from
#'   \code{momentum} to \code{final_momentum}. If
#'   \code{exaggeration_factor > 1}, then this should occur at some point
#'   after \code{stop_lying_iter} (default is 150 iterations after). If
#'   the early exaggeration phase stops early, this value is treated as being
#'   relative to when early exaggeration stops, to avoid wasting iterations
#'   at the lower momentum value. For example, if \code{stop_lying_iter = 100}
#'   and \code{mom_switch_iter = 250} (the defaults), but early exaggeration
#'   converges at iteration 50, the switch iteration will occur at iteration
#'   150.
#' @param eta Learning rate for delta-bar-delta. A positive number gives a
#'   fixed rate. \code{"optsne"} fixes it at the number of observations divided
#'   by \code{exaggeration_factor}. \code{"openTSNE"} uses \eqn{N/(4\alpha)},
#'   where \eqn{N} is the number of observations and \eqn{\alpha} is the
#'   current exaggeration factor (1 outside exaggeration). The 4 accounts for
#'   the factor of 4 in the smallvis t-SNE gradient.
#' @param min_gain Minimum gradient descent step size.
#' @param opt Optional optimizer specification. Optimizer names are
#'   case-insensitive. Built-in names such as \code{"nag"} and \code{"dbd"}
#'   always select the smallvis implementation. When omitted, delta-bar-delta
#'   uses the top-level \code{eta}, \code{momentum}, \code{final_momentum},
#'   \code{mom_switch_iter} and \code{min_gain}. When supplying \code{opt},
#'   set optimizer parameters in the list, including for \code{"dbd"}.
#'   Omitted list entries use that optimizer's defaults. See "Alternative
#'   optimizers".
#' @param exaggeration_factor Numerical value to multiply input probabilities
#'   by during early exaggeration. Values from 4 to 12 are common for random
#'   starts. Methods without an exaggeration function, including metric MDS
#'   and Elastic Embedding, require both exaggeration factors to be 1.
#' @param stop_lying_iter Iteration at which early exaggeration is turned
#'   off.
#' @param late_exaggeration_factor Numerical value to multiply input
#'   probabilities by, during the late exaggeration phase (Linderman and
#'   co-workers, 2017). Smaller values than used with \code{exaggeration_factor}
#'   seem better here (e.g. around 1.5-2).
#' @param start_late_lying_iter Iteration at which to start late exaggeration
#'   (Linderman and co-workers, 2017). Applies \code{late_exaggeration_factor}
#'   after the specified iteration until the end of the optimization. For
#'   \code{max_iter = 1000}, \code{start_late_lying_iter = 900} is suggested.
#'   If the main optimization stops early due to the convergence tolerance being
#'   reached, the late exaggeration stage will start immediately, for the same
#'   relative number of iterations, e.g. if \code{max_iter = 1000} and
#'   \code{start_late_lying_iter = 900}, but the optimization converges at
#'   iteration 800, then late exaggeration will be started between iterations
#'   801 and 900, so that you still only get 100 iterations of late
#'   exaggeration, rather than 200 (which is unlikely to be what you wanted).
#' @param iter0_cost If \code{TRUE} and the method has an objective, calculate
#'   the initial cost when logging progress (\code{verbose = TRUE}) or
#'   returning extra results (\code{ret_extra}).
#' @param ee_mon_epoch If non-\code{NULL}, then this is the number of iterations
#'   between epochs during early exaggeration, and which overrides the value
#'   provided by \code{epoch}. In this mode, the early exaggeration monitoring
#'   of the average relative rate of change in the cost as used in the opt-SNE
#'   method (Belkina and co-workers, 2018) is used and the \code{tol} parameter
#'   is ignored.
#' @param ee_mon_wait If \code{ee_mon_epoch} is non-\code{NULL}, then wait this
#'   number of iterations before monitoring the relative rate of change of the
#'   cost function during early exaggeration.
#' @param ee_mon_buffer If \code{ee_mon_epoch} is non-\code{NULL}, then ignore
#'   this number of occurences of the relative rate of change of the cost
#'   function decreasing, which would otherwise signal termination of
#'   the early exaggeration stage. This is to prevent erroneous termination of
#'   early exaggeration under conditions when the cost can fluctuate noisily.
#' @param tol_wait Wait this number of iterations during standard optimization
#'   (i.e. after early exaggeration, if any), before applying the relative
#'   tolerance early stopping criterion controlled by \code{tol}.
#' @param ret_extra If \code{TRUE}, return value is a list containing additional
#'   values associated with the embedding; otherwise just the output
#'   coordinates. You may also provide a vector of names of potentially large or
#'   expensive-to-calculate values to return, which will be returned in addition
#'   to those value which are returned when this value is \code{TRUE}. See the
#'   \code{Value} section for details.
#' @param n_threads Nonnegative integer number of worker threads. Default is
#'   0, which means no multi-threading. Mainly affects the calculation of things
#'   like distance matrices and perplexity calibration if you set
#'   \code{use_cpp = TRUE}. The thread count also applies to neighbor search,
#'   Barnes-Hut forces, and FFT sparse edge calculations.
#' @param use_cpp If \code{TRUE} use multi-threaded C++ code for some
#'   calculations. Default is \code{FALSE}. This won't speed up all steps and
#'   you will want to use this in conjunction with \code{n_threads}. The
#'   specialized gradient and Student-weight kernels require two output
#'   dimensions. Other dimensions use the general R calculations for those
#'   steps.
#' @param eps Set epsilon for avoiding division-by-zero errors. Default is
#'   \code{.Machine$double.eps}, but if you see inconsistent convergence results
#'   with optimizer that should be reducing the cost each iteration, then try
#'   setting this to a larger value, e.g. between \code{1e-3 - 1e-9}. For
#'   Barnes-Hut, mutual-tree, hybrid, and FFT t-SNE, epsilon is added to the sum of non-self Student
#'   weights in both the cost and gradient. The Barnes-Hut tree uses only the
#'   coordinates.
#'   When floating-point precision limits subdivision, a terminal leaf stores
#'   distinct coordinates as separate groups.
#'   Barnes-Hut SSNE uses unfloored Gaussian output affinities and ignores
#'   \code{eps}.
#'   Barnes-Hut and FFT SNeRV and reverse-KL SNE use a positive \code{eps}
#'   to floor the input affinities and leave the output affinities unfloored.
#'   Barnes-Hut UMAP and t-UMAP and all three approximate Jensen-Shannon SNE methods require a positive
#'   epsilon.
#' @param theta Tree opening threshold. The default is \code{0.5} for
#'   Barnes-Hut and mutual-tree UMAP, and \code{0.35} for other mutual trees. Smaller values open more
#'   cells. Zero evaluates the repulsive sum exactly for the chosen input
#'   affinities. Set this directly or in the \code{method} list.
#' @param bh If \code{TRUE}, approximate repulsive interactions with Barnes-Hut
#'   (van der Maaten, 2014). Available for \code{"tsne"}, \code{"ssne"},
#'   \code{"hssne"}, \code{"dhssne"}, \code{"snerv"}, \code{"rklsne"},
#'   \code{"tee"}, \code{"largevis"}, \code{"umap"}, \code{"tumap"},
#'   \code{"jssne"}, \code{"hlsne"}, and \code{"chsne"} in two dimensions.
#'   SSNE, HSSNE, dynamic HSSNE, SNeRV, reverse-KL SNE, TEE, LargeVis, t-UMAP,
#'   Jensen-Shannon SNE, Hellinger SNE, and chi-squared SNE use
#'   \code{inp_kernel = "nngaussian"} by default and also accept \code{"knn"}.
#'   For UMAP, the input kernel is \code{"skd"} (smooth kNN affinities).
#'   t-UMAP also accepts \code{"skd"}. These modes use approximate neighbor
#'   search by default. Use \code{nn = "exact"} for exact neighbor lookup.
#' @param inp_kernel UMAP and ibUMAP accept \code{"precomputed"} for a sparse
#'   fuzzy membership graph (see Repulsion methods). For t-SNE-like methods, determines how the input
#'   similarities are calculated. Possible values are:
#'   \itemize{
#'   \item{\code{"gaussian"}} Gaussian kernel using the target
#'   \code{perplexity}.
#'   \item{\code{"nngaussian"}} Gaussian kernel using the target
#'   \code{perplexity} but similarities beyond the nearest neighbors of each
#'   observation are set to zero. The number of nearest neighbors is three
#'   times the \code{perplexity}. For large datasets, this is faster than
#'   \code{"gaussian"}, with only a negligible loss of accuracy.
#'   \item \code{"knn"}} k-nearest neighbors kernel. Only the \code{perplexity}
#'   nearest neighbors of each observation are considered and each are given
#'   a similarity of \code{1/perplexity}. This can be a lot faster than using
#'   \code{"nngaussian"} as fewer neighbors need to be found.
#' @param nn Method for finding neighbors for t-SNE and Barnes-Hut neighbor
#'   input kernels. Possible values are:
#'  \itemize{
#'  \item{\code{"exact"}} Exact nearest neighbors.
#'  \item{\code{"approximate"}} Approximate nearest neighbors.
#'  }
#'  Approximate nearest neighbors are faster for large datasets and usually the
#'  small loss in accuracy is not a problem. The default is \code{NULL}, where
#'  each method gets to choose the best method for its needs. Precomputed
#'  distance inputs use exact neighbor lookup.
#' @param verbose If \code{TRUE}, log progress messages to the console.
#' @param neighbors Optional list of precomputed nearest neighbors for
#'   methods using the \code{"knn"}, \code{"nngaussian"}, or
#'   \code{"skd"} input kernel. Supply equally sized matrices \code{idx}
#'   (one-based row indices) and \code{dist} (finite, nonnegative, unsquared
#'   distances).
#'   Match the row order of \code{X} and list non-self neighbors in distance
#'   order, with no duplicate indices. A self entry is optional and is skipped.
#'   Leave \code{nn} unset. Supply a single numeric perplexity (a whole number
#'   for \code{"knn"}). Each row needs \code{perplexity} non-self neighbors for
#'   \code{"knn"}, or \code{floor(3 * perplexity)} for \code{"nngaussian"},
#'   capped at the number of other observations. For \code{"skd"}, the
#'   neighborhood size includes self, so each row needs
#'   \code{floor(perplexity) - 1} non-self neighbors. The supplied graph
#'   defines the input affinities regardless of scaling or PCA.
#' @return If \code{ret_extra} is \code{FALSE}, the embedded output coordinates
#'   as a matrix. Otherwise, a list with the following items:
#' \itemize{
#' \item{\code{Y}} Matrix containing the embedded output coordinates.
#' \item{\code{N}} Number of objects.
#' \item{\code{origD}} Dimensionality of the input data.
#' \item{\code{scale}} Scaling applied to input data, as specified by the
#'   \code{scale} parameter.
#' \item{\code{Y_init}} Initialization type of the output coordinates, as
#'   specified by the \code{Y_init} parameter, or if a matrix was used, this will
#'   contain the string \code{"matrix"}.
#' \item{\code{iter}} Number of iterations the optimization carried out.
#' \item{\code{time_secs}} Time taken for the embedding, in seconds.
#' \item{\code{perplexity}} Target perplexity of the input probabilities, as
#'   specified by the \code{perplexity} parameter.
#' \item{\code{costs}} Contributions to the objective evaluated at the returned
#'   coordinates, after removing exaggeration. Their sum is the final objective.
#'   ASNE and its bandwidth variants report one conditional KL divergence per
#'   row. Other dense methods generally group pairwise terms by column.
#'   Barnes-Hut and FFT methods return a single scalar objective.
#' \item{\code{itercosts}} Objective values recorded at epochs. This history
#'   can be empty if an optimizer stops before the first epoch. Values recorded
#'   during exaggeration need not match the final unexaggerated objective.
#' \item{\code{opt}} List containing optimization parameters. For the default
#'   delta-bar-delta method, \code{mom_switch_iter}, \code{momentum},
#'   \code{final_momentum} and \code{eta}. Otherwise, the contents of the
#'   \code{opt} parameter argument.
#' \item{\code{exaggeration_factor}} Multiplier of the input probabilities
#'   during the early exaggeration phase.
#' \item{\code{stop_lying_iter}} Iteration at which early exaggeration is
#'   stopped, as specified by the \code{stop_lying_iter} parameter.
#' \item{\code{late_exaggeration_factor}} Multiplier of the input probabilities
#'   during the late exaggeration phase.
#' \item{\code{start_late_lying_iter}} Iteration at which late exaggeration is
#'   applied, if the optimization reached that stage.
#' \item{\code{pca_dims}} If PCA was carried out to reduce the initial
#'   dimensionality of the input, the number of components retained, as
#'   specified by the \code{initial_dims} parameter.
#' \item{\code{whiten_dims}} If PCA whitening was carried out to reduce the
#'   dimensionality of the input, the number of components retained, as
#'   specified by the \code{initial_dims} parameter.
#' \item{\code{G2norm}} The 2-norm of the gradient on the final iteration.
#'   A rough measure of convergence.
#' }
#' Additionally, if you set \code{ret_extra} to a vector of names, these will
#' be returned in addition to the values given above. The available optional
#' values are:
#' \itemize{
#' \item{\code{X}} The input data, after filtering and scaling.
#' \item{\code{P}} The input probabilities.
#' \item{\code{Q}} The output probabilities.
#' \item{\code{DX}} Input distance matrix. The same as \code{X} when the input
#'   data is already a distance matrix.
#' \item{\code{DY}} Output coordinate distance matrix.
#' \item{\code{termination_reason}} A single string explaining why the fit
#' ended. Possible values are \code{"initialization_only"} when no iterations
#' ran, \code{"max_iter"} for the iteration limit, \code{"min_cost"} for the
#' objective cutoff, \code{"tol"} for relative objective tolerance,
#' \code{"g2tol"} for gradient norm tolerance, and \code{"optimizer"} when
#' the optimizer reported termination. When multiple epoch criteria end the
#' fit, the first of \code{"min_cost"}, \code{"tol"}, and \code{"g2tol"}
#' applies. A criterion that only advances to another optimization stage
#' does not set the termination reason.
#' }
#'
#' The following additional optional values are available only if the SNE-style
#' perplexity calibration was used as part of the embedding method:
#'
#' \itemize{
#' \item{\code{perplexity_fallback_rows}} Sorted one-based row indices in
#' the original input whose calibration used fallback affinities. An empty
#' integer vector means calibration ran and no row fell back. Multiscale
#' calibration reports the union across scales. Intrinsic dimensionality
#' perplexity selection reports rows from the selected calibration. The field
#' is omitted for kernels that do not run SNE-style perplexity calibration.
#' \item{\code{V}} Input affinities (un-normalized weights used to generate
#' \code{P}).
#' \item{\code{beta}} Precisions (inverse standard deviation) of the input
#' kernel functions. Only available if the gaussian kernel was used.
#' \item{\code{dint}} Intrinsic dimensionalities associated with the input
#' affinities. Only available if the gaussian kernel was used.
#' \item{\code{adegin}} In-degree (column sums) from the un-normalized,
#' un-symmetrized affinity matrix.
#' \item{\code{adegout}} Out-degree (row sums) from the un-normalized,
#' un-symmetrized affinity matrix.
#' \item{\code{adegc}} Degree centrality (average of in-degree and out-degree)
#' from the un-normalized, un-symmetrized affinity matrix.
#' \item{\code{pdeg}} Degree values from the probability matrix. This is always
#' the column sums of the P matrix: For row-normalized P matrices, rows sum to
#' one, so aren't informative and for symmetrized P matrices, the column sum and
#' row sums are identical.
#' }
#'
#' @examples
#' embedding <- smallvis(
#'   iris, Y_init = "spca", perplexity = 30, max_iter = 250,
#'   epoch_callback = FALSE, n_threads = 1, verbose = FALSE
#' )
#' plot(embedding, col = as.integer(iris$Species), pch = 19)
#'
#' \dontrun{
#'
#' # tsne is the default. verbose = TRUE logs progress to console
#' # Also automatically uses github vizier package for plotting coordinates
#' # during optimization
#' tsne_iris <- smallvis(iris, perplexity = 50, verbose = TRUE)
#'
#' # Can use a custom epoch_callback for visualization
#' colors = grDevices::rainbow(length(unique(iris$Species)))
#' names(colors) = unique(iris$Species)
#' ecb = function(x, y) {
#'   plot(x, t = 'n')
#'   text(x, labels = iris$Species, col = colors[iris$Species])
#' }
#' tsne_iris <- smallvis(iris, epoch_callback = ecb, perplexity = 50, verbose = TRUE)
#'
#' # To turn off visualization entirely:
#' tsne_iris <- smallvis(iris, epoch_callback = FALSE, perplexity = 50, verbose = TRUE)
#'
#' # Try the LargeVis cost function, using its default parameters:
#' largevis_iris <- smallvis(iris, method = "largevis", epoch_callback = ecb,
#'                           perplexity = 50, verbose = TRUE)
#'
#' # Use a list with the method parameter for more control over LargeVis
#' largevis_iris <- smallvis(iris, method = list("largevis", gamma = 1),
#'                           epoch_callback = ecb, perplexity = 50, verbose = TRUE)
#'
#' # Use the UMAP cost function and input weights (perplexity here refers to the
#' # smoothed number of nearest neighbors)
#' umap_iris <- smallvis(iris, method = "umap", eta = 0.1,
#'                       epoch_callback = ecb, perplexity = 50, verbose = TRUE)
#'
#' # Can also control extra UMAP parameters via a list
#' umap_iris <- smallvis(iris, method = list("umap", gr_eps = 0.01), eta = 0.01,
#'                       epoch_callback = ecb, perplexity = 50, verbose = TRUE)
#'
#' # Make embedding deterministic by initializing with scaled PCA scores
#' tsne_iris_spca <- smallvis(iris, epoch_callback = ecb, perplexity = 50, Y_init = "spca",
#'                            exaggeration_factor = 4)
#'
#' # Or use Laplacian Eigenmap for initialization (no exaggeration needed)
#' tsne_iris_lap <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
#'                           Y_init = "laplacian")
#'
#' # Return extra details about the embedding
#' tsne_iris_extra <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
#'                             Y_init = "spca", ret_extra = TRUE)
#'
#' # Return even more details (which can be slow to calculate or take up a lot of memory)
#' tsne_iris_xextra <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
#'                              Y_init = "spca", ret_extra = c("P", "Q", "X", "DX", "DY"))
#'
#' # Reduce initial dimensionality to 3 via PCA
#' # (But you would normally do this with a much larger dataset)
#' tsne_iris_pca <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
#'                           pca = TRUE, initial_dims = 3)
#'
#' # Or use PCA whitening, so all columns of X have variance = 1
#' tsne_iris_whiten <- smallvis(iris, epoch_callback = ecb, perplexity = 50,
#'                              pca = "whiten", initial_dims = 3)
#'
#' # Classical momentum optimization instead of delta-bar-delta
#' umap_iris_mom <- smallvis(iris, scale = FALSE, opt = list("mom", eta = 1e-2, mu = 0.8),
#'                           method = "umap", Y_init = "spca")
#'
#' # L-BFGS optimization via the mize package
#' umap_iris_lbfgs <- smallvis(iris, scale = FALSE, opt = list("l-bfgs", c1 = 1e-4, c2 = 0.9),
#'                             method = list("umap", gr_eps = 0),
#'                             Y_init = "spca", max_iter = 300)
#' # L-BFGS controlling maximum number of gradient evaluations and a further stopping
#' # criterion for when the step size gets too small
#' umap_iris_lbfgs <- smallvis(iris, scale = FALSE, opt = list("l-bfgs", max_gr = 1000,
#'                             step_tol = 1e-6), method = list("umap", gr_eps = 0),
#'                             Y_init = "spca", max_iter = 300)
#' ## Example using distance matrix
#' # Use gmmds: metric MDS using geodesic distances estimated from kNN distances
#' # k is set via the perplexity argument. Use an epoch callback to get useful color
#' # in the visualization
#' iris_gmmds <- smallvis(dist(iris[, -5]),
#'                        epoch_callback = function(Y) { plot(Y, col = iris$Species) },
#'                        method = "gmmds", max_iter = 200, perplexity = 8, eta = 1e-4,
#'                        Y_init = "spca")
#' # The above should give equivalent results to the following version,
#' # which uses the original data rather than a distance matrix.
#' iris_gmmds <- smallvis(iris, method = "gmmds", max_iter = 400, perplexity = 8, eta = 1e-4,
#'                        Y_init = "spca")
#'
#' # Let smallvis choose an appropriate perplexity for you using the
#' # Intrinsic Dimensionality Perplexity
#' tsne_iris_idp <- smallvis(iris, epoch_callback = ecb, perplexity = "idp", Y_init = "spca",
#'                            exaggeration_factor = 4)
#'
#' # Use your own IDP candidate perplexities by supplying a vector
#' tsne_iris_idp <- smallvis(iris, epoch_callback = ecb, perplexity = list("idp", 3:12),
#'                           Y_init = "spca", exaggeration_factor = 4)
#'
#' # Early Exaggeration
#' tsne_early_ex <- smallvis(iris, exaggeration_factor = 4, stop_lying_iter = 100)
#'
#' # DBD with the openTSNE learning rate through both phases
#' smallvis(iris, eta = "openTSNE", exaggeration_factor = 12,
#'          stop_lying_iter = 250, mom_switch_iter = 250,
#'          epoch_callback = FALSE)
#'
#' # Lambert's optimizer, with its original unexaggerated objective
#' smallvis(iris, opt = list("nag", eta = 1, mu = 0.995, scale_grad = 0.01),
#'          epoch_callback = FALSE)
#'
#' # Also late exaggeration to improve cluster separation
#' tsne_late_ex <- smallvis(iris, exaggeration_factor = 4, stop_lying_iter = 100,
#'                          late_exaggeration_factor = 1.5, start_late_lying_iter = 900)
#'
#' # FFT t-SNE with the default FFT backend
#' fft_iris <- smallvis(iris, method = list("tsne", repulsion = "fft"))
#'
#' # Settings for a large fit with saved neighbors and zufft installed
#' # smallvis(X, neighbors = nn,
#' #          method = list("tsne", repulsion = "fft",
#' #                        fft_backend = "zufft"),
#' #          n_threads = 4, Y_init = "spca", eta = "optsne",
#' #          exaggeration_factor = 12, stop_lying_iter = 250, max_iter = 500)
#'
#' # Barnes-Hut, approximate nearest neighbors, multi-threading settings
#' # recommended for large datasets
#' bhtsne_iris <- smallvis(iris, bh = TRUE, n_threads = 4, perplexity = 30,
#'                         nn = "approximate", inp_kernel = "knn",
#'                         exaggeration_factor = 12, stop_lying_iter = 250,
#'                         Y_init = "spca")
#' }
#' @references
#' Linderman, G. C., Rachh, M., Hoskins, J. G., Steinerberger, S., & Kluger,
#' Y. (2019). Fast interpolation-based t-SNE for improved visualization of
#' single-cell RNA-seq data. \emph{Nature Methods}, 16, 243--245.
#' \doi{10.1038/s41592-018-0308-4}
#'
#' Belkin, M., & Niyogi, P. (2002).
#' Laplacian eigenmaps and spectral techniques for embedding and clustering.
#' In \emph{Advances in neural information processing systems}
#' (pp. 585-591).
#' \url{http://papers.nips.cc/paper/1961-laplacian-eigenmaps-and-spectral-techniques-for-embedding-and-clustering.pdf}
#'
#' Belkina, A. C., Ciccolella, C. O., Anno, R., Spidlen, J., Halpert, R., & Snyder-Cappione, J. (2018).
#' Automated optimal parameters for T-distributed stochastic neighbor embedding improve visualization and allow analysis of large datasets.
#' \emph{bioRxiv}, 451690.
#' \url{https://www.biorxiv.org/content/10.1101/451690v2.abstract}
#'
#' De Bodt, C., Mulders, D., Verleysen, M., & Lee, J. A. (2018).
#' Perplexity-free t-SNE and twice Student tt-SNE.
#' In \emph{European Symposium on Artificial Neural Networks, Computational Intelligence and Machine Learning (ESANN 2018)} (pp. 123-128).
#' \url{http://hdl.handle.net/2078.1/200844}
#'
#' Borg, I., & Groenen, P. J. (2005).
#' \emph{Modern multidimensional scaling: Theory and applications.}
#' Springer Science & Business Media.
#'
#' Carreira-Perpinan, M. A. (2010, June).
#' The Elastic Embedding Algorithm for Dimensionality Reduction.
#' In \emph{Proceedings of the 27th International Conference on Machine Learning (ICML-10)} (pp. 167-174).
#'
#' Cook, J., Sutskever, I., Mnih, A., & Hinton, G. E. (2007).
#' Visualizing similarity data with a mixture of maps.
#' In \emph{International Conference on Artificial Intelligence and Statistics} (pp. 67-74).
#'
#' Hinton, G. E., & Roweis, S. T. (2002).
#' Stochastic neighbor embedding.
#' In \emph{Advances in neural information processing systems} (pp. 833-840).
#'
#' Im, D. J., Verma, N., & Branson, K. (2018).
#' Stochastic Neighbor Embedding under f-divergences.
#' \emph{arXiv preprint} \emph{arXiv}:1811.01247.
#' \url{https://arxiv.org/abs/1811.01247}
#'
#' Kobak, D., & Berens, P. (2018).
#' The art of using t-SNE for single-cell transcriptomics.
#' \emph{bioRxiv}, 453449.
#' \url{https://doi.org/10.1101/453449}
#'
#' Lee, J. A., Renard, E., Bernard, G., Dupont, P., & Verleysen, M. (2013).
#' Type 1 and 2 mixtures of Kullback-Leibler divergences as cost functions in
#' dimensionality reduction based on similarity preservation.
#' \emph{Neurocomputing}, \emph{112}, 92-108.
#'
#' Linderman, G. C., & Steinerberger, S. (2017).
#' Clustering with t-SNE, provably.
#' \emph{arXiv preprint} \emph{arXiv}:1706.02582.
#' \url{https://arxiv.org/abs/1706.02582}
#'
#' Linderman, G. C., Rachh, M., Hoskins, J. G., Steinerberger, S., & Kluger, Y. (2017).
#' Efficient Algorithms for t-distributed Stochastic Neighborhood Embedding.
#' \emph{arXiv preprint} \emph{arXiv}:1712.09005.
#' \url{https://arxiv.org/abs/1712.09005}
#'
#' McInnes, L., & Healey, J. (2018).
#' UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction
#' \emph{arXiv preprint} \emph{arXiv}:1802.03426.
#' \url{https://arxiv.org/abs/1802.03426}
#'
#' Narayan, K. S., Punjani, A., & Abbeel, P. (2015, June).
#' Alpha-Beta Divergences Discover Micro and Macro Structures in Data.
#' In \emph{Proceedings of the 32nd International Conference on Machine Learning (ICML-14)}
#' (pp 796-804).
#' \url{http://proceedings.mlr.press/v37/narayan15.html}
#'
#' Schubert, E., & Gertz, M. (2017, October).
#' Intrinsic t-stochastic neighbor embedding for visualization and outlier detection.
#' In \emph{International Conference on Similarity Search and Applications}
#' (pp. 188-203). Springer, Cham.
#' \url{https://doi.org/10.1007/978-3-319-68474-1_13}
#'
#' Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016, April).
#' Visualizing large-scale and high-dimensional data.
#' In \emph{Proceedings of the 25th International Conference on World Wide Web}
#' (pp. 287-297).
#' International World Wide Web Conferences Steering Committee.
#' \url{https://arxiv.org/abs/1602.00370}
#'
#' Tenenbaum, J. B., De Silva, V., & Langford, J. C. (2000).
#' A global geometric framework for nonlinear dimensionality reduction.
#' \emph{Science}, \emph{290}(5500), 2319-2323.
#' \url{https://dx.doi.org/10.1126/science.290.5500.2319}
#'
#' Van der Maaten, L., & Hinton, G. (2008).
#' Visualizing data using t-SNE.
#' \emph{Journal of Machine Learning Research}, \emph{9} (2579-2605).
#' \url{http://www.jmlr.org/papers/v9/vandermaaten08a.html}
#'
#' Van der Maaten, L. (2014).
#' Accelerating t-SNE using tree-based algorithms.
#' \emph{Journal of Machine Learning Research}, \emph{15}(1) (3221-3245).
#' \url{https://jmlr.org/papers/v15/vandermaaten14a.html}
#'
#' Venna, J., Peltonen, J., Nybo, K., Aidos, H., & Kaski, S. (2010).
#' Information retrieval perspective to nonlinear dimensionality reduction for
#' data visualization.
#' \emph{Journal of Machine Learning Research}, \emph{11}, 451-490.
#'
#' Vladymyrov, M., & Carreira-Perpinan, M. A. (2012).
#' Partial-Hessian Strategies for Fast Learning of Nonlinear Embeddings.
#' In \emph{Proceedings of the 29th International Conference on Machine Learning (ICML-12)}
#' (pp. 345-352).
#'
#' Yang, Z., King, I., Xu, Z., & Oja, E. (2009).
#' Heavy-tailed symmetric stochastic neighbor embedding.
#' In \emph{Advances in neural information processing systems}
#' (pp. 2169-2177).
#'
#' Yang, Z., Peltonen, J., & Kaski, S. (2014).
#' Optimization equivalence of divergences improves neighbor embedding.
#' In \emph{Proceedings of the 31st International Conference on Machine Learning (ICML-14)}
#' (pp. 460-468).
#'
#' Yang, Z., Peltonen, J., & Kaski, S. (2015).
#' Majorization-Minimization for Manifold Embedding.
#' In \emph{Proceedings of the 18th International Conference on Artificial Intelligence and Statistics (AISTATS 2015)}
#' (pp. 1088-1097).
#'
#' Zhou, Y., & Sharpee, T. (2018).
#' Using global t-SNE to preserve inter-cluster data structure.
#' \emph{bioRxiv}, 331611.
#' \url{https://doi.org/10.1101/331611}
#'
#' @export
smallvis <- function(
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
  epoch = max(1, base::round(max_iter / 10)),
  min_cost = 0,
  tol = 1e-7,
  g2tol = NULL,
  momentum = 0.5,
  final_momentum = 0.8,
  mom_switch_iter = stop_lying_iter + 150,
  eta = 500,
  min_gain = 0.01,
  opt = list("dbd"),
  exaggeration_factor = 1,
  stop_lying_iter = max(1, floor(max_iter / 10)),
  late_exaggeration_factor = 1,
  start_late_lying_iter = max_iter - max(1, floor(max_iter / 10)),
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
) {
  do.call(smallvis_run, as.list(match.call())[-1], envir = parent.frame())
}

# The public entry point keeps its signature; repeats supply a prepared input
# only through this private runner.
smallvis_run <- function(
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
  epoch = max(1, base::round(max_iter / 10)),
  min_cost = 0,
  tol = 1e-7,
  g2tol = NULL,
  momentum = 0.5,
  final_momentum = 0.8,
  mom_switch_iter = stop_lying_iter + 150,
  eta = 500,
  min_gain = 0.01,
  opt = list("dbd"),
  exaggeration_factor = 1,
  stop_lying_iter = max(1, floor(max_iter / 10)),
  late_exaggeration_factor = 1,
  start_late_lying_iter = max_iter - max(1, floor(max_iter / 10)),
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
  calibration = c("bisection", "newton"),
  prepared = NULL,
  prepare_only = FALSE,
  neighbor_perplexities = numeric(),
  warn_unused = TRUE
) {
  is_ibumap <- is_ibumap_method(method)
  if (is_ibumap) {
    if (missing(perplexity)) {
      perplexity <- 15
    }
    if (missing(Y_init)) {
      Y_init <- "normlaplacian"
      if (missing(Y_init_sdev)) Y_init_sdev <- 1
    }
    if (!missing(theta)) {
      stop("ibUMAP has no tree opening threshold", call. = FALSE)
    }
    if (missing(max_iter)) {
      max_iter <- 200L
    }
    if (missing(eta)) {
      eta <- 1
    }
    if (missing(opt)) {
      opt <- list("steepd", eta = eta)
    }
    opt <- as.list(opt)
    if (is.null(opt$eta)) {
      opt$eta <- 1
    }
  }
  opt_key <- optimizer_key(opt)
  if (is_ibumap) {
    if (
      !opt_key %in% c("steepd", "nag") ||
        !is.numeric(opt$eta) ||
        length(opt$eta) != 1L ||
        !is.finite(opt$eta) ||
        opt$eta <= 0
    ) {
      stop(
        "ibUMAP uses steepd or nag with a positive initial eta",
        call. = FALSE
      )
    }
  }
  check_count(max_iter, "max_iter", 0L)
  if (isTRUE(epoch_callback)) {
    epoch_callback <- make_smallvis_cb(X)
  } else if (isFALSE(epoch_callback)) {
    epoch_callback <- NULL
  } else if (
    !is.null(epoch_callback) &&
      (!is.function(epoch_callback) ||
        !length(formals(epoch_callback)) %in% 1:5)
  ) {
    stop(
      "epoch_callback must be TRUE, FALSE, NULL or a function with one to five arguments",
      call. = FALSE
    )
  }

  if (exaggeration_factor != 1) {
    check_count(stop_lying_iter, "stop_lying_iter", 1L)
  }

  if (late_exaggeration_factor != 1) {
    check_count(start_late_lying_iter, "start_late_lying_iter", 1L)
  }

  if (exaggeration_factor != 1 && late_exaggeration_factor != 1) {
    if (start_late_lying_iter < stop_lying_iter) {
      stop("start_late_lying_iter must be >= stop_lying_iter", call. = FALSE)
    }
  }

  start_time <- NULL
  ret_optionals <- c()
  if (methods::is(ret_extra, "character")) {
    ret_optionals <- ret_extra
    ret_extra <- TRUE
  }

  if (ret_extra) {
    start_time <- Sys.time()
  }

  initialize_cost <- is.null(prepared)
  if (initialize_cost) {
    prepared <- prepare_smallvis_input(
      X,
      method,
      perplexity,
      k,
      scale,
      pca,
      initial_dims,
      eps,
      n_threads,
      use_cpp,
      theta,
      inp_kernel,
      nn,
      bh,
      supplied = names(match.call()),
      warn_unused = warn_unused,
      verbose = verbose,
      neighbors = neighbors,
      neighbor_perplexities = neighbor_perplexities
    )
  }
  X <- prepared$X
  n <- prepared$n
  pca <- prepared$pca
  whiten <- prepared$whiten
  original_dims <- prepared$original_dims
  cost_fn <- prepared$cost_fn
  perplexity <- prepared$perplexity
  use_cpp <- prepared$use_cpp
  n_threads <- prepared$n_threads

  # Fail early as possible if matrix initializer is invalid
  if (methods::is(Y_init, "matrix")) {
    if (nrow(Y_init) != n || ncol(Y_init) != k) {
      stop(
        "Y_init matrix does not match necessary configuration for X",
        call. = FALSE
      )
    }
  }

  # Optimizer
  default_dbd <- missing(opt)
  opt_list <- if (default_dbd) {
    list(
      "dbd",
      momentum = momentum,
      final_momentum = final_momentum,
      mom_switch_iter = mom_switch_iter,
      eta = eta,
      min_gain = min_gain,
      verbose = verbose
    )
  } else {
    as.list(opt)
  }
  if (opt_key %in% c("dbd", "ndbd") && identical(opt_list$eta, "optsne")) {
    opt_list$eta <- n / exaggeration_factor
    tsmessage(verbose, "Using opt-SNE learning rate = ", formatC(opt_list$eta))
  }
  opt <- opt_create(opt_list, verbose = verbose, key = opt_key)
  has_objective <- !is.null(cost_fn$pfn)
  exaggerating <- exaggeration_factor != 1 || late_exaggeration_factor != 1
  if (exaggerating && !has_objective) {
    stop("Exaggeration is unavailable for this UMAP update", call. = FALSE)
  }
  if (exaggerating && !is.function(cost_fn$exaggerate)) {
    stop(
      "This method does not support exaggeration. ",
      "Set exaggeration_factor and late_exaggeration_factor to 1.",
      call. = FALSE
    )
  }
  phase_rate <- identical(opt$eta, "openTSNE")
  if (phase_rate) {
    factors <- c(exaggeration_factor, late_exaggeration_factor)
    if (any(!is.finite(factors) | factors <= 0)) {
      stop(
        "The openTSNE learning rate requires positive finite exaggeration",
        call. = FALSE
      )
    }
    opt$eta <- n / 4
  }

  if (nnat(opt$smallvis_uses_function) && exaggerating) {
    stop(
      "Optimizer '",
      opt$name,
      "' cannot be used with early or late exaggeration because smallvis ",
      "does not provide a matching cost function for exaggerated gradients. ",
      "Set exaggeration_factor and late_exaggeration_factor to 1, or use a ",
      "gradient-only optimizer such as 'dbd' or 'adam'.",
      call. = FALSE
    )
  }

  if (nnat(opt$smallvis_uses_function) && nnat(cost_fn$gradient_only)) {
    stop(
      "Optimizer '",
      opt$name,
      "' requires a matching objective and gradient. ",
      "Use a gradient-only optimizer such as 'dbd' or 'adam' for this ",
      "method configuration.",
      call. = FALSE
    )
  }

  # A repeat receives a pristine initialized cost list. R's copy-on-modify
  # semantics keep exaggeration and optimizer updates local to each run.
  if (initialize_cost) {
    if (match.arg(calibration) == "newton") {
      cost_fn$newton_calibration <- TRUE
    }
    cost_fn <- cost_init(
      cost_fn,
      X,
      max_iter = max_iter,
      verbose = verbose,
      ret_extra = ret_optionals
    )
    prepared$cost_fn <- cost_fn
  }
  if (prepare_only) {
    return(prepared)
  }
  prepared <- NULL

  # Output Initialization
  if (!is.null(Y_init)) {
    if (methods::is(Y_init, "matrix")) {
      Y <- Y_init
      Y_init <- "matrix"
    } else {
      Y_init <- match.arg(
        tolower(Y_init),
        c("rand", "pca", "spca", "laplacian", "normlaplacian")
      )

      if (!is_spectral_init(Y_init)) {
        if (isTRUE(cost_fn$precomputed_graph) && Y_init %in% c("pca", "spca")) {
          stop(
            "PCA initialization requires features or distances",
            call. = FALSE
          )
        }
        # We now handle scaling coordinates below, so spca is treated like pca
        non_spectral_init <- Y_init
        if (non_spectral_init == "spca") {
          non_spectral_init <- "pca"
        }
        Y <- init_out(
          non_spectral_init,
          X,
          n,
          k,
          pca_preprocessed = pca,
          verbose = verbose
        )
      } else {
        A <- cost_fn$P
        if (is.null(A)) {
          A <- cost_fn$V
        }

        if (is.null(A)) {
          if (!is.null(cost_fn$knn)) {
            tsmessage(
              verbose,
              "Using knn 1 / 1 + R for spectral initialization"
            )
            A <- 1 / (1 + cost_fn$R)
            A[cost_fn$knn == 0] <- 0
          } else if (!is.null(cost_fn$R)) {
            tsmessage(verbose, "Using 1/ (1 + R) for spectral initialization")
            A <- 1 / (1 + cost_fn$R)
          } else {
            stop("No suitable input for spectral initialization", call. = FALSE)
          }
        }

        # Spectral initialization uses an undirected graph.
        A <- 0.5 * (A + Matrix::t(A))
        if (Y_init == "laplacian") {
          tsmessage(verbose, "Initializing from Laplacian Eigenmap")
          Y <- laplacian_eigenmap(A, ndim = k, verbose = verbose)
        } else {
          tsmessage(verbose, "Initializing from normalized Laplacian")
          Y <- normalized_spectral_init(A, ndim = k, verbose = verbose)
        }
      }
    }
    if (
      !is.null(Y_init_sdev) ||
        Y_init == "spca" ||
        Y_init == "rand"
    ) {
      if (is.null(Y_init_sdev)) {
        Y_init_sdev <- 1e-4
      }
      tsmessage(
        verbose,
        "Scaling initial coords to sdev = ",
        formatC(Y_init_sdev)
      )
      Y <- shrink_coords(Y, Y_init_sdev)
    }
  }

  if (!all(is.finite(Y))) {
    if (is.null(cost_fn$ndim)) {
      stop("Initial coordinates must be finite", call. = FALSE)
    }
    if (identical(cost_fn$repulsion, "fft")) {
      stop("FFT coordinates must be finite", call. = FALSE)
    }
    if (identical(cost_fn$repulsion, "hybrid")) {
      stop("Hybrid coordinates must be finite", call. = FALSE)
    }
    if (identical(cost_fn$repulsion, "mutual")) {
      stop("Mutual tree coordinates must be finite", call. = FALSE)
    }
    if (is_ibumap) {
      stop("ibUMAP coordinates must be finite", call. = FALSE)
    }
    stop("Barnes-Hut coordinates must be finite", call. = FALSE)
  }

  cost <- NA
  itercosts <- c()
  if (has_objective && iter0_cost && (verbose || ret_extra)) {
    cost_eval_res <- cost_eval(cost_fn, Y)
    cost_fn <- cost_eval_res$cost
    cost <- cost_eval_res$value
    check_finite_fit(cost, "cost", method, 0)

    tsmessage(verbose, "Iteration #0 error: ", formatC(cost))

    if (ret_extra) {
      names(cost) <- 0
      itercosts <- c(itercosts, cost)
    }
    cost_fn <- cost_clear(cost_fn)
  }

  # Display initialization
  if (!is.null(epoch_callback)) {
    do_callback(epoch_callback, Y, 0, cost, cost_fn, opt)
  }
  if (max_iter < 1) {
    return(
      ret_value(
        Y,
        ret_extra,
        method,
        X,
        scale,
        Y_init,
        iter = 0,
        cost_fn = cost_fn,
        itercosts = itercosts,
        start_time = start_time,
        optionals = ret_optionals,
        pca = ifelse(pca && !whiten, initial_dims, 0),
        whiten = ifelse(
          pca &&
            whiten,
          initial_dims,
          0
        ),
        use_cpp = use_cpp,
        n_threads = n_threads,
        original_dims = original_dims,
        termination_reason = "initialization_only"
      )
    )
  }

  if (is_ibumap) {
    opt$initial_eta <- opt$eta
    opt$budget <- max_iter
    opt$displacement <- cost_fn$make_displacement(cost_fn$P, max_iter)
    opt$smallvis_step <- opt_step_ibumap
  }

  opt_stages <- c()
  if (exaggeration_factor != 1) {
    opt_stages <- c(opt_stages, "early")
  }
  opt_stages <- c(opt_stages, "opt")
  if (late_exaggeration_factor != 1) {
    opt_stages <- c(opt_stages, "late")
  }
  opt_stage_idx <- 1

  opt_epoch <- epoch
  opt_tol <- tol
  old_cdiffrc <- NULL
  # Start exaggerating
  if (exaggeration_factor != 1) {
    cost_fn <- start_exaggerating(cost_fn, exaggeration_factor)
    if (phase_rate) {
      opt$eta <- opt$eta / exaggeration_factor
    }
    if (!is.null(ee_mon_epoch)) {
      epoch <- ee_mon_epoch
      # prevent tolerance based convergence if we monitor EE
      ee_mon_tol <- 0
      tol <- ee_mon_tol
      stop_lying_iter <- max_iter
      tsmessage(
        verbose,
        "Applying early exaggeration factor = ",
        exaggeration_factor,
        ", epoch every ",
        epoch,
        " iterations"
      )
    }
  } else {
    stop_lying_iter <- 0
  }

  old_cost <- NULL
  tolval <- NULL
  tsmessage(verbose, "Optimizing coordinates")

  # Use a while loop, so we can change max_iter inside the loop
  iter <- 0
  termination_reason <- "max_iter"
  while (iter < max_iter) {
    iter <- iter + 1
    opt_res <- opt_step(opt, cost_fn, Y, iter)
    opt <- opt_res$opt
    cost_fn <- opt_res$cost_fn
    Y <- opt_res$Y

    if (iter == stop_lying_iter && exaggeration_factor != 1) {
      tsmessage(verbose, "Switching off exaggeration at iter ", iter)
      cost_fn <- stop_exaggerating(cost_fn, exaggeration_factor)
      if (phase_rate) {
        opt$eta <- opt$eta * exaggeration_factor
      }
      opt_stage_idx <- opt_stage_idx + 1
      epoch <- opt_epoch
      tol <- opt_tol
    }

    if (iter == start_late_lying_iter && late_exaggeration_factor != 1) {
      tsmessage(
        verbose,
        "Starting late exaggeration = ",
        formatC(late_exaggeration_factor),
        " at iter ",
        iter,
        " until iter ",
        max_iter
      )
      cost_fn <- start_exaggerating(cost_fn, late_exaggeration_factor)
      if (phase_rate) {
        opt$eta <- opt$eta / late_exaggeration_factor
      }

      opt_stage_idx <- opt_stage_idx + 1
    }

    if (nnat(opt$is_terminated)) {
      tsmessage(
        verbose,
        "Iteration #",
        iter,
        " stopping early: optimizer reports convergence: ",
        opt$terminate$what
      )
      max_iter <- iter
      termination_reason <- "optimizer"
      break
    }

    # ibUMAP evaluates the mesh on the supplied coordinate system.
    if (!is_ibumap) {
      Y <- sweep(Y, 2, colMeans(Y))
    }
    check_finite_fit(Y, "coordinates", method, iter, opt_res$opt$eta)

    if ((epoch > 0 && iter %% epoch == 0) || iter == max_iter) {
      if (!has_objective) {
        tsmessage(verbose, "Iteration #", iter)
        if (!is.null(epoch_callback)) {
          do_callback(epoch_callback, Y, iter, NA_real_, cost_fn, opt)
        }
        if (
          !is.null(g2tol) && !is.null(opt_res$G) && norm2(opt_res$G) < g2tol
        ) {
          termination_reason <- "g2tol"
          break
        }
        next
      }
      stage_stop_reasons <- character()

      cost_eval_res <- cost_eval(cost_fn, Y, opt_res)
      cost_fn <- cost_eval_res$cost
      cost <- cost_eval_res$value
      check_finite_fit(cost, "cost", method, iter, opt_res$opt$eta)

      if (!is.null(old_cost)) {
        tolval <- reltol(cost, old_cost) / epoch
      }

      if (verbose) {
        tsmessage(
          verbose,
          "Iteration #",
          iter,
          " error: ",
          formatC(cost),
          " ||G||2 = ",
          formatC(norm2(opt_res$G)),
          appendLF = FALSE
        )
        if (!is.null(tolval)) {
          message(" tol = ", formatC(tolval), appendLF = FALSE)
        }

        if (!is.null(opt$counts)) {
          message(
            " nf = ",
            opt$counts$fn,
            " ng = ",
            opt$counts$gr,
            appendLF = FALSE
          )
        }

        # special treatment for mize innards
        if (!is.null(opt$stages$gradient_descent$step_size$value)) {
          opt$stages$gradient_descent$step_size$value
          message(
            " alpha = ",
            formatC(opt$stages$gradient_descent$step_size$value),
            appendLF = FALSE
          )
        }

        if (!is.null(old_cost) && cost > old_cost) {
          message(" !", appendLF = FALSE)
        }

        if (!is.null(opt$epoch)) {
          opt <- opt$epoch(Y, iter, cost, cost_fn, opt)
        }

        message()
        utils::flush.console()
      }
      if (!is.null(epoch_callback)) {
        do_callback(epoch_callback, Y, iter, cost, cost_fn, opt)
      }

      if (ret_extra) {
        names(cost) <- iter
        itercosts <- c(itercosts, cost)
      }

      # Early stopping tests
      if (!is.null(ee_mon_epoch)) {
        cdiff <- old_cost - cost
        cdiffrc <- cdiff / old_cost
        if (
          length(cdiffrc) > 0 &&
            opt_stages[opt_stage_idx] == "early"
        ) {
          if (
            iter > ee_mon_wait &&
              length(cdiffrc) > 0 &&
              length(old_cdiffrc) > 0 &&
              cdiffrc < old_cdiffrc
          ) {
            if (ee_mon_buffer < 1) {
              stage_stop_reasons <- c(stage_stop_reasons, "ee_relative_change")
              tsmessage(
                verbose,
                "Stopping early: EE relative change reached maximum"
              )
            } else {
              ee_mon_buffer <- ee_mon_buffer - 1
            }
          }
        }
        old_cdiffrc <- cdiffrc
      }
      if (cost < min_cost) {
        stage_stop_reasons <- c(stage_stop_reasons, "min_cost")
        tsmessage(verbose, "Stopping early: cost fell below min_cost")
      }

      if (
        !nnat(opt$is_terminated) &&
          !is.null(tolval) &&
          tolval < tol &&
          cost <= old_cost &&
          (iter > stop_lying_iter + tol_wait ||
            opt_stages[opt_stage_idx] != "opt")
      ) {
        stage_stop_reasons <- c(stage_stop_reasons, "tol")
        tsmessage(
          verbose,
          "Stopping early: relative tolerance (",
          formatC(tol),
          ") met"
        )
      }

      # Alternative tolerance grad 2norm doesn't need cost to decrease to stop
      # (Use this for certain settings with e.g. LargeVis where numerical issues
      # can cause the cost function to increase almost negligibly)
      g2tolval <- (norm2(opt_res$G))
      if (
        !nnat(opt$is_terminated) &&
          !is.null(g2tol) &&
          g2tolval < g2tol &&
          (iter > stop_lying_iter + tol_wait ||
            opt_stages[opt_stage_idx] != "opt")
      ) {
        stage_stop_reasons <- c(stage_stop_reasons, "g2tol")
        tsmessage(
          verbose,
          "Stopping early: ||G||2 tolerance (",
          formatC(g2tol),
          ") met"
        )
      }

      # Stop current stage early if we aren't making progress
      if (length(stage_stop_reasons) > 0L) {
        if (opt_stage_idx == length(opt_stages)) {
          # run out of optimization stages, so give up
          termination_reason <- stage_stop_reasons[[1L]]
          break
        }

        opt_stage <- opt_stages[opt_stage_idx]
        if (opt_stage == "early") {
          if (default_dbd) {
            delay <- opt$mom_switch_iter - stop_lying_iter
            opt$mom_switch_iter <- iter + 1 + delay
          }
          stop_lying_iter <- iter + 1
        }

        # we know there is at least one more stage or we would have hit the
        # break earlier
        next_opt_stage <- opt_stages[opt_stage_idx + 1]

        switch(
          next_opt_stage,
          opt = tsmessage(verbose, "Proceeding to main optimization stage"),
          late = {
            n_late_exagg_iters <- max_iter - start_late_lying_iter
            start_late_lying_iter <- iter + 1
            max_iter <- start_late_lying_iter + n_late_exagg_iters
            tsmessage(verbose, "Proceeding to late exaggeration stage")
          },
          stop("BUG: unknown optimization stage '", next_opt_stage, "'")
        )
      }

      if (nnat(opt$is_terminated)) {
        termination_reason <- "optimizer"
        break
      }

      old_cost <- cost

      # Any special custom epoch stuff
      epoch_res <- do_epoch(opt, cost_fn, iter, Y, cost)
      opt <- epoch_res$opt
      cost_fn <- epoch_res$cost
    }
  }

  if (opt_stages[opt_stage_idx] == "early") {
    cost_fn <- stop_exaggerating(cost_fn, exaggeration_factor)
  }
  if (opt_stages[opt_stage_idx] == "late") {
    cost_fn <- stop_exaggerating(cost_fn, late_exaggeration_factor)
  }

  # Keep ibUMAP coordinates in the frame used by its mesh.
  if (!is_ibumap) {
    Y <- sweep(Y, 2, colMeans(Y))
  }
  check_finite_fit(Y, "coordinates", method, iter, opt_res$opt$eta)
  res <- ret_value(
    Y,
    ret_extra,
    method,
    X,
    scale,
    Y_init,
    iter,
    start_time,
    cost_fn = cost_fn,
    opt_res$G,
    perplexity,
    itercosts,
    stop_lying_iter,
    start_late_lying_iter,
    opt_list,
    opt,
    exaggeration_factor,
    late_exaggeration_factor,
    optionals = ret_optionals,
    pca = ifelse(pca && !whiten, initial_dims, 0),
    whiten = ifelse(pca && whiten, initial_dims, 0),
    use_cpp = use_cpp,
    n_threads = n_threads,
    original_dims = original_dims,
    termination_reason = termination_reason
  )

  res
}

check_finite_fit <- function(value, quantity, method, iter, eta = NULL) {
  if (all(is.finite(value))) {
    return(invisible(NULL))
  }
  name <- if (is.function(method)) "custom method" else method[[1L]]
  advice <- if (is.numeric(eta) && length(eta) == 1L) {
    paste0(" (eta = ", format(eta), "). Try a smaller eta.")
  } else if (iter == 0) {
    ". Check the initial coordinates and input scale."
  } else {
    ". Check the input scale and optimizer settings."
  }
  stop(
    name,
    " produced non-finite ",
    quantity,
    " at iteration ",
    iter,
    advice,
    call. = FALSE
  )
}

# Prepare method and input state without drawing output coordinates. The
# initialized copy is retained by smallvis_rep and reused across built-in runs.
prepare_smallvis_input <- function(
  X,
  method,
  perplexity,
  k,
  scale,
  pca,
  initial_dims,
  eps,
  n_threads,
  use_cpp,
  theta,
  inp_kernel,
  nn,
  bh,
  supplied,
  verbose,
  neighbors = NULL,
  neighbor_perplexities = numeric(),
  warn_unused = TRUE
) {
  if (
    !is.null(neighbors) &&
      (!is.null(nn) || (is.list(method) && !is.null(method[["nn"]])))
  ) {
    stop("Leave nn unset when supplying neighbors")
  }
  # The embedding method
  cost_fn <- create_cost(
    method,
    perplexity,
    eps,
    n_threads,
    use_cpp,
    theta = theta,
    inp_kernel = inp_kernel,
    nn = nn,
    bh = bh,
    supplied = supplied,
    warn_unused = warn_unused
  )

  controls <- lmerge(
    cost_fn$smallvis_controls,
    list(
      perplexity = perplexity,
      use_cpp = use_cpp,
      n_threads = n_threads
    )
  )
  perplexity <- controls$perplexity
  use_cpp <- controls$use_cpp
  n_threads <- controls$n_threads
  check_count(n_threads, "n_threads", 0L)
  if (!is.null(neighbors)) {
    cost_fn$neighbors <- neighbors
    cost_fn$neighbor_perplexities <- neighbor_perplexities
  }

  if (!is.null(cost_fn$ndim) && k != cost_fn$ndim) {
    if (identical(cost_fn$repulsion, "fft")) {
      stop("FFT repulsion requires k = 2")
    }
    if (identical(cost_fn$repulsion, "hybrid")) {
      stop("Hybrid repulsion requires k = 2")
    }
    if (identical(cost_fn$repulsion, "mutual")) {
      stop("Mutual tree requires k = 2")
    }
    if (is_ibumap_method(method)) {
      stop("ibUMAP requires k = 2")
    }
    stop("Barnes-Hut requires k = 2")
  }

  if (methods::is(pca, "character") && pca == "whiten") {
    pca <- TRUE
    whiten <- TRUE
  } else {
    whiten <- FALSE
  }
  if (pca && initial_dims < k) {
    stop(
      "Initial PCA dimensionality must be larger than desired output ",
      "dimension"
    )
  }

  original_dims <- NULL
  if (isTRUE(cost_fn$precomputed_graph)) {
    if (!is.null(neighbors) || !is.null(nn) || !identical(pca, FALSE)) {
      stop(
        "Precomputed fuzzy graphs cannot also use neighbors, nn or PCA preprocessing"
      )
    }
    X <- fuzzy_graph(X)
    n <- nrow(X)
  } else if (methods::is(X, "dist")) {
    n <- attr(X, "Size")
    pca <- FALSE
  } else {
    if (methods::is(X, "data.frame")) {
      indexes <- which(vapply(X, is.numeric, logical(1)))
      tsmessage(verbose, "Found ", length(indexes), " numeric columns")
      if (length(indexes) == 0) {
        stop("No numeric columns found")
      }
      X <- X[, indexes, drop = FALSE]
    }

    original_dims <- ncol(X)
    X <- scale_input(X, scale, verbose = verbose)
    preprocessed <- pca_preprocess(
      X,
      pca,
      whiten,
      initial_dims,
      verbose = verbose
    )
    X <- preprocessed$X
    pca <- preprocessed$pca
    n <- nrow(X)
  }

  # fuzzy_graph() already checked the stored sparse weights.
  if (!isTRUE(cost_fn$precomputed_graph)) {
    check_finite_input(X)
  }

  list(
    X = X,
    n = n,
    pca = pca,
    whiten = whiten,
    original_dims = original_dims,
    cost_fn = cost_fn,
    perplexity = perplexity,
    use_cpp = use_cpp,
    n_threads = n_threads
  )
}

create_cost <- function(
  method,
  perplexity,
  eps,
  n_threads,
  use_cpp,
  theta,
  inp_kernel,
  nn,
  bh,
  supplied = character(),
  warn_unused = TRUE
) {
  method_names <- c(
    "tsne",
    "largevis",
    "umap",
    "ibumap",
    "tumap",
    "ntumap",
    "mmds",
    "gmmds",
    "asne",
    "ssne",
    "wtsne",
    "wssne",
    "hssne",
    "ee",
    "nerv",
    "snerv",
    "jse",
    "sjse",
    "smmds",
    "sammon",
    "tasne",
    "trmsne",
    "trsrsne",
    "tmsne",
    "arsrsne",
    "rsrjse",
    "rsrnerv",
    "btsne",
    "bssne",
    "basne",
    "btasne",
    "bnerv",
    "ballmmds",
    "knnmmds",
    "dhssne",
    "pstsne",
    "tsneu",
    "skdtsne",
    "usne",
    "cetsne",
    "tee",
    "absne",
    "chsne",
    "hlsne",
    "rklsne",
    "jssne",
    "gsne",
    "abssne",
    "bhssne"
  )
  methodlist <- list()
  custom <- is.function(method)
  if (custom) {
    fn <- method
  } else {
    if (is.list(method)) {
      if (
        length(method) == 0 ||
          !is.character(method[[1]]) ||
          length(method[[1]]) != 1 ||
          is.na(method[[1]])
      ) {
        stop("Method list must start with one method name")
      }
      methodlist <- method
      method <- methodlist[[1]]
      methodlist[[1]] <- NULL
      if (
        length(methodlist) &&
          (is.null(names(methodlist)) ||
            anyNA(names(methodlist)) ||
            any(names(methodlist) == "") ||
            anyDuplicated(names(methodlist)))
      ) {
        stop("Method options must have unique names")
      }
    }
    method <- match.arg(tolower(method), method_names)
    bh_methods <- c(
      "tsne",
      "ssne",
      "hssne",
      "dhssne",
      "snerv",
      "rklsne",
      "tee",
      "largevis",
      "umap",
      "tumap",
      "jssne",
      "hlsne",
      "chsne"
    )
    if (method %in% bh_methods && "repulsion" %in% names(methodlist)) {
      repulsion <- methodlist$repulsion
      if (
        !is.character(repulsion) ||
          length(repulsion) != 1L ||
          !repulsion %in% c("exact", "bh", "fft", "mutual", "hybrid")
      ) {
        stop("repulsion must be 'exact', 'bh', 'fft', 'mutual', or 'hybrid'")
      }
      if (!is.logical(bh) || length(bh) != 1L || is.na(bh)) {
        stop("bh must be TRUE or FALSE")
      }
      if (bh && repulsion != "bh") {
        stop("bh = TRUE conflicts with repulsion = '", repulsion, "'")
      }
      if (
        !repulsion %in% c("bh", "mutual", "hybrid") &&
          (!is.null(methodlist$theta) ||
            ("theta" %in% supplied && !is.null(theta)))
      ) {
        stop("theta applies only to repulsion = 'bh', 'mutual', or 'hybrid'")
      }
      methodlist$repulsion <- NULL
      bh <- repulsion == "bh"
      if (repulsion == "hybrid" && method != "tsne") {
        stop("Hybrid repulsion supports only t-SNE")
      }
      if (
        repulsion == "mutual" &&
          !method %in% c("tsne", "tee", "jssne", "hlsne", "chsne", "umap")
      ) {
        stop(
          "Mutual tree repulsion supports tsne, tee, jssne, hlsne, chsne and umap"
        )
      }
      if (repulsion %in% c("mutual", "hybrid")) {
        # Let the mutual constructor supply its own opening threshold.
        if (!"theta" %in% supplied) theta <- NULL
      }
      if (repulsion %in% c("fft", "mutual", "hybrid")) {
        method <- paste0(repulsion, "_", method)
      }
    }
    if (bh) {
      if (!method %in% bh_methods) {
        quoted <- sprintf("'%s'", bh_methods)
        stop(
          "Barnes-Hut is only supported for ",
          paste(utils::head(quoted, -1), collapse = ", "),
          ", and ",
          utils::tail(quoted, 1)
        )
      }
      # bhssne already names the bandwidth-scaled HSSNE method.
      method <- if (method == "ssne") "bh_ssne" else paste0("bh", method)
    }
    fn <- get(method, envir = environment(create_cost), inherits = FALSE)
  }

  param_names <- names(formals(fn))
  unknown <- setdiff(names(methodlist), param_names)
  if (length(unknown)) {
    stop("Unknown method option: ", paste(unknown, collapse = ", "))
  }
  shared <- list(
    perplexity = perplexity,
    k = perplexity,
    eps = eps,
    n_threads = n_threads,
    use_cpp = use_cpp,
    theta = theta,
    inp_kernel = inp_kernel,
    nn = nn
  )
  if (custom) {
    shared <- shared[intersect(names(shared), c("perplexity", "k", supplied))]
  }
  unused <- character()
  if (!custom && warn_unused) {
    explicit <- intersect(c("inp_kernel", "nn", "theta"), supplied)
    unused <- setdiff(names(remove_nulls(shared[explicit])), param_names)
  }
  # NULL input controls leave the constructor's own kernel and NN defaults.
  shared <- remove_nulls(shared[intersect(names(shared), param_names)])
  methodlist <- lmerge(methodlist, shared)
  precomputed <- !custom &&
    method %in% c("umap", "bhumap", "fft_umap", "mutual_umap", "ibumap") &&
    identical(methodlist$inp_kernel, "precomputed")
  if (precomputed) {
    methodlist$inp_kernel <- "skd"
  }
  cost <- do.call(fn, methodlist)
  if (length(unused)) {
    warning(
      "Method '",
      method,
      "' ignores ",
      paste(unused, collapse = ", "),
      call. = FALSE
    )
  }
  if (precomputed) {
    cost$precomputed_graph <- TRUE
  }
  cost$smallvis_controls <- methodlist[intersect(
    names(methodlist),
    c("perplexity", "use_cpp", "n_threads")
  )]
  if (is.null(cost$smallvis_controls$perplexity)) {
    cost$smallvis_controls$perplexity <- methodlist$k
  }
  invisible(cost)
}


# Result Export -----------------------------------------------------------

# Prepare the return value.
# If ret_extra is TRUE, return a list with lots of extra info.
# Otherwise, Y is returned directly.
# If ret_extra is TRUE and iter > 0, then all the NULL-default parameters are
# expected to be present. If iter == 0 then the return list will contain only
# scaling and initialization information.
ret_value <- function(
  Y,
  ret_extra,
  method,
  X,
  scale,
  Y_init,
  iter,
  start_time = NULL,
  cost_fn = NULL,
  G = NULL,
  perplexity = NULL,
  pca = 0,
  whiten = 0,
  itercosts = NULL,
  stop_lying_iter = NULL,
  start_late_lying_iter = NULL,
  opt_input = NULL,
  opt_res = NULL,
  exaggeration_factor = 1,
  late_exaggeration_factor = 1,
  optionals = c(),
  use_cpp = FALSE,
  n_threads = 1,
  original_dims = NULL,
  termination_reason = NULL
) {
  attr(Y, "dimnames") <- NULL
  if (ret_extra) {
    end_time <- Sys.time()

    if (methods::is(X, "dist")) {
      N <- attr(X, "Size")
      origD <- NULL
    } else {
      N <- nrow(X)
      origD <- if (is.null(original_dims)) ncol(X) else original_dims
    }

    res <- list(
      Y = Y,
      N = N,
      origD = origD,
      scale = scale,
      Y_init = Y_init,
      method = method,
      iter = iter,
      time_secs = as.numeric(end_time - start_time, units = "secs")
    )

    if (!is.null(G)) {
      res$G2norm <- norm2(G)
    }

    if (pca > 0) {
      res$pca_dims <- pca
    } else if (whiten > 0) {
      res$whiten_dims <- whiten
    }

    if (!is.null(cost_fn$pfn)) {
      cost_fn <- cost_point(cost_clear(cost_fn), Y)
      res$costs <- cost_fn$pcost
      check_finite_fit(sum(res$costs), "cost", method, iter, opt_res$eta)
    }

    if (!is.null(opt_input)) {
      res$opt <- opt_input
      if (!is.null(opt_res$counts)) {
        res$opt$counts <- opt_res$counts
      }
    }

    # Don't report exaggeration settings if they didn't do anything
    if (exaggeration_factor == 1) {
      exaggeration_factor <- NULL
      stop_lying_iter <- NULL
    }
    if (late_exaggeration_factor == 1 || start_late_lying_iter > iter) {
      late_exaggeration_factor <- NULL
      start_late_lying_iter <- NULL
    }

    res <- c(
      res,
      list(
        perplexity = perplexity,
        itercosts = itercosts,
        exaggeration_factor = exaggeration_factor,
        stop_lying_iter = stop_lying_iter,
        late_exaggeration_factor = late_exaggeration_factor,
        start_late_lying_iter = start_late_lying_iter
      )
    )

    if (isTRUE(cost_fn$precomputed_graph)) {
      res$origD <- res$scale <- res$perplexity <- NULL
    }

    # If using the Intrinsic Dimensionality method, use the chosen perplexity
    if (!is.null(cost_fn$idp)) {
      res$perplexity <- cost_fn$idp
    }

    optionals <- tolower(unique(optionals))
    for (o in optionals) {
      if (o == "termination_reason") {
        res$termination_reason <- termination_reason
        next
      }
      exported <- NULL
      if (!is.null(cost_fn)) {
        # Could be NULL if max_iter was 0
        exported <- cost_fn$export(cost_fn, o)
      }
      if (!is.null(exported)) {
        if (nchar(o) < 3) {
          res[[toupper(o)]] <- exported
        } else {
          res[[o]] <- exported
        }
      } else if (o == "dx") {
        # For DX and DY, we can calculate if not done so already
        if (isTRUE(cost_fn$precomputed_graph)) {
          stop("DX requires input distances or features")
        }
        if (methods::is(X, "dist")) {
          res$DX <- X
        } else {
          res$DX <- calc_d(X, use_cpp = use_cpp, n_threads = n_threads)
        }
      } else if (o == "dy") {
        res$DY <- calc_d(Y, use_cpp = use_cpp, n_threads = n_threads)
      }

      if (o == "x") {
        res$X <- X
      }
    }

    res <- remove_nulls(res)
    res
  } else {
    Y
  }
}
