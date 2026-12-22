#' Choosing a repulsion method
#'
#' Compare all-pairs repulsion, trees and FFT interpolation in
#' \code{\link{smallvis}}. The example checks that two fits start with
#' the same input probabilities before comparing their coordinates.
#'
#' @name smallvis_repulsion
#' @details
#' Use \code{method = list("tsne", repulsion = "bh")} for Barnes-Hut t-SNE.
#' The choices shared by the following methods are \code{"exact"}
#' (the default all-pairs calculation), \code{"bh"} (Barnes-Hut), or
#' \code{"fft"} (FFT interpolation). The selector also works with
#' \code{"tee"}, \code{"jssne"}, \code{"hlsne"}, \code{"chsne"},
#' \code{"hssne"}, \code{"dhssne"}, \code{"ssne"}, \code{"snerv"},
#' \code{"rklsne"}, \code{"largevis"}, \code{"tumap"}, and \code{"umap"}.
#'
#' @section Mutual trees:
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
#' @section Hybrid t-SNE:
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
#' @section Holding input affinities fixed:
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
#' @section FFT interpolation:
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
#' @examples
#' # Use the same 15 neighbors plus self for perplexity 5.
#' X <- as.matrix(iris[1:40, 1:4])
#' nn <- rnndescent::brute_force_knn(X, k = 16, n_threads = 1)
#' Y <- cbind(sin(1:40), cos(1:40)) / 10
#' run <- function(repulsion) {
#'   smallvis(
#'     X, method = list("tsne", repulsion = repulsion),
#'     inp_kernel = "nngaussian", neighbors = nn, perplexity = 5,
#'     scale = FALSE, Y_init = Y, max_iter = 3, eta = 1,
#'     ret_extra = "P", n_threads = 1, epoch_callback = FALSE,
#'     verbose = FALSE
#'   )
#' }
#' direct <- run("exact")
#' tree <- run("bh")
#' stopifnot(isTRUE(all.equal(as.matrix(direct$P), as.matrix(tree$P))))
#' max(abs(direct$Y - tree$Y))
NULL
