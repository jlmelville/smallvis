#' Choosing an optimizer
#'
#' Supply \code{opt} to \code{\link{smallvis}} as a list starting with the
#' optimizer name, followed by named options. For example,
#' \code{list("adam", eta = 0.05)} uses Adam with a fixed learning rate.
#' Names such as \code{"nag"} always select the smallvis implementation.
#'
#' @name smallvis_optimizers
#' @details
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
#'   \item{\code{"dbd"}, \code{"ndbd"}} Delta-bar-delta with classical
#'   or Nesterov momentum, respectively.
#'   \itemize{
#'     \item{\code{eta}} Initial learning rate.
#'     \item{\code{momentum}} Momentum before iteration given by
#'       \code{mom_switch_iter}.
#'     \item{\code{final_momentum}} Momentum after iteration given by
#'       \code{mom_switch_iter}.
#'     \item{\code{mom_switch_iter}} Switch from \code{momentum} to
#'       \code{final_momentum} at this iteration.
#'     \item{\code{min_gain}} Minimum per-coordinate gain.
#'   }
#'   Set these options inside the \code{opt} list. Explicitly selecting
#'   either optimizer gives a fixed rate of 500 unless the list specifies
#'   \code{eta}. Omit \code{opt} to use the t-SNE default rate, or specify
#'   \code{opt = list("dbd", eta = "openTSNE")} when setting other options.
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
#' @section Optimizers from mize:
#' Optimization methods from the mize package,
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
#'   Due to its non-sparse formulation, this is even more time-consuming to use
#'   than BFGS in its current state.
#' }
#'
#' One line search can evaluate the objective and gradient several times.
#' When comparing optimizers, check \code{opt$counts} in the result with
#' \code{ret_extra = TRUE}. Use \code{max_gr} in the optimizer list to limit
#' gradient evaluations, or \code{step_tol} to stop on a small step.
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
#' @examples
#' # Start both optimizers from the same coordinates.
#' X <- as.matrix(iris[1:30, 1:4])
#' Y <- cbind(sin(1:30), cos(1:30)) / 10
#' run <- function(opt) {
#'   smallvis(
#'     X, perplexity = 5, Y_init = Y, max_iter = 10, opt = opt,
#'     epoch_callback = FALSE, verbose = FALSE, ret_extra = TRUE
#'   )
#' }
#' adam <- run(list("adam", eta = function(i) 0.05 / sqrt(i)))
#' lbfgs <- run(list("L-BFGS", max_gr = 30))
#' c(adam = sum(adam$costs), lbfgs = sum(lbfgs$costs))
#' lbfgs$opt$counts
NULL
