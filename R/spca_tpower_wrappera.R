#' Sparse PCA by the truncated power method (TPower)
#'
#' Computes cardinality-constrained sparse weights using Yuan and Zhang (2013,
#' Algorithm 1), with projection deflation for subsequent components.
#'
#' @param X numeric matrix with observations in rows and variables in columns.
#'   Must be column-centred; no centering or scaling is performed internally.
#'   #input
#' @param cardinality maximum number of nonzero weights per component, between
#'   1 and ncol(X); recycled to length n_comps. No automatic tuning is 
#'   performed. #sparsity
#' @param n_comps number of components. #components
#' @param warm_start logical; run cardinalities 8k, 4k, 2k, k as in Section
#'   4.1.1, capped at ncol(X), with duplicates removed. Default TRUE.
#'   #initialization
#' @param init optional ncol(X)-by-n_comps matrix of nonzero starting vectors
#'   (a vector is accepted for one component). Default: leading eigenvector of
#'   the current deflated Gram matrix. Each start is truncated and normalized.
#'   #initialization
#' @param iter_max maximum iterations per warm-start stage. #computation
#' @param eps tolerance on the Euclidean change of the unit weight vector,
#'   allowing for a sign reversal. The paper does not specify this tolerance.
#'   #computation
#'
#' @details Each iteration multiplies the current weights by the deflated
#'   Gram matrix, retains the largest absolute entries, and normalizes.
#'   Ties are resolved by variable order. The solution need not be globally
#'   optimal. Deflation uses (I - ww') A (I - ww'); sparse weights and scores
#'   are not guaranteed to be mutually orthogonal.
#'   When ncol(X) > nrow(X), a wide-matrix backend stores a deflated copy Z
#'   of X, initializes through the n-by-n matrix Z Z', and computes Gram
#'   products as Z' (Z w). Deflation is Z <- Z - (Z w) w', equivalent to
#'   projection deflation of the Gram matrix. Otherwise, a dense p-by-p
#'   Gram backend is used. Neither backend modifies X. The wide backend
#'   needs O(n p + n^2) storage and O(n p) work per power iteration.
#'   Numerically exhausted residuals produce zero
#'   columns and a warning. An initialization yielding a zero iterate is an error.
#'
#' @return An object of class c("cspca", "spca", "list") containing:
#'   \item{weights}{Sparse unit-length weight columns (zero after exhaustion).}
#'   \item{n_comps}{Number of requested components.}
#'   \item{cardinality}{Actual number of nonzero weights per component.}
#'   \item{target_cardinality}{Requested cardinality bounds.}
#'   \item{pev}{Zou's adjusted proportion of explained variance, computed by
#'     \code{compute_pev} on the original data.}
#'   \item{objective}{Squared component length on the successively deflated
#'     data, w' A w with the unnormalized Gram matrix; not adjusted PEV.}
#'   \item{iterations}{Total iterations across stages per component.}
#'   \item{converged}{Whether the final stage met the tolerance.}
#'   \item{exhausted}{Whether the component was skipped after numerical exhaustion.}
#'   \item{stage_cardinality, stage_iterations, stage_converged}{Lists of
#'     cardinalities, iteration counts and convergence flags per component.}
#'   \item{method_name, method_descrip}{Method label and description.}
#'
#' @references X.-T. Yuan and T. Zhang (2013). Truncated Power Method for
#'   Sparse Eigenvalue Problems. Journal of Machine Learning Research, 14, 899--925.
#' @examples
#' set.seed(1)
#' X = scale(matrix(rnorm(100 * 24), 100), scale = FALSE)
#' fit = spca_tpower(X, cardinality = c(6, 5, 4), n_comps = 3)
#' fit$cardinality
#' @export
spca_tpower = function(X, cardinality, n_comps = 1L, warm_start = TRUE,
                       init = NULL, iter_max = 1000L, eps = 1e-7) {
  tryCatch({
    if (is.data.frame(X)) X = as.matrix(X)
    if (!is.matrix(X) || !(is.numeric(X) || is.logical(X)) || is.complex(X))
      stop("X must be a numeric matrix or data frame")
    if (nrow(X) < 2L || ncol(X) < 1L || any(!is.finite(X)))
      stop("X must be finite with at least two rows and one column")
    storage.mode(X) = "double"
    p = ncol(X)
    integer_scalar = function(x, upper) {
      is.numeric(x) && length(x) == 1L && is.finite(x) &&
        x >= 1 && x <= upper && x == floor(x)
    }
    if (!integer_scalar(n_comps, min(nrow(X), p)))
      stop("n_comps must be an integer between 1 and min(nrow(X), ncol(X))")
    n_comps = as.integer(n_comps)
    if (!is.numeric(cardinality) || !length(cardinality) ||
        any(!is.finite(cardinality)) || any(cardinality != floor(cardinality)) ||
        any(cardinality < 1 | cardinality > p))
      stop("cardinality must contain integers between 1 and ncol(X)")
    cardinality = as.integer(rep_len(cardinality, n_comps))
    if (!integer_scalar(iter_max, .Machine$integer.max))
      stop("iter_max must be a positive integer")
    if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0)
      stop("eps must be positive and finite")
    if (!is.logical(warm_start) || length(warm_start) != 1L || is.na(warm_start))
      stop("warm_start must be TRUE or FALSE")
    if (is.null(init)) {
      init = matrix(numeric(0), 0, 0)
    } else {
      init = as.matrix(init)
      if (!is.numeric(init) || is.complex(init) ||
          !identical(dim(init), c(p, n_comps)) || any(!is.finite(init)))
        stop("init must be a finite ncol(X)-by-n_comps numeric matrix")
      if (any(colSums(abs(init)) == 0)) stop("init columns must be nonzero")
      storage.mode(init) = "double"
    }
    engine = if (p > nrow(X)) .spca_tpower_fat_cpp else .spca_tpower_cpp
    fit = engine(X, cardinality, init, warm_start,
                            as.integer(iter_max), as.double(eps))
    if (any(fit$exhausted))
      warning("Residual variance exhausted; remaining weights are zero", call. = FALSE)
    if (any(!unlist(fit$stage_converged)))
      warning("Iteration limit reached in one or more TPower stages", call. = FALSE)
    W = fit$V
    dimnames(W) = list(colnames(X), paste0("sPC", seq_len(n_comps)))
    structure(list(
      weights = W, n_comps = n_comps, cardinality = colSums(W != 0),
      target_cardinality = cardinality, pev = compute_pev(W, X),
      objective = fit$objective, iterations = fit$iterations,
      converged = fit$converged, exhausted = fit$exhausted,
      stage_cardinality = fit$stage_cardinality,
      stage_iterations = fit$stage_iterations,
      stage_converged = fit$stage_converged,
      method_name = "TPower",
    fitting_function = "spca_tpower",
      method_descrip = "TPower (Yuan and Zhang 2013), cardinality constraints and projection deflation"),
      class = c("cspca", "spca", "list"))
  }, error = function(e) {
    stop("spca_tpower(): ", conditionMessage(e), call. = FALSE)
  })
}
