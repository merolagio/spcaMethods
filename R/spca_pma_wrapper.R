#' Sparse PCA by penalised matrix decomposition
#'
#' Fits the SPC model of Witten, Tibshirani and Hastie in C++. Supply
#' column-centred data. The function neither centres nor imputes entries.
#' The same L1 bound applies to each unit weight vector. Smaller bounds
#' encourage sparsity without specifying an exact cardinality.
#'
#' @param X Finite numeric matrix with observations in rows and centred
#'   variables in columns. #input
#' @param sumabsv Scalar L1 bound between 1 and the square root of the
#'   number of columns. #sparsity
#' @param n_comps \code{[1L]} Number of components. #components
#' @param orth \code{[FALSE]} If \code{TRUE}, project each left factor onto
#'   the orthogonal complement of the preceding left factors.
#'   This does not guarantee orthogonality of the scores XW. #extraction
#' @param iter_max \code{[100L]} Maximum number of updates per component.
#'   #computation
#' @param eps \code{[1e-7]} Absolute tolerance for the L1 change in unit
#'   weights and, for projected updates, the left factor. #computation
#' @param initial_vectors \code{[NULL]} Numeric matrix with one nonzero
#'   starting vector per column. If \code{NULL}, use the leading right
#'   singular vectors of the original data. #initialization
#' @details For ordinary extraction each fitted term is subtracted implicitly
#'   using the coefficient \eqn{d=u^T E v} for the current residual E.
#'   Orthogonal extraction uses the original data and projects left factors.
#'   Wide matrices use the observation Gram operator for initialisation.
#'   Each update chooses a soft threshold by bisection. Tied maxima at
#'   extremely tight bounds are resolved in column order. A warning identifies
#'   components that reached the iteration limit before convergence.
#'   Signs are fixed so that the first nonzero weight of each component is
#'   positive; the left factor is flipped with it.
#' @return A cspca object inheriting from spca, with unit weights, n_comps,
#'   cardinality, adjusted per-component pev from \code{\link{compute_pev}},
#'   cumulative weight-projection PEV in own_pev, left factors U, fitted coefficients d, thresholds lambda, iterations,
#'   converged flags, sumabsv, orth, method_name and method_descrip.
#' @references Witten, D. M., Tibshirani, R. and Hastie, T. (2009).
#'   A penalized matrix decomposition, with applications to sparse principal
#'   components and canonical correlation analysis. Biostatistics 10, 515-534.
#' @examples
#' X = scale(iris[, 1:4], scale = FALSE)
#' fit = spca_pma(X, sumabsv = 1.5, n_comps = 2, iter_max = 500)
#' fit$cardinality
#' @export
spca_pma = function(X, sumabsv, n_comps = 1L, orth = FALSE,
                    iter_max = 100L, eps = 1e-7, initial_vectors = NULL) {
  X = .matrix_double(X)
  if (!is.double(X) || !length(X)) stop("X must be a nonempty numeric matrix")
  p = ncol(X)
  scalar = function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(sumabsv) || sumabsv < 1 || sumabsv > sqrt(p))
    stop("sumabsv must be a single number between 1 and sqrt(ncol(X))")
  if (!scalar(n_comps) || n_comps < 1 || n_comps != floor(n_comps) ||
      n_comps > min(dim(X))) stop("Invalid n_comps")
  if (!is.logical(orth) || length(orth) != 1L || is.na(orth))
    stop("orth must be TRUE or FALSE")
  if (!scalar(iter_max) || iter_max < 1 || iter_max != floor(iter_max) ||
      iter_max > .Machine$integer.max) stop("Invalid iter_max")
  if (!scalar(eps) || eps <= 0) stop("eps must be positive")
  n_comps = as.integer(n_comps)
  if (!is.null(initial_vectors)) {
    initial_vectors = .matrix_double(initial_vectors)
    if (!is.double(initial_vectors) ||
        !identical(dim(initial_vectors), c(p, n_comps)))
      stop("initial_vectors must have ncol(X) rows and n_comps columns")
  }
  fit = .spca_pma_cpp(X, sumabsv, n_comps, orth, as.integer(iter_max),
                      eps, initial_vectors)
  if (any(!fit$converged))
    warning("spca_pma did not converge for component(s) ",
            paste(which(!fit$converged), collapse = ", "), call. = FALSE)
  W = fit$V
  dimnames(W) = list(colnames(X), paste0("sPC", seq_len(n_comps)))
  structure(list(weights = W, n_comps = n_comps, cardinality = colSums(W != 0),
    pev = compute_pev(W, X), own_pev = fit$cpev,
    U = fit$U, d = fit$d, lambda = fit$lambda,
    iterations = fit$iterations, converged = fit$converged, sumabsv = sumabsv,
    orth = orth, method_name = "PMA",
    fitting_function = "spca_pma",
    method_descrip = "Penalised matrix decomposition (Witten et al. 2009)"),
    class = c("cspca", "spca", "list"))
}
