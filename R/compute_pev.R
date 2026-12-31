#' Proportion of variance explained by sparse components
#'
#' Compute one contribution per component in the supplied column order.
#' Supply either centred observations or their covariance matrix.
#'
#' @param W Numeric weight matrix with one column per component, or a vector.
#' @param X Numeric data matrix with observations in rows, centred by the caller.
#' @param S Covariance matrix of the variables in X.
#' @param type One of \code{"qr"} (Zou), \code{"vanilla"} (component variance),
#'   or \code{"weights"} (Shen and Huang and Witten et al.).
#' @param cumulative Return successive sums of the contributions.
#' @param normalize Divide each nonzero weight column by its Euclidean norm.
#'   Defaults to TRUE for vanilla PEV. QR uses the supplied weights by default
#'   for compatibility with earlier versions. Weight projection is scale invariant.
#' @details All denominators use the total variance, proportional to
#'   \code{sum(X^2)} or \code{sum(diag(S))}. With \code{type = "qr"} the
#'   numerator is the squared length of the score after projecting out earlier
#'   scores. With \code{type = "vanilla"} it is the squared score length.
#'   Correlated components can count the same variance more than once.
#'
#'   With \code{type = "weights"} the weights are orthogonalised in order
#'   and rescaled to unit length before computing the scores. The cumulative
#'   value is the proportion captured by projection onto the weight subspace.
#'   A direction already in the preceding span contributes zero for that
#'   projection. No variable covariance matrix is formed for the data route.
#' @return A numeric vector with one entry per column of W.
#' @examples
#' X = scale(iris[, 1:4], scale = FALSE)
#' W = diag(4)[, 1:2]
#' compute_pev(W, X, type = "weights", cumulative = TRUE)
#' @export
compute_pev = function(W, X = NULL, S = NULL,
                       type = c("qr", "vanilla", "weights"),
                       cumulative = FALSE, normalize = NULL) {
  type = match.arg(type)
  if (is.null(X) == is.null(S))
    stop("compute_pev: supply exactly one of X (data) or S (covariance)")
  if (is.null(normalize)) normalize = type == "vanilla"
  flag = function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!flag(normalize) || !flag(cumulative))
    stop("normalize and cumulative must be single logical values")
  W = .matrix_double(W)
  cov = is.null(X)
  A = .matrix_double(if (cov) S else X)
  if (!is.double(W) || !is.double(A)) stop("Expected numeric matrices")
  if (normalize && type != "weights") {
    norms = sqrt(colSums(W^2))
    norms[which(norms == 0)] = 1
    W = sweep(W, 2L, norms, "/")
  }
  pevMetricC(W, A, cov, switch(type, qr = 0L, vanilla = 1L, weights = 2L),
             cumulative)
}
