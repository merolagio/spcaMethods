#' Variance inflation factors from a data or covariance matrix
#'
#' Variance inflation factors \eqn{VIF_i = 1 / (1 - R_i^2)}, with \eqn{R_i^2}
#' the squared multiple correlation of variable \eqn{i} with the other
#' variables. Wrapper for the C++ functions \code{vifXC} (data) and
#' \code{vifSC} (covariance or correlation matrix), which use one Cholesky
#' factorisation for all variables.
#'
#' Supply exactly one of \code{X} or \code{S}. With \code{X} the columns must
#' be centred (no intercept is fitted).
#'
#' Rank-deficient matrices (perfect multicollinearity, or \code{nrow(X)} not
#' larger than the number of variables) do not give an error. The C++ code then
#' uses an eigendecomposition and a pseudo-inverse: a variable that is an exact
#' linear combination of the others (\eqn{R^2 = 1}) gets \code{Inf}; the other
#' variables get their VIF computed from the pseudo-inverse. Missing values
#' still give an error.
#'
#' @param X numeric data matrix, \eqn{n \times p}, columns centred. Default
#'   \code{NULL}.
#' @param S numeric covariance or correlation matrix, \eqn{p \times p}.
#'   Default \code{NULL}.
#' @param ind variables to use, as column numbers (or names) of \code{X} or
#'   \code{S}. Default \code{NULL}: all variables.
#' @param within logical. If \code{TRUE} (default) the regressions use only the
#'   variables in \code{ind} (the VIFs inside that subset, as needed for the
#'   variables of one sparse component). If \code{FALSE}, the VIFs of the
#'   variables in \code{ind} are computed against all the other columns of
#'   \code{X} or \code{S}, which are passed to C++ by reference, without a
#'   copy.
#' @param R2 logical. Return \eqn{R_i^2 = 1 - 1/VIF_i} instead of the VIF.
#' @param tol relative tolerance for numerical rank deficiency: the
#'   pseudo-inverse is used when the Cholesky pivot ratio is below \code{tol},
#'   and eigenvalues below \code{tol} times the largest are treated as zero.
#'
#' @return named numeric vector, in the order of \code{ind}. A single variable
#'   (\code{within = TRUE}) has VIF 1. \code{Inf} for variables that are
#'   exact linear combinations of the others.
#'
#' @examples
#' \dontrun{
#' Rcpp::sourceCpp("vif.cpp")   # not needed when built as a package
#' X = scale(matrix(rnorm(100 * 6), 100), scale = FALSE)
#' vif_ind(X = X)                        # all variables
#' vif_ind(X = X, ind = c(1, 3, 5))      # within the subset 1, 3, 5
#' vif_ind(S = cor(X), ind = c(1, 3, 5), within = FALSE)
#' }
#'
#' @export
vif_ind = function(X = NULL, S = NULL, ind = NULL, within = TRUE, R2 = FALSE,
                   tol = 1e-10) {
  if (is.null(X) == is.null(S))
    stop("vif_ind(): supply exactly one of X (data) or S (covariance)")
  M = if (is.null(X)) S else X
  M = as.matrix(M)
  storage.mode(M) = "double"              # copies only if not already double
  nam = colnames(M)
  if (is.null(nam)) nam = paste0("Var", seq_len(ncol(M)))
  if (is.null(ind)) ind = seq_len(ncol(M))
  if (is.character(ind)) ind = match(ind, nam)
  if (is.logical(ind)) ind = which(ind)
  if (anyNA(ind) || any(ind < 1 | ind > ncol(M)))
    stop("vif_ind(): ind must be between 1 and ncol(X or S)")
  ind = as.integer(ind)
  vf = if (is.null(X)) vifSC else vifXC
  if (!within) {
    out = vf(M, ind - 1L, tol)               # C++ takes 0-based indices
  } else if (length(ind) == 1L) {
    out = 1                               # a single variable: R^2 = 0
  } else {
    if (!identical(ind, seq_len(ncol(M))))  # subset: a copy of the sub-matrix
      M = if (is.null(X)) M[ind, ind, drop = FALSE] else M[, ind, drop = FALSE]
    out = vf(M, tol = tol)
  }
  if (R2) out = 1 - 1 / out
  names(out) = nam[ind]
  out
}

#' Variance inflation factors of the variables in sparse components
#'
#' For each component of an \code{"spca"} object, computes the VIFs among the
#' variables with nonzero entries in \code{object$weights[, j]}, using
#' \code{\link{vif_ind}} with \code{within = TRUE}. Variables selected only
#' by other components are excluded. The stored \code{indices} element is
#' not used. A single selected variable has VIF 1; an empty component
#' returns \code{numeric(0)}.
#'
#' @param object an object of class \code{"spca"}, with a finite numeric
#'   \code{weights} matrix (variables by components). Its rows must match
#'   the columns of \code{X} or \code{S}, in the same order.
#' @param X numeric data matrix, columns centred. Default \code{NULL}.
#' @param S numeric covariance or correlation matrix. Default \code{NULL}.
#'   Supply exactly one of \code{X} or \code{S}.
#' @param R2 logical. Return \eqn{R^2} instead of the VIF.
#' @param tol tolerance for numerical rank deficiency, see
#'   \code{\link{vif_ind}}.
#' @param prn logical. Print the results?
#' @param digits number of decimal figures to round to. If 0 (default) the
#'   values are returned unrounded and printed with 2 decimals.
#' @param ... not used.
#'
#' @return a list with one element per component: a named numeric vector with
#'   the VIFs of its variables, in the order of the (sorted) variable indices.
#'
#' @examples
#' \dontrun{
#' make_vif(fit, X = X)
#' make_vif(fit, S = cov(X), digits = 2, prn = FALSE)
#' }
#'
#' @export
make_vif = function(object, ...) UseMethod("make_vif")

#' @rdname make_vif
#' @export
make_vif.spca = function(object, X = NULL, S = NULL, R2 = FALSE, tol = 1e-10,
                         prn = TRUE, digits = 0, ...) {
  stopifnot(inherits(object, "spca"))
  if (is.null(X) == is.null(S))
    stop("make_vif.spca(): supply exactly one of X or S")
  W = object$weights
  if (!is.matrix(W) || !is.numeric(W) || any(!is.finite(W)))
    stop("make_vif.spca(): object$weights must be a finite numeric matrix")
  M = as.matrix(if (is.null(X)) S else X)
  if (ncol(M) != nrow(W) || (is.null(X) && nrow(M) != ncol(M)))
    stop("make_vif.spca(): X or S dimensions must match the weight variables")
  if (is.null(colnames(M))) {
    colnames(M) = if (is.null(rownames(W))) paste0("Var", seq_len(nrow(W))) else rownames(W)
  }
  indices = lapply(seq_len(ncol(W)), function(j) which(W[, j] != 0))
  vifs = lapply(indices, function(ind)
    if (length(ind) == 0L) numeric(0)
    else {
      values = vif_ind(X = if (is.null(X)) NULL else M,
                       S = if (is.null(X)) M else NULL,
                       ind = ind, within = TRUE, R2 = R2, tol = tol)
      setNames(as.numeric(values), colnames(M)[ind])
    })
  names(vifs) = if (is.null(colnames(W))) paste0("Comp", seq_len(ncol(W))) else colnames(W)
  if (digits > 0) vifs = lapply(vifs, round, digits = digits)
  if (prn)
    for (j in seq_along(vifs)) {
      cat("Comp", j, "\n")
      print(round(vifs[[j]], max(2, digits)))
      cat("\n")
    }
  vifs
}
