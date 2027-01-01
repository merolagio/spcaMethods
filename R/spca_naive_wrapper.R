#' Naive sparse components from PCA weights
#'
#' @param X Data matrix. Supply the same variable scaling used for PCA.
#' @param n_comps Number of leading PCs. Defaults to the number of groups
#'   or the length of fixed_cardinality.
#' @param fixed_cardinality Number of weights to keep per PC, common to all
#'   components or specified separately for each. With groups, NULL keeps
#'   the entire assigned group. Larger targets are capped at its size.
#' @param variable_groups A partition given by a list of variable indices,
#'   a factor or a character vector.
#' @param S Covariance or correlation matrix, supplied instead of X.
#' @param pca_obj Optional spca::pca result. Supply alone for weights only,
#'   or with the corresponding X or S to evaluate the sparse components.
#' @details Without groups, retain the largest absolute PC weights, breaking
#'   ties by variable order. With groups, repeatedly assign the strongest
#'   available PC and group pair, measured by mean absolute PC weight.
#'   Remove both from consideration. Ties follow PC order then list order,
#'   factor levels or sorted character labels. Each PC keeps its own weights
#'   on the assigned group, retaining the largest absolute weights when
#'   a smaller target is supplied. All columns are normalized to unit length.
#' @return An spca object from spca::new_spca, or a matrix of sparse weights
#'   when only pca_obj is supplied. Dependent scores can prevent evaluation.
#' @examples
#' X = scale(iris[, 1:4])
#' spca_naive(X, 2, fixed_cardinality = 2)
#' spca_naive(X, variable_groups = list(1:2, 3:4))
#' spca_naive(X, fixed_cardinality = c(1, 2), variable_groups = list(1:2, 3:4))
#' @export
spca_naive = function(X = NULL, n_comps = NULL, fixed_cardinality = NULL,
                      variable_groups = NULL, S = NULL, pca_obj = NULL) {
  if (inherits(X, "pca") && is.null(pca_obj)) {
    pca_obj = X
    X = NULL
  }
  if (!is.null(X) && !is.null(S)) stop("Supply only one of X and S")
  if (is.data.frame(X)) X = as.matrix(X)
  M = if (is.null(X)) S else X
  if (is.null(M) && is.null(pca_obj)) stop("Supply X, S or pca_obj")
  if (!is.null(M) && (!is.matrix(M) || !is.numeric(M) || !ncol(M) ||
                      nrow(M) < 2L || !all(is.finite(M))))
    stop("Expected a finite numeric matrix")
  if (!is.null(S) && !isSymmetric(S, check.attributes = FALSE))
    stop("S must be symmetric")
  if (!is.null(pca_obj) && (!inherits(pca_obj, "pca") ||
                            !is.matrix(pca_obj$weights) || !is.numeric(pca_obj$weights)))
    stop("Expected a pca object with numeric weights")
  p = if (is.null(M)) nrow(pca_obj$weights) else ncol(M)
  valid = function(x) is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
    all(is.finite(x) & x >= 1 & x <= p & x == floor(x))
  if (is.null(variable_groups) && is.null(fixed_cardinality))
    stop("Supply fixed_cardinality or variable_groups")
  groups = list()
  if (!is.null(variable_groups)) {
    g = variable_groups
    if (is.factor(g) || is.character(g)) {
      if (length(g) != p || anyNA(g) || !is.null(dim(g)))
        stop("Supply one group label per variable")
      g = split(seq_len(p), g, drop = TRUE)
    }
    if (!is.list(g) || is.data.frame(g) || !all(vapply(g, valid, TRUE)))
      stop("Expected a list of nonempty index vectors or group labels")
    groups = lapply(g, as.integer)
    if (!identical(sort(unlist(groups, use.names = FALSE)), seq_len(p)))
      stop("Each variable must occur in exactly one group")
    if (is.null(n_comps)) n_comps = length(groups)
  } else if (is.null(n_comps)) n_comps = length(fixed_cardinality)
  if (!valid(n_comps) || length(n_comps) != 1L ||
      (length(groups) && n_comps > length(groups)))
    stop("Invalid number of components")
  sizes = integer()
  if (!is.null(fixed_cardinality)) {
    if (!valid(fixed_cardinality) ||
        !length(fixed_cardinality) %in% c(1L, n_comps))
      stop("Supply one cardinality or one per component, between 1 and p")
    sizes = rep_len(as.integer(fixed_cardinality), n_comps)
  }
  if (is.null(pca_obj)) {
    pca_obj = spca::pca(M, n_comps = n_comps, center_data = !is.null(X),
                        fat_matrix = nrow(M) < p, screeplot = FALSE)
  }
  V = pca_obj$weights
  if (nrow(V) != p || ncol(V) < n_comps || !all(is.finite(V)))
    stop("Incompatible PCA weights")
  W = .spca_naive_cpp(V, n_comps, sizes, groups)
  dimnames(W) = list(rownames(V), paste0("Comp", seq_len(n_comps)))
  if (is.null(M)) return(W)
  spca::new_spca(W, X = X, S = S, pca_obj = pca_obj,
                 method_name = "spca_naive")
}
