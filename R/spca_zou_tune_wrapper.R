#' Zou's sparse PCA with the cardinality chosen by a PEV stopping rule
#'
#' Fits the sparse PCA of Zou, Hastie and Tibshirani (2006) (elastic-net
#' weights computed by LARS-EN, as in \code{spca_zou()}), choosing the number of
#' non-zero weights of each component by a stopping rule. Component by
#' component, with the cardinalities of the earlier components kept, the
#' cardinality \eqn{c_k} is the smallest one such that
#' \deqn{PEV(k) \ge \alpha PEV_{PCA}(k),}
#' where \eqn{PEV_{PCA}(k)} is the variance explained by the first k PCs and
#' PEV is
#' \itemize{
#'   \item \code{method = "Z"} (sPCA_Z): Zou's adjusted variance, from the QR
#'     decomposition of the scores \eqn{XP};
#'   \item \code{method = "C"} (sPCA_C): \eqn{PEV_{pq}} of Camacho et al.
#'     (2025), the variance of the model \eqn{X P (Q'P)^{-1} Q'}.
#' }
#' The search takes a candidate from one LARS-EN path (PEV evaluated after
#' every step, with column k of Zou's matrix \eqn{A} fixed), then confirms it
#' with full fits, stepping down or up by 1, 2, 4, ... and bisecting. Each
#' full fit starts from the matrix \eqn{A} of the previous one.
#'
#' With \code{lambda = 0} and \code{ncol(X) >= nrow(X)}, LARS-EN is a lasso and
#' selects at most \code{nrow(X) - 1} variables, so a ridge of 1e-6 is used
#' instead (returned as \code{lambda}).
#'
#' X is passed to C++ by reference and is not copied; \eqn{X'X} is never
#' formed.
#'
#' @param X numeric matrix, observations in rows, already preprocessed
#'   (column-centred, and scaled if wanted); it is used as it is. #input
#' @param n_comps number of components. #components
#' @param method \code{"Z"} (Zou's adjusted variance) or \code{"C"}
#'   (Camacho's \eqn{PEV_{pq}}). #sparsity #vexp
#' @param lambda ridge parameter of the elastic net. #penalty
#' @param alpha smallest fraction of the PEV of PCA that the first k
#'   components must explain. #sparsity #vexp
#' @param max_iter maximum number of iterations of the alternating algorithm.
#'   #computation
#' @param eps_conv convergence tolerance (as \code{elasticnet::spca}).
#'   #computation
#' @param max_steps maximum number of LARS-EN steps; 0 means 50 times the
#'   largest number of variables. #computation
#'
#' @return an object of class \code{c("cspca", "spca", "list")} with
#'   \item{weights}{\eqn{p \times n_comps} matrix of sparse weights, columns
#'     of unit length (\eqn{P}).}
#'   \item{n_comps}{number of components.}
#'   \item{cardinality}{chosen number of non-zero weights per component.}
#'   \item{pev}{Zou's adjusted proportion of explained variance of each
#'     component, from the QR decomposition of \code{X \%*\% weights};
#'     the total is \code{sum(X^2)}.}
#'   \item{coefficients}{orthonormal coefficients \eqn{Q = polar(X'XP)} of
#'     the model \eqn{\hat X = X P Q'}.}
#'   \item{pev_pq}{Camacho's \eqn{PEV_{pq}} of the final model.}
#'   \item{pev_pca}{PEV of the first k PCs, k = 1, ..., n_comps.}
#'   \item{lambda}{ridge used.}
#'   \item{candidate}{cardinalities proposed by the LARS-EN paths.}
#'   \item{n_fits}{full fits used per component.}
#'   \item{iterations}{iterations of the final fit.}
#'   \item{method_name}{short label of the method, \code{"sPCA_M_Z"} or
#'     \code{"sPCA_M_C"}.}
#'   \item{method_descrip}{one-line description of the method.}
#'
#' @references H. Zou, T. Hastie, R. Tibshirani (2006). Sparse principal
#'   component analysis. \emph{Journal of Computational and Graphical
#'   Statistics}, 15, 265--286.
#'
#' @examples
#' \dontrun{
#' Rcpp::sourceCpp("spca_zou_tune.cpp")   # not needed when built as a package
#' set.seed(1)
#' X = scale(matrix(rnorm(100 * 40), 100))
#' fz = spca_zou_tune(X, n_comps = 2, method = "Z")
#' fc = spca_zou_tune(X, n_comps = 2, method = "C")
#' fz$cardinality
#' fc$cardinality
#' }
#'
#' @export
spca_zou_tune = function(X, n_comps = 1L, method = c("Z", "C"), lambda = 0,
                         alpha = 0.95, max_iter = 200L, eps_conv = 1e-3,
                         max_steps = 0L) {
  tryCatch({
  method = match.arg(method)
  if (is.data.frame(X)) {
    X = as.matrix(X)
    # only copies when the input is not already double
    storage.mode(X) = "double"
  }
  if (anyNA(X)) stop("X must not contain missing values")
  n_comps = as.integer(n_comps)
  if (n_comps < 1L || n_comps > min(dim(X)))
    stop("n_comps must be between 1 and min(nrow(X), ncol(X))")
  if (lambda < 0 || is.infinite(lambda)) stop("lambda must be finite, >= 0")
  if (alpha <= 0 || alpha > 1) stop("alpha must be in (0, 1]")
  fit = .spca_zou_tune_cpp(X, n_comps, as.double(lambda), method == "C",
                           as.double(alpha), as.integer(max_iter),
                           as.double(eps_conv), as.integer(max_steps))
  W = fit$P
  dimnames(W) = list(colnames(X), paste0("sPC", seq_len(n_comps)))
  structure(list(
    weights = W, n_comps = n_comps, cardinality = fit$cardinality,
    pev = compute_pev(W, X), coefficients = fit$Q, pev_pq = fit$pev_pq,
    pev_pca = fit$pev_pca, lambda = fit$lambda, candidate = fit$candidate,
    n_fits = fit$n_fits, iterations = fit$iterations,
    method_name = paste0("sPCA_M_", method),
    fitting_function = "spca_zou_tune",
    method_descrip = paste0("Sparse PCA of Zou et al. (2006), cardinality ",
                            "by PEV >= ", alpha, " PEV of PCA (",
                            if (method == "Z") "Zou's adjusted PEV"
                            else "Camacho's PEV_pq", ")")),
    class = c("cspca", "spca", "list"))
  }, error = function(e) {
    stop("spca_zou_tune(): ", conditionMessage(e), call. = FALSE)
  })
}

