#' Sparse PCA of Zou, Hastie and Tibshirani (elastic-net / LARS-EN version)
#'
#' Port to C++ (RcppEigen) of \code{spca()} from the R package \pkg{elasticnet}
#' (Zou and Hastie), the reference implementation of Zou, Hastie and Tibshirani (2006).
#' SpaSM's \code{spca.m}, which Camacho et al. call \code{spca_zouhastie}, implements the
#' same alternating algorithm: an elastic-net fit (ridge \code{lambda}) of each score
#' \eqn{X a_k} on \eqn{X} gives the sparse weights, and a Procrustes step gives the
#' orthonormal coefficients.
#'
#' The data matrix is passed to C++ by reference (\code{Eigen::Map}). The fit
#' depends on \code{X} only through \eqn{X'X}: when there are more observations
#' than variables, the cross-product is computed in C++ and its square root is
#' used instead of \code{X}, which is much faster and gives the same results.
#' With more variables than observations \eqn{X'X} is never formed.
#' preprocessed data with \code{center = FALSE} to avoid the copy.
#'
#' @param X numeric matrix, observations in rows. Ignored when \code{gram} is given.
#'   #input
#' @param n_comps number of components. #components
#' @param para for \code{sparse = "penalty"}, the l1 penalties; for
#'   \code{sparse = "varnum"}, the numbers of non-zero weights. Recycled to length
#'   \code{n_comps}. #sparsity #penalty
#' @param gram optional covariance or correlation matrix, used instead of \code{X}
#'   (\code{type = "Gram"} in \pkg{elasticnet}): \code{X} is then its square root.
#'   Negative eigenvalues within rounding tolerance are set to zero.
#'   More negative eigenvalues cause an error. #input
#' @param lambda ridge penalty (\eqn{\lambda_2}, SpaSM's \code{delta}). 0 gives the
#'   lasso. Use \code{\link{spca_soft}} for \code{lambda = Inf}. #penalty
#' @param sparse \code{"penalty"} or \code{"varnum"}, as in \pkg{elasticnet}.
#'   #sparsity #penalty
#' @param center,scale centre and scale the columns of \code{X} first
#'   (\pkg{elasticnet} always centres, and scales when \code{use.corr = TRUE}).
#'   #preprocessing
#' @param max_iter maximum number of alternating iterations. #computation
#' @param eps_conv convergence tolerance (\pkg{elasticnet}'s \code{eps.conv}).
#'   #computation
#' @param max_steps maximum number of LARS-EN steps per fit; 0 means
#'   \pkg{elasticnet}'s default, 50 times the maximal number of variables.
#'   #computation
#'
#' @return an object of class \code{c("cspca", "spca", "list")} with
#'   \item{weights}{\eqn{p \times n_comps} matrix of sparse weights,
#'     unit-norm columns (signs are arbitrary). This is \eqn{B} (\code{P} in
#'     Camacho et al.) of Zou et al. (2006).}
#'   \item{n_comps}{number of components.}
#'   \item{cardinality}{number of non-zero weights of each component.}
#'   \item{pev}{Zou's adjusted proportion of explained variance of each
#'     component, from the QR decomposition of \code{X \%*\% weights}
#'     (Zou et al. 2006; \code{$pev} in \pkg{elasticnet});
#'     the total is \code{sum(X^2)}.}
#'   \item{coefficients}{\eqn{p \times n_comps} orthonormal matrix
#'     \eqn{C = A} of the regression model \eqn{\hat X = X W C'} of Zou et
#'     al., the polar factor of \eqn{X'XW} (\code{Q} in Camacho et al.).}
#'   \item{pev_pq}{proportion of explained variance of the model
#'     \eqn{X P (Q'P)^{-1} Q'} (Camacho et al. 2025, eq. 21).}
#'   \item{pev_pq_comp}{per-component variances \eqn{\|X w_k\|^2 / \|X\|^2}
#'     with \eqn{W = P (Q'P)^{-1}}, as \code{expvar} in MEDA.}
#'   \item{iterations}{alternating iterations used.}
#'   \item{totvar}{total sum of squares of \code{X}.}
#'   \item{method_name}{short label of the method, \code{"sPCA_Z"}.}
#'   \item{method_descrip}{one-line description of the method.}
#'
#' @references H. Zou, T. Hastie, R. Tibshirani (2006). Sparse principal component
#'   analysis. \emph{Journal of Computational and Graphical Statistics}, 15, 265--286.
#'
#'   J. Camacho et al. (2025). All sparse PCA models are wrong, but some are useful.
#'   Part III: model interpretation. \emph{Chemometrics and Intelligent Laboratory
#'   Systems}, 266, 105498.
#'
#' @examples
#' \dontrun{
#' Rcpp::sourceCpp("spca_zou.cpp")   # not needed when built as a package
#' data(pitprops, package = "elasticnet")
#' fit = spca_zou(gram = pitprops, n_comps = 6, para = c(0.06, 0.16, 0.1, 0.5, 0.5, 0.5))
#' round(100 * fit$pev, 1)           # 28.0 14.0 13.3 7.4 6.8 6.2
#' }
#'
#' @export
spca_zou = function(X = NULL, n_comps = 1L, para, gram = NULL, lambda = 1e-6,
                    sparse = c("penalty", "varnum"), 
                    center = TRUE, scale = FALSE,
                    max_iter = 200L, eps_conv = 1e-3, max_steps = 0L) {
  tryCatch({
  sparse = match.arg(sparse)
  if (!is.null(gram)) {
    X = gramRootC(.matrix_double(gram))
  } else {
    if (is.null(X)) stop("give X or gram")
    if (is.data.frame(X)) X = as.matrix(X)
    if (center || scale) {
      dn = dimnames(X)
      X = scaleC(.matrix_double(X), center = center, scale = scale)
      dimnames(X) = dn
    }
    if (!is.double(X)) storage.mode(X) = "double"
  }
  if (anyNA(X)) stop("X must not contain missing values")
  n_comps = as.integer(n_comps)
  if (n_comps < 1L || n_comps > min(dim(X)))
    stop("n_comps must be between 1 and min(nrow(X), ncol(X))")
  if (lambda < 0) stop("lambda must be non-negative")
  if (is.infinite(lambda)) stop("for lambda = Inf use spca_soft()")
  para = as.double(rep_len(para, n_comps))
  cn = colnames(X)
  # tall data: the square root of X'X has the same fit and only p rows
  if (is.null(gram) && nrow(X) > ncol(X))
    X = gramRootC(matMultC(X, X, transA = TRUE))
  fit = .spca_zou_cpp(X, n_comps, para, as.double(lambda),
                      sparse == "varnum", as.integer(max_iter),
                      as.double(eps_conv), as.integer(max_steps))
  W = fit$P
  dimnames(W) = list(cn, paste0("sPC", seq_len(n_comps)))
  structure(list(
    weights = W, n_comps = n_comps, cardinality = colSums(W != 0),
    pev = fit$pev, coefficients = fit$Q, pev_pq = fit$pev_pq,
    pev_pq_comp = fit$pev_pq_comp, iterations = fit$iterations,
    totvar = fit$totvar, method_name = "sPCA_Z",
    method_descrip = paste0("Sparse PCA of Zou et al. (2006), elastic net ",
                            "(LARS-EN), ridge ", lambda)),
    class = c("cspca", "spca", "list"))
  }, error = function(e) {
    stop("spca_zou(): ", conditionMessage(e), call. = FALSE)
  })
}

#' Sparse PCA by soft thresholding (Zou et al. with ridge = Inf, MEDA spcaZou)
#'
#' Port to C++ (RcppEigen) of \code{spcaZou.m} from the MEDA Toolbox v1.8 (Camacho et
#' al.), which is the \eqn{\lambda_2 = \infty} case of Zou et al. (2006): the sparse
#' weights are soft-thresholded \eqn{X'X a_k}, followed by a Procrustes step for the
#' coefficients. Iterations, stopping rule (spectral norm of the change in the weights)
#' and outputs follow the MATLAB. \code{X} is passed by reference and is not
#' preprocessed, as in MEDA; autoscale it first if needed.
#'
#' @param X numeric matrix, observations in rows. Ignored when \code{gram} is given.
#'   #input
#' @param n_comps number of components. #components
#' @param stop per component: a negative value \code{-k} keeps the \code{k} largest
#'   weights; a non-negative value is the soft threshold. Recycled to length
#'   \code{n_comps}. #sparsity
#' @param gram optional cross-product matrix \eqn{X'X}, used instead of \code{X}
#'   via its positive semidefinite square root.
#'   Negative eigenvalues within rounding tolerance are set to zero.
#'   More negative eigenvalues cause an error. #input
#' @param tol stopping tolerance (MEDA default 1e-15). #computation
#' @param max_iter maximum number of iterations (MEDA default 1000).
#'   #computation
#'
#' @return an object of class \code{c("cspca", "spca", "list")} with the
#'   elements of \code{\link{spca_zou}}: \code{weights}, \code{n_comps},
#'   \code{cardinality}, \code{pev} (Zou's adjusted PEV, computed by
#'   \code{\link{compute_pev}}), \code{coefficients} (MEDA \code{altloads}),
#'   \code{pev_pq}, \code{pev_pq_comp} (MEDA \code{expvar} divided by
#'   \code{var}), \code{iterations}, \code{totvar}, \code{method_name}
#'   (\code{"sPCA_soft"}) and \code{method_descrip}.
#'
#' @examples
#' \dontrun{
#' Rcpp::sourceCpp("spca_zou.cpp")
#' X = scale(matrix(rnorm(30 * 200), 30))
#' fit = spca_soft(X, n_comps = 3, stop = -4)
#' fit$cardinality                   # 4 4 4
#' }
#'
#' @export
spca_soft = function(X = NULL, n_comps = 1L, stop, gram = NULL, tol = 1e-15,
                     max_iter = 1000L) {
  tryCatch({
  if (!is.null(gram)) {
    X = gramRootC(.matrix_double(gram))
  } else {
    if (is.null(X)) base::stop("give X or gram")
    if (is.data.frame(X)) X = as.matrix(X)
    if (!is.double(X)) storage.mode(X) = "double"
  }
  if (anyNA(X)) base::stop("X must not contain missing values")
  n_comps = as.integer(n_comps)
  if (n_comps < 1L || n_comps > min(dim(X)))
    base::stop("n_comps must be between 1 and min(nrow(X), ncol(X))")
  stop = as.double(rep_len(stop, n_comps))
  fit = .spca_soft_cpp(X, n_comps, stop, as.double(tol),
                       as.integer(max_iter))
  W = fit$P
  dimnames(W) = list(colnames(X), paste0("sPC", seq_len(n_comps)))
  structure(list(
    weights = W, n_comps = n_comps, cardinality = colSums(W != 0),
    pev = compute_pev(W, X), coefficients = fit$Q, pev_pq = fit$pev_pq,
    pev_pq_comp = fit$pev_pq_comp, iterations = fit$iterations,
    totvar = fit$totvar, method_name = "sPCA_soft",
    method_descrip = paste0("Sparse PCA of Zou et al. (2006) with ridge ",
                            "Inf (soft thresholding, MEDA spcaZou)")),
    class = c("cspca", "spca", "list"))
  }, error = function(e) {
    base::stop("spca_soft(): ", conditionMessage(e), call. = FALSE)
  })
}


#' Sjostrand et al. Sequential sparse PCA (zSPCA_seq) with sPCA_M cardinality selection
#'
#' Fits the sequential sparse PCA of Sjostrand et al. (2018, Algorithm 4),
#' the \code{spca} function of the SpaSM toolbox, ported to C++ (RcppEigen).
#' Components are computed one at a time, the earlier ones kept fixed: for
#' component k, the algorithm alternates
#' \itemize{
#'   \item \eqn{\beta_k}: elastic net (LARS-EN) of \eqn{X\alpha_k} on X with
#'     ridge \code{lambda} and \eqn{c_k} non-zero weights, normalised; for
#'     \code{lambda = Inf}, soft thresholding of \eqn{X'X\alpha_k} keeping its
#'     \eqn{c_k} largest entries;
#'   \item \eqn{\alpha_k = (I - A_{k-1}A_{k-1}')X'X\beta_k}, normalised, where
#'     \eqn{A_{k-1}} holds the earlier \eqn{\alpha}'s,
#' }
#' until \eqn{\beta_k} converges. A starts at the PCA loadings.
#'
#' The cardinalities are either given (\code{card}, as SpaSM's negative
#' \code{stop}), or, by default, chosen by the sPCA_M rule: \eqn{c_k} is the
#' smallest cardinality such that Zou's adjusted PEV of the first k
#' components is at least \code{alpha} times the PEV of the first k principal
#' components. The search takes a candidate from one LARS-EN path (PEV
#' evaluated after every step, with \eqn{\alpha_k} fixed; for
#' \code{lambda = Inf} the candidate is half the number of variables), then
#' confirms it with fits of component k, stepping down or up by 1, 2, 4, ...
#' and bisecting; each fit starts from the \eqn{\alpha_k} of the previous one.
#'
#' With \code{lambda = 0} and \code{ncol(X) >= nrow(X)}, LARS-EN is a lasso and
#' selects at most \code{nrow(X) - 1} variables, so a ridge of 1e-6 is used
#' instead (returned as \code{lambda}).
#'
#' The convergence criterion of SpaSM is not documented; here iterations stop
#' when the largest change of \eqn{\beta_k} (up to its sign) is below
#' \code{eps_conv}. X is passed to C++ by reference and is not copied;
#' \eqn{X'X} is never formed.
#'
#' @param X numeric matrix, observations in rows, already preprocessed
#'   (column-centred, and scaled if wanted); it is used as it is. #input
#' @param n_comps number of components. #components
#' @param card number of non-zero weights of each component (recycled to
#'   length \code{n_comps}); \code{NULL} (default) chooses them by the sPCA_M
#'   rule. #sparsity
#' @param alpha smallest fraction of the PEV of PCA that the first k
#'   components must explain (sPCA_M rule). Ignored when \code{card} is
#'   given. #sparsity #vexp
#' @param lambda ridge parameter of the elastic net (\eqn{\delta} in SpaSM);
#'   \code{Inf} gives soft thresholding. #penalty
#' @param max_iter maximum number of iterations per component. #computation
#' @param eps_conv convergence tolerance on \eqn{\beta_k}. #computation
#' @param max_steps maximum number of LARS-EN steps; 0 means 50 times the
#'   largest number of variables. #computation
#'
#' @return an object of class \code{c("cspca", "spca", "list")} with
#'   \item{weights}{\eqn{p \times n_comps} matrix of sparse weights
#'     \eqn{\beta}, columns of unit length.}
#'   \item{n_comps}{number of components.}
#'   \item{cardinality}{number of non-zero weights per component.}
#'   \item{pev}{Zou's adjusted proportion of explained variance of each
#'     component, from the QR decomposition of \code{X \%*\% weights};
#'     the total is \code{sum(X^2)}.}
#'   \item{A}{the matrix A of the algorithm (orthonormal columns).}
#'   \item{coefficients}{orthonormal coefficients \eqn{Q = polar(X'XP)} of
#'     the model \eqn{\hat X = X P Q'}.}
#'   \item{pev_pq}{Camacho's \eqn{PEV_{pq}} of the final model.}
#'   \item{pev_pca}{PEV of the first k PCs, k = 1, ..., n_comps.}
#'   \item{lambda}{ridge used.}
#'   \item{candidate}{sPCA_M rule only: cardinalities proposed by the
#'     LARS-EN paths.}
#'   \item{n_fits}{fits of each component.}
#'   \item{iterations}{iterations of the final fit of each component.}
#'   \item{method_name}{short label of the method, \code{"zSPCA_seq"}.}
#'   \item{method_descrip}{one-line description of the method.}
#'
#' @references K. Sjostrand, L. H. Clemmensen, R. Larsen, G. Einarsson,
#'   B. Ersboll (2018). SpaSM: A MATLAB toolbox for sparse statistical
#'   modeling. \emph{Journal of Statistical Software}, 84(10), 1--37.
#'
#'   H. Zou, T. Hastie, R. Tibshirani (2006). Sparse principal component
#'   analysis. \emph{Journal of Computational and Graphical Statistics}, 15,
#'   265--286.
#'
#' @examples
#' \dontrun{
#' Rcpp::sourceCpp("spca_zou_tune.cpp")   # not needed when built as a package
#' set.seed(1)
#' X = scale(matrix(rnorm(100 * 40), 100))
#' fm = spca_zou_seq(X, n_comps = 2)                   # sPCA_M rule
#' fs = spca_zou_seq(X, n_comps = 2, card = c(10, 5))  # as SpaSM
#' fm$cardinality
#' }
#'
#' @export
spca_zou_seq = function(X, n_comps = 1L, card = NULL, alpha = 0.95,
                        lambda = 0, max_iter = 3000L, eps_conv = 1e-9,
                        max_steps = 0L) {
  tryCatch({
    if (is.data.frame(X)) {
      X = as.matrix(X)
      # only copies when the input is not already double
      storage.mode(X) = "double"
    }
    if (anyNA(X)) stop("X must not contain missing values")
    n_comps = as.integer(n_comps)
    if (n_comps < 1L || n_comps > min(dim(X)))
      stop("n_comps must be between 1 and min(nrow(X), ncol(X))")
    if (is.null(card)) {
      card = integer(0)
      if (alpha <= 0 || alpha > 1) stop("alpha must be in (0, 1]")
    } else {
      card = as.integer(rep_len(card, n_comps))
      if (any(card < 1L)) stop("card must be positive")
    }
    if (lambda < 0) stop("lambda must be >= 0")
    fit = .spca_zou_seq_cpp(X, n_comps, card, as.double(lambda),
                            as.double(alpha), as.integer(max_iter),
                            as.double(eps_conv), as.integer(max_steps))
    W = fit$P
    dimnames(W) = list(colnames(X), paste0("sPC", seq_len(n_comps)))
    structure(list(
      weights = W, n_comps = n_comps, cardinality = fit$cardinality,
      # the C++ returns the cumulative PEV; R_jj does not depend on later
      # columns, so the differences are the per-component values
      pev = diff(c(0, fit$pev)), A = fit$A, coefficients = fit$Q,
      pev_pq = fit$pev_pq, pev_pca = fit$pev_pca, lambda = fit$lambda,
      candidate = fit$candidate, n_fits = fit$n_fits,
      iterations = fit$iterations, method_name = "zSPCA_seq",
      method_descrip = paste0("Sequential sparse PCA (Sjostrand et al. ",
                              "2018), cardinality ",
                              if (length(card) == 0L)
                                paste0("by sPCA_M rule, alpha ", alpha)
                              else "given")),
      class = c("cspca", "spca", "list"))
  }, error = function(e) {
    stop("spca_zou_seq(): ", conditionMessage(e), call. = FALSE)
  })
}


