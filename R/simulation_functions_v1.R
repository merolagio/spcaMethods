# Simulation utilities for sparse PCA, version 1
# Source this file before the article-specific simulation runner.

# 01 Internal helpers -------------------------------------------------------

# Express signal, noise and covariance matrices in the units of X.
# Sigma = Psi + Phi. The sample covariance S also includes cross terms.
.signal_recovery_output = function(X, Y, noise, Psi, Phi, stand) {
  X = scaleC(X, center = TRUE, scale = stand)
  scales = if (stand) attr(X, "scaled:scale") else rep(1, ncol(X))
  Y = scaleC(Y, scale = FALSE, divisors = scales)
  noise = scaleC(noise, scale = FALSE, divisors = scales)
  Psi = rescaleC(Psi, scales, both = TRUE)
  Phi = rescaleC(Phi, scales, both = TRUE)
  Sigma = Psi + Phi
  S = corC(X, scale = FALSE)
  list(X = X, signal = Y, noise = noise, Sigma = Sigma, Psi = Psi, Phi = Phi,
       S = S, noise_fraction = traceC(Phi) / traceC(Sigma),
       sample_noise_fraction = sum(colVarsC(noise)) / traceC(S),
       sample_cross_cov = crossCovC(Y, noise))
}

# Choose the covariance representation for standalone generators.
.use_factors = function(n, p, fat_matrix, quiet) {
  stopifnot(is.logical(quiet), length(quiet) == 1L, !is.na(quiet))
  if (is.null(fat_matrix)) fat_matrix = p > n
  stopifnot(is.logical(fat_matrix), length(fat_matrix) == 1L,
            !is.na(fat_matrix))
  if (!quiet) {
    if (p > n && !fat_matrix)
      warning("Dense covariance matrices requested for wide data.",
              call. = FALSE)
    message(if (fat_matrix) "Using covariance factors."
            else "Using dense covariances.")
  }
  fat_matrix
}

# Cache factors and traces once. The sample and model factors have p rows.
.compact_output = function(X, Y, noise, L, phi, factors, stand) {
  X = scaleC(X, center = TRUE, scale = stand)
  scales = if (stand) attr(X, "scaled:scale") else rep(1, ncol(X))
  Y = scaleC(Y, divisors = scales, scale = FALSE)
  noise = scaleC(noise, divisors = scales, scale = FALSE)
  L = rescaleC(L, scales, rows = TRUE)
  phi = phi / scales^2
  sample = c(normSqC(Y), normSqC(noise), normSqC(X)) / (nrow(X)-1)
  model = c(normSqC(L), sum(phi))
  model = c(model, sum(model))
  list(X = X, signal = Y, noise = noise,
       factors = list(sample = sampleFactorC(Y, factors), model = L,
                      phi = phi, traces = list(sample = sample, model = model)),
       noise_fraction = model[2]/model[3],
       sample_noise_fraction = sample[2]/sample[3],
       sample_cross_cov = NULL)
}

# Remove the intercept and the entire centered signal column space from noise.
# Restore expected unit sample variance after removing residual degrees of
# freedom. Columns need not be mutually orthogonal, but cov(signal, noise)=0.
.orthogonal_signal_noise = function(signal, noise) {
  signal = scaleC(signal, center = TRUE, scale = FALSE)
  n = nrow(signal)
  decomp = svd(signal, nu = min(dim(signal)), nv = 0)
  rank = sum(decomp$d > max(decomp$d) * max(dim(signal)) * .Machine$double.eps)
  df = n - 1L - rank
  if (df < 1L)
    stop("Orthogonal noise requires n > rank(centered signal) + 1")
  noise = scaleC(noise, center = TRUE, scale = FALSE)
  if (rank > 0L) {
    U = decomp$u[, seq_len(rank), drop = FALSE]
    noise = noise - matMultC(U, matMultC(U, noise, transA = TRUE))
  }
  noise * sqrt((n - 1) / df)
}

# 02 Simulation class and validation ----------------------------------------

#' Test for a sparse PCA simulation
#' @param x An R object.
#' @return TRUE if x inherits from spca_sim.
#' @export
is.spca_sim = function(x) inherits(x, "spca_sim")

#' Validate a simulated data set
#' @param x An spca_sim object.
#' @return TRUE invisibly. Invalid inputs raise an error.
#' @export
validate_spca_sim = function(x) {
  if (!is.spca_sim(x) || !is.list(x)) stop("Expected an spca_sim object")
  required = c("X", "signal", "noise", "Sigma", "Psi", "Phi", "S",
               "data_details")
  compact = !is.null(x$factors)
  if (compact) required = c("X", "signal", "noise", "data_details")
  absent = setdiff(required, names(x))
  if (length(absent))
    stop("Missing simulation fields: ", paste(absent, collapse = ", "))
  dims = dim(x$X)
  if (length(dims) != 2L || dims[1] < 2L || dims[2] < 1L)
    stop("X must have at least two rows and one column")
  for (nm in setdiff(required, "data_details")) {
    a = x[[nm]]
    expected = if (nm %in% c("X", "signal", "noise")) dims else rep(dims[2], 2L)
    if (!is.numeric(a) || !is.matrix(a) || !identical(dim(a), expected) ||
        any(!is.finite(a))) stop("Invalid dimensions or values in ", nm)
  }
  info = x$data_details
  if (!is.list(info) || !isTRUE(info$n == dims[1]) ||
      !isTRUE(info$p == dims[2]))
    stop("data_details must contain n and p matching X")
  if (!sumCheckC(.matrix_double(x$X), .matrix_double(x$signal),
                 .matrix_double(x$noise)))
    stop("X must equal signal + noise")
  if (compact) {
    z = x$factors
    for (nm in c("sample","model")) {
      a = z[[nm]]
      if (!is.matrix(a) || nrow(a) != dims[2] || !is.double(a) ||
          !ncol(a) || any(!is.finite(a)) || length(z$traces[[nm]]) != 3 ||
          any(!is.finite(z$traces[[nm]]))) stop("Invalid compact factors")
    }
    if (length(z$phi) != dims[2] || any(!is.finite(z$phi)) || any(z$phi < 0))
      stop("Invalid noise diagonal")
  } else if (!sumCheckC(.matrix_double(x$Sigma), .matrix_double(x$Psi),
                        .matrix_double(x$Phi)))
    stop("Sigma must equal Psi + Phi")
  invisible(TRUE)
}

#' Construct a sparse PCA simulation
#' @param out List containing X, signal, noise, Sigma, Psi, Phi and S.
#' @param data_details Named list of generating settings, including n and p.
#'   Defaults to the dimensions of X for externally generated data.
#' @return A validated spca_sim list with the original fields and data_details.
#' @export
new_spca_sim = function(out, data_details = out$data_details) {
  if (!is.list(out) || !is.matrix(out$X)) stop("Supply a list with a matrix X")
  if (is.null(data_details))
    data_details = list(n = nrow(out$X), p = ncol(out$X))
  out$data_details = data_details
  class(out) = c("spca_sim", "list")
  validate_spca_sim(out)
  out
}

# 03 Unstructured data ------------------------------------------------------

#' Generate unstructured data for signal recovery
#'
#' Generate a signal from Gaussian factors and random dense loadings, then
#' add Gaussian noise to obtain a specified signal fraction.
#'
#' @param n Number of observations.
#' @param r Number of latent factors.
#' @param p Number of variables.
#' @param vaf Target fraction of combined signal and noise sums of squares
#'   attributable to the signal, in (0, 1]. Use 1 for noise-free data.
#' @param stand Logical. Center all columns and, if TRUE (the default),
#'   divide each by its sample standard deviation.
#' @param orthogonal_noise Logical. If TRUE, center the signal and project
#'   centered noise onto the orthogonal complement of the signal space
#'   before scaling the noise. For nonzero noise, the centered signal rank
#'   must be less than n - 1.
#' @param fat_matrix With \code{NULL}, use covariance factors when p > n.
#'   TRUE stores factors for any dimensions. FALSE stores dense covariances.
#' @param quiet Suppress backend messages and the dense wide-data warning
#'   by default. Numerical warnings remain active.
#' @param seed Random seed passed to \code{set.seed()}.
#'
#' @details The signal is the product of an n by r matrix of independent
#'   standard normal factors and an r by p matrix of independent normal
#'   loadings with mean zero and standard deviation 0.5.
#'
#'   By default, noise is calibrated before centering. With orthogonal
#'   noise, \code{vaf} equals the fraction of total sample variance due to
#'   the signal before standardization. Standardization can change this
#'   fraction. Signal and noise remain orthogonal after standardization
#'   if they were generated with \code{orthogonal_noise = TRUE}.
#'
#' @return An spca_sim list with the following elements. All covariance matrices
#'   are expressed in the units of the returned data.
#'   \item{X}{Centered n by p data matrix, optionally standardized.}
#'   \item{signal, noise}{Realized signal and noise matrices whose sum is
#'   \code{X}.}
#'   \item{factors}{Compact only. Signal factors, noise diagonal and traces.}
#'   \item{Sigma, Psi, Phi}{Dense only. Model covariance matrices of the data,
#'   signal
#'     and noise, respectively, with \code{Sigma = Psi + Phi}.}
#'   \item{S}{Dense only. Sample covariance matrix of \code{X}.}
#'   \item{noise_fraction}{Ratio of the traces of \code{Phi} and \code{Sigma}.}
#'   \item{sample_noise_fraction}{Ratio of total sample noise variance to
#'     total sample variance of \code{X}.}
#'   \item{sample_cross_cov}{Dense only. Sample cross-covariance of signal and
#'   noise.}
#'   \item{vaf_real}{Realized signal fraction at the noise calibration step.}
#'   \item{orthogonal_noise}{Value of the corresponding argument.}
#'
#'   \item{data_details}{Generating settings and the original call.}
#' @examples
#' sim <- generate_data(n = 200, r = 4, p = 20, vaf = 0.85)
#' dim(sim$X)
#' apply(sim$X, 2, sd)
#'
#' sim <- generate_data(n = 200, r = 4, p = 20, vaf = 0.85,
#'                      stand = FALSE, orthogonal_noise = TRUE)
#' 1 - sim$sample_noise_fraction
#' max(abs(sim$sample_cross_cov))
#'
#' @export
generate_data = function(n, r, p, vaf, stand = TRUE,
                         orthogonal_noise = FALSE, seed = 1,
                         fat_matrix = NULL, quiet = TRUE) {
  stopifnot(length(n) == 1L, is.finite(n), n >= 2, n == floor(n),
            length(p) == 1L, is.finite(p), p >= 1, p == floor(p),
            length(r) == 1L, is.finite(r), r >= 1, r == floor(r),
            length(vaf) == 1L, is.finite(vaf), vaf > 0, vaf <= 1,
            is.logical(stand), length(stand) == 1L, !is.na(stand))
  stopifnot(is.logical(orthogonal_noise), length(orthogonal_noise) == 1L,
            !is.na(orthogonal_noise))
  set.seed(seed)
  M = matrix(rnorm(n * r), n, r)       #signal
  B = matrix(rnorm(r * p, 0, 0.5), r, p)       # r x p loading matrix
  E = matrix(rnorm(n * p, 0, 1), n, p)  # noise
  X0 = matMultC(M, B)
  if (orthogonal_noise) {
    X0 = scaleC(X0, center = TRUE, scale = FALSE)
    E = if (is.finite(vaf) && vaf > 0 && vaf < 1)
      .orthogonal_signal_noise(X0, E) else E * 0
  }
  signal_ss = normSqC(X0)
  noise_ss = normSqC(E)
  f = 0
  if (is.finite(vaf)  && (vaf > 0)  && (vaf < 1))
    f = sqrt(signal_ss * (1 / vaf - 1) / noise_ss)
  X = X0 + f*E
  vaf_real = signal_ss / (signal_ss + f^2 * noise_ss)
  
  if (.use_factors(n, p, fat_matrix, quiet)) {
    out = .compact_output(X, X0, f * E, t(B), f^2, M, stand)
  } else out = .signal_recovery_output(X, X0, f * E,
                                       matMultC(B, B, transA = TRUE),
                                       diag(f^2, p), stand)
  # Original uncentered sample energy fraction, distinct from model VAF.
  out$vaf_real = vaf_real
  out$orthogonal_noise = orthogonal_noise
  new_spca_sim(out, list(type = "unstructured", n = n, p = p, r = r,
                         vaf = vaf, stand = stand, orthogonal_noise = orthogonal_noise,
                         seed = seed, call = match.call()))
}

# 04 Grouped data -----------------------------------------------------------

#' Generate Data with Grouped Correlations
#'
#' @description
#' Generates a numeric data matrix with group structure correlation.
#' It uses one global factor, one factor per group, and independent
#' Gaussian noise.
#' Group signal strengths can be equal or decrease with group index,
#' and random signs allow both positive and negative correlations.
#' Variables within the last group are randomly reordered.
#'
#' @param n Number of observations (at least 2).
#' @param p Number of variables.
#' @param vaf Population signal variance fraction before standardization,
#'   in (0, 1].
#' @param n_groups Number of approximately equal-sized groups, from 1 to p.
#' @param between Global factor weight, from 0 (independent groups) to
#'   1 (no group distinction). Larger values weaken the group structure.
#' @param stand Logical; standardize columns if TRUE, otherwise only center.
#' @param orthogonal_noise Logical; if TRUE, project centered Gaussian noise
#'   off the centered signal column space. Requires at least one residual
#'   degree of freedom when vaf < 1. Noise is rescaled to expected unit sample
#'   variance; vaf remains a model target, not an exact sample fraction.
#'   Default FALSE preserves independent Gaussian noise generation.
#' @param strength_decay Numeric scalar in [0, 1]. Default 1 preserves the
#'   original geometric group strengths (first/last variance ratio 16).
#'   Use 0 for equal strengths or a value between 0 and 1 for less decay;
#'   the first/last ratio is 16^strength_decay when n_groups > 1.
#'   Strengths are normalized to a variable-weighted mean of one, preserving
#'   overall signal variance before standardization. This controls the
#'   group-specific factor variances, before mixing in the global factor.
#' @param fat_matrix With \code{NULL}, use covariance factors when p > n.
#'   TRUE stores factors for any dimensions. FALSE stores dense covariances.
#' @param quiet Suppress backend messages and the dense wide-data warning
#'   by default. Numerical warnings remain active.
#' @param seed Random seed.
#' @details With orthogonal noise, cov(signal, noise) is zero up to roundoff
#'   even
#'   after standardization. Sigma, Psi and Phi remain model targets; realized
#'   cov(signal) + cov(noise) equals S. Noise columns are not made mutually
#'   orthogonal.
#'
#' @return An spca_sim list containing X, centered signal and noise, model
#'   covariances
#'   noise_fraction,
#'   sample_noise_fraction, indices, cardinality, orthogonal_noise and
#'   data_details.
#'   Compact objects store factors. Dense objects include Sigma, Psi, Phi,
#'   S and sample_cross_cov.
#'   The latter records all generator arguments and the original call.
#'   All covariances use the units of X, with Sigma = Psi + Phi.
#'   X retains group, sign and group_strength attributes. Variables in the
#'   last group are randomly reordered.
#'
#' @examples
#' X <- generate_grouped_data(
#'   n = 500, p = 24, vaf = 0.7, n_groups = 4, between = 0.4
#' )
#'
#' @export
generate_grouped_data = function(n, p, n_groups, vaf, between, stand = TRUE,
                                 orthogonal_noise = FALSE, strength_decay = 1,
                                 seed = 1, fat_matrix = NULL, quiet = TRUE) {
  stopifnot(
    is.logical(orthogonal_noise), length(orthogonal_noise) == 1L,
    !is.na(orthogonal_noise),
    is.numeric(strength_decay), length(strength_decay) == 1L,
    is.finite(strength_decay), strength_decay >= 0, strength_decay <= 1,
    n >= 2, n == floor(n),
    p >= 1, p == floor(p),
    n_groups >= 1, n_groups <= p,
    n_groups == floor(n_groups),
    is.finite(vaf), vaf > 0, vaf <= 1,
    is.finite(between), between >= 0, between <= 1
  )
  
  if(is.null(seed)) seed = floor(runif(1, 1, 1e6))
  set.seed(seed)
  
  group = sort(rep(seq_len(n_groups), length.out = p))
  cardinality = tabulate(group, nbins = n_groups)
  indices = lapply(seq_len(n_groups),
                   function(x, gr) which(x == gr), gr = group)
  
  # Geometric decay: 1 reproduces the original strengths; 0 makes them equal.
  # Normalize so the average signal variance remains one.
  strength = if (n_groups == 1L) {
    1
  } else {
    exp(seq(strength_decay * log(4), strength_decay * log(0.25),
            length.out = n_groups))
  }
  strength = strength / weighted.mean(strength, cardinality)
  
  signs = sample(c(-1, 1), p, replace = TRUE)
  
  global = matrix(rnorm(n), n, 1)
  M = matrix(rnorm(n * n_groups), n, n_groups)
  E = matrix(rnorm(n * p), n, p)
  
  group_signal = rescaleC(M[, group, drop = FALSE], sqrt(strength[group]),
                          divide = FALSE)
  
  X0 = sqrt(between) * global[, rep(1L, p), drop = FALSE] +
    sqrt(1 - between) * group_signal
  
  X0 = rescaleC(X0, signs, divide = FALSE)
  if (orthogonal_noise)
    E = if (vaf < 1) .orthogonal_signal_noise(X0, E) else E * 0
  
  X = sqrt(vaf) * X0 + sqrt(1 - vaf) * E
  
  # Randomly reorder variables within the last group
  last_group = which(group == n_groups)
  permutation = seq_len(p)
  permutation[last_group] =
    last_group[sample.int(length(last_group))]
  
  X = X[, permutation, drop = FALSE]
  signs = signs[permutation]
  
  # Independent unit-variance global and group factors define the signal.
  Y = sqrt(vaf) * X0[, permutation, drop = FALSE]
  N = sqrt(1 - vaf) * E[, permutation, drop = FALSE]
  if (.use_factors(n, p, fat_matrix, quiet)) {
    L = matrix(0, p, n_groups + 1L)
    L[, 1] = signs * sqrt(vaf * between)
    L[cbind(seq_len(p), group + 1L)] =
      signs * sqrt(vaf * (1 - between) * strength[group])
    out = .compact_output(X, Y, N, L, 1 - vaf, cbind(global, M), stand)
  } else {
    Psi = groupCovC(group, signs, strength, between, vaf)
    out = .signal_recovery_output(X, Y, N, Psi, diag(1 - vaf, p), stand)
  }
  X = out$X
  
  attr(X, "group") = group
  attr(X, "sign") = signs
  attr(X, "group_strength") = strength
  
  out$X = X
  out$indices = indices
  out$cardinality = cardinality
  out$orthogonal_noise = orthogonal_noise
  new_spca_sim(out, list(type = "grouped", n = n, p = p, n_groups = n_groups,
                         vaf = vaf, between = between,
                         strength_decay = strength_decay,
                         stand = stand, orthogonal_noise = orthogonal_noise,
                         seed = seed,
                         call = match.call()))
}

# 05 Display and summarize simulated data -----------------------------------

#' Display a simulated data set
#' @param x,object A simulated data set.
#' @param ... Additional arguments, currently unused.
#' @return Print returns x invisibly. Summary returns a list of settings,
#'   signal rank, variance fractions, sample eigenvalues and group details.
#' @export
print.spca_sim = function(x, ...) {
  d = x$data_details
  cat("Sparse PCA simulation |", d$type, "|", d$n, "observations |", d$p,
      "variables\n")
  settings = d[setdiff(names(d), c("type", "n", "p", "call"))]
  if (length(settings))
    cat(paste(names(settings), vapply(settings, toString, character(1)),
              sep = " = ", collapse = ", "), "\n")
  invisible(x)
}

#' @rdname print.spca_sim
#' @export
summary.spca_sim = function(object, ...) {
  x = object
  tr = function(A) traceC(.matrix_double(A))
  if (!is.null(x$factors)) {
    a = x$factors$traces$sample
    b = x$factors$traces$model
    fractions = rbind(model = c(b[1:2], 0)/b[3],
                      sample = c(a[1:2], a[3]-a[1]-a[2])/a[3])
    colnames(fractions) = c("signal","noise","cross")
    wide = nrow(x$X) < ncol(x$X)
    gram = matMultC(x$X, x$X, transA = !wide, transB = wide)
    ev = symValuesC(gram/(nrow(x$X)-1))
    ans = list(data_details = x$data_details, signal_rank = dataRankC(x$signal),
               variance_fractions = fractions,
               eigenvalues = c(ev, rep(0, ncol(x$X)-length(ev))))
  } else {
    total = tr(x$S)
    fractions = rbind(
      model = c(signal = tr(x$Psi), noise = tr(x$Phi), cross = 0) / tr(x$Sigma),
      sample = c(signal = normSqC(.matrix_double(x$signal)),
                 noise = normSqC(.matrix_double(x$noise)),
                 cross = 2 * innerC(.matrix_double(x$signal),
                                    .matrix_double(x$noise))) /
        ((nrow(x$X) - 1) * total))
    ans = list(data_details = x$data_details, signal_rank = dataRankC(x$signal),
               variance_fractions = fractions,
               eigenvalues = symValuesC(.matrix_double(x$S)))
  }
  if (!is.null(x$cardinality))
    ans$groups = data.frame(group = seq_along(x$cardinality),
                            cardinality = x$cardinality,
                            strength = attr(x$X, "group_strength"))
  ans
}

# 06 Evaluate signal recovery -----------------------------------------------

#' Evaluate signal recovery by a fitted sparse PCA model
#'
#' @param fit A fitted spca or cspca object with a p-by-k weights matrix.
#'   A numeric weight matrix or vector is also accepted.
#' @param sim An spca_sim object from either generator or new_spca_sim().
#' @param target "sample" (default) uses the realized signal and noise,
#'   including their sample cross-covariance. "model" uses Sigma, Psi
#'   and Phi and assumes zero signal-noise cross-covariance.
#' @param S Reconstruction covariance in sim variable units. Defaults to
#'   cov(sim$X) for sample evaluation, or sim$Sigma for model evaluation.
#' @param cumulative TRUE evaluates the first j columns for every j; FALSE
#'   evaluates all supplied columns together.
#' @param weight_scale Optional positive length-p vector of divisors used to
#'   scale sim$X before fitting. For a fit to scale(sim$X), supply
#'   apply(sim$X, 2, sd). Weights are divided by these values to express them
#'   in sim units. Default NULL assumes the fit uses sim$X units. Preprocessing
#'   cannot reliably be inferred from these fitted objects. Variable order
#'   must match sim; named rows are checked when sim variable names exist.
#'
#' @details Y denotes the realized signal (sim$signal).
#'   Reconstruction is XQ, Q = W solve(W'SW) W'S. Define P = cov(Y),
#'   F = cov(noise), C = cov(Y, noise), T = P + F + C + C' in sample mode.
#'   Model mode uses P = Psi, F = Phi, C = 0, T = Sigma.
#'   Signal/noise recovery uses Q'PQ and Q'FQ; cross variance uses Q'(C+C')Q.
#'   Thus signal_variance + noise_variance + cross_variance = total_variance,
#'   including when the realized signal and noise are not orthogonal.
#'   Cross variance may be negative. Purity and vaf use the actual total T,
#'   so they need not lie in [0,1] in sample mode. Signal/noise ratios may
#'   exceed one because Q is generally an oblique projection.
#'
#' @return A sig_rec list. \code{details} contains method_name, target,
#'   cumulative and call. \code{metrics} is a data frame with comps and six
#'   recovery metrics.
#'   signal = tr(Q'PQ)/tr(P); noise = tr(Q'FQ)/tr(F), NA if absent;
#'   purity = signal_variance/total_variance (NA if total is zero);
#'   loss = ||P-Q'PQ||_F/||P||_F; pev = tr(Q'SQ)/tr(S);
#'   vaf = tr(P)/tr(T). Additional columns give signal_variance,
#'   noise_variance, cross_variance, total_variance, cross_fraction (cross
#'   variance divided by total recovered variance), and target.
#'   PEV measures variance explained by the joint least-squares projection.
#'   Zero or dependent components are rejected;
#'   explicitly select usable weight columns from exhausted fits.
#'
#' @examples
#' sim = generate_data(200, 4, 20, vaf = 0.85)
#' result = evaluate_signal_recovery(diag(20)[, 1:2], sim)
#' print(result)
#' summary(result)
#' @export
evaluate_signal_recovery = function(fit, sim, target = c("sample", "model"),
                                    S = NULL, cumulative = TRUE,
                                    weight_scale = NULL) {
  if (missing(fit) || missing(sim))
    stop("Supply both an estimated fit and generating data: ",
         "evaluate_signal_recovery(fit, sim)",
         call. = FALSE)
  target = match.arg(target)
  if (!is.spca_sim(sim) || !is.list(sim))
    stop("sim must be an spca_sim object from a generator or new_spca_sim()")
  fitted = is.list(fit) && inherits(fit, c("spca", "cspca"))
  if (!fitted && !(is.numeric(fit) && (is.matrix(fit) || is.null(dim(fit)))))
    stop("fit must be an spca or cspca object, numeric weight matrix or vector")
  method = if (fitted) fit[["method_name"]] else "Supplied weights"
  if (!length(method)) method = class(fit)[1]
  valid = function(A) is.matrix(A) && is.numeric(A) && !is.complex(A) &&
    all(is.finite(A)) && all(dim(A) > 0L)
  if (!is.logical(cumulative) || length(cumulative) != 1L || is.na(cumulative))
    stop("cumulative must be TRUE or FALSE")
  compact = !is.null(sim$factors)
  if (compact) {
    p = ncol(sim$X)
    variable_names = colnames(sim$X)
    traces = sim$factors$traces[[target]]
    if (!is.null(S)) {
      S = .matrix_double(S)
      if (!valid(S) || !identical(dim(S), c(p,p)) || !symmetricC(S) ||
          traceC(S) <= 0) stop("Invalid custom covariance")
    }
  } else {
    if (target == "sample") {
      X = sim$X
      Y = sim$signal
      if (!valid(X) || nrow(X) < 2L || !valid(Y) || !identical(dim(X), dim(Y)))
        stop("Sample evaluation requires finite matching matrices sim$X and ",
             "sim$signal, with at least two rows")
      variable_names = colnames(X)
      X = .matrix_double(X)
      Y = .matrix_double(Y)
      N = sim$noise
      if (is.null(N)) N = X - Y
      if (!valid(N) || !identical(dim(X), dim(N)))
        stop("sim$noise must have the same dimensions as sim$X")
      N = .matrix_double(N)
      if (!centeredSumC(X, Y, N))
        stop("Centered sim$X must equal sim$signal + sim$noise in the same ",
             "units")
      Psi = corC(Y, scale = FALSE)
      Phi = corC(N, scale = FALSE)
      C = crossCovC(Y, N)
      Total = corC(X, scale = FALSE)
      if (is.null(S)) S = Total
    } else {
      Psi = sim$Psi
      Phi = sim$Phi
      Total = sim$Sigma
      if (!valid(Total))
        stop("Model evaluation requires sim$Sigma, sim$Psi and sim$Phi")
      C = NULL
      if (is.null(S)) S = Total
      variable_names = colnames(Total)
      if (is.null(variable_names) && !is.null(sim$X))
        variable_names = colnames(sim$X)
    }
    p = nrow(Total)
    for (nm in c("Psi", "Phi", "Total", "S")) {
      A = get(nm)
      if (!valid(A) || !identical(dim(A), c(p, p)))
        stop(nm, " must be a finite p-by-p numeric matrix")
      if (!symmetricC(.matrix_double(A)))
        stop(nm, " must be symmetric")
    }
    Total = .matrix_double(Total)
    Psi = .matrix_double(Psi)
    Phi = .matrix_double(Phi)
    S = .matrix_double(S)
    if (!sumCheckC(Total, Psi, Phi, C))
      stop("Covariance contributions do not sum to the total; check units")
    traces = c(traceC(Psi), traceC(Phi), traceC(Total))
    if (traceC(S) <= 0) stop("Invalid covariance trace")
  }
  W = if (is.list(fit)) fit$weights else fit
  if (is.null(W))
    stop("fit must contain estimated $weights; sim alone is not a fitted model")
  W = .matrix_double(W)
  if (!valid(W) || nrow(W) != p || ncol(W) > p)
    stop("Estimated weights must be a finite p-by-k matrix with 1 <= k <= p")
  if (!is.null(variable_names) && !is.null(rownames(W)) &&
      !identical(variable_names, rownames(W)))
    stop("Weight row names and sim variable names/order differ")
  if (!is.null(weight_scale)) {
    if (!is.numeric(weight_scale) || is.complex(weight_scale) ||
        length(weight_scale) != p || any(!is.finite(weight_scale)) ||
        any(weight_scale <= 0))
      stop("weight_scale must contain p positive finite divisors in variable ",
           "order")
    W = rescaleC(W, as.double(weight_scale), rows = TRUE)
  }
  scales = colNormC(W, maximum = TRUE)
  if (any(scales == 0))
    stop("Zero weight columns: select usable components from the fit")
  W = rescaleC(W, scales)
  if (dataRankC(W) != ncol(W))
    stop("Estimated weight columns must be linearly independent")
  if (traces[1] <= 0 || traces[2] < 0 || traces[3] <= 0)
    stop("Signal and total variances must be positive; noise variance must be ",
         "nonnegative")
  js = if (cumulative) seq_len(ncol(W)) else ncol(W)
  rows = lapply(js, function(j) {
    Wj = if (j == ncol(W)) W else W[, seq_len(j), drop = FALSE]
    if (compact) {
      rec = compactRecoveryC(Wj, sim$X, sim$signal, sim$noise,
                             sim$factors[[target]], sim$factors$phi,
                             target == "model", S)
    } else rec = recoveryC(Wj, S, Psi, Phi, Total, C)
    sig = rec[1]
    noi = rec[2]
    cross = rec[3]
    total = rec[4]
    data.frame(comps = j, signal = sig / traces[1],
               noise = if (traces[2] == 0) NA_real_ else noi / traces[2],
               purity = if (total <= 0) NA_real_ else sig / total,
               loss = rec[5], pev = rec[6], vaf = traces[1] / traces[3],
               signal_variance = sig, noise_variance = noi,
               cross_variance = cross,
               total_variance = total,
               cross_fraction = if (total <= 0) NA_real_ else cross / total,
               target = target)
  })
  out = list(metrics = do.call(rbind, rows),
             details = list(method_name = method, target = target,
                            cumulative = cumulative, call = match.call()))
  class(out) = c("sig_rec", "list")
  out
}

# 07 Signal recovery methods ------------------------------------------------

#' Display signal recovery results
#' @param x,object A sig_rec result from evaluate_signal_recovery().
#' @param digits Number of significant digits to display.
#' @param ... Additional arguments passed to the data frame method.
#' @param row.names,optional Standard data frame conversion arguments.
#' @return Print displays the six metrics and returns x invisibly. Summary
#'   returns a list with settings, metrics and the recovered variance
#'   decomposition. Data frame conversion returns all metric columns.
#' @export
print.sig_rec = function(x, digits = 4L, ...) {
  d = x$details
  cat("Signal recovery |", d$method_name, "|", d$target, "|",
      if (d$cumulative) "cumulative" else "all components", "\n")
  print(x$metrics[, 1:7, drop = FALSE], digits = digits, row.names = FALSE, ...)
  invisible(x)
}

#' @rdname print.sig_rec
#' @export
summary.sig_rec = function(object, ...) {
  m = object$metrics
  list(details = object$details, metrics = m[, 1:7, drop = FALSE],
       variance_decomposition = m[, c("comps", "signal_variance",
                                      "noise_variance",
                                      "cross_variance", "total_variance",
                                      "cross_fraction"), drop = FALSE])
}

#' @rdname print.sig_rec
#' @export
as.data.frame.sig_rec = function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame(x$metrics, row.names = row.names, optional = optional, ...)
}
