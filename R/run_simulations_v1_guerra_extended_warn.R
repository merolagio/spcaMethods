# 01 Joint recovery metrics ------------------------------------------------

.sim_recovery_table = function(fits, sim, target, iteration, seed) {
  values = matrix(NA_real_, length(fits), 12)
  errors = data.frame(iteration = integer(), seed = numeric(),
                      method = character(),
                      target = character(), message = character())
  for (j in seq_along(fits)) {
    if (is.null(fits[[j]])) next
    metrics = tryCatch(
      evaluate_signal_recovery(fits[[j]], sim, target = target,
                               cumulative = FALSE)$metrics,
      error = function(e) e)
    if (inherits(metrics, "error")) {
      msg = conditionMessage(metrics)
      errors = rbind(errors,
                     data.frame(iteration, seed, method = names(fits)[j],
                                        target, message = msg))
      warning(sprintf("Iteration %d, seed %s, %s, %s recovery: %s",
                      iteration, seed, names(fits)[j], target, msg),
              call. = FALSE, immediate. = TRUE)
      next
    }
    values[j, ] = as.matrix(metrics[, names(metrics) != "target", drop = FALSE])
  }
  list(values = values, errors = errors)
}

# Both execution modes use this same iteration and its preassigned seed.
.sim_iteration = function(i, ..., quiet = TRUE) {
  if (quiet) suppressMessages(.fit_iteration(i, ...))
  else .fit_iteration(i, ...)
}

.fit_iteration = function(i, n, r, p, vaf, stand, orthogonal_noise, seed,
                          model, n_groups, between, strength_decay,
                          rsvd_deflation, k, setting) {
  methods = c("cspca", "zspca", "rspca", "tspca")
  if (model == "unstructured") {
    
    X_gen = generate_data(n = n, r = r, p = p,
                          vaf = vaf, stand = stand,
                          orthogonal_noise = orthogonal_noise,
                          seed = seed[i], fat_matrix = TRUE, quiet = TRUE)
    
  } else {
    
    X_gen = generate_grouped_data(n = n, p = p, n_groups = n_groups,
                                  vaf = vaf, between = between, stand = stand,
                                  orthogonal_noise = orthogonal_noise,
                                  strength_decay = strength_decay,
                                  seed = seed[i], fat_matrix = TRUE,
                                  quiet = TRUE)
    
  }
  
  X = X_gen$X
  pc = spca::pca(X, n_comps = r, screeplot = FALSE, 
                 fat_matrix = (nrow(X) < ncol(X))
  )
  rank_x = dataRankC(X)
  pairs = if (r > 1) combn(r, 2) else matrix(integer(), 2, 0)
  if (r > 1) pair_names = paste0("cor_", pairs[1, ], "_", pairs[2, ])
  x_fitsp = list(pca = pc, cspca = NULL, zspca = NULL,
                 rspca = NULL, tspca = NULL)
  matched = NULL
  rows = list()
  for (method in methods) {
    target = if (is.null(k)) matched else rep(k, r)
    row = data.frame(seed = seed[i], setting, method, comp = seq_len(r), rank_x,
                     requested = if (is.null(target)) NA_real_ else target,
                     cardinality = NA_real_, rcvexp = NA_real_,
                     cor_with_pc = NA_real_,
                     pev_qr = NA_real_, cor_spcs = NA_real_, vif_med = NA_real_,
                     vif_max = NA_real_, deficient = NA_real_, status = "ok",
                     note = "")
    if (r > 1) row[pair_names] = NA_real_
    notes = character()
    if (!is.null(k) && method == "cspca" && k > rank_x) {
      row$status = "infeasible"
    } else if (method != "cspca" && is.null(target)) {
      row$status = "no_target"
    } else {
      ans = tryCatch(withCallingHandlers({
        fit = switch(method,
                     cspca = if (is.null(k)) {
                       spca::spca(X, n_comps = r, alpha = .95, 
                                  intensive = (nrow(X) >= ncol(X)),
                                  objective = 
                                    ifelse(nrow(X) >= ncol(X), "cvexp", "r2")
                       )
                     } else {
                       spca::spca(X, n_comps = r, fixed_cardinality = k,
                                  intensive = FALSE, var_selection = "fwd",
                                  objective = 
                                    ifelse(nrow(X) >= ncol(X), "cvexp", "r2")
                                  )
                     },
                     zspca = spcaMethods::spca_zou(X, n_comps = r,
                                                   para = target,
                                                   sparse = "varnum"),
                     rspca = spca_rsvd(X, n_comps = r, cardinality = target,
                                       deflation = rsvd_deflation),
                     tspca = spcaMethods::spca_tpower(X, n_comps = r,
                                                      cardinality = target))
        W = fit$weights
        stopifnot(all(is.finite(W)), all(colSums(W^2) > 0))
        W = sweep(W, 2, sqrt(colSums(W^2)), "/")
        if (method != "cspca")
          fit = spca::new_spca(W, X = X, pca_obj = pc)
        fit = spca::change_sign(fit)
        tab = row
        tab$cardinality = colSums(W != 0)
        tab$rcvexp = as.numeric(fit$rcvexp)
        tab$cor_with_pc = abs(as.numeric(fit$cor_with_pc))
        tab$pev_qr = compute_pev(W, X)
        cors = if (r > 1) abs(fit$spc_cor[t(pairs)]) else numeric()
        if (length(cors)) tab$cor_spcs = mean(cors)
        for (j in seq_along(cors)) tab[[pair_names[j]]] = cors[j]
        stopifnot(all(is.finite(c(tab$rcvexp, tab$cor_with_pc,
                                  tab$pev_qr, cors))))
        # Compute VIFs on the selected support directly in C++.
        for (j in seq_len(r)) {
          selected = W[, j] != 0
          tab$deficient[j] = 1
          if (sum(selected) > rank_x) next
          v = if (sum(selected) == 1L) 1 else vifSelectedXC(X, which(selected))
          if (any(!is.finite(v))) next
          tab$deficient[j] = 0
          tab$vif_med[j] = median(v)
          tab$vif_max[j] = max(v)
        }
        tab
      }, warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
      if (inherits(ans, "error")) {
        row$status = "failed"
        notes = c(notes, conditionMessage(ans))
      } else {
        x_fitsp[[method]] = fit
        row = ans
        if (method == "cspca" && is.null(k)) matched = row$cardinality
      }
      row$note = paste(unique(notes), collapse = " | ")
    }
    rows[[length(rows) + 1L]] = row
  }
  
  records = do.call(rbind, rows)
  Cardinalities = rows[[1]]$cardinality
  list_weights = lapply(x_fitsp, function(fit) fit$weights)
  
  # The four methods are stored in the same order in every iteration.
  component_matrix = function(values)
    matrix(values, r, 4, dimnames = list(paste0("Comp", seq_len(r)), methods))
  list_cvexps = component_matrix(records$rcvexp)
  list_cor_with_pc = component_matrix(records$cor_with_pc)
  list_pev_qr = component_matrix(records$pev_qr)
  list_pev_raw = matrix(NA_real_, r, 5,
                        dimnames = list(paste0("Comp", seq_len(r)),
                                        names(x_fitsp)))
  for (method in names(x_fitsp)) {
    if (!is.null(x_fitsp[[method]]))
      list_pev_raw[, method] = pevRawC(x_fitsp[[method]]$weights, X)
  }
  list_cor_spcs = matrix(NA_real_, 4, ncol(pairs))
  cor_stats = matrix(NA_real_, 4, 6)
  if (r > 1) for (j in seq_along(methods)) {
    fit = x_fitsp[[methods[j]]]
    if (is.null(fit)) next
    cors = fit$spc_cor[t(pairs)]
    list_cor_spcs[j, ] = cors
    cor_stats[j, ] = summary(abs(cors))
  }
  
  # Signal recovery ----
  sa = .sim_recovery_table(x_fitsp, X_gen, "sample", i, seed[i])
  ma = .sim_recovery_table(x_fitsp, X_gen, "model", i, seed[i])
  list_Sa = sa$values
  list_Ma = ma$values
  errors = rbind(sa$errors, ma$errors)
  recovery_errors = errors
  for (j in seq_len(nrow(errors))) {
    idx = records$method == errors$method[j]
    records$note[idx] = trimws(paste(records$note[idx],
                                     errors$target[j], "recovery failed:",
                                     errors$message[j]))
  }
  
  colnames(list_cvexps) = c("cspca", "zspca", "rspca", "tspca")
  rownames(list_cvexps) = paste0("Comp", 1:r)
  rownames(list_cor_spcs) = c("cspca", "zspca", "rspca", "tspca")
  if (r > 1L)
    colnames(list_cor_spcs) = apply(combn(r, 2L), 2L, paste, collapse = "-")
  rownames(list_Sa) = c("pca", "cspca", "zspca", "rspca", "tspca")
  colnames(list_Sa) = c("comps", "signal", "noise", "purity", "loss",
                        "pev", "vaf", "sig_var", "n.se_var", "cross_var",
                        "tot_var", "cross_frac")
  rownames(list_Ma) = c("pca", "cspca", "zspca", "rspca", "tspca")
  colnames(list_Ma) = c("comps", "signal", "noise", "purity", "loss",
                        "pev", "vaf", "sig_var", "n.se_var", "cross_var",
                        "tot_var", "cross_frac")
  list(records = records,
       list_pev_qr = list_pev_qr,
       cor_stats = cor_stats,
       Cardinalities = Cardinalities,
       list_cor_with_pc = list_cor_with_pc,
       list_cvexps = list_cvexps,
       list_pev_raw = list_pev_raw,
       list_cor_spcs = list_cor_spcs,
       list_Ma = list_Ma,
       list_Sa = list_Sa,
       list_weights = list_weights,
       recovery_errors = recovery_errors)
}

# 02 Simulation runner -----------------------------------------------------

#' Compare Sparse PCA Methods over Repeated Simulations
#'
#' Generate unstructured or grouped data and compare PCA, cSPCA, Zou's SPCA,
#' sparse rSVD, and TPower. Collect signal-recovery measures, correlations,
#' cardinalities, and fitted weights, with summaries averaged over iterations.
#'
#' @param n Number of observations passed to the data generator.
#' @param r Number of fitted components; also the signal dimension for the
#'   unstructured generator.
#' @param p Number of variables.
#' @param vaf Signal variance fraction passed to the generator. Its precise
#'   calibration depends on the generator and \code{orthogonal_noise}; it is
#'   not generally the realized signal fraction after standardization.
#' @param stand Logical; standardize generated columns if \code{TRUE},
#'   otherwise only center them.
#' @param orthogonal_noise Logical; project noise off the centered signal
#'   space. Requires sufficient residual degrees of freedom in the generator.
#' @param workers By default (NULL), use one fewer than the number of logical
#'   cores, with at least one worker. Use 1 for sequential execution.
#'   Larger values distribute iterations over a PSOCK cluster,
#'   capped at niter. Each worker uses separate memory. When developing
#'   with load_all, workers use pkgload and the existing compiled library.
#' @param niter Positive integer number of simulation iterations.
#' @param quiet Suppress informational messages by default. Warnings and
#'   failure records remain active. Use \code{print_output} for final tables.
#' @param print_output Logical; print the averaged matrices, rounded to two
#'   decimal places. Returned values are not rounded.
#' @param return_output Logical; return the result list? If \code{FALSE},
#'   the function returns \code{NULL} invisibly.
#' @param seed A numeric seed or vector of iteration seeds. A scalar is
#'   expanded to \code{seed + seq_len(niter) - 1}. Supply a scalar or a
#'   vector of length \code{niter}; noninteger values are rounded down.
#'   If \code{NULL}, the initial seed is obtained from the current time.
#' @param model Data model: \code{"unstructured"} (default) calls
#'   \code{generate_data}; \code{"grouped"} calls \code{generate_grouped_data}.
#' @param n_groups Number of groups for the grouped generator; defaults to
#'   \code{r}. Ignored for the unstructured model.
#' @param between Global-factor weight for grouped data, between zero and
#'   one. Larger values weaken group distinction. Ignored for unstructured data.
#' @param ps Fraction of zero weights. With \code{NULL}, match adaptive
#'   cSPCA. Otherwise request round(p * (1 - ps)) variables for all fits.
#' @param rsvd_deflation Deflation passed to \code{spca_rsvd} for both
#'   data models. Choose \code{"original"} (default) or \code{"gu"} for
#'   Guerra-Urzola et al.'s residual scaling.
#' @param strength_decay Group-strength decay in \code{[0, 1]}. The default
#'   \code{1} retains the original geometric decay; \code{0} gives equal
#'   strengths. Intermediate values reduce decay. For more than one group,
#'   the first-to-last group-factor variance ratio is
#'   \code{16^strength_decay}. Ignored for unstructured data.
#'
#' @details
#' All simulations use covariance factors for both tall and wide data to
#' avoid constructing full covariance matrices during signal recovery.
#'
#' The data generators, recovery evaluator and sign-alignment method
#' must be available. Fitting requires \pkg{spca} and
#' \pkg{spcaMethods}.
#'
#' Adaptive cSPCA uses intensive selection only when n >= p. Fixed cSPCA uses
#' forward
#' selection and is marked infeasible above the data rank. Failed fits
#' are logged and excluded from means. Other methods continue.
#'
#' Sample and model metrics are calculated by \code{evaluate_signal_recovery}
#' with \code{cumulative = FALSE}, evaluating all fitted components jointly.
#' Summary matrices are arithmetic means across iterations. In particular,
#' \code{cor_spcs} averages within-iteration correlation summaries; it is
#' not a summary of correlations pooled across iterations.
#'
#' Raw PEV is computed separately for each fitted weight column as
#' \eqn{w_j^T S w_j / \mathrm{tr}(S)}, where \eqn{S=\mathrm{cov}(X)}
#' for the generated data after its requested preprocessing. It is not
#' cumulative, QR-adjusted, LS reconstruction PEV, or relative to PCA.
#' Weights are used as stored, without additional normalization; the usual
#' variance interpretation assumes unit-norm weights. Existing recovery
#' metric columns named \code{pev} retain their LS definition.
#'
#' Pairwise correlations have one column per component pair. Their
#' summary always has six columns, regardless of the number of pairs.
#'
#' Recovery errors trigger a warning and leave only the affected recovery
#' row missing. Valid fit statistics remain available for paired comparisons.
#' The recovery_errors data frame lists iteration, seed, method, target and
#' message.
#' @return If \code{return_output = TRUE}, an \code{spca_sim_results} list.
#' \describe{
#'   \item{pev_raw}{An \code{r}-by-5 matrix of mean raw PEVs across
#'     iterations. Columns are \code{pca}, \code{cspca}, \code{zspca},
#'     \code{rspca}, and \code{tspca}; rows are individual components.}
#'   \item{list_pev_raw}{List of the corresponding \code{r}-by-5 raw PEV
#'     matrices, one per iteration, before averaging.}
#'   \item{cvexps}{An \code{r}-by-4 matrix of mean \code{rcvexp} values:
#'     cumulative explained variance relative to the corresponding PCA
#'     reference. Rows are components; columns are \code{cspca},
#'     \code{zspca}, \code{rspca}, and \code{tspca}.}
#'   \item{cor_with_pc}{An \code{r}-by-4 matrix of mean correlations between
#'     each sparse component and its corresponding PC, with the same layout.}
#'   \item{cor_spcs}{A 4-by-6 matrix of averaged summaries of
#'     absolute correlations between sparse scores: \code{Min}, \code{Q1},
#'     \code{Median},
#'     \code{Mean}, \code{Q3}, and \code{Max}. Rows are the four sparse
#'     methods.}
#'   \item{sample_metrics, model_metrics}{Averaged 5-by-12 matrices from
#'     \code{evaluate_signal_recovery}. Rows are \code{pca}, \code{cspca},
#'     \code{zspca}, \code{rspca}, and \code{tspca}; columns are
#'     \code{comps}, \code{signal}, \code{noise}, \code{purity}, \code{loss},
#'     \code{pev}, \code{vaf}, \code{sig_var}, \code{n.se_var},
#'     \code{cross_var}, \code{tot_var}, and \code{cross_frac}.}
#'   \item{records}{Per-component results, status, warnings and VIF summaries.}
#'   \item{pev_qr, list_pev_qr}{Mean and per-iteration QR PEV matrices.}
#'   \item{cardinalities}{List of cSPCA cardinality vectors, one per iteration.}
#'   \item{list_cvexps, list_cor_with_pc}{Lists of the corresponding
#'     \code{r}-by-4 matrices before averaging, one per iteration.}
#'   \item{list_cor_spcs}{List of 4-by-\code{choose(r, 2)} matrices of
#'     pairwise sparse-score correlations, one per iteration. These contain
#'     the lower-triangle entries of each fit's \code{spc_cor} matrix.}
#'   \item{list_sample_metrics, list_model_metrics}{Lists of the 5-by-12
#'     recovery matrices before averaging, one per iteration.}
#'   \item{list_weights}{Named list by method, including PCA. Each method
#'     contains a list of \code{niter} weight matrices after sign alignment;
#'     access a fit as \code{list_weights$cspca[[1]]}.}
#'   \item{niter, seed, call}{Iteration count, seed vector constructed by the
#'     function, and matched function call.}
#' }
#'
#' @examples
#' \dontrun{
#' out = run_simulation(n = 300, r = 4, p = 20, vaf = 0.7,
#'                      niter = 10, seed = 123, print_output = FALSE)
#' summary(out)
#' out$cor_with_pc
#' out$list_cor_with_pc[[1]]
#' out$list_weights$cspca[[1]]
#'
#' grouped = run_simulation(n = 300, r = 4, p = 20, niter = 10,
#'                          model = "grouped", n_groups = 4,
#'                          strength_decay = 0, seed = 123)
#' }
#' @export
run_simulation = function(n, r, p, vaf = 0.85, stand = TRUE,
                          orthogonal_noise = TRUE, niter = 20,
                          print_output = TRUE, return_output = TRUE,
                          seed = NULL, model = c("unstructured", "grouped"),
                          n_groups = r, between = 0.25, strength_decay = 1,
                          rsvd_deflation = c("original", "gu"), ps = NULL,
                          workers = NULL, quiet = TRUE) {
  stopifnot(is.logical(quiet), length(quiet) == 1L, !is.na(quiet))
  if (!quiet) message("Using covariance factors for signal recovery.")
  rsvd_deflation = match.arg(rsvd_deflation)
  if (!exists("pevRawC", mode = "function"))
    pevRawC = utils::getFromNamespace("pevRawC", "spcaMethods")
  
  call = match.call()
  model = match.arg(model)
  
  if(is.null(seed))
    seed = as.numeric(Sys.time())
  if(length(seed) < niter)
    seed = (seq_len(niter) - 1) + seed
  if(any(!is.integer(seed)))
    seed = floor(seed)
  
  if (!is.null(ps)) {
    stopifnot(length(ps) == 1, is.finite(ps), ps >= 0, ps < 1)
    k = round(p * (1 - ps))
    if (k < 1) stop("ps leaves no selected variables")
    setting = paste0("ps", 100*ps)
  } else {
    k = NULL
    setting = "matched"
  }
  if (is.null(workers)) {
    workers = max(1L, parallel::detectCores(logical = TRUE) - 1L, na.rm = TRUE)
  }
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1 || workers != floor(workers))
    stop("workers must be a positive integer")
  workers = min(workers, niter)
  iterations = seq_len(niter)
  if (workers == 1L) {
    runs = lapply(iterations, .sim_iteration, n, r, p, vaf, stand,
                  orthogonal_noise, seed, model, n_groups, between,
                  strength_decay, rsvd_deflation, k, setting, quiet = quiet)
  } else {
    # PSOCK workers start clean. Load the same package as the parent session.
    cl = parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    path = getNamespaceInfo(asNamespace("spcaMethods"), "path")
    init = function(path, libs, rng) {
      .libPaths(libs)
      if (file.exists(file.path(path, "R", "RcppExports.R"))) {
        pkgload::load_all(path, compile = FALSE, helpers = FALSE, quiet = TRUE)
      } else {
        loadNamespace("spcaMethods", lib.loc = dirname(path))
      }
      do.call(RNGkind, as.list(rng))
      TRUE
    }
    environment(init) = baseenv()
    parallel::clusterCall(cl, init, path, .libPaths(), RNGkind())
    runs = parallel::parLapplyLB(cl, iterations, .sim_iteration, n, r, p,
                                 vaf, stand, orthogonal_noise, seed, model, n_groups, between,
                                 strength_decay, rsvd_deflation, k, setting, quiet = quiet)
  }
  
  # Restore the original order and list structure.
  records = lapply(runs, "[[", "records")
  list_pev_qr = lapply(runs, "[[", "list_pev_qr")
  cor_stats = lapply(runs, "[[", "cor_stats")
  Cardinalities = lapply(runs, "[[", "Cardinalities")
  list_cor_with_pc = lapply(runs, "[[", "list_cor_with_pc")
  list_cvexps = lapply(runs, "[[", "list_cvexps")
  list_pev_raw = lapply(runs, "[[", "list_pev_raw")
  list_cor_spcs = lapply(runs, "[[", "list_cor_spcs")
  list_Ma = lapply(runs, "[[", "list_Ma")
  list_Sa = lapply(runs, "[[", "list_Sa")
  recovery_errors = lapply(runs, "[[", "recovery_errors")
  list_weights = lapply(names(runs[[1]]$list_weights), function(m)
    lapply(runs, function(x) x$list_weights[[m]]))
  names(list_weights) = names(runs[[1]]$list_weights)
  rm(runs)
  if (workers > 1 && sum(vapply(recovery_errors, nrow, integer(1))) > 0)
    warning("Recovery failures recorded in recovery_errors", call. = FALSE)
  records = do.call(rbind, records)
  failures = sum(records$status == "failed") / r
  if (failures) warning(failures, " failed fits. See records$note.",
                        call. = FALSE)
  
  # Average each cell over available fits, preserving the original dimensions.
  average = function(tables) {
    ans = as.matrix(tables[[1]])
    ans[] = rowMeans(matrix(unlist(tables), nrow = length(ans)), na.rm = TRUE)
    ans[is.nan(ans)] = NA_real_
    ans
  }
  cvexps = average(list_cvexps)
  pev_raw = average(list_pev_raw)
  cor_with_pc = average(list_cor_with_pc)
  cor_spcs = average(cor_stats)
  Sa = average(list_Sa)
  Ma = average(list_Ma)
  colnames(cvexps) = c("cspca", "zspca", "rspca", "tspca")
  rownames(cvexps) = paste0("Comp", 1:r)
  rownames(cor_spcs) = c("cspca", "zspca", "rspca", "tspca")
  colnames(cor_spcs) = c("Min", "Q1", "Median", "Mean", "Q3", "Max")
  rownames(Sa) = c("pca", "cspca", "zspca", "rspca", "tspca")
  colnames(Sa) = c("comps", "signal", "noise", "purity", "loss", "pev", "vaf",
                   "sig_var", "n.se_var", "cross_var", "tot_var", "cross_frac")
  rownames(Ma) = c("pca", "cspca", "zspca", "rspca", "tspca")
  colnames(Ma) = c("comps", "signal", "noise", "purity", "loss", "pev", "vaf",
                   "sig_var", "n.se_var", "cross_var", "tot_var", "cross_frac")
  # Assemble results ----
  out = list(cvexps = cvexps,
             cor_spcs = cor_spcs,
             cor_with_pc = cor_with_pc,
             pev_raw = pev_raw,
             sample_metrics = Sa,
             model_metrics = Ma,
             cardinalities = Cardinalities,
             list_cvexps = list_cvexps,
             list_cor_spcs = list_cor_spcs,
             list_cor_with_pc = list_cor_with_pc,
             list_pev_raw = list_pev_raw,
             list_sample_metrics = list_Sa,
             list_model_metrics = list_Ma,
             list_weights = list_weights,
             niter = niter,
             seed = seed,
             call = call,
             pev_qr = average(list_pev_qr),
             list_pev_qr = list_pev_qr,
             records = records,
             recovery_errors = do.call(rbind, recovery_errors)
  )
  class(out) = c("spca_sim_results", "list")
  if (print_output) print(out, digits = 2L)
  if (return_output) return(out)
  invisible(NULL)
}

# 03 Result methods --------------------------------------------------------

#' Inspect repeated sparse PCA simulations
#'
#' @param x,object A result from \code{run_simulation()}.
#' @param digits Decimal places displayed by print.
#' @param ... Additional arguments passed to print, or unused by summary.
#' @return Summary returns the six unrounded tables of iteration means.
#'   Print displays them and returns the original object invisibly.
#' @export
summary.spca_sim_results = function(object, ...) {
  object[c("pev_raw", "cvexps", "cor_with_pc", "cor_spcs",
           "sample_metrics", "model_metrics")]
}

#' @rdname summary.spca_sim_results
#' @export
print.spca_sim_results = function(x, digits = 4L, ...) {
  cat("Sparse PCA simulation |", x$niter, "iterations\n")
  tables = summary(x)
  labels = c("Raw PEV by component", "Relative cumulative variance explained",
             "Correlations with corresponding PCs",
             "Absolute correlations between sPCs",
             "Sample recovery", "Model recovery")
  for (i in seq_along(tables)) {
    cat("\n", labels[i], " (iteration means)\n", sep = "")
    print(round(tables[[i]], digits), ...)
  }
  invisible(x)
}
