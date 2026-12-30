#' Show argument help for a conventional sparse PCA fit
#'
#' Uses the saved method name to select the fitting function. Defaults come
#' from its current signature. The fitted component count and TPower target
#' cardinalities are shown when selected. The fit is never recomputed.
#'
#' @param fun A fitted `cspca` object.
#' @param arg One or more argument names. With no selection, show the signature.
#' @param group One or more group names, or `"show_groups"` to list them.
#'   Takes precedence over `arg`.
#' @param show_default Whether to show the function defaults.
#' @return Invisible `NULL`.
#' @examples
#' fit = spca_tpower(scale(iris[, 1:4]), cardinality = 2, n_comps = 2)
#' spca::show_argument(fit, "cardinality")
#' spca::show_argument(fit, group = "show_groups")
#' spca::show_argument(fit, group = "computation", show_default = FALSE)
#' @importFrom spca show_argument
#' @export
show_argument.cspca = function(fun, arg = NULL, group = NULL,
                               show_default = TRUE) {
  method = fun[["method_name"]]
  if (!is.character(method) || length(method) != 1L || is.na(method))
    stop("Missing or invalid cspca method_name", call. = FALSE)

  wrapper = switch(sub("^GPower_.*$", "GPower", method),
                   TPower = spca_tpower, rSVD = spca_rsvd,
                   GPower = spca_gpower, sPCA_Z = spca_zou,
                   sPCA_soft = spca_soft, zSPCA_seq = spca_zou_seq,
                   stop("Unknown cspca method: ", method, call. = FALSE))

  show_argument(wrapper, arg, group, show_default)
  selected = function(a, g) if (is.null(group)) a %in% arg else g %in% group
  if (selected("n_comps", "components") && !is.null(fun[["n_comps"]]))
    cat("  Components fitted:", fun[["n_comps"]], "\n")
  if (selected("cardinality", "sparsity") && method == "TPower" &&
      !is.null(fun[["target_cardinality"]]))
    cat("  Target cardinality:", fun[["target_cardinality"]], "\n")
  invisible(NULL)
}
