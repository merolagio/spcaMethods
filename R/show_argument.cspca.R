#' Show argument help for a conventional sparse PCA fit
#'
#' Looks up the saved fitting_function. If absent, uses method_name for older
#' fits. Without either field the fitting function cannot be identified. Defaults come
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
  id = fun[["fitting_function"]]
  # The unreleased soft-thresholding wrapper had a shorter name.
  if (identical(id, "spca_soft")) id = "spca_zou_soft"
  if (is.null(id)) {
    # Compatibility with fits saved before the wrapper name was recorded.
    label = fun[["method_name"]]
    if (!is.character(label) || length(label) != 1L || is.na(label))
      stop("Cannot identify the fitting function. Supply fitting_function or a recognised method_name.", call. = FALSE)
    id = switch(sub("^GPower_.*$", "GPower", label),
                TPower = "spca_tpower", rSVD = "spca_rsvd", PMA = "spca_pma",
                GPower = "spca_gpower", sPCA_Z = "spca_zou",
                sPCA_soft = "spca_zou_soft", zSPCA_seq = "spca_zou_seq",
                stop("Unknown cspca method: ", label, call. = FALSE))
  }
  ns = environment(show_argument.cspca)
  if (!is.character(id) || length(id) != 1L || is.na(id) ||
      !startsWith(id, "spca_") || !id %in% getNamespaceExports(ns))
    stop("Invalid cspca fitting function", call. = FALSE)
  wrapper = get(id, envir = ns, mode = "function", inherits = FALSE)

  show_argument(wrapper, arg, group, show_default)
  selected = function(a, g) if (is.null(group)) a %in% arg else g %in% group
  if (selected("n_comps", "components") && !is.null(fun[["n_comps"]]))
    cat("  Components fitted:", fun[["n_comps"]], "\n")
  if (selected("cardinality", "sparsity") &&
      !is.null(fun[["target_cardinality"]]))
    cat("  Target cardinality:", fun[["target_cardinality"]], "\n")
  invisible(NULL)
}
