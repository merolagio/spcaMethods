
#' Show help for the arguments of a function
#'
#' Prints the default and the help text of one argument, or of a group of
#' arguments, read from the installed package documentation.
#'
#' @param fun function from an installed package.
#' @param arg character, name of one argument.
#' @param group character, name of a group of arguments, e.g. "labels".
#'   Arguments belong to a group if their help text contains "#labels".
#'   If both are given, \code{group} is used.
#'
#' @return Invisible NULL. Called for its printed output. With neither
#'   \code{arg} nor \code{group}, the signature of \code{fun} is printed.
#' @examples
#' show_options(spca::spca, "alpha")
#' show_options(spca::spca)
#' @export

show_options = function(fun, arg = NULL, group = NULL) {
  name = sub("^.*::", "", deparse(substitute(fun)))
  pkg = environmentName(environment(fun))
  tag = function(x) vapply(x, function(y) paste0("", attr(y, "Rd_tag")), "")
  txt = function(x) trimws(paste(unlist(x), collapse = ""))
  if (is.null(arg) && is.null(group)) return(print(args(fun)))
  if (!is.null(arg)) arg = match.arg(arg, names(formals(fun)))
  items = list()
  
  for (rd in tools::Rd_db(pkg)) {
    if (!name %in% vapply(rd[tag(rd) == "\\alias"], txt, "")) next
    for (block in rd[tag(rd) == "\\arguments"])
      for (item in block[tag(block) == "\\item"])
        for (a in trimws(strsplit(txt(item[[1]]), ",")[[1]]))
          items[[a]] = txt(item[[2]])
  }
  if (!length(items)) stop("no argument help found for ", name)
  groups = lapply(items, function(x)
    sub("#", "", regmatches(x, gregexpr("#[A-Za-z_]+", x))[[1]]))
  if (!is.null(group)) {
    arg = names(items)[vapply(groups, function(g) group %in% g, TRUE)]
    if (!length(arg))
      stop("no such group. Groups: ", paste(unique(unlist(groups)), collapse = ", "))
  }
  defaults = formals(fun)
  for (a in arg) {
    if (is.null(items[[a]])) stop("no help for argument ", a)
    d = deparse(defaults[[a]])
    cat(a, "=", if (identical(d, "")) "(required)" else d, "\n")
    cat(strwrap(gsub("#[A-Za-z_]+\\s*", "", items[[a]]), indent = 2, exdent = 2), sep = "\n")
  }
  invisible()
}
# show_options(spca::spca, "method")
# args(spca::spca)
