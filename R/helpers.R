# Eigen maps dense double matrices directly. Convert integer inputs only.
.matrix_double = function(x) {
  if (!is.matrix(x)) x = as.matrix(x)
  if (is.integer(x) || is.logical(x)) storage.mode(x) = "double"
  x
}

# converts vaf to snr, snrDB and f value
convert_vaf = function(v){
  snr = v/(1 - v)
  list(snr = snr, f = ifelse(v == 1, 0, sqrt(snr)),  10 * log10(snr))
}

#converts the strength_decay passed to generate_grouped_data = d, n_groups = r
# q = 16^{-d/(r - 1)}} and group total variance decays as V1*q^(i - 1)
  
decay_ratio = function(d, r){
  q = 16^(-d/(r - 1))
  lin_decay = q^(seq_len(r) - 1)
  return(list(q = q, lin_decay = lin_decay))
}

#roundl(decay_ratio(0.5, 4), 2)

#' Summarize the lower triangle of a correlation matrix
#'
#' @param A A square matrix, usually of correlations.
#' @param abso Logical (default \code{TRUE}). Summarize absolute values.
#' @param diag Logical (default \code{FALSE}). Include the diagonal.
#'
#' @return The \code{summary()} of the selected elements.
#' @noRd
sum_cor = function(A, abso = TRUE, diag = FALSE){
  if(abso) 
    A = abs(A)
  summary(A[lower.tri(A, diag = diag)] )
}
#' Summarize the correlations between sparse components
#'
#' @param spca_object An object with a matrix \code{spc_cor} of correlations
#'   between sparse components.
#' @param abso Logical (default \code{TRUE}). Summarize absolute values.
#' @param diag Logical (default \code{FALSE}). Include the diagonal.
#'
#' @return The \code{summary()} of the selected elements.
#' @noRd
sum_cor_spca = function(spca_object, abso = TRUE, diag = FALSE){
  if(abso) 
    A = abs(spca_object$spc_cor)
  else
    A = spca_object$spc_cor
  summary(A[lower.tri(A, diag = diag)] )
}

#which weights in two groups are the same
fu = function(a, n){
  which( (abs(a[1:n]) > 0) & (abs(a[(n + 1):(2*n)]) > 0) )
} 
#sum weights in two groupos are the same
fus = function(a, n){
  sum( (abs(a[1:n]) > 0) & (abs(a[(n + 1):(2*n)]) > 0))
}

#data manipulation ======
#' Convert a Vector to a List
#'
#' Convert a vector of group labels to a list of positions.
#'
#' @param vec A vector of group labels.
#'
#' @return A list with one element per unique value in \code{vec}. Each element
#' contains the positions of that value.
#'
#' @details For example, \code{c(1, 2, 2, 1)} is converted to
#' \code{list(`1` = c(1, 4), `2` = c(2, 3))}.
#'
#' @examples
#' vec = c(1, 2, 2, 1)
#' vec2list(vec)
#' @noRd
vec2list = function(vec) {
  u = sort(unique(vec))
  li = lapply(u, function(x) which(vec == x))
  names(li) = as.character(u)
  li
}

#' Convert a List of Indices to a Vector
#'
#' Concatenate a list of indices and optionally remove duplicates or sort the
#' result.
#'
#' @param li A list of indices.
#' @param uniq A logical value (default \code{TRUE}). If \code{TRUE}, duplicate
#'   values are removed.
#' @param sorted A logical value (default \code{FALSE}). If \code{TRUE}, the
#'   result is sorted.
#'
#' @return A vector of indices.
#'
#' @details For example, \code{list(c(1, 4), c(2, 3))} is converted to
#' \code{c(1, 4, 2, 3)}.
#' @noRd
list2vec = function(li, uniq = TRUE, sorted = FALSE) {
  a = unlist(li, use.names = FALSE)
  
  if (uniq)
    a = unique(a)
  
  if (sorted)
    a = sort(a)
  
  a
}

#' Convert a Factor to a List of Positions
#'
#' Convert a factor to a list with one element per level.
#'
#' @param fac A factor.
#'
#' @return A list of positions, named by factor levels.
#' @noRd
fac2list = function(fac) {
  fac = droplevels(fac)
  u = levels(fac)
  li = lapply(u, function(x) which(fac == x))
  names(li) = u
  li
}

#' Convert a List of Indices to a Factor
#'
#' Convert a list of positions to a factor with one level per list element.
#'
#' @param li A list of index vectors.
#'
#' @return A factor with levels defined by the names of \code{li}, or generated
#' names if \code{li} has no names.
#' @noRd
list2fac = function(li) {
  if (is.null(names(li)))
    namex = paste0("e", seq_along(li))
  else
    namex = names(li)
  
  ind = unlist(li, use.names = FALSE)
  fa = rep(NA_integer_, max(ind))
  
  for (i in seq_along(li))
    fa[li[[i]]] = i
  
  factor(fa, levels = seq_along(li), labels = namex)
}

#' Convert a Factor to Ordered Indices
#'
#' Return positions ordered by factor level.
#'
#' @param fac A factor.
#'
#' @return An integer vector of positions ordered by factor level.
#' @noRd
fac2index = function(fac) {
  fac = droplevels(fac)
  vec = as.numeric(fac)
  (seq_along(fac))[order(vec)]
}

#' Convert a Vector to a Factor
#'
#' Convert a vector of group labels to a factor with sorted unique values as
#' levels.
#'
#' @param vec A vector of group labels.
#'
#' @return A factor.
#' @noRd
vec2fac = function(vec) {
  u = sort(unique(vec))
  val = match(vec, u)
  factor(val, levels = seq_along(u), labels = as.character(u))
}

#' Round the Elements of a List
#'
#' Apply \code{round()} to each element of a list.
#'
#' @param li A list of numeric objects.
#' @param d An integer scalar (default \code{2}). Number of digits.
#'
#' @return A list with rounded elements.
#' @noRd
roundl = function(li, d = 2) {
  lapply(li, round, digits = d)
}


