##
## converts a vector to factor
vec2fac = function(vec) {
  u = sort(unique(vec))
  val = match(vec, u)
  factor(val, levels = seq_along(u), labels = as.character(u))
}
#equivalent to  reshape2::melt(S[, p:1]) to avoid importing reshape2
#checkout melt_SC
melt_S = function(S) {
  p = nrow(S)
  data.frame(
    Var1 = rep(seq_len(p), times = p),
    Var2 = rep(seq_len(p), each = p),
    value = c(S[, p:1])
  )
}
#' Correlation heatmap with optional grouping and annotations
#'
#' Draws a correlation heatmap from a square matrix `S`, optionally reordering
#'   variables by groups, adding block separators (and subgroup rectangles), and
#'    overlaying numeric correlation labels.
#'
#' @param S A square numeric matrix (typically a correlation matrix) with values
#'   in \eqn{[-1, 1]}. Rows/columns are reordered if `groups` is provided. #data
#' @param axis_labels Controls axis labels. `TRUE` uses column/row names if
#'   available (otherwise uses `V1, ..., Vp`); `FALSE` or `"none"` removes
#'   labels. A character/factor vector can be supplied to use custom labels. #labels
#' @param groups Optional grouping information used to reorder variables and
#'   (optionally) draw separators. Accepted inputs: `FALSE` (no grouping), a
#'   permutation vector of indices `1:p`, a character/factor vector of length
#'   `p` (group labels), or a list of integer vectors (one per group). #groups
#' @param subgroups Optional subgroup specification (same accepted formats as
#'   `groups`). When provided and groups are separated, subgroup rectangles are
#'   drawn. #groups
#' @param separate_groups Logical or numeric. If positive, draws separators
#'   between groups with the specified line width. #groups
#' @param group_sepline Color for group separator lines. #groups #colours
#' @param bnw Logical. If `TRUE`, uses a black/white fill scale; otherwise uses
#'   a diverging scale. #colours
#' @param addlabels Logical. If `TRUE`, overlays numeric correlation labels
#'   inside cells. #labels
#' @param thresholdFontColLabels Numeric. Threshold used to choose black/white
#'   text for overlaid labels (relative to the displayed values). #labels
#' @param label_size Numeric. Size of overlaid labels. #labels
#' @param label_face Character. Font face for overlaid labels (e.g., `"plain"`,
#'   `"bold"`). #labels
#' @param lowcol,highcol Length-2 character vectors. Colors used for the
#'   diverging fill scale (only the first element is used). #colours
#' @param axis_lab_size Numeric. Axis label text size. #labels
#' @param bottom_axis_labels,side_axis_labels Logical. Whether to show x- and
#'   y-axis labels. #labels
#' @param add_group_names Logical. If `TRUE`, adds group names above the plot
#'   (requires `separate_groups > 0` and grouped input). #groups
#' @param group_names Optional character vector of group names (length must
#'   match the number of groups). If `NULL` and groups are named, names are
#'   used. #groups
#' @param group_names_size Numeric. Size of group name labels. #groups
#' @param group_names_face Character. Font face for group name labels. #groups
#' @param group_names_vjust Numeric. Vertical adjustment for group name labels. #groups
#' @param expandTop Numeric vector. Top expansion for group names, applied with
#'   ggplot2::scale_y_discrete() and ggplot2::expansion(). #groups
#' @param clipPlotOff Logical. If TRUE, allows group names to extend beyond the
#'   panel using ggplot2::coord_cartesian(). #groups
#' @param subgroup_sepline_colour Color for subgroup rectangle outlines. #groups #colours
#' @param subgroup_sepline_size Numeric. Line width for subgroup rectangle
#'   outlines. #groups
#' @param plt Logical. If `TRUE`, prints the plot. #output
#' @param rtn_plot Logical. If `TRUE`, returns the `ggplot` object. #output
#' @examples
#' S = cor(mtcars[, 1:6])
#' g = list(engine = c(2, 3, 4), other = c(1, 5, 6))
#'
#' # group names with the default space
#' plotcor(S, groups = g, add_group_names = TRUE)
#'
#' # more space above the matrix for larger group names
#' plotcor(S, groups = g, add_group_names = TRUE, group_names_size = 6,
#'         expandTop = 0.15)
#'
#' @return If `rtn_plot = TRUE`, a `ggplot` object; otherwise `NULL`
#'   (invisibly). If `plt = TRUE`, the plot is printed.
#'
#' @seealso \code{\link[ggplot2]{ggplot}}
#'
#' @examples
#' S = cor(mtcars[, 1:6])
#' g = list(engine = c(2, 3, 4), other = c(1, 5, 6))
#'
#' # group names with the default space
#' plotcor(S, groups = g, add_group_names = TRUE)
#'
#' # more space above the matrix for larger group names
#' plotcor(S, groups = g, add_group_names = TRUE, group_names_size = 6,
#'         expandTop = 0.15)
#'
#' @export
plotcor <- function (S, axis_labels = TRUE, groups = FALSE,
                      subgroups = FALSE,
                     separate_groups = (!(groups[[1]] == FALSE))[1],
                     group_sepline = "black", bnw = FALSE,
                     addlabels = FALSE, thresholdFontColLabels = 0.33,
                     label_size = 5, label_face = "plain",
                     lowcol = c("firebrick", "darkgreen"),
                     highcol = c("dodgerblue3", "darkblue"),
                     axis_lab_size = 10,
                     bottom_axis_labels = FALSE,
                     side_axis_labels = TRUE,
                     add_group_names = F, group_names = NULL,
                     group_names_size = 4, group_names_face = "plain",
                     group_names_vjust = 0,
                     expandTop = c(0, 0.1),
                     clipPlotOff = FALSE,
                     subgroup_sepline_colour  = "black",
                     subgroup_sepline_size = 1,
                     plt = TRUE,
                     rtn_plot = FALSE
                     ) {
  p = ncol(S)
  # Validate groups before indexing or converting it.
  if (!identical(groups, FALSE)) {
    if (!is.null(dim(groups)) || is.data.frame(groups) || is.null(groups))
      stop(
        paste(
          "groups must be FALSE, a vector of length ncol(S), or a",
          "list of index vectors; matrices, arrays and data",
          "frames are not supported."
        ),
        call. = FALSE
      )
    if (is.list(groups)) {
      valid_group = function(x) {
        is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
          all(is.finite(x)) && all(x == floor(x)) &&
          all(x >= 1 & x <= p)
      }
      if (length(groups) == 0L || !all(vapply(groups, valid_group, logical(1))))
        stop(
          paste(
            "Each group must be a non-empty numeric vector of",
            "integer indices between 1 and ncol(S)."
          ),
          call. = FALSE
        )
      group_indices = unlist(groups, use.names = FALSE)
      if (length(group_indices) != p || anyDuplicated(group_indices) ||
          !all(sort(group_indices) == seq_len(p)))
        stop(
          paste(
            "The groups must include each column index exactly",
            "once, with no duplicates or missing indices."
          ),
          call. = FALSE
        )
    } else {
      if (!(is.factor(groups) || is.character(groups) || is.numeric(groups)) ||
          length(groups) != p || anyNA(groups))
        stop(
          paste(
            "groups must be FALSE, a numeric/character/factor",
            "vector of length ncol(S) without missing values, or a",
            "list of index vectors."
          ),
          call. = FALSE
        )
      if (is.numeric(groups) && any(!is.finite(groups)))
        stop("Numeric groups must contain only finite values.", call. = FALSE)
    }
  }

  #if (is.null(rownames(S) && is.null(colnames(S)

  if((!(groups[[1]][1] == FALSE)) &  (!is.list(groups))){
    if(is.vector(groups))
      groups = vec2fac(groups)
    if(is.factor(groups)){
      nam = levels(groups)
      groups = lapply(levels(groups),
                             function(m, x) which(x == m), x = groups)
    names(groups) = nam
      }
    }
  if( (!(subgroups[[1]][1] == FALSE)) &  (!is.list(subgroups))){
  if(is.vector(subgroups))
    subgroups = vec2fac(subgroups)
  if(is.factor(subgroups))
    subgroups = lapply(levels(subgroups),
                           function(m, x) which(x == m), x = subgroups)
}

  if(is.list(groups))
    ind_list = groups
  else
    ind_list = NA

  if (groups[[1]][1] == FALSE){
    ind = 1:p
    separate_groups = FALSE
  }
  else
      if (is.vector(groups) & !is.list(groups)){
        ind = groups
        separate_groups = FALSE
        if (!all(sort(ind) == 1:p))
          stop("There are missing indices groups")
      }
      else{
        if (!is.list(groups) &&length(groups) < p)
      groups = list(groups, (1:p)[-groups])
    if (is.list(groups)){
      nblocks =length(groups)
#separates blocks==================================
      if (separate_groups == TRUE){
        if(add_group_names){
          if((is.list(groups)) && !is.null(names(groups)) &&
             is.null(group_names))
            group_names = names(groups)
          else
            if(is.factor(groups) &&
               is.null(group_names))  group_names = levels(groups)
            else
              if (is.vector(groups)&&
                  is.null(group_names))  group_names = unique(groups)
        }
        nvar = sapply(groups, length) #c(7, 6, 7)
        cv = c(0,cumsum(nvar))
        nv =length(nvar) + 1
        xM = cv[-nv] + 0.5
        yM = p - cv[-nv] + 0.5
        xm = cv[-1] + 0.5
        ym = p - cv[-1] + 0.5
        xmm = cumsum(nvar)[-nblocks] + 0.5
      }##
      ind = unlist(groups)
      if (!all(sort(ind) == 1:p))
        stop("There are missing indices groups")
    }
  }
  if (!is.vector(ind))
    stop("something wrong with vargrouop_list")
    else
      S = S[ind, ind]
  # axis text, in the order of the reordered matrix
  if (is.factor(axis_labels)) axis_labels = as.character(axis_labels)
  no_labels = length(axis_labels) == 1L &&
    (isFALSE(axis_labels) || identical(axis_labels, "none"))
  if (no_labels) {
    bottom_axis_labels = FALSE
    side_axis_labels = FALSE
  }
  axis_text = colnames(S)
  if (is.null(axis_text)) axis_text = rownames(S)
  if (is.null(axis_text)) axis_text = paste0("V", ind)
  if (!no_labels && !isTRUE(axis_labels)) {
    if (length(axis_labels) == p)
      axis_text = as.character(axis_labels)[ind]
    else
      message("axis_labels must have one label per variable; ignored")
  }

## plot
  dat <- melt_S(S)
  q <- ggplot2::ggplot(
    data = dat, ggplot2::aes(x = Var1, y = Var2, fill = value)
  ) +
    ggplot2::geom_raster() + ggplot2::xlab("") + ggplot2::ylab("") +
    ggplot2::theme(axis.text = ggplot2::element_text(size = axis_lab_size))
  # melt_S puts variable 1 on the left and at the top
  y_expand = if (expandTop[1] > 0)
    ggplot2::expansion(mult = c(0.01, expandTop[length(expandTop)])) else ggplot2::waiver()
  q = q +
    ggplot2::scale_x_continuous(breaks = seq_len(p), labels = axis_text,
                                minor_breaks = NULL) +
    ggplot2::scale_y_continuous(breaks = seq_len(p), labels = rev(axis_text),
                                minor_breaks = NULL, expand = y_expand)
  if (bottom_axis_labels == FALSE)
    q = q +  ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                            axis.ticks = ggplot2::element_blank())
  if (side_axis_labels == FALSE)
    q = q +  ggplot2::theme(axis.text.y = ggplot2::element_blank())

  if (bnw == TRUE) {
    q = q + ggplot2::theme_bw() +
      ggplot2::scale_fill_gradient(
        limits = c(-1, 1), high = "black", low = "white",
        guide = ggplot2::guide_legend(title = "Cor")
      ) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.key = ggplot2::element_rect(
          color = "black", linewidth = 1, linetype = 1
        )
      )
  } else if (!(is.na(lowcol[1]) | is.na(highcol[1]))) {
    q = q + ggplot2::scale_fill_gradient2(
      limits = c(-1, 1), low = lowcol[1], high = highcol[1],
      guide = ggplot2::guide_legend(title = "Cor")
    ) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.key = ggplot2::element_rect(
          color = "black", linewidth = 1, linetype = 1
        )
      )
  } else {
    q = q + ggplot2::scale_fill_gradient2(
      limits = c(-1, 1), guide = ggplot2::guide_legend(title = "Cor")
    ) +
      ggplot2::theme(
        legend.position = "bottom",
        legend.key = ggplot2::element_rect(
          color = "black", linewidth = 1, linetype = 1
        )
      )
  }
  if (separate_groups > 0){
    hline_df = data.frame(y = yM[-1], yend = yM[-1], x = 0.5, xend = p +0.5)
    q = q + ggplot2::geom_segment(
      inherit.aes = FALSE, data = hline_df,
      ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
      linewidth = separate_groups
    )
    nvlines = length(xmm)
    vline_df = data.frame(
      x = xmm, y = rep(0.5, nvlines), yend = rep(p, nvlines) + 0.5
    )
    q <- q + ggplot2::geom_segment(
      inherit.aes = FALSE, data = vline_df,
      ggplot2::aes(x = x, xend = x, y = y, yend = yend),
      colour = group_sepline, lwd = separate_groups
    )

    if (subgroups[[1]][1] != FALSE){
      if (!is.list(subgroups) && seq_along(subgroups) < p)
        subgroups = list(subgroups, (1:p)[-subgroups])
      if (is.list(subgroups)){
        xm = sapply(subgroups, min) - 0.5
        xM = sapply(subgroups, max) + 0.5
        ym = p - sapply(subgroups, max) + 0.5
        yM = p - (sapply(subgroups, min) ) + 1.5

        q = q + ggplot2::annotate(
          geom = "rect", xmin = xm, xmax = xM, ymin = ym, ymax = yM,
          colour = subgroup_sepline_colour, size = subgroup_sepline_size,
          fill = "transparent"
        )
      }
    }
    if(separate_groups > 0){
      if(add_group_names){
        if (length(group_names) != nblocks){
          message("cannot add block names, too few or too many")
          group_names = NA
        }

        else{
          if(add_group_names){
            st = cumsum(nvar) - nvar / 2 + 0.5
            hjustb = 0.5
            top_y =  max(dat$Var2) + 0.5  # upper edge of the top row
            q <- q +
              ggplot2::annotate(
                "text",
                x = st, y = top_y,
                label = group_names,
                hjust = hjustb,
                vjust = -0.6 + group_names_vjust,
                size = group_names_size,
                fontface = group_names_face
              )

            if(clipPlotOff || !(expandTop[1] > 0))
              q = q + ggplot2::coord_cartesian(clip = "off") +
                ggplot2::theme(plot.margin = ggplot2::margin(
                  t = 6 + 4 * group_names_size, r = 6, b = 6, l = 6))
          }
        }
      }
    }
  }
  if (bottom_axis_labels == FALSE)
    q = q + ggplot2::theme(axis.text.x = ggplot2::element_blank())
  else
    if (axis_labels[1] != FALSE)
      q = q + ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 90, hjust = 1)
      )
  if (side_axis_labels == FALSE)
    q = q +  ggplot2::theme(axis.text.y = ggplot2::element_blank())

  if (addlabels == TRUE){
    myf = function(x) ifelse (rev(x) < thresholdFontColLabels, "black", "white")
    mic = apply(t(S), 2, myf)
    myl = function(x) round(rev(x), 1)
    labs =  apply(S, 1, myl)
    q = q + ggplot2::geom_text(
      ggplot2::aes(x = rep(1:p, each = p), y = rep(1:p, p), label = c(labs)),
      colour = c(mic), size = label_size, fontface = label_face
    )
  }
  q = q + ggplot2::theme(
    panel.background = ggplot2::element_rect(
      fill = "white", colour = "black", linetype = 1
    )
  )
  if (plt == TRUE)
    print(q)
  if (rtn_plot == TRUE)
    return(q)
}
