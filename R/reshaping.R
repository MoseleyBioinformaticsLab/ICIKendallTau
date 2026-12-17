utils::globalVariables(c("stack", "ind", "values"))

#' convert matrix to data.frame
#'
#' Given a square correlation matrix, converts it to a long data.frame, with three columns.
#'
#' @param in_matrix the correlation matrix
#'
#' @details The data.frame contains three columns:
#' * s1: the first entry of comparison
#' * s2: the second entry of comparison
#' * cor: the correlation value
#'
#' Do not use the names "index" or "ind" in your matrix, or the generated
#' data.frame may be incorrect.
#'
#' @export
#' @return data.frame
cor_matrix_2_long_df = function(in_matrix) {
  # in_matrix = diag(3); dimnames(in_matrix) <- list(c("row", "a", "b"), c("row", "a", "b"))

  in_arg = rlang::caller_arg(in_matrix)

  check_matrix_or_df_dimnames(in_matrix, c("index", "ind"), in_arg)

  wide_df = as.data.frame(in_matrix)
  wide_df$index = rownames(in_matrix)

  long_df = data.frame(index = wide_df$index, stack(wide_df, select = -index))
  long_df$s1 = as.character(long_df$index)
  long_df$s2 = as.character(long_df$ind)
  long_df$cor = long_df$values
  long_df$index = NULL
  long_df$ind = NULL
  long_df$values = NULL

  long_df
}

#' convert data.frame to matrix
#'
#' Given a long data.frame, converts it to a possibly square correlation matrix
#'
#' @param long_df the long data.frame
#' @param is_square should it be a square matrix?
#'
#'
#' @export
#' @return matrix
long_df_2_cor_matrix = function(long_df, is_square = TRUE) {
  df_arg = rlang::caller_arg(long_df)
  check_is_missing_names(long_df, c("s1", "s2", "cor"), df_arg)
  if (is_square) {
    s1_factors = s2_factors = factor(c(long_df[["s1"]], long_df[["s2"]]))
  } else {
    s1_factors = factor(long_df[["s1"]])
    s2_factors = factor(long_df[["s2"]])
  }
  cor_matrix = matrix(
    nrow = nlevels(s1_factors),
    ncol = nlevels(s2_factors),
    dimnames = list(levels(s1_factors), levels(s2_factors))
  )
  single_dir_combs = cbind(long_df[["s1"]], long_df[["s2"]])
  cor_matrix[cbind(long_df[["s1"]], long_df[["s2"]])] = long_df[["cor"]]

  # if the number of rows aren't equal, then we only have one half of
  # the matrix, and we need to grab the rest.
  # Otherwise, we assume we have all of the matrix, and we are good.
  if ((nrow(long_df) != (nrow(cor_matrix) * ncol(cor_matrix))) && (is_square)) {
    other_dir_combs = cbind(long_df[["s2"]], long_df[["s1"]])
    # this is a check that we only grab those
    # combinations that haven't already been
    # been put in the matrix
    single_dir_names = paste0(
      single_dir_combs[, 1],
      ".",
      single_dir_combs[, 2]
    )
    other_dir_names = paste0(
      other_dir_combs[, 1],
      ".",
      other_dir_combs[, 2]
    )
    keep_other = !(other_dir_names %in% single_dir_names)
    if (sum(keep_other) > 0) {
      cor_matrix[other_dir_combs[keep_other, , drop = FALSE]] = long_df[[
        "cor"
      ]][keep_other]
    }
  }

  return(cor_matrix)
}
