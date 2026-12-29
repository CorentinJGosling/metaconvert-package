#' Convert a table of ordered categories
#'
#' Groups the improved participants against all the others and computes the effect sizes of the
#' 2x2 table that results, such as for a global rating (better, the same, worse) or a clinical
#' global impression
#'
#' @param counts_exp Number of participants of the exposed group in each category, from the most
#'   improved to the least improved. A vector gives one table, and a matrix or a data frame
#'   gives one table per row
#' @param counts_nexp Number of participants of the non-exposed group in the same categories, in
#'   the same order
#' @param n_improved Number of categories, counted from the first one, that count as improved.
#'   Tables with different limits take one value per row
#'
#'   With seven categories it is 2 when missing, the "very much improved" and "much improved"
#'   ratings of the CGI-I. With another number of categories it must be given
#' @param missing_as_zero If `TRUE`, a category without a number (`NA`) has no participant. By
#'   default such a category stops the function
#' @param table_2x2_to_cor Formula that gives a correlation from a 2x2 table. Only
#'   `"tetrachoric"` is available (see [es_from_2x2()])
#' @param reverse_2x2 If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function adds up the improved categories of each group, then computes the effect sizes as
#' [es_from_2x2_sum()]. The cases are the improved participants, and the size of a group is the
#' sum of all its categories
#' \deqn{n\_cases\_exp = \sum_{i=1}^{n\_improved} counts\_exp_i}
#' \deqn{n\_exp = \sum_{i} counts\_exp_i}
#'
#' An odds ratio above 1, or a positive Cohen's d, means that more participants improved in the
#' exposed group.
#'
#' A table gives one effect size, never one per category. The effect size depends on where
#' "improved" stops, so choose this limit before looking at the results.
#'
#' Participants without a rating are part of the group size only if their number is entered in
#' one of the categories.
#'
#' [convert_df()] has no input for these counts.
#'
#' @return
#' A data frame with one row per table. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab OR + RR + NNT + RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @export es_from_ordinal_counts
#'
#' @examples
#' # better, the same, worse
#' es_from_ordinal_counts(
#'   counts_exp = c(9, 4, 2), counts_nexp = c(6, 5, 2),
#'   n_improved = 1
#' )
#'
#' # the seven ratings of the CGI-I, from "very much improved" to "very much worse"
#' es_from_ordinal_counts(
#'   counts_exp = c(3, 4, 2, 1, 1, 0, 0),
#'   counts_nexp = c(0, 0, 5, 4, 1, 1, 0)
#' )
es_from_ordinal_counts <- function(counts_exp, counts_nexp, n_improved, missing_as_zero = FALSE,
                                   table_2x2_to_cor = "tetrachoric", reverse_2x2) {
  fn <- "es_from_ordinal_counts"
  # a data frame is read as the matrix of its columns, each of them numeric
  if (!missing(counts_exp) && is.data.frame(counts_exp)) counts_exp <- .counts_from_df(counts_exp, "counts_exp", fn)
  if (!missing(counts_nexp) && is.data.frame(counts_nexp)) counts_nexp <- .counts_from_df(counts_nexp, "counts_nexp", fn)
  # inputs of length 0 give a table of 0 rows, as in the other functions
  if (.numeric_inputs(c("counts_exp", "counts_nexp", "n_improved"), environment(), fn) ||
      (length(counts_exp) == 0L && length(counts_nexp) == 0L)) {
    es <- es_from_2x2_sum(numeric(0), numeric(0), numeric(0), numeric(0))
    es$info_used <- character(0)
    return(es)
  }
  missing_as_zero <- .validate_flag_argument(missing_as_zero, "missing_as_zero")
  counts_exp <- .ordinal_table(counts_exp, "counts_exp", missing_as_zero)
  counts_nexp <- .ordinal_table(counts_nexp, "counts_nexp", missing_as_zero)
  n_cat <- ncol(counts_exp)
  if (nrow(counts_exp) != nrow(counts_nexp)) {
    stop("es_from_ordinal_counts(): 'counts_exp' and 'counts_nexp' must give as many tables (",
         nrow(counts_exp), " and ", nrow(counts_nexp), ").", call. = FALSE)
  }
  if (n_cat != ncol(counts_nexp)) {
    stop("es_from_ordinal_counts(): 'counts_exp' and 'counts_nexp' must give the same categories (",
         n_cat, " and ", ncol(counts_nexp), ").", call. = FALSE)
  }
  if (missing(n_improved)) {
    if (n_cat != 7L) {
      stop("es_from_ordinal_counts(): 'n_improved' must say how many of the ", n_cat,
           " categories, from the first one, count as improved.", call. = FALSE)
    }
    n_improved <- 2
  }
  if (!length(n_improved) %in% c(1L, nrow(counts_exp)) || anyNA(n_improved) ||
      any(n_improved != round(n_improved)) || any(n_improved < 1) || any(n_improved >= n_cat)) {
    stop("es_from_ordinal_counts(): 'n_improved' must be a whole number between 1 and ", n_cat - 1L,
         ", one for all the tables or one per table.", call. = FALSE)
  }
  if (missing(reverse_2x2)) reverse_2x2 <- FALSE

  # (a vector is compared with a matrix down its columns, so one value per table is read by row)
  improved <- col(counts_exp) <= n_improved
  es <- es_from_2x2_sum(
    n_cases_exp = rowSums(counts_exp * improved), n_exp = rowSums(counts_exp),
    n_cases_nexp = rowSums(counts_nexp * improved), n_nexp = rowSums(counts_nexp),
    table_2x2_to_cor = table_2x2_to_cor, reverse_2x2 = reverse_2x2
  )
  es$info_used <- "ordinal_counts"
  es
}

#' The matrix of a data frame of counts, one row per table
#' @noRd
.counts_from_df <- function(x, arg, fn) {
  for (v in x) if (!is.numeric(v) && !is.logical(v)) .stop_not_numeric(v, arg, fn)
  m <- as.matrix(x)
  dimnames(m) <- NULL
  storage.mode(m) <- "double"
  m
}

#' The counts of one group as a matrix, one row per table and one column per category
#'
#' Stops on a table of less than two categories, on a count that is not a whole number of 0 or more
#' (a percentage), on a category without a number unless `missing_as_zero`, and on a group without
#' any participant.
#' @noRd
.ordinal_table <- function(x, arg, missing_as_zero) {
  fail <- function(...) stop("es_from_ordinal_counts(): ", ..., call. = FALSE)
  if (is.null(dim(x))) x <- matrix(x, nrow = 1L)
  if (ncol(x) < 2L) fail("'", arg, "' must give at least two categories.")
  row_txt <- function(i) if (nrow(x) > 1L) paste0(" (row ", i, ")") else ""
  bad <- !is.na(x) & (!is.finite(x) | x < 0 | x != round(x))
  if (any(bad)) {
    i <- which(rowSums(bad) > 0)[1]
    fail("the counts must be whole numbers of 0 or more, not percentages: '", arg, "'", row_txt(i), " gives ",
         paste(format(x[i, bad[i, ]], digits = 6, trim = TRUE), collapse = ", "), ".")
  }
  for (i in which(rowSums(is.na(x)) > 0)) {
    gap <- which(is.na(x[i, ]))
    if (!missing_as_zero) {
      fail(if (length(gap) > 1L) "categories " else "category ", paste(gap, collapse = ", "), " of '", arg, "'", row_txt(i),
           if (length(gap) > 1L) " have" else " has",
           " no number. Give it, or set 'missing_as_zero = TRUE' if there was no participant in it.")
    }
    x[i, gap] <- 0
  }
  empty <- which(rowSums(x) == 0)
  if (length(empty)) fail("'", arg, "'", row_txt(empty[1]), " has no participant.")
  x
}
