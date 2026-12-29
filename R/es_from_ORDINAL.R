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
#' @param reverse_ordinal If `TRUE`, the direction of the effect sizes is reversed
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
#' In [convert_df()], enter the counts in the columns `n_cat1_exp` to `n_cat7_exp` and
#' `n_cat1_nexp` to `n_cat7_nexp`, and the number of improved categories in `n_cat_improved`.
#' A category without participant is entered as 0 there, never left empty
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
                                   table_2x2_to_cor = "tetrachoric", reverse_ordinal) {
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
  if (missing(reverse_ordinal)) reverse_ordinal <- FALSE
  reverse_ordinal <- .read_flag_argument(reverse_ordinal, "reverse_ordinal", fn)
  if (!length(reverse_ordinal) %in% c(1L, nrow(counts_exp))) {
    stop("es_from_ordinal_counts(): 'reverse_ordinal' must be one value for all the tables or one per table.",
         call. = FALSE)
  }

  # (a vector is compared with a matrix down its columns, so one value per table is read by row)
  improved <- col(counts_exp) <= n_improved
  .ordinal_effects(
    improved_exp = rowSums(counts_exp * improved), n_exp = rowSums(counts_exp),
    improved_nexp = rowSums(counts_nexp * improved), n_nexp = rowSums(counts_nexp),
    table_2x2_to_cor = table_2x2_to_cor, reverse_ordinal = reverse_ordinal
  )
}

#' The effect sizes of the 2x2 table of the improved participants against all the others
#'
#' The one calculation of es_from_ordinal_counts() and of convert_df(). The record of the tables
#' with an empty cell, read by summary()'s checks, is the one of the chi-square routes.
#' @noRd
.ordinal_effects <- function(improved_exp, n_exp, improved_nexp, n_nexp,
                             table_2x2_to_cor = "tetrachoric", reverse_ordinal = FALSE) {
  es <- es_from_2x2_sum(n_cases_exp = improved_exp, n_exp = n_exp,
                        n_cases_nexp = improved_nexp, n_nexp = n_nexp,
                        table_2x2_to_cor = table_2x2_to_cor, reverse_2x2 = reverse_ordinal)
  es$info_used <- "ordinal_counts"
  attr(es, "table_empty_cell") <- improved_exp == 0 | improved_nexp == 0 | improved_exp == n_exp |
    improved_nexp == n_nexp
  es
}

#' The method name of the entry, and the routes that read a 2x2 table given by its counts or
#' proportions (its tetrachoric correlation is their correlation)
#' @noRd
.ordinal_routes <- function() "ordinal_counts"
.table_2x2_routes <- function() c("2x2", "2x2_sum", "2x2_prop", .ordinal_routes())

#' The measures a 2x2 table gives, as convert_df() stores them
#' @noRd
.ordinal_measures <- function() c("d", "g", "logor", "logrr", "rd", "nnt", "r", "z")

#' The columns of convert_df() that hold the categories of a group, from the most improved
#' @noRd
.ordinal_cols <- function(side) paste0("n_cat", 1:7, "_", side)

#' The categories of each row of convert_df(), grouped into improved and not improved
#'
#' A row is read when every category up to the last one filled in either group has a whole number of
#' participants, when each group has a participant, and when 'n_cat_improved' says where "improved"
#' stops (2 when it is empty and the seven categories are filled). Any other row with a category
#' filled gives nothing, and its notes say why.
#' @param x the data the routes read
#' @param entered NULL, or the same columns before the input checks: a cell they set to missing is
#'   named by them, not called empty here, and never read as an empty 'n_cat_improved'
#' @param sizes NULL, or data.frame(n_exp, n_nexp), the group sizes the user entered: a size below the
#'   sum of the categories of its group is noted, and the effect stays
#' @param informational whether a single empty cell of the 2x2 table is noted (enable_informational)
#' @return data.frame with one row per row of x (n_cat, n_improved, improved_exp, n_exp,
#'   improved_nexp, n_nexp: NA where nothing is read), and its attr "notes" (a list of messages per row)
#' @noRd
.ordinal_read <- function(x, entered = NULL, sizes = NULL, informational = FALSE) {
  n <- nrow(x)
  cols <- c(.ordinal_cols("exp"), .ordinal_cols("nexp"))
  table_of <- function(d) {
    m <- vapply(c(cols, "n_cat_improved"), function(cc) {
      if (cc %in% names(d)) suppressWarnings(as.numeric(d[[cc]])) else rep(NA_real_, n)
    }, numeric(n))
    matrix(m, nrow = n, dimnames = list(NULL, c(cols, "n_cat_improved")))
  }
  now <- table_of(x)
  was <- if (is.null(entered)) now else table_of(entered)
  was[!is.na(now)] <- now[!is.na(now)]
  out <- data.frame(n_cat = rep(NA_real_, n), n_improved = NA_real_, improved_exp = NA_real_, n_exp = NA_real_,
                    improved_nexp = NA_real_, n_nexp = NA_real_)
  notes <- vector("list", n)
  category <- rep(1:7, 2)
  lost <- "of this row give no effect size"
  for (i in which(rowSums(!is.na(was[, cols, drop = FALSE])) > 0)) {
    v <- now[i, cols]
    n_cat <- max(2, category[!is.na(was[i, cols])])
    used <- category <= n_cat
    said <- character(0)
    empty <- cols[used & is.na(was[i, cols])]
    if (length(empty)) {
      many <- length(empty) > 1L
      said <- c(said, sprintf(paste0(
        "[UNUSUAL] %s empty, so the ordered categories %s. Enter 0 for a category without participant"),
        paste0(.ordinal_quote(empty), if (many) " are" else " is"), lost))
    }
    bad <- cols[used & !is.na(v) & (!is.finite(v) | v < 0 | v != round(v))]
    if (length(bad)) {
      said <- c(said, sprintf(paste0(
        "[INVALID] %s: a number of participants is a whole number of 0 or more (not a percentage), so the ",
        "ordered categories %s"), .no_est_cite(x, i, bad), lost))
    }
    limit <- was[i, "n_cat_improved"]
    if (is.na(limit) && n_cat == 7) {
      limit <- 2
    } else if (is.na(limit)) {
      said <- c(said, sprintf(paste0(
        "[UNUSUAL] 'n_cat_improved' is empty, so the %d ordered categories %s. Enter how many of them, from ",
        "the first one, count as improved"), as.integer(n_cat), lost))
    } else if (!is.finite(limit) || limit != round(limit) || limit < 1 || limit >= n_cat) {
      if (!is.na(now[i, "n_cat_improved"])) {
        said <- c(said, sprintf(paste0(
          "[INVALID] 'n_cat_improved' = %s: with %d ordered categories it is a whole number from 1 to %d, so ",
          "the ordered categories %s"), format(limit, digits = 7), as.integer(n_cat), as.integer(n_cat - 1), lost))
      }
      limit <- NA_real_
    }
    side_of <- rep(c("exp", "nexp"), each = 7)
    if (!length(empty) && !length(bad) && !anyNA(v[used])) {
      total <- vapply(c("exp", "nexp"), function(s) sum(v[used & side_of == s]), numeric(1))
      for (s in names(total)[total == 0]) {
        said <- c(said, sprintf(paste0(
          "[INVALID] '%s' to '%s' are all 0: a group with no participant gives no effect size"),
          paste0("n_cat1_", s), paste0("n_cat", n_cat, "_", s)))
      }
      if (all(total > 0) && is.finite(limit)) {
        better <- vapply(c("exp", "nexp"), function(s) sum(v[used & side_of == s & category <= limit]), numeric(1))
        out[i, ] <- c(n_cat, limit, better[["exp"]], total[["exp"]], better[["nexp"]], total[["nexp"]])
        for (s in names(total)) {
          size <- if (is.null(sizes)) NA_real_ else suppressWarnings(as.numeric(sizes[[paste0("n_", s)]][i]))
          if (is.finite(size) && size < total[[s]]) {
            said <- c(said, sprintf(paste0(
              "[UNUSUAL] '%s' to '%s' add up to %g participants, more than 'n_%s' = %g. The effect size of the ",
              "ordered categories is computed on %g participants. Check these columns"),
              paste0("n_cat1_", s), paste0("n_cat", n_cat, "_", s), total[[s]], s, size, total[[s]]))
          }
        }
        said <- c(said, .ordinal_zero_notes(better, total, n_cat, limit, informational))
      }
    }
    notes[[i]] <- said
  }
  attr(out, "notes") <- notes
  out
}

#' "'a'", "'a' and 'b'", "'a', 'b' and 'c'"
#' @noRd
.ordinal_quote <- function(cols, sep = " and ") {
  q <- paste0("'", cols, "'")
  if (length(q) == 1L) q else paste0(paste(q[-length(q)], collapse = ", "), sep, q[length(q)])
}

#' "'n_cat1_exp' + 'n_cat2_exp' = 0": the categories `from` to `to` of a group and their sum
#' @noRd
.ordinal_sum_txt <- function(side, from, to, value = 0) {
  sprintf("%s = %g", paste0("'", .ordinal_cols(side)[from:to], "'", collapse = " + "), value)
}

#' The notes of a table with an empty cell, those the input checks write on the cells of a 2x2 table
#' @noRd
.ordinal_zero_notes <- function(better, total, n_cat, limit, informational = FALSE) {
  said <- character(0)
  for (k in 1:2) {
    rng <- if (k == 1L) c(1, limit) else c(limit + 1, n_cat)
    cell <- if (k == 1L) better else total - better
    zero <- names(cell)[cell == 0]
    txt <- vapply(zero, .ordinal_sum_txt, character(1), from = rng[1], to = rng[2])
    if (length(zero) == 2L) {
      said <- c(said, sprintf(paste0(
        "[INFO] Double-zero study: %s. OR/RR are degenerate even with continuity correction"),
        paste(txt, collapse = " and ")))
    }
    if (isTRUE(informational)) for (z in txt) {
      said <- c(said, sprintf("[INFO] Zero cell in 2x2 table (%s): OR/RR/RD use +0.5 continuity correction", z))
    }
  }
  said
}

#' The columns the entry needs on one row, for the guidance: the categories up to the last one filled
#' in either group, and 'n_cat_improved' below seven categories
#' @noRd
.ordinal_required_columns <- function(entry, row_data) {
  has <- function(cc) {
    v <- row_data[[cc]]
    length(v) == 1L && !is.na(v)
  }
  filled <- vapply(1:7, function(k) has(paste0("n_cat", k, "_exp")) || has(paste0("n_cat", k, "_nexp")), logical(1))
  if (!any(filled)) return(entry)
  n_cat <- max(2, which(filled))
  entry$specific <- c(.ordinal_cols("exp")[seq_len(n_cat)], .ordinal_cols("nexp")[seq_len(n_cat)])
  if (n_cat < 7) entry$shared <- "n_cat_improved"
  entry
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
