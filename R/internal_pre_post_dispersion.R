# Rows whose means report different kinds of dispersion: an SD at baseline and an SE or a
# 95% CI at follow-up (pre/post routes), an SD in one arm and an SE or a CI in the other
# (endpoint means, mean changes). Read by convert_df() before the routes concerned, and by
# summary() for the check of a within-group effect entered by the user. Kept in a file of
# its own: R/internal_multiple_formulas.R is recorded in the provenance of twenty
# simulation aggregates, none of which reaches these helpers.

#' Standard deviation of one time point of a pre/post arm, whatever dispersion it reports
#'
#' The SD when the time point reports one, else its SE times sqrt(n), else the 95% CI of
#' its mean (width over 2 qt(.975, n - 1), times sqrt(n)): the conversions the SE and CI
#' pre/post routes apply to both time points. `kind` says which one was read (1 = SD,
#' 2 = SE, 3 = CI, NA when the time point reports no usable dispersion). A reported SE or
#' interval width must be strictly positive (R/internal_guards.R); the SD is passed on as
#' it is, for the kernel's own predicate.
#'
#' @param sd,se,ci_lo,ci_up the three kinds of dispersion of one time point (vectors)
#' @param n the size of the arm
#' @param p_ci the probability of the quantile the interval is read with (`ci_level`, .ci_p())
#' @return list(value, kind)
#' @noRd
.time_point_sd <- function(sd, se, ci_lo, ci_up, n, p_ci = .975) {
  n_ok <- is.finite(n) & n >= 2
  from_se <- .positive_or_na(se) * sqrt(n)
  q <- stats::qt(p_ci, ifelse(n_ok, n - 1, 1))
  from_ci <- ifelse(n_ok, .positive_or_na(.ci_width(ci_lo, ci_up) / (2 * q)) * sqrt(n), NA_real_)
  kind <- ifelse(!is.na(sd), 1L,
                 ifelse(!is.na(from_se), 2L, ifelse(!is.na(from_ci), 3L, NA_integer_)))
  list(value = ifelse(kind %in% 1L, sd, ifelse(kind %in% 2L, from_se, from_ci)),
       kind = kind)
}

#' Rows whose means report different kinds of dispersion
#'
#' A primary study often gives a standard deviation at baseline (its table of sample
#' characteristics) and a standard error or a 95% confidence interval at follow-up (its
#' table of results), or an SD for one arm and an SE for the other. Each route reads ONE
#' kind for every mean it uses, so such a row had no estimate at all ("None available")
#' although nothing was missing. It is also the row on which a reviewer is most likely to
#' have taken the SE for an SD.
#'
#' The means of a route are its "cells": the two time points of each arm for the pre/post
#' routes, the two arms for the endpoint means and for the mean changes. A row is "mixed"
#' when every cell reports a usable dispersion and no single kind is reported by all of
#' them; a row one of the existing routes can already read is left to that route, so
#' nothing moves on it. On a mixed row every cell is read through .time_point_sd(), and
#' `kind` is the least direct kind used (2 = an SE, 3 = a CI), which decides the route the
#' row is reported under (see convert_df()).
#'
#' The group sizes are the ones the route the row is reported under reads (sixth correction
#' round of the broad audit, cF-02, interface I-I1): a size of 0 or fewer, or not finite, is
#' missing (.size_or_na(), as in every route), and on a row whose least direct kind is in
#' `fill_kinds` a missing group is completed from `n_sample` minus the other group when at
#' least two participants are left (.fill_one_arm(), min_arm = 2). The two-group SE routes
#' (es_from_means_se(), es_from_means_se_pre_post(), es_from_mean_change_se()) complete this
#' way (gF-01, fC-01), so the default is 2; the CI routes, the SD routes and the single-group
#' routes take no `n_sample`, so a row read under them keeps its sizes as entered (one group
#' alone cannot be completed). The reference is the same row entered with the one kind of its
#' route: an SD in one group and an SE in the other, with `n_exp` and `n_sample`, reads the
#' sizes the row entered with two SEs reads.
#'
#' @param x the data, after .check_data() and the input validation
#' @param stems named character vector: the column stem of each mean ("mean_pre" and
#'   "mean" for the two time points, "mean" for an endpoint, "mean_change" for a change),
#'   the names labelling the cells of the result
#' @param arms "exp" for the single-group routes, c("exp", "nexp") for the two-group ones
#' @param all_rows TRUE to return the SD of every row that has one in each cell (the
#'   within-group checks of summary() read it), FALSE to keep the mixed rows only
#' @param fill_kinds the kinds (2 = SE, 3 = CI) whose route completes a missing group from
#'   `n_sample` (see above)
#' @param kind with `all_rows = TRUE`, the kind of the route whose reading is wanted (1 = SD,
#'   2 = SE, 3 = CI). A row that is not mixed is read as a route reads it: every cell with ONE
#'   kind, the one of that route when every cell reports it (NA otherwise), and with `kind =
#'   NULL` the first kind every cell reports in the order of the hierarchy (SD, SE, CI) whose
#'   route has its group sizes (the SD and CI routes read them as entered, the SE route of two
#'   groups completes one from n_sample), the route that row is reported under; where none has
#'   them, the first kind every cell reports. Before the seventh correction round of the broad audit
#'   such a row was read cell by cell with the SD first, so a row that reports an SE in every
#'   cell and also an SD in one was read with that SD where its SE route reads SE x sqrt(n)
#'   (bD-01 of the verification of 2026-11-27: E13 printed 3.08 beside a route giving 3.04). A
#'   mixed row is read cell by cell, as convert_df() reads it, and only for its own kind when
#'   `kind` is given (it sits in the frame of the route of that kind and of no other).
#' @return list(mixed, kind, sd, n, read_kind): `sd` a list of vectors named "<stem name>_<arm>",
#'   `n` a list of vectors named by `arms`, the sizes each returned row was read with (NA on the
#'   rows not returned, as `sd`), `read_kind` the kind each returned row was read with
#' @noRd
.mixed_dispersion <- function(x, stems, arms = c("exp", "nexp"), all_rows = FALSE,
                              fill_kinds = 2L, kind = NULL) {
  n_row <- nrow(x)
  col <- function(nm) {
    if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n_row)
  }
  p_ci <- .ci_p_of(x)   # the level of the entered intervals ('ci_level')
  # the sizes as entered, read as the routes read them
  n_raw <- lapply(stats::setNames(arms, arms), function(arm) .size_or_na(col(paste0("n_", arm))))
  read_cells <- function(n_by_arm) {
    cells <- list()
    for (arm in arms) {
      for (tp in names(stems)) {
        stem <- stems[[tp]]
        sd <- col(paste0(stem, "_sd_", arm))
        se <- col(paste0(stem, "_se_", arm))
        lo <- col(paste0(stem, "_ci_lo_", arm))
        up <- col(paste0(stem, "_ci_up_", arm))
        res <- .time_point_sd(sd, se, lo, up, n_by_arm[[arm]], p_ci)
        cells[[paste(tp, arm, sep = "_")]] <- list(
          sd = res$value, kind = res$kind,
          has = cbind(sd = !is.na(sd), se = !is.na(se), ci = !is.na(lo) & !is.na(up)),
          raw = list(sd = sd, se = se, lo = lo, up = up, arm = arm))
      }
    }
    cells
  }
  row_kind <- function(cells) do.call(pmax, lapply(cells, function(cc) cc$kind))
  n_use <- n_raw
  if (length(arms) == 2L && length(fill_kinds)) {
    # the sizes of the routes that complete a group from n_sample, kept on the rows whose kind
    # (read with these sizes) is one of theirs. A row of another kind keeps its sizes as
    # entered: completion only gives a size to a cell that had none, so the kind of such a row
    # read with its own sizes is its kind here or no kind at all (not read).
    one <- .fill_one_arm(n_raw[[arms[1]]], n_raw[[arms[2]]], .size_or_na(col("n_sample")),
                         min_arm = 2)
    n_fill <- stats::setNames(list(one$n_exp, one$n_nexp), arms)
    fill_row <- row_kind(read_cells(n_fill)) %in% fill_kinds
    n_use <- lapply(stats::setNames(arms, arms),
                    function(arm) ifelse(fill_row, n_fill[[arm]], n_raw[[arm]]))
  }
  cells <- read_cells(n_use)
  # a kind reported in every cell is a route that already exists
  homog <- Reduce(`|`, lapply(c("sd", "se", "ci"), function(k) {
    Reduce(`&`, lapply(cells, function(cc) cc$has[, k]))
  }))
  all_have <- Reduce(`&`, lapply(cells, function(cc) !is.na(cc$kind)))
  mixed <- !homog & all_have
  kind_m <- row_kind(cells)
  if (!all_rows) {
    return(list(mixed = mixed, kind = ifelse(mixed, kind_m, NA_integer_),
                sd = lapply(cells, function(cc) ifelse(mixed, cc$sd, NA_real_)),
                n = lapply(n_use, function(v) ifelse(mixed, v, NA_real_)),
                read_kind = ifelse(mixed, kind_m, NA_integer_)))
  }
  # all_rows: a row that is not mixed is read as a route reads it, every cell with one kind
  # (bD-01): the kind asked for when every cell reports it, else (kind NULL) the first kind
  # every cell reports, SD, then SE, then CI
  # (unnamed: on a data frame of one row, cc$has[, k] carries the name of the column)
  every <- lapply(c(sd = "sd", se = "se", ci = "ci"), function(k) {
    unname(Reduce(`&`, lapply(cells, function(cc) cc$has[, k])))
  })
  # with kind NULL, the first kind whose route has its group sizes: the SD and CI routes read the
  # sizes as entered, the SE route of two groups completes one from n_sample (`fill_kinds`). A row
  # that reports an SD and an SE in every cell with n_nexp blank beside n_sample has no estimate by
  # the SD route, and convert_df() reports it under the SE route (lot 1 of 2.0.2, aF-04 of the
  # verification of 2026-11-28: E13 read the SDs with n_nexp missing and said nothing). Where no
  # route has its sizes, the first kind every cell reports, as before.
  has_n <- function(nl) Reduce(`&`, lapply(arms, function(a) is.finite(nl[[a]]) & nl[[a]] > 0))
  n_k <- function(k) if (length(arms) == 2L && length(fill_kinds) && k %in% fill_kinds) n_fill else n_raw
  ok_k <- lapply(1:3, function(k) has_n(n_k(k)))
  first_any <- ifelse(every$sd, 1L, ifelse(every$se, 2L, ifelse(every$ci, 3L, NA_integer_)))
  first_k <- ifelse(every$sd & ok_k[[1]], 1L, ifelse(every$se & ok_k[[2]], 2L,
                    ifelse(every$ci & ok_k[[3]], 3L, first_any)))
  hk <- if (is.null(kind)) first_k else ifelse(every[[c("sd", "se", "ci")[kind]]], as.integer(kind), NA_integer_)
  hk[mixed] <- NA_integer_
  # the sizes of such a row: those of the route of its kind (an SE route completes a group)
  n_hom <- n_raw
  if (length(arms) == 2L && length(fill_kinds)) {
    n_hom <- lapply(stats::setNames(arms, arms),
                    function(arm) ifelse(hk %in% fill_kinds, n_fill[[arm]], n_raw[[arm]]))
  }
  conv <- function(cc, k, nn) {
    n_ok <- is.finite(nn) & nn >= 2
    q <- stats::qt(p_ci, ifelse(n_ok, nn - 1, 1))
    from_se <- .positive_or_na(cc$raw$se) * sqrt(nn)
    from_ci <- ifelse(n_ok, .positive_or_na(.ci_width(cc$raw$lo, cc$raw$up) / (2 * q)) * sqrt(nn), NA_real_)
    ifelse(k %in% 1L, cc$raw$sd, ifelse(k %in% 2L, from_se, ifelse(k %in% 3L, from_ci, NA_real_)))
  }
  keep_m <- unname(mixed) & (is.null(kind) | kind_m %in% kind)
  sd_out <- lapply(cells, function(cc) {
    ifelse(keep_m, cc$sd, ifelse(!is.na(hk), conv(cc, hk, n_hom[[cc$raw$arm]]), NA_real_))
  })
  n_out <- lapply(stats::setNames(arms, arms), function(arm) {
    ifelse(keep_m, n_use[[arm]], ifelse(!is.na(hk), n_hom[[arm]], NA_real_))
  })
  list(mixed = mixed, kind = ifelse(mixed, kind_m, NA_integer_), sd = sd_out, n = n_out,
       read_kind = ifelse(keep_m, kind_m, hk))
}

#' Pre/post rows whose time points (or arms) report different kinds of dispersion
#'
#' .mixed_dispersion() over the two time points of each arm, `sd` named "<pre|post>_<arm>",
#' `n` (the sizes each row was read with, interface I-I1) passed on unchanged.
#' @noRd
.pre_post_mixed_dispersion <- function(x, arms = "exp", all_rows = FALSE, kind = NULL) {
  .mixed_dispersion(x, stems = c(pre = "mean_pre", post = "mean"), arms = arms,
                    all_rows = all_rows, kind = kind)
}

#' Put the rows of one route frame into another, keeping the receiving route's label
#' @noRd
.splice_route_rows <- function(target, source, rows) {
  if (!length(rows)) return(target)
  label <- target$info_used[1]
  cols <- intersect(names(target), names(source))
  target[rows, cols] <- source[rows, cols]
  target$info_used <- label
  # the spliced rows carry the quantiles of the route that computed them (interface I-A6)
  .ci_crit_copy(target, source, rows)
}

#' Warn on a reported 95% CI of a mean that is not symmetric around it
#'
#' The asymmetry is the one the input check of convert_df() measures, the difference of
#' the two half-widths in percent of their mean (audit 2026-11-15, jE-10: the four CI
#' routes of pre/post means and mean changes divided by the larger half-width, so one
#' interval at one tolerance was flagged by convert_df() and not by the route). `label` is
#' the argument the caller typed (jE-06: the mean-change routes named the follow-up mean
#' they hand their change on as). Nothing is changed in the computation.
#'
#' @param val,lo,up the mean and the bounds of its interval (vectors)
#' @param label the argument to name in the warning
#' @param max_asymmetry the tolerance, in percent
#' @return the rows warned about, invisibly
#' @noRd
.warn_ci_asymmetry <- function(val, lo, up, label, max_asymmetry) {
  half_up <- abs(up - val)
  half_lo <- abs(val - lo)
  mid <- (half_up + half_lo) / 2
  asym_pct <- ifelse(mid == 0, 0, abs(half_up - half_lo) / mid * 100)
  bad <- which(!is.na(asym_pct) & asym_pct > max_asymmetry)
  if (length(bad) > 0) {
    warning(sprintf("Asymmetric CI detected for '%s' in row(s) %s (asymmetry > %s%%)",
                    label, paste(bad, collapse = ", "), max_asymmetry), call. = FALSE)
  }
  invisible(bad)
}
