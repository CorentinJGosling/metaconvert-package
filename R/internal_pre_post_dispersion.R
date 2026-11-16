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
#' @return list(value, kind)
#' @noRd
.time_point_sd <- function(sd, se, ci_lo, ci_up, n) {
  n_ok <- is.finite(n) & n >= 2
  from_se <- .positive_or_na(se) * sqrt(n)
  q <- stats::qt(0.975, ifelse(n_ok, n - 1, 1))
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
#' @param x the data, after .check_data() and the input validation
#' @param stems named character vector: the column stem of each mean ("mean_pre" and
#'   "mean" for the two time points, "mean" for an endpoint, "mean_change" for a change),
#'   the names labelling the cells of the result
#' @param arms "exp" for the single-group routes, c("exp", "nexp") for the two-group ones
#' @param all_rows TRUE to return the SD of every row that has one in each cell (the
#'   within-group checks of summary() read it), FALSE to keep the mixed rows only
#' @return list(mixed, kind, sd), `sd` a list of vectors named "<stem name>_<arm>"
#' @noRd
.mixed_dispersion <- function(x, stems, arms = c("exp", "nexp"), all_rows = FALSE) {
  n_row <- nrow(x)
  col <- function(nm) {
    if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n_row)
  }
  cells <- list()
  for (arm in arms) {
    n <- col(paste0("n_", arm))
    for (tp in names(stems)) {
      stem <- stems[[tp]]
      sd <- col(paste0(stem, "_sd_", arm))
      se <- col(paste0(stem, "_se_", arm))
      lo <- col(paste0(stem, "_ci_lo_", arm))
      up <- col(paste0(stem, "_ci_up_", arm))
      res <- .time_point_sd(sd, se, lo, up, n)
      cells[[paste(tp, arm, sep = "_")]] <- list(
        sd = res$value, kind = res$kind,
        has = cbind(sd = !is.na(sd), se = !is.na(se), ci = !is.na(lo) & !is.na(up)))
    }
  }
  # a kind reported in every cell is a route that already exists
  homog <- Reduce(`|`, lapply(c("sd", "se", "ci"), function(k) {
    Reduce(`&`, lapply(cells, function(cc) cc$has[, k]))
  }))
  all_have <- Reduce(`&`, lapply(cells, function(cc) !is.na(cc$kind)))
  mixed <- !homog & all_have
  kind <- do.call(pmax, lapply(cells, function(cc) cc$kind))
  keep <- if (all_rows) all_have else mixed
  list(mixed = mixed, kind = ifelse(mixed, kind, NA_integer_),
       sd = lapply(cells, function(cc) ifelse(keep, cc$sd, NA_real_)))
}

#' Pre/post rows whose time points (or arms) report different kinds of dispersion
#'
#' .mixed_dispersion() over the two time points of each arm, `sd` named "<pre|post>_<arm>".
#' @noRd
.pre_post_mixed_dispersion <- function(x, arms = "exp", all_rows = FALSE) {
  .mixed_dispersion(x, stems = c(pre = "mean_pre", post = "mean"), arms = arms,
                    all_rows = all_rows)
}

#' Put the rows of one route frame into another, keeping the receiving route's label
#' @noRd
.splice_route_rows <- function(target, source, rows) {
  if (!length(rows)) return(target)
  label <- target$info_used[1]
  cols <- intersect(names(target), names(source))
  target[rows, cols] <- source[rows, cols]
  target$info_used <- label
  target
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
