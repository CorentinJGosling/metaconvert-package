# ---- Complete inputs that give no estimate (interface I-N of the second correction round of the
# broad audit of 59f8bb0, 2026-11-17) -------------------------------------------------------------
#
# The notes on a row whose route has every input it reads and gives no estimate of the measure
# requested used to be written by the input checks, before the routes, on a condition of the data
# that restated a condition of the route (interface I-2 of the first round): they fell on rows that
# kept their estimate (gC-01 under pre_post_to_smd = "morris_dav", gG-02 beside another route),
# promised what no setting gives (gC-02, gC-06), or were missing (gD-06 under r, gG-04 under zp,
# gG-06 under nnt, gD-02 for a native risk ratio). They are now written by convert_df() after the
# routes, from what each route returned, as the notes of the user values are (.user_no_se_notes()).
# One record, attr(<metaConvert>, "no_estimate"), one line per row, scope and method of the
# hierarchy: `row`, `scope` ("crude" or "adjusted", the scope summary() gives the route), `method`
# (the route as info_used names it), `cause` (a short code), `cols` (the columns the note cites,
# joined by " + ") and `note` (the whole message). A line exists only when (i) no route gives the
# row the measure requested in that scope (split_adjusted = FALSE: in any scope), (ii) the route
# `method` gives none on the row, and (iii) a property of the input names the cause. A note says
# what another measure gives only when the route's own frame shows it. summary()'s guidance reads
# the record.

#' The method name of a route frame, as info_used and the hierarchy name it
#' @noRd
.frame_method <- function(fr) as.character(unique(fr$info_used)[1])

#' The scope summary() gives a route by its name: adjusted for a name holding "adj" or "ancova"
#' @noRd
.route_scope <- function(method) {
  ifelse(grepl("adj", method, fixed = TRUE) | grepl("ancova", method, fixed = TRUE),
         "adjusted", "crude")
}

#' Whether a route frame gives the measure requested on each row, as summary() reads it: an
#' estimate and a standard error both finite (an NNT may stand without its standard error).
#' `measure` is the measure as convert_df() stores it ("logor" for "or").
#' @noRd
.frame_gives <- function(fr, measure) {
  v <- suppressWarnings(.extract_es(fr, measure, exp = FALSE))
  is.finite(suppressWarnings(as.numeric(v$value))) &
    (measure == "nnt" | is.finite(suppressWarnings(as.numeric(v$se_value))))
}

#' Which rows some route of the hierarchy gives the measure requested, per scope (read by the
#' refusals of the 2x2 reconstruction and by the record of the inputs without an estimate)
#' @noRd
.rows_with_estimate <- function(frames, measure) {
  n <- max(vapply(frames, nrow, integer(1)))
  has <- list(crude = rep(FALSE, n), adjusted = rep(FALSE, n))
  for (fr in frames) {
    sc <- .route_scope(.frame_method(fr))
    has[[sc]] <- has[[sc]] | .frame_gives(fr, measure)
  }
  has
}

#' For rows `rows` read in scopes `scope`, whether the row has an estimate as summary() pools it:
#' in that scope under split_adjusted = TRUE, in either scope otherwise
#' @noRd
.has_estimate_at <- function(has, rows, scope, split_adjusted) {
  if (isTRUE(split_adjusted)) {
    ifelse(scope == "adjusted", has$adjusted[rows], has$crude[rows])
  } else (has$crude | has$adjusted)[rows]
}

#' The record with no line
#' @noRd
.no_estimate_empty <- function() {
  data.frame(row = integer(0), scope = character(0), method = character(0),
             cause = character(0), cols = character(0), note = character(0),
             stringsAsFactors = FALSE)
}

#' The note of a native or user NNT requested from a null effect (the user reason
#' "null_effect_nnt", hB-03, and the native routes, gG-06): one text for both
#' @noRd
.null_effect_nnt_tail <- function() {
  paste0("has no finite number needed to treat - pool the risk differences, odds ratios or ",
         "risk ratios instead")
}
# (a ratio of 1 gives a risk difference of 0 whatever the baseline risk, and the guidance says so
# of a row without one, dB-01: the text set the baseline risk as a condition of the null effect,
# cB-02 of the verification of 2026-11-26)
.null_effect_nnt_txt <- function() {
  paste0("a risk difference of 0, or an odds ratio or a risk ratio of 1, whatever the baseline ",
         "risk, ", .null_effect_nnt_tail())
}

#' The note of a value whose risk of the event in the exposed group is outside 0 to 1 with
#' baseline_risk (the user reason "exposed_risk_out_of_range", hB-03, and the native risk ratio,
#' gD-02): one text for both
#' @noRd
.exposed_risk_txt <- function(baseline_risk) {
  sprintf(paste0("with 'baseline_risk' = %g the value gives a risk of the event in the exposed ",
                 "group outside 0 to 1, where no ratio, risk difference or number needed to treat ",
                 "is defined - check the value and 'baseline_risk'"), baseline_risk)
}

#' The note of a risk ratio converted to an odds ratio under rr_to_or = "grant" whose own exposed
#' risk is inside 0 to 1 and the upper bound of its interval is not (the user reason
#' "exposed_risk_bound_out_of_range", gB-01, and the native risk ratio routes, fA-02 of the
#' verification of 2026-11-22): one text for both
#' @noRd
.exposed_risk_bound_txt <- function(baseline_risk) {
  sprintf(paste0("with 'baseline_risk' = %g the upper bound of its interval gives a risk of the ",
                 "event in the exposed group of 1 or more, which rr_to_or = 'grant' cannot convert ",
                 "to an odds ratio - check the interval and 'baseline_risk'"), baseline_risk)
}

#' The note of a baseline risk the conversions read as missing (1 or more, or below 0, as
#' .baseline_risk_or_na() reads it), beside a value that needs it (the user reason
#' "baseline_risk_out_of_range" and the native routes, fA-03 of the verification of 2026-11-22):
#' one text for both
#' @noRd
.baseline_risk_read_txt <- function(baseline_risk) {
  sprintf(paste0("'baseline_risk' = %g is read as missing, because a baseline risk converts a ",
                 "ratio or a risk difference only from 0 to below 1, so the value gives no ",
                 "effect size - check 'baseline_risk'"), baseline_risk)
}

#' The message of a signed statistic of the changes (a t, a difference of the mean changes, a d or
#' g of the changes) whose sign contradicts the two mean changes of its row (the routes of
#' R/es_from_CHANGE_T.R and R/es_from_CHANGE_D.R mark such rows in attr(, "sign_conflict")): one
#' text for the flag convert_df() writes and for the record of the inputs that give no estimate.
#' The column of the route is quoted first, so the message goes to the crude scope.
#' @param x the data the routes read, `i` the row
#' @param col the column the route reads its value from (.change_signed_col())
#' @noRd
.change_sign_conflict_msg <- function(x, i, col = "student_t_change") {
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]][i])) else NA_real_
  fmt <- function(v) format(v, digits = 7, scientific = FALSE, trim = TRUE)
  sprintf(paste0("[INVALID] Sign of '%s' (%s) disagrees with 'mean_change_exp' - ",
                 "'mean_change_nexp' (%s): one of them is wrong"),
          col, fmt(num(col)), fmt(num("mean_change_exp") - num("mean_change_nexp")))
}

#' The note of a baseline risk of 0 beside an odds ratio or a risk ratio converted to a risk
#' difference or a number needed to treat (Q-N2-1 of the fourth correction round of the broad
#' audit of 59f8bb0, decided by the maintainer on 2026-11-25): the risk of the exposed group is
#' then 0 too, whatever the ratio, so no route gives the measure from the ratio. The conversions
#' read such a baseline risk as valid (.baseline_risk_or_na() refuses a risk below 0, or of 1
#' or more), so no other cause covers it.
#' @noRd
.baseline_risk_zero_txt <- function() {
  paste0("'baseline_risk' = 0 gives a risk of 0 in the two groups whatever the odds ratio or the ",
         "risk ratio, so the value gives no risk difference and no number needed to treat - ",
         "enter the 2x2 table of the study instead")
}

#' The quoted columns of a note that are columns of the data, joined by " + "
#' @noRd
.no_est_note_cols <- function(note, cols_x) {
  # (a measure named in the note, "measure = 'rd'", is no column the note cites)
  z <- gsub("measure = '[^']*'", "", note)
  q <- gsub("'", "", unlist(regmatches(z, gregexpr("'[A-Za-z0-9_.]+'", z))), fixed = TRUE)
  paste(unique(q[q %in% cols_x]), collapse = " + ")
}

#' The input columns of a method present on row i, as the guidance lists them (the first
#' column present of each set of alternatives)
#'
#' A route of means that the SD route of its family computed on a row whose cells report
#' different kinds of dispersion (an SD in one group, an SE in the other: the row is reported
#' under the SE or the CI route, interface I-H1) lacks some of its own dispersion columns. On such
#' a row every cell is cited by the column it was read from, the SD, the SE or the two bounds of
#' its interval, by .time_point_sd() itself (cF-03 of the verification of 2026-11-26: the note
#' cited the SE of one group and not the SD of the other, which the route had read)
#' @noRd
.no_est_inputs <- function(method, x, i, mc) {
  spec <- mc[[method]]$specific
  if (is.null(spec)) return(character(0))
  # (of the ordered categories, those that count as improved in the two groups)
  if (method %in% .ordinal_routes()) {
    lim <- .ordinal_read(x[i, , drop = FALSE])$n_improved
    if (is.na(lim)) return(character(0))
    return(c(.ordinal_cols("exp")[seq_len(lim)], .ordinal_cols("nexp")[seq_len(lim)]))
  }
  if (!is.list(spec)) spec <- as.list(spec)
  pres <- function(cc) cc %in% names(x) && !is.na(x[[cc]][i]) && nzchar(as.character(x[[cc]][i]))
  # the cell (the stem of its mean and its group) of a dispersion column of the route
  cell_of <- function(alt) {
    if (length(alt) != 1L) return(NA_character_)
    m <- regmatches(alt, regexec("^(.+)_(sd|se|ci_lo|ci_up)_(exp|nexp)$", alt))[[1]]
    if (length(m) == 4L) paste(m[2], m[4], sep = "\r") else NA_character_
  }
  cells <- vapply(spec, cell_of, character(1))
  mixed <- any(!is.na(cells) & !vapply(spec, function(alt) any(vapply(alt, pres, logical(1))), logical(1)))
  out <- character(0)
  done <- character(0)
  for (j in seq_along(spec)) {
    if (mixed && !is.na(cells[j])) {
      if (cells[j] %in% done) next
      done <- c(done, cells[j])
      sa <- strsplit(cells[j], "\r", fixed = TRUE)[[1]]
      nm <- paste0(sa[1], c("_sd_", "_se_", "_ci_lo_", "_ci_up_"), sa[2])
      val <- vapply(nm, function(cc) {
        if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]][i])) else NA_real_
      }, numeric(1))
      # (the kind does not depend on the group size once the cell is read: 2 reads every kind)
      k <- .time_point_sd(val[1], val[2], val[3], val[4], 2)$kind
      out <- c(out, if (k %in% 1L) nm[1] else if (k %in% 2L) nm[2] else if (k %in% 3L) nm[3:4] else character(0))
      next
    }
    hit <- spec[[j]][vapply(spec[[j]], pres, logical(1))]
    if (length(hit)) out <- c(out, hit[1])
  }
  out
}

#' "'a' = 1, 'b' = 2 and 'c' = 3" for the columns `cols` of row i
#' @noRd
.no_est_cite <- function(x, i, cols) {
  if (!length(cols)) return("")
  v <- vapply(cols, function(cc) {
    val <- x[[cc]][i]
    num <- suppressWarnings(as.numeric(val))
    sprintf("'%s' = %s", cc, if (is.finite(num)) format(num, digits = 7) else .group_label(val))
  }, character(1))
  if (length(v) == 1L) v else paste0(paste(v[-length(v)], collapse = ", "), " and ", v[length(v)])
}

#' The record of the inputs that give no estimate, and their notes (interface I-N)
#'
#' @param frames the routes of the hierarchy (convert_df()'s `res`), after the rows of an
#'   unreadable formula cell were blanked
#' @param x the data the routes read
#' @param measure the measure as convert_df() stores it
#' @param split_adjusted the argument of convert_df()
#' @param single,two the method names of the within-group routes of one group and of the paired
#'   routes of two groups (the lists of the hierarchy), which correct each group by its own J
#' @param bad_row rows whose formula cell is unreadable (no estimate whatever the route did)
#' @param exp whether the measure is displayed on the natural scale (the label of "logor")
#' @param sum_withdrawn rows on which convert_df() withdrew the route from the cases and the
#'   group sizes because both sizes come from the four cells (hF-06): that route reads the
#'   table of the "2x2" route, and takes its line
#' @param hide columns of `x` whose values are not the study's (the values the guidance builds
#'   to replay an advice, lot 3 of 2.0.2): the notes do not cite them
#' @return the record (see the head of this file)
#' @noRd
.no_estimate_record <- function(frames, x, measure, split_adjusted, single, two,
                                bad_row = NULL, exp = FALSE, sum_withdrawn = NULL,
                                hide = character(0)) {
  n <- max(vapply(frames, nrow, integer(1)))
  if (!n) return(.no_estimate_empty())
  if (is.null(bad_row)) bad_row <- rep(FALSE, n)
  num <- function(cc) if (cc %in% names(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  # the citation of the columns `cols` of row i, without the columns whose values are not the study's
  cite <- function(i, cols) .no_est_cite(x, i, setdiff(cols, hide))
  m_lab <- if (isTRUE(exp)) sub("^log", "", measure) else measure
  mc <- .method_required_columns()
  has <- .rows_with_estimate(frames, measure)
  out <- list()
  add <- function(rows, method, cause, note) {
    if (!length(rows)) return(invisible(NULL))
    out[[length(out) + 1L]] <<- data.frame(row = as.integer(rows), scope = .route_scope(method),
                                           method = method, cause = cause, note = note,
                                           stringsAsFactors = FALSE)
  }
  for (fr in frames) {
    m <- .frame_method(fr)
    if (is.na(m) || grepl("^user_input", m)) next
    gives <- .frame_gives(fr, measure) | bad_row
    # A paired t, or a within-group d or g, whose sign contradicts the mean change of its group
    # (2.0.3, lot 3, uC-01): convert_df() set the route to missing on the row and marked it
    psc_fr <- attr(fr, "paired_sign_conflict", exact = TRUE)
    if (length(psc_fr) == n) {
      psg <- attr(fr, "paired_sign_gave", exact = TRUE)
      for (i in which(nzchar(psc_fr) & psg %in% TRUE & !gives)) {
        add(i, m, "paired_sign_conflict",
            .paired_sign_conflict_msg(x, i, strsplit(psc_fr[i], " + ", fixed = TRUE)[[1]][1]))
      }
    }
    # (a), (b), (c): a group of 2 corrected by Hedges' J(n - 1), which does not exist at one
    # degree of freedom
    if (m %in% c(single, two)) {
      sides <- if (m %in% single) "exp" else c("exp", "nexp")
      # the sizes the route read (.route_read_sizes(), interface I-J1): an SE route completes a
      # group from n_sample, and a group of 2 read so has the same cause (bF-05 of the verification
      # of 2026-11-27, the sister in this record: the row was called complete by the guidance and
      # its cause went unnamed)
      rs <- .route_read_sizes(m, num("n_exp"), num("n_nexp"), num("n_sample"))
      ns <- lapply(sides, function(sd) rs[[paste0("n_", sd)]])
      two_of <- Reduce(`|`, lapply(ns, function(v) v %in% 2))
      # a group of 2 the route completed from n_sample is cited by the columns it was read from
      # (a size the guidance built to replay an advice, `hide`, is not the study's: a group of 2 is
      # cited from n_sample and the other group when the row gives them, and not at all otherwise,
      # NA, so that no cause rests on a value the row does not give)
      size_txt <- function(sd, i) {
        grp <- if (sd == "exp") "an exposed" else "a non-exposed"
        if (!paste0("n_", sd) %in% hide && num(paste0("n_", sd))[i] %in% 2) return(sprintf("'n_%s' = 2", sd))
        o <- c(exp = "nexp", nexp = "exp")[[sd]]
        if (any(c("n_sample", paste0("n_", o)) %in% hide) || !is.finite(num("n_sample")[i])) return(NA_character_)
        sprintf("'n_sample' = %s and 'n_%s' = %s (%s group of 2)", format(num("n_sample")[i], digits = 7), o,
                format(num(paste0("n_", o))[i], digits = 7), grp)
      }
      if (m %in% c("paired_g", "paired_g_single_group") &&
          measure %in% c("dw", "gw", "d", "g", "r", "z", "logor")) {
        # a within-group g reported by the study: its route divides J out, so no d or g at all
        gs <- lapply(sides, function(sd) num(paste0("paired_g_", sd)))
        typ <- if ("paired_d_type" %in% names(x)) x$paired_d_type else rep(NA, n)
        complete <- Reduce(`&`, lapply(seq_along(sides), function(k)
          is.finite(gs[[k]]) & is.finite(ns[[k]]) & ns[[k]] > 0)) & !is.na(typ)
        for (i in which(complete & two_of & !gives)) {
          s2 <- sides[vapply(ns, function(v) v[i] %in% 2, logical(1))]
          # (a size the guidance built to replay an advice is no cause: `hide`)
          s2 <- s2[!paste0("n_", s2) %in% hide]
          if (!length(s2)) next
          part <- vapply(s2, function(sd) sprintf("'paired_g_%s' = %s with 'n_%s' = 2", sd,
                                                  format(num(paste0("paired_g_", sd))[i], digits = 7), sd),
                         character(1))
          # a within-group d of the same group gives the measure (no J to divide out), except
          # under g and gw, where the d needs the same J
          ptr <- if (measure %in% c("g", "gw")) "" else sprintf(
            " - a within-group d reported by the study goes in %s",
            paste0("'paired_d_", s2, "'", collapse = " and "))
          add(i, m, "j_one_df", sprintf(paste0(
            "[INFO] %s: Hedges' correction J(n - 1) does not exist at one degree of freedom, so no ",
            "d or g can be drawn from this g and it gives no effect size%s"),
            paste(part, collapse = " and "), ptr))
        }
      } else if (measure %in% c("g", "gw")) {
        # the route gives its d and not its g, on a row with a group of 2
        d_m <- if (measure == "gw") "dw" else "d"
        for (i in which(two_of & .frame_gives(fr, d_m) & !gives)) {
          cited <- cite(i, .no_est_inputs(m, x, i, mc))
          s2 <- sides[vapply(ns, function(v) v[i] %in% 2, logical(1))]
          sz <- vapply(s2, size_txt, character(1), i = i)
          # (a group of 2 cited by no value of the row is no cause: `hide`)
          if (!any(!is.na(sz))) next
          sz <- paste(sz[!is.na(sz)], collapse = " and ")
          note <- if (measure == "gw") {
            sprintf(paste0(
              "[INFO] %s with %s under measure = 'gw': Hedges' correction J(n - 1) does not exist ",
              "at one degree of freedom, so the within-group statistics of this group give no g ",
              "(they give a within-group d under measure = 'dw')"), cited, sz)
          } else {
            sprintf(paste0(
              "[INFO] %s with %s under measure = 'g': each group is corrected by Hedges' J(n - 1) ",
              "of its own size, which does not exist at one degree of freedom, so these statistics ",
              "give no g for this row (they give a d under measure = 'd')"), cited, sz)
          }
          add(i, m, "j_one_df", note)
        }
      }
    }
    # a 2x2 table with an empty cell under r or z: its tetrachoric correlation is -1 or 1, which
    # has no Fisher's z, and whose standard error cannot always be estimated (the route gives r
    # = -1 with its standard error on some tables and nothing on others, as metafor's RTET)
    if (m %in% .table_2x2_routes() && measure %in% c("r", "z")) {
      read <- .frame_gives(fr, "logor")
      cats <- if (m %in% .ordinal_routes() && any(read & !gives)) .ordinal_read(x) else NULL
      for (i in which(read & !gives)) {
        desc <- character(0)
        if (m == "2x2") {
          for (cc in c("n_cases_exp", "n_controls_exp", "n_cases_nexp", "n_controls_nexp")) {
            if (num(cc)[i] %in% 0) desc <- c(desc, sprintf("'%s' = 0", cc))
          }
        } else if (!is.null(cats)) {
          for (sd in c("exp", "nexp")) {
            ev <- cats[[paste0("improved_", sd)]][i]
            if (ev %in% 0) desc <- c(desc, .ordinal_sum_txt(sd, 1, cats$n_improved[i]))
            if (ev %in% cats[[paste0("n_", sd)]][i]) {
              desc <- c(desc, .ordinal_sum_txt(sd, cats$n_improved[i] + 1, cats$n_cat[i]))
            }
          }
        } else {
          for (sd in c("exp", "nexp")) {
            nv <- num(paste0("n_", sd))[i]
            if (m == "2x2_sum") {
              ev <- num(paste0("n_cases_", sd))[i]
              if (ev %in% 0) desc <- c(desc, sprintf("'n_cases_%s' = 0", sd))
              if (is.finite(ev) && ev > 0 && ev %in% nv) desc <- c(desc, sprintf("'n_cases_%s' = 'n_%s' = %g", sd, sd, nv))
            } else {
              pv <- num(paste0("prop_cases_", sd))[i]
              if (pv %in% c(0, 1)) desc <- c(desc, sprintf("'prop_cases_%s' = %g", sd, pv))
            }
          }
        }
        if (!length(desc)) next
        what <- if (measure == "z") {
          "its tetrachoric correlation is -1 or 1, which has no Fisher's z"
        } else {
          "its tetrachoric correlation lies at -1 or 1, where its standard error cannot be estimated"
        }
        add(i, m, "empty_cell_tetrachoric", sprintf(paste0(
          "[INFO] 2x2 table with an empty cell under measure = '%s' (%s): %s, so the table gives ",
          "no effect size. Pool such a table by its odds ratio, risk ratio or risk difference instead"),
          measure, paste(desc, collapse = ", "), what))
      }
    }
    # a partial correlation whose Fisher's z has no variance: 1/(n_sample - 3 - n_covariates)
    # needs n_sample - 3 - n_covariates above 0 (van Aert & Goos 2023)
    if (measure == "zp" && all(c("zp", "zp_se") %in% names(fr))) {
      ns_ <- num("n_sample"); q_ <- num("n_covariates")
      zp_read <- is.finite(suppressWarnings(as.numeric(fr$zp)))
      for (i in which(zp_read & !gives & is.finite(ns_) & is.finite(q_) & ns_ - 3 - q_ <= 0)) {
        cited <- cite(i, setdiff(.no_est_inputs(m, x, i, mc), c("n_sample", "n_covariates")))
        rp_ok <- .frame_gives(fr, "rp")[i]
        add(i, m, "zp_no_df", sprintf(paste0(
          "[INFO] %s with 'n_sample' = %g and 'n_covariates' = %g under measure = 'zp': the Fisher's z ",
          "of a partial correlation has the variance 1/(n_sample - 3 - n_covariates), which needs ",
          "n_sample - 3 - n_covariates above 0 (here %g), so the row gives no effect size%s"),
          cited, ns_[i], q_[i], ns_[i] - 3 - q_[i],
          if (rp_ok) " (it gives a partial correlation under measure = 'rp')" else ""))
      }
    }
    # an NNT requested from a null effect: the risk difference the route computed is 0 (a risk
    # difference of 0, an odds ratio or a risk ratio of 1 whatever the baseline risk, equal risks
    # in the two groups of a table), and its NNT is infinite
    if (measure == "nnt" && "rd" %in% names(fr)) {
      # (the route read its inputs: its risk difference has a standard error)
      rd_fr <- suppressWarnings(as.numeric(fr$rd))
      for (i in which(rd_fr %in% 0 & .frame_gives(fr, "rd") & !gives)) {
        ins <- .no_est_inputs(m, x, i, mc)
        if (grepl("^(or($|_)|rr|logreg)", m) && "baseline_risk" %in% names(x) &&
            is.finite(num("baseline_risk")[i])) ins <- c(ins, "baseline_risk")
        lead <- cite(i, ins)
        note <- if (m == "cases_time") {
          sprintf(paste0(
            "[INFO] Under measure = 'nnt', %s: the incidence rate difference is 0, which has no ",
            "finite number needed to treat - pool the incidence rate ratios instead"), lead)
        } else {
          sprintf("[INFO] Under measure = 'nnt', %s: the risk difference is 0, which %s",
                  lead, .null_effect_nnt_tail())
        }
        add(i, m, "null_effect_nnt", note)
      }
    }
    # The conversions that read baseline_risk, by the ratio or the risk difference the route
    # read (`src`): a risk ratio into a risk difference or an NNT, and into an odds ratio under
    # rr_to_or = "grant"; an odds ratio into a risk difference or an NNT, and into a risk ratio
    # under or_to_rr = "grant"; a risk difference into an odds ratio or a risk ratio. The routes
    # read baseline_risk through .baseline_risk_or_na() (a risk of 1 or more, or below 0, is
    # missing), and so it is read here: a baseline risk of 1 gave the note of an exposed risk
    # outside 0 to 1 where that risk was 1 and the ratio defined, and none beside a risk ratio of
    # 0.5 (fA-03 of the verification of 2026-11-22). The logistic-regression route reads the
    # ratio it records in attr(, "ratio_read") (interface I-F2), else the one its frame carries.
    br_in <- num("baseline_risk")
    br <- .baseline_risk_or_na(br_in)
    br_unread <- is.finite(br_in) & is.na(br)
    src <- if (m == "logreg_t") {
      read_attr <- attr(fr, "ratio_read", exact = TRUE)
      if (length(read_attr) == n) ifelse(read_attr %in% "rr", "rr", ifelse(read_attr %in% "or", "or", NA)) else
        ifelse(.frame_gives(fr, "logor"), "or", ifelse(.frame_gives(fr, "logrr"), "rr", NA))
    } else if (grepl("^rr_", m)) rep("rr", n) else if (grepl("^rd_", m)) rep("rd", n) else
      if (m %in% c("or", "or_se", "or_ci", "or_pval")) rep("or", n) else rep(NA_character_, n)
    opt_of <- function(cc) if (cc %in% names(x)) .fold_option(as.character(x[[cc]])) else rep(NA_character_, n)
    grant_rr <- opt_of("rr_to_or") %in% "grant"
    grant_or <- opt_of("or_to_rr") %in% "grant"
    reads_br <- (src %in% c("rr", "or") & measure %in% c("rd", "nnt")) |
      (src %in% "rd" & measure %in% c("logor", "logrr")) |
      (src %in% "rr" & measure == "logor" & grant_rr) |
      (src %in% "or" & measure == "logrr" & grant_or)
    src_read <- ifelse(src %in% "rr", .frame_gives(fr, "logrr"),
                ifelse(src %in% "or", .frame_gives(fr, "logor"),
                ifelse(src %in% "rd", .frame_gives(fr, "rd"), FALSE)))
    # the value the conversion read, as entered: the risk ratio or odds ratio (or its log), the
    # risk difference
    val_of <- function(i) {
      cand <- switch(src[i], rr = c("rr", "logrr"), or = c("or", "logor"), rd = "rd", character(0))
      for (cc in cand) if (is.finite(num(cc)[i])) return(list(col = cc, val = num(cc)[i]))
      NULL
    }
    lead_of <- function(i) {
      v <- val_of(i)
      if (is.null(v)) "" else sprintf("'%s' = %s ", v$col, format(v$val, digits = 7))
    }
    open <- which(reads_br & src_read & !gives)
    # (fA-03) a baseline risk the routes read as missing
    for (i in open[br_unread[open]]) {
      add(i, m, "baseline_risk_out_of_range", sprintf("[INFO] %sunder measure = '%s': %s",
          lead_of(i), m_lab, .baseline_risk_read_txt(br_in[i])))
    }
    # a baseline risk of 0 beside an odds ratio or a risk ratio, under rd and nnt: the risk of
    # the exposed group is 0 too, and no route gives a risk difference or an NNT from the ratio
    # (Q-N2-1 of the fourth correction round: the complete row was told "for a reason the input
    # checks do not name", and offered a logistic statistic that gives nothing either)
    for (i in open[!br_unread[open] & (br[open] %in% 0) & src[open] %in% c("rr", "or") &
                     measure %in% c("rd", "nnt")]) {
      add(i, m, "baseline_risk_zero", sprintf("[INFO] %sunder measure = '%s': %s",
          lead_of(i), m_lab, .baseline_risk_zero_txt()))
    }
    open <- open[!br_unread[open] & is.finite(br[open]) & br[open] > 0]
    # a risk ratio whose risk of the event in the exposed group, the risk ratio times
    # baseline_risk, is outside 0 to 1: no risk difference or NNT is defined from it (gD-02), and
    # Grant's transform gives no odds ratio from it (fA-02 of the verification of 2026-11-22: the
    # native routes under rr_to_or = "grant" had no line where the user value had one); the
    # reverse conversion, a risk difference whose exposed risk baseline_risk - rd is outside 0 to
    # 1, gives no odds ratio or risk ratio (the sister of the user value of hB-03). An odds ratio
    # gives an exposed risk inside 0 to 1 whatever the baseline risk: no line.
    for (i in open[src[open] %in% c("rr", "rd")]) {
      v <- val_of(i)
      if (is.null(v)) next
      ratio <- if (v$col == "logrr") exp(v$val) else v$val
      risk <- if (src[i] == "rr") ratio * br[i] else br[i] - v$val
      if (!is.finite(risk)) next
      if (risk >= 1 || risk <= 0) {
        add(i, m, "exposed_risk_out_of_range", sprintf("[INFO] %sunder measure = '%s': %s",
            lead_of(i), m_lab, .exposed_risk_txt(br[i])))
      } else if (src[i] == "rr" && measure == "logor" && grant_rr[i]) {
        # Grant's transform reads the upper bound of the interval the route built too, which
        # leaves the domain first (the warning of the route says so): the bound of the frame,
        # in the labelling of the value entered (before reverse_rr)
        se_fr <- if ("logrr_se" %in% names(fr)) suppressWarnings(as.numeric(fr$logrr_se))[i] else NA_real_
        up_risk <- ratio * exp(stats::qnorm(.975) * se_fr) * br[i]
        if (is.finite(up_risk) && up_risk >= 1) {
          add(i, m, "exposed_risk_bound_out_of_range", sprintf("[INFO] %sunder measure = '%s': %s",
              lead_of(i), m_lab, .exposed_risk_bound_txt(br[i])))
        }
      }
    }
    # The t or F that compares the changes of the two groups (R/es_from_CHANGE_T.R), the
    # difference of the mean changes and a d or g of the changes (R/es_from_CHANGE_D.R), read on
    # what the route returned.
    # (a) A value whose sign contradicts the two mean changes of its row: the route gives nothing
    # and marks the row (attr "sign_conflict"). The note is the message convert_df() writes on
    # every such row, whatever the other routes give.
    if (m %in% .change_pooled_routes()) {
      sc <- attr(fr, "sign_conflict", exact = TRUE)
      if (length(sc) == n && measure %in% .change_t_measures()) {
        for (i in which(sc %in% TRUE & !gives)) {
          add(i, m, "change_sign_conflict", .change_sign_conflict_msg(x, i, .change_signed_col(m)))
        }
      }
      # (b) Under md, a mean difference without its standard error: the standard error is read
      # as |difference| / t, which a t of 0 (a p-value of 1) or a difference of 0 does not give.
      # The row gives a standardized mean difference under d or g. Not the difference of the mean
      # changes entered as such, whose md and standard error are those of the md routes.
      # The reason is the route's own (attr "md_no_se" of .change_t_worker()): the record copied the
      # route's condition on the group sizes, and a t of 0 beside a group size between 1 and 2 had no
      # line (yD-01, lot 3 of 2.0.2). A group of fewer than 2 ("small_n") is not this cause.
      md_why <- attr(fr, "md_no_se", exact = TRUE)
      if (measure == "md" && all(c("md", "md_se") %in% names(fr)) && !m %in% .md_change_routes() &&
          length(md_why) == n) {
        md_fr <- suppressWarnings(as.numeric(fr$md)); se_fr <- suppressWarnings(as.numeric(fr$md_se))
        for (i in which(is.finite(md_fr) & !is.finite(se_fr) & !gives & md_why %in% c("t0", "diff0"))) {
          cited <- cite(i, c(.no_est_inputs(m, x, i, mc),
                             intersect(c("mean_change_exp", "mean_change_nexp"), names(x))))
          why <- if (md_why[i] == "diff0") {
            "a difference of 0 between the two mean changes gives it no standard error"
          } else if (m %in% .change_d_routes()) {
            "a d or g of 0 gives it no standard error"
          } else {
            "a statistic of exactly no difference (a t or an F of 0, a p-value of 1) gives it no standard error"
          }
          d_ok <- .frame_gives(fr, "d")[i]
          add(i, m, "change_t_no_md_se", sprintf(paste0(
            "[INFO] %s under measure = 'md': the standard error of the mean difference is read as ",
            "|difference| / t, and %s, so the row gives no effect size%s"), cited, why,
            if (d_ok) " (it gives a standardized mean difference under measure = 'd')" else ""))
        }
      }
    }
    # Under z, a standardized mean difference whose biserial correlation lies outside -1 to 1
    # (smd_to_cor = "viechtbauer" at a large d, a small group or a statistic on one degree of
    # freedom): that correlation has no Fisher's z, whatever is added to the row. Read on the frame,
    # as .user_cor_out() reads it for an entered value (the user reason "cor_out_of_range", bB-02),
    # on a route whose frame gives the d and a correlation beyond 1 in absolute value (a 2x2 table
    # with an empty cell, whose tetrachoric correlation is -1 or 1, has its own line above). Before,
    # only the notice of convert_df() on the biserial correlation named such a row, and the guidance
    # asked for a cov_outcome_r that, added, gave no z (Q-R2-1, lot 3 of 2.0.2, the maintainer's
    # answer of 2026-12-02).
    if (measure == "z" && !m %in% .table_2x2_routes() && "r" %in% names(fr)) {
      r_fr <- suppressWarnings(as.numeric(fr$r))
      d_fr <- .frame_gives(fr, "d")
      for (i in which(.user_cor_out(fr, "z") & is.finite(r_fr) & abs(r_fr) > 1 & d_fr & !gives)) {
        # (the note cites the group sizes, on which the bound of the biserial correlation depends,
        # and no value of the route: the routes of one row share it, one note per row)
        both <- is.finite(num("n_exp")[i]) && is.finite(num("n_nexp")[i])
        sz <- c("n_exp", "n_nexp", if (!both) "n_sample")
        sz <- sz[is.finite(vapply(sz, function(cc) num(cc)[i], numeric(1)))]
        cited <- cite(i, sz)
        add(i, m, "cor_out_of_range", sprintf(paste0(
          "[INFO] Under measure = 'z'%s, the standardized mean difference of this row has a biserial ",
          "correlation outside -1 to 1, which has no Fisher's z, so the row gives no effect size (it ",
          "gives a d under measure = 'd')"), if (nzchar(cited)) paste0(" with ", cited) else ""))
      }
    }
    # a logistic-regression statistic read on a risk ratio (a log-binomial or modified Poisson
    # model) under a standardized measure or a correlation: the package converts only an odds
    # ratio to them (fC-04 of the verification of 2026-11-22: the complete row ended on the text of
    # a cause the input checks do not name)
    if (m == "logreg_t" && measure %in% c("d", "g", "r", "z")) {
      for (i in which(src %in% "rr" & .frame_gives(fr, "logrr") & !gives)) {
        add(i, m, "logreg_rr_no_smd", sprintf(paste0(
          "[INFO] 'logreg_t' = %s with %sunder measure = '%s': a statistic of a model read on a risk ",
          "ratio gives no standardized mean difference or correlation (only an odds ratio converts to ",
          "them), so the row gives no effect size (it gives a risk ratio under measure = 'rr')"),
          format(num("logreg_t")[i], digits = 7), lead_of(i), m_lab))
      }
    }
  }
  if (!length(out)) return(.no_estimate_empty())
  rec <- do.call(rbind, out)
  # the route from the cases and the group sizes, withdrawn where both sizes come from the four
  # cells, reads the same table as the "2x2" route: same cause, same note
  if (!is.null(sum_withdrawn)) {
    tw <- rec[rec$method == "2x2" & sum_withdrawn[rec$row] %in% TRUE, , drop = FALSE]
    if (nrow(tw)) {
      tw$method <- "2x2_sum"
      rec <- rbind(rec, tw)
    }
  }
  rec <- rec[!bad_row[rec$row] & !.has_estimate_at(has, rec$row, rec$scope, split_adjusted), , drop = FALSE]
  if (!nrow(rec)) return(.no_estimate_empty())
  rec$cols <- vapply(rec$note, .no_est_note_cols, character(1), cols_x = names(x), USE.NAMES = FALSE)
  rec <- rec[order(rec$row), c("row", "scope", "method", "cause", "cols", "note"), drop = FALSE]
  rownames(rec) <- NULL
  rec
}
