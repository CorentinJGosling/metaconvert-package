################# WITHIN-GROUP d / g REPORTED BY THE STUDY ##############
# A within-group Cohen's d or Hedges' g that a study reports as such, with no interval.
# Between groups such a value goes in `cohen_d` / `hedges_g`; within a group it had no
# column: those two are not read under dw / gw / mdw, and `user_es_crude` needs a
# standard error or an interval (and names the value under scrutiny, not a statistic of
# the study). Four routes, on the model of the paired t ones.
#
# No arithmetic of their own: the reported value is expressed as the paired t that would
# give it and handed to the paired t route, so the standardization, the variances, the
# n >= 2 guard and the intervals are those of .paired_t_to_smd() by construction.
#   g reported:        d = g / J(n - 1)
#   "change_score":    t = d sqrt(n)                   (d_z, the d of the paired t)
#   "raw_score":       t = d sqrt(n / (2 (1 - r)))     (an SD of the raw scores, or d_rm)
# The standardizer of the reported value has no default: a d_z of 1.0 is 0.63 on the
# raw-score metric at r = 0.8, and nothing in the value says which of the two it is.
#
# This file holds its own label table and helpers on purpose: internal_labels.R,
# internal_guards.R and internal_multiple_formulas.R are in the provenance of the
# simulation aggregates, and an edit there would mark up to 41 of them stale.

#' Synonyms of the standardizer of a reported within-group d or g
#'
#' Keyed as by .label_key() (lower case, accents folded, letters only). "change_score":
#' the SD of the change scores (d_z). "raw_score": an SD of the raw scores (baseline,
#' follow-up, their average or pooled value) or the change SD rescaled to that metric
#' (d_rm); all of these are on the raw-score metric, the one distinction the conversion
#' needs.
#' @noRd
.paired_d_type_map <- c(
  changescore = "change_score", changescores = "change_score", change = "change_score",
  changesd = "change_score", sdchange = "change_score", sdofchange = "change_score",
  sdofthechange = "change_score", sdofchangescores = "change_score",
  sdofthechangescores = "change_score", changescoresd = "change_score",
  difference = "change_score", differencescore = "change_score",
  differencescores = "change_score", sddiff = "change_score", sddifference = "change_score",
  sdofdifferences = "change_score", sdofthedifferences = "change_score",
  sdofthedifference = "change_score", dz = "change_score", cohensdz = "change_score",
  cohendz = "change_score", gz = "change_score", morrisdz = "change_score",
  pairedt = "change_score", pairedttest = "change_score", smcc = "change_score",
  changement = "change_score", sdduchangement = "change_score",
  sdchangement = "change_score", scoredechangement = "change_score",
  rawscore = "raw_score", rawscores = "raw_score", raw = "raw_score", rawsd = "raw_score",
  sdraw = "raw_score", rawscoresd = "raw_score", sdofrawscores = "raw_score",
  sdoftherawscores = "raw_score", drm = "raw_score", cohensdrm = "raw_score",
  morrisdrm = "raw_score", cooper = "raw_score", dav = "raw_score", cohensdav = "raw_score",
  morrisdav = "raw_score", bonett = "raw_score", becker = "raw_score",
  baseline = "raw_score", baselinesd = "raw_score", sdbaseline = "raw_score",
  pre = "raw_score", presd = "raw_score", sdpre = "raw_score", pretest = "raw_score",
  pretestsd = "raw_score", post = "raw_score", postsd = "raw_score", sdpost = "raw_score",
  posttest = "raw_score", posttestsd = "raw_score", followup = "raw_score",
  followupsd = "raw_score", sdfollowup = "raw_score", average = "raw_score",
  averagesd = "raw_score", avg = "raw_score", avgsd = "raw_score", meansd = "raw_score",
  pooled = "raw_score", pooledsd = "raw_score", sdpooled = "raw_score",
  smcr = "raw_score", smcrh = "raw_score", smcrp = "raw_score", smcrph = "raw_score",
  scoresbruts = "raw_score", scorebrut = "raw_score", brut = "raw_score", bruts = "raw_score",
  sdbrute = "raw_score", sdbrut = "raw_score", initiale = "raw_score",
  sdinitiale = "raw_score", finale = "raw_score", sdfinale = "raw_score",
  moyenne = "raw_score", sdmoyenne = "raw_score", groupee = "raw_score",
  sdgroupee = "raw_score")

#' Normalise paired_d_type: "change_score", "raw_score", or NA
#'
#' NA for an empty cell, for a cell saying the standardizer was not reported and for a
#' label the table cannot read: the three give no effect size. Idempotent.
#' @noRd
.normalise_paired_d_type <- function(x) {
  .label_resolve(x, .paired_d_type_map)$out
}

#' Resolve paired_d_type inside a route, and say which rows it leaves without an estimate
#'
#' One warning per call, with the same text on the four routes when no label is
#' unreadable (convert_df() stores the column normalised and shows a repeated warning
#' once).
#' @param type the cells, one per row
#' @param has_value logical, TRUE where the row reports a within-group d or g
#' @return character vector: "change_score", "raw_score" or NA
#' @noRd
.paired_d_type_or_warn <- function(type, has_value) {
  r <- .label_resolve(type, .paired_d_type_map)
  no_type <- has_value & is.na(r$out)
  if (any(no_type)) {
    unread <- unique(r$raw[r$bad & has_value])
    warning(
      if (length(unread)) paste0("Unrecognised 'paired_d_type' value(s) '",
                                 paste(unread, collapse = "', '"), "', read as missing. "),
      "No effect size is computed from a within-group d or g ('paired_d_exp', ",
      "'paired_d_nexp', 'paired_g_exp', 'paired_g_nexp') where 'paired_d_type' is ",
      "missing: state how the reported value was standardized, 'change_score' (by the ",
      "SD of the change, d_z) or 'raw_score' (by an SD of the raw scores: baseline, ",
      "follow-up, average or pooled SD, or d_rm).", call. = FALSE)
  }
  r$out
}

#' The paired t statistic that gives a reported within-group d or g
#'
#' @param es the reported d or g
#' @param n the group size
#' @param r the pre-post correlation, already guarded (NA outside (-1, 1))
#' @param type "change_score", "raw_score" or NA
#' @param hedges TRUE when `es` is a Hedges' g (corrected on n - 1 degrees of freedom)
#' @return the equivalent paired t, NA where the type is missing, where the raw-score
#'   conversion has no usable r, or where n < 2
#' @noRd
.paired_smd_to_t <- function(es, n, r, type, hedges = FALSE) {
  n_ok <- ifelse(is.finite(n) & n >= 2, n, NA_real_)
  # the warning for df <= 1 is raised once, by .paired_t_to_smd()
  d <- if (isTRUE(hedges)) es / suppressWarnings(.d_j(n_ok - 1)) else es
  ifelse(type %in% "change_score", d * sqrt(n_ok),
         ifelse(type %in% "raw_score", d * sqrt(n_ok / (2 * (1 - r))), NA_real_))
}

#' pre_post_to_smd of a reported within-group d or g: "morris_drm" or "morris_dz"
#' @noRd
.validate_paired_d_method <- function(pre_post_to_smd, fn) {
  tryCatch(
    .validate_pre_post_to_smd(pre_post_to_smd,
                              allowed_methods = c("morris_drm", "morris_dz"),
                              context = "paired_d", func_name = fn),
    error = function(e) {
      stop(paste0(
        sub("\\s+$", "", conditionMessage(e)), "\n\n",
        "A within-group d or g reported by a study can be returned on two metrics:\n\n",
        "  - 'morris_drm' (alias: 'cooper'): raw-score metric (default)\n",
        "  - 'morris_dz': change-score metric\n\n",
        "Other methods not applicable:\n",
        "  - 'bonett', 'morris_dav': require the separate pre and post SDs, which a\n",
        "    reported d or g does not carry.\n\n",
        "When the requested metric is not that of the reported value ('paired_d_type'),\n",
        "the value is converted with the pre-post correlation."
      ), call. = FALSE)
    })
}

#' Worker of the two single-group routes
#' @noRd
.paired_smd_single_group <- function(es, n_exp, paired_d_type, r_pre_post_exp,
                                     smd_to_cor, smd_var, pre_post_to_smd, reverse,
                                     hedges, fn) {
  es_nm <- if (hedges) "paired_g_exp" else "paired_d_exp"
  rev_nm <- if (hedges) "reverse_paired_g" else "reverse_paired_d"
  if (is.null(reverse)) reverse <- FALSE
  if (is.null(paired_d_type)) paired_d_type <- NA_character_
  a <- stats::setNames(list(es, n_exp, paired_d_type, r_pre_post_exp, reverse),
                       c(es_nm, "n_exp", "paired_d_type", "r_pre_post_exp", rev_nm))
  a <- .recycle_rows(a, .n_rows(es, n_exp, paired_d_type, r_pre_post_exp, reverse), fn)
  es <- a[[1]]; n_exp <- a[[2]]; r_pre_post_exp <- a[[4]]
  # a flag given as text is read as convert_df() reads its cell (yC-01, 2026-11-29)
  reverse <- .read_flag_argument(a[[5]], rev_nm, fn)
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8

  pre_post_to_smd <- .validate_paired_d_method(pre_post_to_smd, fn)
  type <- .paired_d_type_or_warn(a[[3]], has_value = !is.na(es))

  t_eq <- .paired_smd_to_t(es, n_exp, .guard_r_pre_post(r_pre_post_exp), type, hedges)

  out <- es_from_paired_t_single_group(
    paired_t_exp = t_eq, n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse_paired_t = reverse
  )
  out$info_used <- if (hedges) "paired_g_single_group" else "paired_d_single_group"
  out
}

#' Worker of the two two-group routes
#' @noRd
.paired_smd_two_groups <- function(es_exp, es_nexp, n_exp, n_nexp, paired_d_type,
                                   r_pre_post_exp, r_pre_post_nexp,
                                   smd_to_cor, smd_var, pre_post_to_smd, reverse,
                                   hedges, fn) {
  es_nm <- if (hedges) c("paired_g_exp", "paired_g_nexp") else c("paired_d_exp", "paired_d_nexp")
  rev_nm <- if (hedges) "reverse_paired_g" else "reverse_paired_d"
  if (is.null(reverse)) reverse <- FALSE
  if (is.null(paired_d_type)) paired_d_type <- NA_character_
  if (is.null(r_pre_post_exp)) r_pre_post_exp <- 0.8
  if (is.null(r_pre_post_nexp)) r_pre_post_nexp <- 0.8
  a <- stats::setNames(
    list(es_exp, es_nexp, n_exp, n_nexp, paired_d_type, r_pre_post_exp, r_pre_post_nexp, reverse),
    c(es_nm, "n_exp", "n_nexp", "paired_d_type", "r_pre_post_exp", "r_pre_post_nexp", rev_nm))
  a <- .recycle_rows(a, .n_rows(es_exp, es_nexp, n_exp, n_nexp, paired_d_type,
                                r_pre_post_exp, r_pre_post_nexp, reverse), fn)
  es_exp <- a[[1]]; es_nexp <- a[[2]]; n_exp <- a[[3]]; n_nexp <- a[[4]]
  r_pre_post_exp <- a[[6]]; r_pre_post_nexp <- a[[7]]
  # a flag given as text is read as convert_df() reads its cell (yC-01, 2026-11-29)
  reverse <- .read_flag_argument(a[[8]], rev_nm, fn)
  r_pre_post_exp[is.na(r_pre_post_exp)] <- 0.8
  r_pre_post_nexp[is.na(r_pre_post_nexp)] <- 0.8

  pre_post_to_smd <- .validate_paired_d_method(pre_post_to_smd, fn)
  type <- .paired_d_type_or_warn(a[[5]], has_value = !is.na(es_exp) | !is.na(es_nexp))

  t_exp <- .paired_smd_to_t(es_exp, n_exp, .guard_r_pre_post(r_pre_post_exp), type, hedges)
  t_nexp <- .paired_smd_to_t(es_nexp, n_nexp, .guard_r_pre_post(r_pre_post_nexp), type, hedges)

  out <- es_from_paired_t(
    paired_t_exp = t_exp, paired_t_nexp = t_nexp, n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse_paired_t = reverse
  )
  out$info_used <- if (hedges) "paired_g" else "paired_d"
  out
}


#' Convert the within-group Cohen's d of a single group
#'
#' @param paired_d_exp Within-group Cohen's d reported by the study, the mean change from
#'   baseline to follow-up divided by a standard deviation (see `paired_d_type`)
#' @param n_exp Number of participants in the group
#' @param paired_d_type Standard deviation behind the reported value, `"change_score"` for
#'   the SD of the change (a d often written d_z) or `"raw_score"` for an SD of the raw
#'   scores (see Details). There is no default, and a value without a type gives no effect
#'   size
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the
#'   default) for the raw-score metric or `"morris_dz"` for the SD of the change.
#'   `"cooper"` is also called `"morris_drm"`, and a reported value of the other type is
#'   converted with the pre-post correlation (see Details)
#' @param reverse_paired_d If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads a within-group Cohen's d reported by a study and returns a
#' within-group Cohen's d (Dw) and Hedges' g (Gw). With the default hierarchy,
#' [convert_df()] uses it only for a row where no other within-group statistic gives an
#' estimate (the pre-post means with their dispersion, a mean change with its dispersion or
#' its p-value, or a paired t statistic).
#'
#' In [convert_df()], a d of the opposite sign to the mean change of its group gives no
#' effect size when the t it implies is above 2 in absolute value. Below, it keeps its
#' effect size and the row carries a note.
#'
#' ## Two kinds of standard deviation
#' Studies divide the mean change by the SD of the change or by an SD of the raw scores
#' \deqn{d\_z = \frac{mean\_change}{SD\_change} \qquad d\_raw = \frac{mean\_change}{SD\_raw}}
#' The SD of the raw scores can be the baseline SD, the follow-up SD, their average or
#' pooled value, or the SD of the change rescaled to the raw-score metric (the d_rm of
#' Morris and DeShon, 2002).
#'
#' With equal SDs at baseline and follow-up
#' \deqn{d\_z = \frac{d\_raw}{\sqrt{2 (1 - r)}}}
#'
#' The two agree only at a pre-post correlation of 0.5, and at 0.8 a d_z of 1.0 is 0.63
#' on the raw-score metric. Nothing in the value tells which one a study used, so
#' `paired_d_type` has no default.
#'
#' ## Calculations
#' The reported value is converted to the paired t statistic it implies, and the
#' calculations of [es_from_paired_t_single_group()] are applied to that t. With d the
#' reported value and n the group size, the estimates and their variances are these.
#'
#' | `paired_d_type` | `pre_post_to_smd` | Estimate | Variance |
#' |---|---|---|---|
#' | `"change_score"` | `"morris_dz"` | d | \eqn{1/n + d^2/(2n)} |
#' | `"change_score"` | `"cooper"` | \eqn{d\_rm = d \sqrt{2(1 - r)}} | \eqn{2(1 - r)/n + d\_rm^2/(2n)} |
#' | `"raw_score"` | `"cooper"` | d | \eqn{2(1 - r)/n + d^2/(2n)} |
#' | `"raw_score"` | `"morris_dz"` | \eqn{d\_z = d / \sqrt{2(1 - r)}} | \eqn{1/n + d\_z^2/(2n)} |
#'
#' These are the variances of d under the default `smd_var = "borenstein"`, and the
#' variance of g is \eqn{J^2} times that of d. With `smd_var = "hedges_olkin"`, the variance
#' of g takes g in place of d, as in [es_from_paired_t_single_group()].
#'
#' The pre-post correlation enters every case but the first, and 0.8 is used when
#' `r_pre_post_exp` is missing. Run sensitivity analyses with other plausible values.
#'
#' A `"raw_score"` value is taken as d_rm, whichever SD of the raw scores the study used.
#' Its conversion to the change-score metric and its standard error are therefore exact
#' only when the baseline and follow-up SDs are equal.
#'
#' Hedges' g applies the correction J on \eqn{n\_exp - 1} degrees of freedom, and the
#' other measures are derived as in [es_from_cohen_d()]. The raw mean difference cannot be
#' recovered from a standardized value, so it is `NA`.
#'
#' A standardized difference between the change scores of two groups is not a
#' within-group d. Enter it in `cohen_d_change`, with `cohen_d_change_type` (see
#' [es_from_cohen_d_change()]).
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: within-group Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_d_single_group
#'
#' @md
#'
#' @examples
#' # a d_z of 0.45, returned on the change-score metric
#' es_from_paired_d_single_group(
#'   paired_d_exp = 0.45, n_exp = 30,
#'   paired_d_type = "change_score", pre_post_to_smd = "morris_dz"
#' )
#' # the same value, converted to the raw-score metric with a pre-post correlation of 0.6
#' es_from_paired_d_single_group(
#'   paired_d_exp = 0.45, n_exp = 30,
#'   paired_d_type = "change_score", r_pre_post_exp = 0.6
#' )
es_from_paired_d_single_group <- function(paired_d_exp, n_exp, paired_d_type,
                                          r_pre_post_exp = 0.8,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_paired_d) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_d_exp", "n_exp", "r_pre_post_exp"), environment(), "es_from_paired_d_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  .paired_smd_single_group(
    es = paired_d_exp, n_exp = n_exp,
    paired_d_type = if (missing(paired_d_type)) NULL else paired_d_type,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_paired_d)) NULL else reverse_paired_d,
    hedges = FALSE, fn = "es_from_paired_d_single_group"
  )
}

#' Convert the within-group Hedges' g of a single group
#'
#' @param paired_g_exp Within-group Hedges' g reported by the study, the mean change from
#'   baseline to follow-up divided by a standard deviation (see `paired_d_type`) and
#'   corrected on \eqn{n\_exp - 1} degrees of freedom
#' @param n_exp Number of participants in the group
#' @param paired_d_type Standard deviation behind the reported value, `"change_score"` for
#'   the SD of the change or `"raw_score"` for an SD of the raw scores (see
#'   [es_from_paired_d_single_group()]). There is no default, and a value without a type
#'   gives no effect size
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the
#'   default) for the raw-score metric or `"morris_dz"` for the SD of the change.
#'   `"cooper"` is also called `"morris_drm"`, and a reported value of the other type is
#'   converted with the pre-post correlation (see [es_from_paired_d_single_group()])
#' @param reverse_paired_g If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads a within-group Hedges' g reported by a study and returns a
#' within-group Cohen's d (Dw) and Hedges' g (Gw). The reported g is converted to a
#' Cohen's d, and the calculations of [es_from_paired_d_single_group()] are applied
#' (Morris and DeShon, 2002)
#' \deqn{paired\_d\_exp = \frac{paired\_g\_exp}{J(n\_exp - 1)}}
#'
#' In [convert_df()], a g of the opposite sign to the mean change of its group gives no
#' effect size when the t it implies is above 2 in absolute value. Below, it keeps its
#' effect size and the row carries a note.
#'
#' The function assumes the correction of a within-group effect, on \eqn{n\_exp - 1}
#' degrees of freedom. Some studies entered the baseline and the follow-up as two
#' independent groups, and corrected their g on \eqn{2 n\_exp - 2} degrees of freedom.
#'
#' Such a g gives here a d about 5% too large with 10 participants and 1% with 30
#'
#' A standardized difference between the change scores of two groups is not a
#' within-group g. Enter it in `hedges_g_change`, with `cohen_d_change_type` (see
#' [es_from_hedges_g_change()]).
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' The within-group SMDs (Dw, Gw) are in the `d` and `g` columns, and the within-group
#' mean difference, when it can be computed, in the `mdw` columns
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Dw + Gw\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: within-group Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_g_single_group
#'
#' @md
#'
#' @examples
#' es_from_paired_g_single_group(
#'   paired_g_exp = 0.62, n_exp = 25,
#'   paired_d_type = "change_score", pre_post_to_smd = "morris_dz"
#' )
es_from_paired_g_single_group <- function(paired_g_exp, n_exp, paired_d_type,
                                          r_pre_post_exp = 0.8,
                                          smd_to_cor = "viechtbauer", smd_var = "borenstein",
                                          pre_post_to_smd = "cooper",
                                          reverse_paired_g) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_g_exp", "n_exp", "r_pre_post_exp"), environment(), "es_from_paired_g_single_group")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  .paired_smd_single_group(
    es = paired_g_exp, n_exp = n_exp,
    paired_d_type = if (missing(paired_d_type)) NULL else paired_d_type,
    r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_paired_g)) NULL else reverse_paired_g,
    hedges = TRUE, fn = "es_from_paired_g_single_group"
  )
}

#' Convert the within-group Cohen's d of two groups
#'
#' @param paired_d_exp Within-group Cohen's d of the exposed group reported by the study,
#'   its mean change divided by a standard deviation (see `paired_d_type`)
#' @param paired_d_nexp Within-group Cohen's d of the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param paired_d_type Standard deviation behind the two reported values,
#'   `"change_score"` for the SD of the change or `"raw_score"` for an SD of the raw scores
#'   (see [es_from_paired_d_single_group()]). There is no default, and a row without a
#'   type gives no effect size
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the
#'   default) for the raw-score metric or `"morris_dz"` for the SD of the change.
#'   `"cooper"` is also called `"morris_drm"`, and reported values of the other type are
#'   converted with the pre-post correlations (see [es_from_paired_d_single_group()])
#' @param reverse_paired_d If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the within-group Cohen's d that a study reports for each of two
#' independent groups, and returns a Cohen's d (D) and a Hedges' g (G) comparing them. The
#' odds ratio (OR) and the correlations (R, Z) are converted from the Cohen's d.
#'
#' In [convert_df()], a d of the opposite sign to the mean change of its group gives no
#' effect size when the t it implies is above 2 in absolute value. Below, it keeps its
#' effect size and the row carries a note.
#'
#' Each value is put on the standardizer requested by `pre_post_to_smd` (Morris and
#' DeShon, 2002), as in [es_from_paired_d_single_group()]. The two are then subtracted,
#' and their variances added
#' \deqn{cohen\_d = d\_exp - d\_nexp \qquad d\_se = \sqrt{cohen\_d\_se\_exp^2 + cohen\_d\_se\_nexp^2}}
#'
#' Each group keeps its own SD, as with a paired t statistic, because two within-group d
#' values do not give the ratio of the SDs. There is therefore no `pool_sd` argument, and
#' [es_from_means_sd_pre_post()] or [es_from_mean_change_sd()] are preferable when the SDs
#' of the groups are reported.
#'
#' The pre-post correlations enter the result unless the values are of the
#' `"change_score"` type and `pre_post_to_smd = "morris_dz"`. When they are missing, 0.8
#' is used, so run sensitivity analyses with other plausible values.
#'
#' A standardized difference between the change scores of two groups is not a
#' within-group d. Enter it in `cohen_d_change`, with `cohen_d_change_type` (see
#' [es_from_cohen_d_change()]).
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: within-group Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_d
#'
#' @md
#'
#' @examples
#' es_from_paired_d(
#'   paired_d_exp = 0.80, paired_d_nexp = 0.25, n_exp = 20, n_nexp = 22,
#'   paired_d_type = "raw_score"
#' )
es_from_paired_d <- function(paired_d_exp, paired_d_nexp, n_exp, n_nexp, paired_d_type,
                             r_pre_post_exp, r_pre_post_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             pre_post_to_smd = "cooper",
                             reverse_paired_d) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_d_exp", "paired_d_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_d")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .paired_smd_two_groups(
    es_exp = paired_d_exp, es_nexp = paired_d_nexp, n_exp = n_exp, n_nexp = n_nexp,
    paired_d_type = if (missing(paired_d_type)) NULL else paired_d_type,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_paired_d)) NULL else reverse_paired_d,
    hedges = FALSE, fn = "es_from_paired_d"
  )
}

#' Convert the within-group Hedges' g of two groups
#'
#' @param paired_g_exp Within-group Hedges' g of the exposed group reported by the study,
#'   its mean change divided by a standard deviation (see `paired_d_type`) and corrected
#'   on \eqn{n\_exp - 1} degrees of freedom
#' @param paired_g_nexp Within-group Hedges' g of the non-exposed group, corrected on
#'   \eqn{n\_nexp - 1} degrees of freedom
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param paired_d_type Standard deviation behind the two reported values,
#'   `"change_score"` for the SD of the change or `"raw_score"` for an SD of the raw scores
#'   (see [es_from_paired_d_single_group()]). There is no default, and a row without a
#'   type gives no effect size
#' @param r_pre_post_exp Correlation between the baseline and follow-up scores of the
#'   exposed group, 0.8 when missing
#' @param r_pre_post_nexp Correlation between the baseline and follow-up scores of the
#'   non-exposed group, 0.8 when missing
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param pre_post_to_smd Standardizer of the effect size returned, `"cooper"` (the
#'   default) for the raw-score metric or `"morris_dz"` for the SD of the change.
#'   `"cooper"` is also called `"morris_drm"`, and reported values of the other type are
#'   converted with the pre-post correlations (see [es_from_paired_d_single_group()])
#' @param reverse_paired_g If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function reads the within-group Hedges' g that a study reports for each of two
#' independent groups, and returns a Cohen's d (D) and a Hedges' g (G) comparing them. Each
#' g is converted to a Cohen's d, and the calculations of [es_from_paired_d()] are applied
#' (Morris and DeShon, 2002)
#' \deqn{paired\_d\_exp = \frac{paired\_g\_exp}{J(n\_exp - 1)} \qquad paired\_d\_nexp = \frac{paired\_g\_nexp}{J(n\_nexp - 1)}}
#'
#' In [convert_df()], a g of the opposite sign to the mean change of its group gives no
#' effect size when the t it implies is above 2 in absolute value. Below, it keeps its
#' effect size and the row carries a note.
#'
#' The function assumes the correction of a within-group effect, on \eqn{n - 1} degrees of
#' freedom in each group. Some studies entered the baseline and the follow-up of a group as
#' two independent groups, and corrected their g on \eqn{2n - 2} degrees of freedom.
#'
#' Such a g gives here a d about 5% too large with 10 participants and 1% with 30
#'
#' A standardized difference between the change scores of two groups is not a
#' within-group g. Enter it in `hedges_g_change`, with `cohen_d_change_type` (see
#' [es_from_hedges_g_change()]).
#'
#' @references
#' Morris, S. B., & DeShon, R. P. (2002). Combining effect size estimates in meta-analysis with repeated measures and independent-groups designs. Psychological Methods, 7(1), 105-125. https://doi.org/10.1037/1082-989X.7.1.105
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Paired: within-group Cohen's d or Hedges' g'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_paired_g
#'
#' @md
#'
#' @examples
#' es_from_paired_g(
#'   paired_g_exp = 0.78, paired_g_nexp = 0.24, n_exp = 20, n_nexp = 22,
#'   paired_d_type = "raw_score"
#' )
es_from_paired_g <- function(paired_g_exp, paired_g_nexp, n_exp, n_nexp, paired_d_type,
                             r_pre_post_exp, r_pre_post_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein",
                             pre_post_to_smd = "cooper",
                             reverse_paired_g) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("paired_g_exp", "paired_g_nexp", "n_exp", "n_nexp", "r_pre_post_exp",
                        "r_pre_post_nexp"), environment(), "es_from_paired_g")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  .paired_smd_two_groups(
    es_exp = paired_g_exp, es_nexp = paired_g_nexp, n_exp = n_exp, n_nexp = n_nexp,
    paired_d_type = if (missing(paired_d_type)) NULL else paired_d_type,
    r_pre_post_exp = if (missing(r_pre_post_exp)) NULL else r_pre_post_exp,
    r_pre_post_nexp = if (missing(r_pre_post_nexp)) NULL else r_pre_post_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse = if (missing(reverse_paired_g)) NULL else reverse_paired_g,
    hedges = TRUE, fn = "es_from_paired_g"
  )
}
