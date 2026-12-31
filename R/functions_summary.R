#' Keep one placeholder row for comparisons no estimation route could reach.
#'
#' The long-format branches build the crude and adjusted pools with two separate
#' \code{.generate_df()} calls and then drop every row whose \code{measure} is NA.
#' That deletes whole comparisons from the output: the row count no longer
#' matches the input, the console banner reports a vacuous
#' "ES estimated: n/n (100%)", and since \code{.add_es_guidance()} only writes
#' where \code{es} is NA, the entire \code{es_guidance} feature becomes
#' unreachable in these modes. Re-attach the untouched crude row for any
#' comparison that survived in neither pool.
#'
#' @noRd
.retain_unestimable <- function(res_transit, res_all) {
  missing_ids <- setdiff(res_all$row_id, res_transit$row_id)
  if (length(missing_ids) == 0) return(res_transit)
  filler <- res_all[res_all$row_id %in% missing_ids, , drop = FALSE]
  rbind(res_transit, filler)
}

#' @noRd
.compact_measure_label <- function(measure, exp, rel_method = NULL) {
  if (exp && measure == "logor") return("OR")
  if (exp && measure == "logrr") return("RR")
  if (exp && measure == "logirr") return("IRR")
  if (exp && measure == "loghr") return("HR")
  labels <- c(d = "d", g = "g", md = "MD", r = "r", z = "z",
              logor = "logOR", logrr = "logRR", logirr = "logIRR",
              loghr = "logHR",
              logvr = "logVR", logcvr = "logCVR",
              nnt = "NNT", rd = "RD", dw = "d_w", gw = "g_w", mdw = "MD_w",
              rp = "r_p", zp = "z_p",
              prop = "prop", alpha = "alpha", omega = "omega", icc = "ICC",
              sem = "SEM")
  base <- if (measure %in% names(labels)) unname(labels[measure]) else measure

  # The reliability and proportion measures are reported on an analysis scale rather
  # than on the coefficient scale, and the string has to say so. Under the default
  # alpha_to_es = "bonett" it would otherwise print
  # `alpha = -1.204 [-1.385, -1.023]`: an impossible alpha, labelled "alpha", with
  # the bounds in transformed order, ready to be pasted into a supplement. Name the
  # scale instead.
  scale_txt <- switch(measure,
    alpha = switch(as.character(rel_method),
                   bonett = "ln(1 - alpha)",
                   hakstian_whalen = "1 - (1 - alpha)^(1/3)", NULL),
    omega = switch(as.character(rel_method),
                   bonett = "ln(1 - omega)",
                   hakstian_whalen = "1 - (1 - omega)^(1/3)", NULL),
    icc   = switch(as.character(rel_method), bonett = "ln(1 - ICC)",
                   fisher_tf = "Fisher z: ln((1 + (k - 1) ICC) / (1 - ICC)) / 2", NULL),
    prop  = switch(as.character(rel_method),
                   logit = "logit", freeman_tukey = "Freeman-Tukey", NULL),
    sem   = switch(as.character(rel_method), log = "ln SEM", NULL),
    NULL)
  if (!is.null(scale_txt)) paste0(base, " [", scale_txt, "]") else base
}

.make_es_summary <- function(res, measure, exp, digits, suffix, rel_method = NULL) {
  es_col <- paste0("es", suffix)
  ci_lo_col <- paste0("es_ci_lo", suffix)
  ci_up_col <- paste0("es_ci_up", suffix)
  out_col <- paste0("es_summary", suffix)
  label <- .compact_measure_label(measure, exp, rel_method)
  lo <- suppressWarnings(as.numeric(as.character(res[[ci_lo_col]])))
  up <- suppressWarnings(as.numeric(as.character(res[[ci_up_col]])))
  # An interval missing by construction (the disjoint interval of an NNT whose risk
  # difference interval includes 0, a biserial correlation above 1) is said, not printed
  # "[NA, NA]" (broad audit of 59f8bb0, hH-07)
  ci_txt <- ifelse(!is.na(lo) & !is.na(up),
                   paste0(" [", round(lo, digits), ", ", round(up, digits), "]"),
                   " (no confidence interval)")

  res[[out_col]] <- ifelse(
    is.na(res[[es_col]]), NA_character_,
    paste0(label, " = ",
           round(as.numeric(as.character(res[[es_col]])), digits),
           ci_txt)
  )
  res
}

.make_es_consistency <- function(res, digits, suffix) {
  es_col <- paste0("es", suffix)
  n_est_col <- paste0("n_estimations", suffix)
  min_info_col <- paste0("min_info", suffix)
  min_val_col <- paste0("min_es_value", suffix)
  max_info_col <- paste0("max_info", suffix)
  max_val_col <- paste0("max_es_value", suffix)
  overlap_col <- paste0("overlap_min_max", suffix)
  disp_col <- paste0("dispersion_es", suffix)
  out_col <- paste0("es_consistency", suffix)

  n_est <- suppressWarnings(as.numeric(as.character(res[[n_est_col]])))
  overlap_raw <- suppressWarnings(as.numeric(as.character(res[[overlap_col]])))
  disp_raw <- suppressWarnings(as.numeric(as.character(res[[disp_col]])))
  min_val <- suppressWarnings(as.numeric(as.character(res[[min_val_col]])))
  max_val <- suppressWarnings(as.numeric(as.character(res[[max_val_col]])))

  res[[out_col]] <- ifelse(
    is.na(res[[es_col]]), NA_character_,
    ifelse(!is.na(n_est) & n_est > 1,
      paste0("min: ", res[[min_info_col]], " = ", round(min_val, digits),
             ", max: ", res[[max_info_col]], " = ", round(max_val, digits),
             # an overlap or a dispersion that cannot be computed (an interval missing by
             # construction) is left out rather than printed "NA" (hH-07)
             ifelse(is.na(overlap_raw), "", paste0(", overlap: ", round(overlap_raw * 100), "%")),
             # 'dispersion_es' is .dispersion_stat() = max|v - median(v)|, not a
             # sample SD (see the rationale at internal_generate_df.R). Label it
             # for what it is; this string is the one place a user reads it.
             ifelse(is.na(disp_raw), "", paste0(", max dev: ", round(disp_raw, digits)))),
      "")
  )
  res
}

# Round the diagnostic numeric columns for display.
#
# `es`, `se`, `es_ci_lo` and `es_ci_up` are not in this list, on purpose. They
# are the analysis columns: `se` becomes an inverse-variance weight the moment
# the result reaches rma(), so rounding it in the returned data.frame, rather
# than merely in the printout, corrupts every pooled estimate. At the default
# digits = 3 a Bonett-scale alpha SE of 0.0203460 comes back as 0.020, a 3.4%
# weight error on every study, and a raw-scale alpha SE of 0.00010173 comes back
# as exactly 0, at which point rma() aborts with "Division by zero when
# computing the inverse variance weights". Rounding for the reader is the job of
# the `es_summary` / `es_consistency` strings, which .make_es_summary() and
# .make_es_consistency() build at `digits` from these full-precision values.
.round_numeric_cols <- function(res, digits, suffix) {
  cols_to_round <- paste0(
    c("overlap_min_max", "diff_min_max", "dispersion_es",
      "min_es_value", "min_es_se", "min_es_ci_lo", "min_es_ci_up",
      "max_es_value", "max_es_se", "max_es_ci_lo", "max_es_ci_up"),
    suffix
  )
  for (col in cols_to_round) {
    if (!col %in% colnames(res)) next
    vals <- res[[col]]
    numeric_rows <- which(vals != "< 2 types of input data available")
    if (length(numeric_rows) > 0) {
      res[numeric_rows, col] <- round(
        as.numeric(as.character(vals[numeric_rows])), digits)
    }
  }
  res
}

#' Summarize a metaConvert object into a data frame of effect sizes
#'
#' @description
#' `summary()` turns the object returned by [convert_df()] into a data frame ready for
#' meta-analysis. By default it gives one row per comparison.
#'
#' Each row gives the main effect size with its standard error and 95% CI, the columns
#' that compare the calculation methods of the row, and the quality flags. For a row
#' without an effect size, a column lists the input columns it still needs.
#'
#' @param object An object of class `metaConvert` returned by [convert_df()]
#' @param digits Number of decimals of the text columns `es_summary` and `es_consistency`
#'   and of the columns that compare the methods (default 3). The columns `es`, `se`,
#'   `es_ci_lo` and `es_ci_up` are never rounded, because `se` becomes a weight in the
#'   meta-analysis
#' @param flags If `TRUE` (the default), the function adds the quality flags (see
#'   Details)
#' @param flag_options Named list of thresholds of the quality flags (see Details). It
#'   overrides the defaults and the values set in [convert_df()]. The options of the
#'   table "Checks of the input data" below have an effect only in [convert_df()]
#' @param guidance If `TRUE` (the default), the function adds the column `es_guidance`.
#'   For a row without an effect size, it lists the closest calculation methods and the
#'   input columns they still need
#' @param include_raw If `TRUE` (the default), the input columns follow the effect size
#'   columns
#' @param formulas If `TRUE`, the function reports how much each effect size depends on
#'   the choice of a conversion formula such as `or_to_rr` or `pre_post_to_smd`
#'   (default `FALSE`)
#'
#'   A `[FORMULA]` message is added to the rows concerned, and the table of
#'   [es_formulas()] is attached as the attribute `"formulas"`. Each alternative formula
#'   takes one more run of [convert_df()], so on a few hundred rows this can take a
#'   minute or more
#' @param ... Not used
#'
#' @details
#' For each row, `summary()` keeps the main effect size chosen by the `es_selected`
#' argument of [convert_df()]. It also compares the estimates of the calculation methods
#' of the row and adds the quality flags and the guidance.
#'
#' ## Quality flags
#'
#' Each message starts with its severity
#'
#' | Tag | Meaning |
#' |---|---|
#' | `[INVALID]` | The value is arithmetically impossible |
#' | `[UNUSUAL]` | The value is possible but rare. Check the extraction |
#' | `[DISCORDANT]` | Two calculation methods of the row disagree |
#' | `[INFO]` | A note that asks for no correction |
#'
#' The checks of the input data run in [convert_df()], and their messages appear in the
#' same column
#'
#' | Checks | What they detect |
#' |---|---|
#' | Numeric integrity | Inf or NaN values, a negative SE, an inverted CI, an effect size outside its CI, a CI with a width that does not match the SE, and an SE of zero |
#' | Bounds | A correlation, a proportion or a risk difference outside its range, a ratio of 0 or less, an NNT between -1 and 1, and a CI bound outside the range of its measure |
#' | Plausibility | A large SMD, correlation or log ratio, and a small sample |
#' | Outliers | An effect size or an SE far from those of the other rows |
#' | Agreement between methods | Estimates or SEs of one row that disagree, within-group effects that the pre/post data of their row cannot reproduce, and pools that mix standardizers or NNT types |
#' | SE and sample size | An SE too small or too large for the sample size, or below what the number of events allows |
#' | Direction | Significantly positive and significantly negative studies in one pool, and a row whose sign opposes most of its pool |
#' | Duplication | Several rows with one `study_id`, and two studies that report the same results |
#' | Columns not used | A within-group d or g without `paired_d_type`, a d or g of the changes of two groups without `cohen_d_change_type`, and a `cohen_d` or `hedges_g` under dw, gw or mdw |
#'
#' ## Flag options
#'
#' `flag_options` is a named list, and an option not given keeps its default. The
#' options `enable_cross_row`, `enable_informational` and `flag_group` act on the checks
#' of both functions, so pass them to [convert_df()] to change both.
#'
#' ### Plausibility of each effect size
#'
#' | Option | Default | Effect |
#' |---|---|---|
#' | `smd_max` | 3 | Largest absolute d or g, and largest mean difference in SDs |
#' | `smd_within_max` | `Inf` | Same limit for dw, gw and a within-group mean difference. There is none by default, because the change of one group over time is often several SDs |
#' | `r_max` | 0.95 | Largest absolute r |
#' | `log_or_max` | 5 | Largest absolute logOR, logRR, logIRR or logHR |
#' | `n_min` | 10 | A smaller sample gets a note with `enable_informational = TRUE` |
#' | `group_ratio_max` | 20 | Largest ratio of the larger group to the smaller one, for d, g, or, rr, nnt and rd |
#' | `alpha_max`, `icc_max`, `omega_max` | 0.99 | A larger coefficient is flagged as near-perfect |
#' | `se_event_floor` | `TRUE` | Flags a log odds ratio, a log hazard ratio or a log risk ratio with an SE below what its number of events, or of participants when the events are unknown, allows |
#' | `se_event_floor_margin`, `se_event_floor_min_events`, `se_event_floor_min_n` | 0.75, 4, 4 | Share of that smallest SE below which the SE is flagged, and smallest numbers of events and participants for the check |
#' | `se_two_group_floor` | `TRUE` | Compares the SE of a d or g entered by the user with the smallest SE that two independent groups allow, also when another method gives the estimate of the row |
#' | `se_two_group_floor_margin`, `se_two_group_floor_info` | 0.7, 0.8 | Shares of that smallest SE below which the row is flagged and below which it gets a note |
#' | `se_two_group_floor_small_n`, `se_two_group_floor_small_margin` | 12, 0.5 | With this number of participants in total or fewer, the row is flagged only below this lower share (see below) |
#'
#' The smallest SE is that of two independent groups. An adjusted analysis, change scores or a
#' crossover trial can go below it. The lower share is for the crossover trials, often very small.
#'
#' Without the number of events, the smallest SE of a ratio is that of the most favourable number
#' of events. An odds ratio needs 4 / sqrt(N) and a hazard ratio
#' 2 / sqrt(N) for two groups of the same size. A hazard ratio of 14 participants cannot have
#' an interval narrower than a factor of 2.9 on each side.
#'
#' To check the interval printed beside a d or g without using the value itself, enter
#' both in the `user_*_crude` columns and call [convert_df()] with
#' `es_selected = "hierarchy"` and `user_input_crude` at the end of `hierarchy`. The
#' effect size is then calculated from the other data of the row.
#'
#' ### Agreement between the methods of one row
#'
#' | Option | Default | Effect |
#' |---|---|---|
#' | `dispersion_max_smd`, `dispersion_max_r`, `dispersion_max_logor` | 0.5, 0.15, 1.0 | Largest deviation of the estimates from their median, for the SMDs, r and the log ratios |
#' | `diff_max_smd`, `diff_max_r`, `diff_max_logor` | 1.0, 0.3, 2.0 | Largest difference between the smallest and the largest estimate, for the same measures |
#' | `overlap_min` | 0.85 | Smallest overlap of their confidence intervals, between 0 and 1 |
#' | `overlap_min_diff_smd`, `overlap_min_diff_r`, `overlap_min_diff_logor`, `overlap_min_diff_prop`, `overlap_min_diff_rel` | 0.1, 0.03, 0.05, 0.01, 0.05 | Smallest difference between two estimates for their intervals to be compared, for the SMDs, r, the log ratios, proportions and risk differences, and mean differences (as a share of the larger value) |
#' | `overlap_alert_diff_smd` | 0.2 | For the SMDs, a low overlap is an alert from this difference between the two estimates, or below an overlap of 0.5, and a note otherwise |
#' | `estimand_gap_z`, `estimand_gap_z_small`, `estimand_gap_small_n`, `estimand_gap_med_n_max` | 3.89, 3.29, 40, 100 | Comparison of two estimates that measure different things (see below) |
#' | `se_route_ratio_max`, `se_route_ratio_max_empty_cell` | 2, 3 | Largest ratio between the SEs of two methods of a row (see below) |
#' | `pool_sd_diff_max` | 0.2 | With `pool_sd = FALSE`, a note gives both values of a two-group pre/post d or g when the two settings of `pool_sd` differ in sign or by more than this value (`Inf` switches the note off) |
#' | `r_implied_range`, `r_implied_tolerance`, `r_implied_share`, `r_implied_rel_tolerance` | `c(0, 0.95)`, 0.2, 0.75, 0.10 | Checks of a within-group effect entered by the user (see below) |
#' | `r_row_range`, `r_row_rel_tolerance` | `c(0, 0.99)`, 0.05 | Range of the pre-post correlation computed from the data of a row, and tolerance of an effect entered beside it (see below) |
#' | `direction_disagreement_min` | 0.1 | Smallest distance from the null for two estimates to be reported in opposite directions (in SDs for a mean difference) |
#' | `direction_gap_z` | 2.58 | Direction of an endpoint against a change estimate (see below) |
#' | `ignore_sign_reversal` | `FALSE` | With `TRUE`, when the two estimates of every row are exact reversals of each other, the reversal is taken as a coding of direction and not reported |
#'
#' #### Dispersion, range and overlap
#'
#' `dispersion_max_smd` and `diff_max_smd` also apply to the measures other than the SMDs, r
#' and the log ratios. The measures that no `overlap_min_diff` option covers have no smallest difference.
#'
#' Dispersion and range are not checked for md and mdw, because each study has its own
#' units. They are not checked for nnt either, because the NNT grows without limit as the
#' risk difference nears 0.
#'
#' A low overlap is reported only for two estimates from the same type of data that
#' differ by at least a quarter of the SE of their difference. Two intervals that do not
#' overlap at all are reported without these two conditions.
#'
#' Under d, g, dw and gw, a low overlap is a note when the two estimates differ by less
#' than `overlap_alert_diff_smd` and share at least half of their interval, because the
#' two then lead to the same reading of the study.
#'
#' Under or, the smallest difference between two estimates from continuous data is
#' `overlap_min_diff_smd` converted to the log odds ratio (0.18 by default). Under r and
#' z, the smallest difference between two estimates converted from a standardized mean
#' difference is `overlap_min_diff_smd` converted to a biserial correlation (0.063 by
#' default).
#'
#' #### Estimates that measure different things
#'
#' An endpoint estimate and a change estimate measure different things, and so do an
#' estimate from the means and one from the medians. The checks of dispersion, range and
#' overlap compare only estimates that measure the same thing, standardized the same way
#' and relying on an assumed pre-post correlation in the same way.
#'
#' Two estimates that measure different things are flagged when they differ by more
#' than `estimand_gap_z` times the standard error that chance alone gives to their
#' difference. An endpoint and a change estimate are compared at `estimand_gap_z_small`
#' below `estimand_gap_small_n` participants in all.
#'
#' When both give a mean difference, an endpoint and a change estimate are compared on
#' it, because the two mean differences then differ exactly by the difference between
#' the groups at baseline. That difference is compared with its standard error once the
#' rounding of the printed means is taken off.
#'
#' For a mean rebuilt from medians, the chance difference is computed with
#' `estimand_gap_med_n_max` participants per group at most, because the skew of the
#' scores does not shrink as the sample grows.
#'
#' On a row with estimates that measure different things, an effect entered by the user
#' that no method of the row reproduces is flagged only when it disagrees with each set
#' of estimates of the row (the endpoint ones and the change ones, for example).
#' Estimates computed at the default pre-post correlation are left out of that
#' comparison.
#'
#' An estimate from a Mann-Whitney test is the effect size of the ranks. It is left out
#' of the checks of dispersion, range and overlap, and of the comparison of estimates
#' that measure different things.
#'
#' #### Estimates rebuilt from medians
#'
#' Two estimates rebuilt from the medians of one row can differ because of the estimator
#' and the skew of the scores. They are not compared by the checks of dispersion, range
#' and direction.
#'
#' Their intervals are not compared for a standardized mean difference, a correlation or
#' an odds ratio, because these divide by two SDs rebuilt from different summaries. For a
#' mean difference they are compared only when the intervals do not overlap at all.
#'
#' #### Direction
#'
#' An estimate from a Mann-Whitney test is compared with another for its direction only
#' when the test is significant at 5%.
#'
#' An endpoint and a change estimate are flagged in opposite directions only when their
#' difference is more than `direction_gap_z` times the standard error that chance
#' alone gives to it (`estimand_gap_z` when one of them is rebuilt from medians).
#'
#' When both estimates give a mean difference, the direction is that of the mean
#' difference. An estimate
#' that standardizes each group by its own SD (a paired t, or the mean changes with
#' `pool_sd = FALSE`) is not compared for direction with an endpoint estimate when the row
#' gives the two baseline SDs.
#'
#' With `pool_sd = TRUE`, the mean changes pool one SD of the change over the two groups. A
#' paired t, F, d or g standardizes each group by its own SD, and it is compared with the
#' mean changes computed that way.
#'
#' #### Standard errors of two methods
#'
#' An SE entered as an SD changes the standard error of a mean difference by a factor of
#' sqrt(n), and the ratio of the standard errors of two methods shows it. A confidence
#' interval adjusted for clustering can also produce such a ratio when it sits beside
#' unadjusted summary data.
#'
#' The ratio is not checked in these cases
#'
#' - One of the standard errors relies on an assumed pre-post correlation
#' - The larger one comes from a p-value, or from an odds ratio entered without the
#'   sizes of the two groups
#' - One method uses binary data and the other continuous data, because dichotomizing an
#'   outcome costs precision
#' - One method estimates an endpoint and the other a change, or the two standardize one
#'   change differently (under the baseline or the average SD)
#' - One estimate is converted at a fixed baseline risk (a risk difference from an odds
#'   ratio or a risk ratio, the reverse, or `or_to_rr = "grant"` and `rr_to_or = "grant"`)
#' - A proportion has no event or events only
#' - The measure is nnt, icc or sem
#'
#' The threshold `se_route_ratio_max_empty_cell` applies to a 2x2 table with an empty
#' cell, and to two mean differences rebuilt from the medians of one row.
#'
#' With `split_adjusted = FALSE`, an adjusted estimate is compared with a crude one only
#' when `cov_outcome_r` is known. Its standard error is first brought back to the scale
#' of the crude one.
#'
#' #### Adjusted results without `cov_outcome_r`
#'
#' No adjusted effect size is computed from an F, a t, a p-value, a partial eta-squared, an
#' adjusted difference or an adjusted d without `cov_outcome_r`, the within-group correlation
#' between the covariates and the outcome. A note names the statistics left unused. No
#' correlation is assumed.
#'
#' Two such statistics in one row are still compared. The correlation cancels between an
#' F, a t, a p-value, a partial eta-squared and a difference with its SE or CI, and a gap
#' between them is flagged. Two adjusted means with their SEs, CIs or residual SDs are
#' compared too, but only a t twice as large as another is flagged, because their SEs do
#' not always give that of their difference. An adjusted d divided by the unadjusted SD depends on the
#' correlation. The note gives the correlation at which it agrees with the other
#' statistic, for you to check in the report, and the row is flagged when no correlation
#' from 0 to 0.99 reconciles them.
#'
#' The note also gives the correlation that the SE of the adjusted difference implies, when
#' the row has the unadjusted SDs at the end point. This SE can come from a CI, or from the
#' SEs or CIs of the two adjusted means. All these CIs are read with the degrees of freedom
#' of the ANCOVA, n_exp + n_nexp - 2 - `n_cov_ancova` (one covariate when it is blank). The
#' SE of a mixed model or of a trial of more than two groups follows another formula, so
#' this value is only shown.
#'
#' With a single covariate (`n_cov_ancova` = 1), the F or the t of the covariate itself gives
#' the correlation exactly, r = t / sqrt(t^2 + n_exp + n_nexp - 3). Enter it in
#' `cov_ancova_f` or `cov_ancova_t`. It fills a blank `cov_outcome_r`, and a note gives the
#' value. An entered `cov_outcome_r` is always kept, and the row is flagged when the two
#' differ enough to change the adjusted effect size by more than 10%. It is read with two
#' decimals at least, because 0.80 is stored as 0.8.
#'
#' With several covariates, or a blank `n_cov_ancova`, a note says that this F or t is not
#' used. An entered `cov_outcome_r` that is too low is still flagged, because the correlation
#' of all the covariates is at least the one that this F or t gives.
#'
#' #### Within-group effects entered by the user
#'
#' A within-group effect (dw, gw, mdw) entered in `user_es_crude` beside the pre/post
#' means and SDs of its group is flagged when none of these reproduces it
#'
#' - A usual standardizer
#' - The SD of the change, at a pre-post correlation that a sample of its size allows
#'   around `r_row_range`
#' - The effect from that SD rescaled to the raw scores, at a correlation within
#'   `r_implied_range`
#'
#' A row with `r_pre_post_exp` is compared with the effect computed at that correlation
#' instead, and so are all rows when both `r_pre_post` and `pre_post_to_smd` are passed
#' to [convert_df()].
#'
#' When at least three rows and a share `r_implied_share` of the pool follow one
#' convention (a usual standardizer, or one correlation within `r_implied_range`), a row
#' more than `r_implied_tolerance` away from it in correlation, or
#' `r_implied_rel_tolerance` in effect, is flagged.
#'
#' #### Pre-post correlation computed from a row
#'
#' A within-group row that reports its pre and post SDs and a statistic of the change
#' gives its own pre-post correlation. Its methods are not compared with one another,
#' because they differ only by the correlation each assumes.
#'
#' A statistic that no correlation can produce is flagged, and so is a correlation
#' outside what `r_row_range` allows at that sample size. An effect in `user_es_crude`
#' within `r_row_rel_tolerance` of the value the change statistic gives is taken as
#' computed from that statistic, and is only noted
#'
#' For a row of two groups that reports the pre and post SDs of both groups and a
#' statistic that compares their changes, one correlation is computed for the two
#' groups. A statistic that no correlation can produce, and a correlation outside what
#' `r_row_range` allows, are flagged in the same way.
#'
#' Each of the two groups is also checked on its own when the row gives a statistic of its
#' change (a paired t or F, their p-values, a within-group d or g, or a mean change with
#' its SD, SE, CI or p-value). The message names the group. A correlation at the upper
#' limit of `r_row_range` or above, but possible at that sample size, is only noted
#'
#' ### Comparison between rows
#'
#' | Option | Default | Effect |
#' |---|---|---|
#' | `enable_cross_row` | `TRUE` | Runs the checks that compare rows |
#' | `flag_group` | `NULL` | Columns that define the pools within which rows are compared, such as `"outcome"` or `c("outcome", "subgroup")` (the whole dataset by default) |
#' | `iqr_mult` | 3 | Multiplier of the interquartile range in the outlier checks (not run for nnt). An outlier among mean differences is a note |
#' | `outlier_min_deviation` | `NULL` | Smallest deviation from the median of the pool for an outlier (by default 1.0 for the SMDs and the log ratios, 0.3 for r, rp and rd, 0.5 for z, zp, and alpha, omega, icc and sem on their default scale, and none for the mean differences, nnt, prop, logvr and logcvr) |
#' | `se_outlier_min_ratio`, `se_ratio_extreme` | 3, 10 | Ratios to the median of the pool above which a standard error, relative to its sample size, is an outlier or an extreme one |
#' | `se_outlier_missing_n`, `se_missing_n_ratio` | `FALSE`, 5 | With `TRUE`, a row without a sample size is flagged when its standard error is more than `se_missing_n_ratio` times below the median (it is otherwise left out of the outlier checks) |
#' | `sd_outlier_ratio`, `sd_outlier_smd` | 4, `FALSE` | Flags an SD at least `sd_outlier_ratio` times below the median of the other rows of the pool, for md and mdw (and for the SMDs with `sd_outlier_smd = TRUE`) |
#' | `sd_instrument_se_ratio` | 3 | Same limit between the rows of one `instrument`, for an SD that the square root of its group size brings back to the others (see below) |
#' | `sd_cv_outlier`, `sd_cv_outlier_ratio` | `TRUE`, 3 | In a d or g pool, flags an SD at least `sd_cv_outlier_ratio` times below the median, both as it is and divided by its mean (see below) |
#' | `direction_conflict_z` | 2.58 | In a pool with studies significant in both directions, distance from the null, in standard errors, from which a study of the smaller side is flagged (see below) |
#' | `direction_conflict_min`, `direction_conflict_pct`, `direction_conflict_lone_pct` | 2, 0, 0 | Number of studies and shares of the pool each side needs (see below) |
#' | `direction_conflict_info` | `TRUE` | With `FALSE`, only the minority side of such a pool is flagged (the majority side otherwise gets a note) |
#' | `minority_sign` | `TRUE` | Flags or notes a row whose sign opposes most of its pool, for d, g, md, or and rr (see below) |
#' | `minority_sign_min_rows` | 4 | Smallest number of rows with an estimate in the pool for that check |
#' | `minority_sign_max_share` | 0.25 | Largest share of the rows that the sign of the row can have |
#' | `minority_sign_size_ratio` | 1 | Smallest absolute effect of the row, as a multiple of the median absolute effect of the other sign |
#' | `minority_sign_flip_min`, `minority_sign_flip_clear` | 2, 6 | How much better the reversed row must agree with the other rows for a note, and for an alert whatever the conclusion of the pool (see below) |
#' | `se_convention` | `TRUE` | Flags the SE of a d or g entered by the user that is below the convention the other rows of its pool share (see below) |
#' | `se_convention_min_rows`, `se_convention_share`, `se_convention_gap` | 4, 0.7, 0.1 | Smallest pool, smallest share of the other rows that follow one convention, and smallest gap below it (a proportion) for that check |
#' | `direction_conflict_large_n` | 4 | A study with this many times the participants of the other studies (their median) gets a note instead of an alert (`Inf` switches this off, see below) |
#' | `sign_convention` | `TRUE` | Does not compare the methods of a row whose entered value follows a convention of its pool, for d and g (see below) |
#' | `unit_ratio_max` | 5 | Flags a study of a pool of mean differences whose SDs, read from its SEs, are this many times above or below those of the others (see below) |
#' | `decimal_sd_ratio` | 20 | Flags the SDs that lost their decimal point, this many times above the other SDs of the pool for the same means (see below) |
#'
#' Set `flag_group` when the sheet contains several outcomes or several meta-analyses.
#'
#' #### Standard deviations of the pool
#'
#' In an SMD pool, the SDs of three rows or more that share one `instrument` are
#' compared with each other, whatever `sd_outlier_smd` says. The SDs at the end point are
#' compared together, and those of the mean changes together. Each one is read against the
#' median of the others. It is flagged when it is `sd_outlier_ratio` times below it, or
#' `sd_instrument_se_ratio` times when multiplying it by the square root of its group size
#' gives back that median within a factor of 2, as for a standard error entered as an SD.
#' Set both to `Inf` to switch this off. Name the score and not only the questionnaire, because
#' a subscale and the total, or raw and T scores, have different SDs.
#'
#' `sd_cv_outlier` compares an SD both as it is and divided by its mean, because a
#' standard error entered as an SD is too small both ways. An SD on another instrument
#' can be small as it is, but not once divided by its mean.
#'
#' An SD of 0.240 entered as 240 is far above the mean of its own group, while other studies
#' with the same means have SDs that are not. These SDs are flagged, even when they are the majority of the
#' pool, and the correct ones are then compared without them. No other study is needed when the SDs of both
#' groups are whole numbers of 10 or more, 5 times their means or more, beside means with two decimals.
#' `decimal_sd_ratio = Inf` switches both off.
#'
#' #### A study in another unit
#'
#' In a pool of mean differences, the SE and the group sizes of a row give the SD of the
#' outcome. When four other studies or more agree on it (each within 3 times their median) and the
#' rows of one study give an SD `unit_ratio_max` times above or below, all the rows of this study
#' are flagged. Its values may be a percentage, a total, a standardized
#' difference or another scale.
#'
#' #### Studies in opposite directions
#'
#' In a pool with significantly positive and significantly negative studies, the studies of
#' the smaller side are flagged when their effect is `direction_conflict_z` standard errors
#' or more from the null. Closer to the null they get a note, because chance gives such a
#' result among many studies. When the two sides are even, both are read this way.
#'
#' Each side can also be asked for `direction_conflict_min` studies making up
#' `direction_conflict_pct` percent of the pool, or for one study making up
#' `direction_conflict_lone_pct` percent of it (`Inf` switches this second case off).
#'
#' A very large study, usually a cohort, that contradicts several small ones is noted and not
#' flagged. It has `direction_conflict_large_n` times their median number of participants and an SE at least 2.5
#' times smaller, and small studies are the ones that most often overestimate an effect.
#'
#' #### A row of the other sign
#'
#' A row is read when its sign is that of at most `minority_sign_max_share` of the rows of
#' its pool and its absolute effect reaches `minority_sign_size_ratio` times the median of
#' the other sign. A ratio is read on its log.
#'
#' The row is then compared with a random-effects pool of the other rows (DerSimonian and
#' Laird), with its sign as it is and reversed. It is kept when the reversed row is closer
#' to them by more than `minority_sign_flip_min`, in squared standard deviations of their
#' prediction.
#'
#' The row is flagged when reversing it changes the conclusion of the pool of all the rows
#' (its significance at 5%, or the sign of a significant result), or when it agrees better
#' by more than `minority_sign_flip_clear` (6 makes the reversed sign 20 times as likely as the
#' printed one). It is noted otherwise. A row that the check of significant studies in opposite
#' directions already flags gets no second message.
#'
#' The message says so when the two means of the row are negative and those of most of
#' the other rows positive, which is a sign of a scale that runs the other way.
#'
#' #### Standard errors of the pool
#'
#' The SE of a row computed from its 2x2 table follows from its counts. A table with few
#' events is therefore not an SE outlier, and it is an outlier for its effect only beyond
#' three of its own SEs. An SE far above the others is only noted for a mean difference,
#' which can be in another unit, and for every measure when it is more than
#' `se_ratio_extreme` times the median of the pool but not an outlier of its quartiles.
#'
#' A review usually computes all its intervals with one formula, so the ratio of the SE of an
#' entered d or g to the SE of two independent groups is nearly the same in all its rows. When
#' a share `se_convention_share` of the other rows of the pool agree on it within 5%, a row more
#' than `se_convention_gap` below them is flagged, beyond the rounding of its interval. Its
#' interval or its group sizes are not those of the analysis. A wider SE is not flagged,
#' because clusters, dropouts and shared control groups give one.
#'
#' #### Sign conventions
#'
#' A review can print every effect with the sign that favours the treatment, or divide a
#' change by the SD of the changes. The check reads a value entered in `user_es_crude`
#' beside the means of its row, under d and g.
#'
#' The value can follow a convention when a method of its row gives it back with the
#' opposite sign, or with its own sign only once the change is divided by the SD of the
#' changes (within 0.02 in both cases). Whether it does depends on every value of the pool
#' that a method gives back, in these ways or under the settings of the analysis.
#'
#' A value given back with the opposite sign follows a convention when at least two values
#' of the pool are given back with the opposite sign and they outnumber those given back
#' with their own sign. A value given back with its own sign only under the SD of the
#' changes follows one unless more values are given back with the opposite sign than with
#' their own sign.
#'
#' The methods of a row that follows a convention are not compared, and a note says why.
#' A value that a method gives back with its own sign under the settings of the analysis
#' follows no convention, and its row is compared as usual.
#'
#' The checks of the values of the row itself still run, such as the check of a mean change
#' that is not the difference of its pre/post means
#'
#' #### Tables without events
#'
#' Adding 0.5 to the cells of a 2x2 table with an empty cell gives it a large standard
#' error. A log odds ratio or log risk ratio entered without its counts is not flagged as
#' an SE outlier when its SE is above what any table with an event and a non-event in
#' each group allows.
#'
#' An effect and an SE that are those of a table without any event, at the group sizes of
#' the row, are not flagged as an SE too large for the sample size. They are left out of
#' the check of a row of the other sign.
#'
#' ### Checks of the input data
#'
#' Pass these options to [convert_df()]
#'
#' | Option | Default | Effect |
#' |---|---|---|
#' | `sd_ratio_max`, `sd_ratio_cv` | 7, 4 | Largest ratio between the SDs of two arms. At baseline and at the end point, it is not flagged when the SDs follow their means, that is when the ratio is below `sd_ratio_cv` once each SD is divided by its mean, nor in groups so small that chance gives it |
#' | `ci_asymmetry_max` | 20 | Largest asymmetry, in percent, of the interval of a mean, a mean difference, an SMD or a Fisher z (see below) |
#' | `sd_ratio_bl_ep_min` | 0.7 | Smallest ratio of the SD at baseline to the SD at the end point |
#' | `baseline_imbalance_max` | 0.30 | Largest standardized difference between the arms at baseline without a note |
#' | `baseline_chance_p` | 0.0001 | The note becomes an alert when the p-value of this difference is below this: chance does not explain it between randomised groups, and the usual cause is an SE entered as an SD. `0` keeps the note only, for groups that were not randomised |
#' | `templated_min_match` | 3 | Number of values with decimals that a block of statistics identical in two studies must share to be flagged |
#' | `outcome_id` | `NULL` | Columns that name the outcome of a row, such as `"outcome"` or `c("outcome", "time")`, to search for a line copied inside one study (see below) |
#' | `identical_es_n_ratio` | 1.5 | Ratio between the sample sizes of two studies with the same effect size and CI above which they are flagged (see below) |
#' | `paired_as_indep_tol` | 0.07 | Tolerance of the check that finds a within-subject CI built with the SE of two independent groups (flagged where three quarters of the rows of a pool match it, noted elsewhere) |
#' | `range_sd_lo_mult`, `range_sd_hi_mult` | 0.5, 2.5 | Band, in multiples of the ratio of range to SD expected for normal data of that size, outside which a range and an SD are flagged. The upper limit widens up to twice above 100 participants, and the lower limit is never above a ratio of 3 |
#' | `range_iqr_lo_mult`, `range_iqr_hi_mult` | 0, 8 | Band, in multiples of the ratio of range to interquartile range expected for normal data of that size, outside which the range and quartiles of a group of 6 participants or more are flagged. The upper limit is wider below 20 participants, and `0` means no lower limit |
#' | `margin_range_min` | 0.3 | Spread of event rates above which an r or z pool built from 2x2 tables gets a note on the tetrachoric correlation (when a rate is below 0.10 or above 0.90) |
#' | `floor_position_severe`, `floor_position_mild` | 0.20, 0.28 | Positions of `scale_mean` below which the SE of a reliability computed from n and k is flagged or noted (see below) |
#' | `omega_hs_suspect_max` | 0.40 | A total or subscale omega at or below this value is flagged as a possible omega_hierarchical_subscale (`0` switches the check off) |
#' | `overlap_tol` | 0.02 | With a `cohort_id` column, flags a cohort reported by two papers, and a row with an `n_sample` equal to the sum of other rows of the cohort within `max(2, overlap_tol x n)` |
#' | `reliability_se_min_ratio` | 0.5 | A reported SE of alpha, omega or an ICC, or of an SEM or an SDC, below this multiple of the one computed from n and k is flagged |
#' | `ancova_f_r_range` | -0.20 to 0.95 | Range of the correlation between the baseline score and the outcome read by the check of an ANCOVA against the means of its row (see below) |
#' | `ancova_f_hi_mult`, `ancova_f_lo_mult` | 1.25, 0.5 | An F of the ANCOVA above this multiple of the largest F its row allows, or below this multiple of the smallest, is flagged |
#' | `ancova_f_min`, `ancova_f_lo_min` | 0.5, 3.9 | No F below the first is flagged as too large, and none is flagged as too small when the smallest F its row allows is below the second |
#' | `sd_se_n_ratio` | 0.9 | Flags the SDs and SEs of both groups that give group sizes below this share of those of the row (see below), or that are the same number |
#' | `prop_n_ratio` | 0.95 | Same limit for the group sizes that the proportions and the numbers of events of both groups give |
#' | `change_sd_ratio_max` | 2 | Largest ratio of the SD of the change to the only other SD known, at baseline or at the end point |
#' | `entered_smd_gap` | 0.05 | Largest difference between an entered d or g and those that the means and SDs of the row give, or between an entered mean difference and that of its means, in SDs (see below) |
#'
#' Set `sd_se_n_ratio` and `prop_n_ratio` to `0`, and the last two to `Inf`, to switch these checks off.
#'
#' #### The numbers of one group
#'
#' An SE is the SD divided by the square root of the group size. The SD and the SE (or the
#' CI) of a mean therefore give the number of participants measured. The row is flagged when an SD
#' and its SE are the same number, because one of them is then in both places.
#' It is also flagged when both groups give fewer participants than the row has, as when the participants
#' randomised are entered instead of those measured. One group alone is not flagged, because the
#' SEs of a model are often common to the two groups. The percentages and the numbers of events are read in the
#' same way, and a percentage cut instead of rounded is accepted.
#'
#' The SD of a change is at most the sum of the SDs before and after. When only one of these is known,
#' the SD of the change is compared with it. The row is also flagged when the mean changes of
#' both groups are the means at the end point.
#'
#' #### An entered effect size and the means of its row
#'
#' An SMD in `cohen_d`, `hedges_g` or `user_es_crude` and the means of its row come from the same
#' participants. They must agree, up to the rounding of the numbers and the choice of the SD, however small
#' their difference is. The value is compared with the SMDs of the means at the end point, with Hedges'
#' correction or not, divided by the pooled SD, the average SD, the SD of either group and the baseline
#' SD. It is flagged when it is further than `entered_smd_gap` from all of them. A mean difference in
#' `md` or `user_es_crude` is compared with the difference of the means in the same way.
#'
#' It is only noted when it is that of the changes or the value of another analysis of the
#' row, and when half of the rows of a pool (three at least) differ from their means, because the review
#' then uses another formula.
#'
#' A ratio that is the exact inverse of the one that the table of the row gives is noted too. It has the
#' other reference category, or the two groups of the table are exchanged.
#'
#' #### An ANCOVA and the means of its row
#'
#' With the baseline score as the only covariate, the F of an ANCOVA of two groups depends
#' on the means and SDs at baseline and at the end point, the group sizes, and the
#' within-group correlation between the baseline score and the outcome. A row with these
#' means and SDs gives the range of F for the correlations in `ancova_f_r_range`, or for
#' those near `cov_outcome_r` when the row has it. No adjusted effect size is needed.
#'
#' A t, its exact p-value or that of the F, a partial eta-squared and an adjusted difference
#' with its SE, CI or exact p-value are read as the F they give (one of them per row). Two
#' adjusted means are not, because their SEs do not always give that of their difference.
#'
#' The rounding of the values is allowed for. The four means are read with the largest
#' number of decimals among them, because 13.00 is stored as 13.
#'
#' An F above that range is flagged with the correlation it would need. It is unusual, not
#' impossible, because a measure such as body weight can correlate above 0.95 with its
#' baseline value. An F that no correlation gives, or that contradicts `cov_outcome_r`, is
#' discordant when `n_cov_ancova` is 1. When it is blank the F is only unusual, because
#' several covariates can give it without any error. The other usual innocent causes are
#' another covariate, the F of the interaction or of time, a mixed or multilevel model, and
#' cluster-robust SEs.
#'
#' The direction is read too. An adjusted result is flagged when it goes in one direction
#' and the means of its row go in the other at every correlation in the range. It is
#' discordant with one covariate. With several, or a blank `n_cov_ancova`, it is unusual,
#' because groups that differ on another covariate can give it without any error. A t below
#' 1, or a difference or a d smaller than its SE, is not read. An F, a p-value and a partial
#' eta-squared have no sign, and stand for a higher score in the exposed group unless their
#' `reverse_*` column is TRUE. An adjusted d follows `reverse_d`.
#' This check runs with `split_adjusted = TRUE`, under which adjusted and unadjusted
#' estimates are not compared.
#'
#' The check of the F is not run with more than one covariate in `n_cov_ancova`, or with
#' fewer than 3 participants in a group.
#'
#' #### Baseline values repeated at the end point
#'
#' An SD at the end point equal to the SD at baseline can be a baseline value entered twice.
#' The row is flagged, or only noted when the SD can repeat by chance. This is the case of
#' an SD of fewer than three significant digits when both groups repeat it, and of fewer
#' than four, or in a large trial, when one group does.
#'
#' When the mean of a group is repeated with its SD, the two are read together. The row is
#' then flagged, whatever the digits, when chance would give both in fewer than 0.5% of
#' correct rows (at a pre-post correlation of 0.95, for the group size, the decimals of the
#' means and those of the SDs). A mean of 47.51 with an SD of 8.56, repeated in a group of 20, is
#' flagged. A mean of 36.82 with an SD of 0.41 is only noted. No effect size changes.
#'
#' #### Identical results in two studies
#'
#' The search for statistics identical in two studies covers the whole dataset. Two
#' studies of one pool that share them are flagged, and two studies of different pools
#' are only noted, because one trial can appear in two pools under two labels.
#'
#' Inside one study, one result is often entered twice on purpose, so nothing is searched
#' until `outcome_id` names the columns that hold the outcome. Two rows of one study with
#' the same means and SDs, at the end point or for the changes, are then flagged when
#' these columns differ and at least `templated_min_match` of the numbers are different
#' values with decimals and two significant digits. A total score and its only subscale share their numbers, and
#' stay silent when you give them one label. Rows without a label are not read.
#'
#' Two studies with the same effect size and CI are flagged when their sample sizes
#' differ by `identical_es_n_ratio` or more, or when they belong to one pool where chance
#' would give fewer than 0.01 such pair. This number follows from the rows of the pool, the
#' spread of their estimates and intervals, and the decimals printed. In the second case a
#' proportion, an odds ratio, a risk ratio, a risk difference or an NNT is only noted,
#' because its interval follows from counts that can repeat, and so is an effect of 0.
#'
#' In the other cases they are only noted.
#'
#' Two reports of one trial share their numbers for a good reason. Two studies that share at
#' least two different sets of numbers of one kind (such as two end points) are therefore named
#' once, as probable reports of one trial, and their other identical rows are not flagged. In a
#' meta-analysis the trial must be counted once.
#'
#' #### Asymmetric intervals
#'
#' A mean, a mean difference, an SMD and a Fisher z are usually in the middle of their
#' interval. One that is not, by more than `ci_asymmetry_max` percent of the mean half-width
#' and more than the rounding of the printed values allows, is flagged, because one of the
#' three values may have been typed wrong. The report can also print it so, which is then to
#' note and not to correct. An interval cut at the lowest possible score, or computed
#' on a log scale, is flagged too: its width does not give the right SE. On the other scales, the
#' asymmetry is only noted, from the `max_asymmetry` of [convert_df()].
#'
#' #### Notes that are not errors
#'
#' These findings are only noted: one percentage that no count of its group size gives
#' (several in one study are flagged), an SD of 0 beside a whole or half mean when nothing else
#' on the row says that the group has a spread, a group of one
#' participant without an SD, groups of very different sizes, and a mean change that differs
#' from the pre/post means by less than twice the SE of the baseline mean and a tenth of its SD.
#'
#' #### Position of the scale mean
#'
#' When `score_min_possible` and `score_max_possible` are given, the position of
#' `scale_mean` is measured on that range under 'sum' (the default for an empty cell) and
#' when `scale_metric` says the metric is not reported. Otherwise, under 'sum' and
#' 'item_mean', it is measured on the range of one item (`item_min` and `item_max`), with
#' the mean divided by `n_items` for a sum score.
#'
#' When `scale_metric` says the metric is not reported and the possible range of the
#' score is not given, the check is not run.
#'
#' Under 'item_mean', when the range of one item is not given, the possible range of the
#' score is taken as the range of one item if `scale_mean` lies inside it, and the check
#' is not run if it does not. Nor is it run when `n_items` is given and `scale_mean`
#' also lies inside that range divided by `n_items`.
#'
#' Under '0-100', the position is `scale_mean` divided by 100. The distance to the
#' nearer end of the range is used, so a mean near the top of the scale counts as a
#' floor effect too.
#'
#' #### Possible range of the score
#'
#' With `score_min_possible` and `score_max_possible`, a mean, a median, a quartile, a
#' minimum or a maximum outside that range is flagged as invalid, and so is an SD larger
#' than the range allows. The range of the items is compared with it when given.
#'
#' #### An SD that looks like a standard error
#'
#' On a row of two groups with at least three of the four pre/post SDs, an SD close to the
#' others divided by the square root of its group size is flagged. A standard error entered
#' as an SD gives such a value, and so does an inclusion criterion on the score for a
#' baseline SD.
#'
#' The SD is taken at the high end of its rounding, so an SD printed 2 counts as 2.5. The
#' value is kept.
#'
#' When no mean is negative, the ratio of the SD to its mean must also be below 0.4 times
#' the median ratio of the other cells. A cell whose mean is 0 is not flagged.
#'
#' An SD that falls with its mean keeps that ratio, and a standard error does not
#'
#' ### Optional notes
#'
#' | Option | Default | Effect |
#' |---|---|---|
#' | `enable_informational` | `FALSE` | Adds the optional notes (a small sample, identical SDs or means in both arms, a zero cell in a 2x2 table, a possible change score entered as an end point, and a user CI that matches a t but not a z critical value) |
#'
#' @return
#' A data frame, by default with one row per comparison (see `main_es` and
#' `format_adjusted` in [convert_df()]). The columns marked `*` take the suffix `_crude`
#' or `_adjusted` when crude and adjusted estimates are in separate columns.
#'
#' ## Row identifiers
#'
#' These columns copy the identifiers of the input data. A column absent from the input
#' is absent from the output.
#'
#' | Column | Content |
#' |---|---|
#' | `row_id` | Number of the row in the data passed to [convert_df()], once the rows marked in `discard` are removed (the number a flag gives when it refers to another row) |
#' | `study_id` | Identifier of the study |
#' | `author` | Author of the study |
#' | `year` | Year of publication |
#' | `predictor` | Name of the predictor, such as an intervention or a risk factor |
#' | `outcome` | Name of the outcome |
#' | `info_expected` | Types of input data expected for the effect size |
#'
#' ## Calculations
#'
#' | Column | Content |
#' |---|---|
#' | `all_info*` | Input data of the row used to estimate any measure |
#' | `measure*` | Effect size measure (for a value entered by the user, the measure it was entered as) |
#' | `info_measure*` | Input data available to estimate the requested measure |
#' | `n_estimations*` | Number of methods that can estimate it |
#' | `es_selected*` | Rule that chose the main effect size |
#' | `info_used*` | Method that gave the main effect size |
#'
#' The effect size itself is always on the requested scale. A log ratio shown on the
#' natural scale is named by its ratio (or, rr, irr, hr).
#'
#' ## Main effect size
#'
#' | Column | Content |
#' |---|---|
#' | `es*` | Main effect size |
#' | `se*` | Its standard error. For `"or"`, `"rr"`, `"irr"` and `"hr"` it is the standard error of the log ratio, so pool the logarithm of `es` with it |
#' | `es_ci_lo*`, `es_ci_up*` | Bounds of its 95% CI |
#' | `se_source*` | For alpha, omega, icc and sem only, the source of the standard error (`"closed_form"`, `"df"`, `"reported_se"`, `"reported_ci"` or `"user_input"`) |
#'
#' `"closed_form"` and `"df"` (for an SEM) mean that the standard error is computed from
#' the sample size and the number of items or measurements.
#'
#' ## Comparison of the methods of the row
#'
#' These columns matter when several methods give an estimate for the row
#'
#' | Column | Content |
#' |---|---|
#' | `min_info*`, `max_info*` | Methods that give the smallest and the largest estimate |
#' | `min_es_value*`, `max_es_value*` | Smallest and largest estimate |
#' | `min_es_se*`, `max_es_se*` | Their standard errors |
#' | `min_es_ci_lo*`, `min_es_ci_up*`, `max_es_ci_lo*`, `max_es_ci_up*` | Bounds of their 95% CIs |
#' | `diff_min_max*` | Difference between the largest and the smallest estimate |
#' | `overlap_min_max*` | Overlap of their 95% CIs, as a proportion between 0 and 1 |
#' | `dispersion_es*` | Largest absolute deviation of the estimates from their median |
#'
#' On a row with one method, these columns contain a sentence instead of a number. In a
#' dataset with such rows they are text, so convert them with `as.numeric()` before a
#' calculation.
#'
#' ## Flags, summaries and guidance
#'
#' | Column | Content |
#' |---|---|
#' | `flags*` | Messages of the quality flags, separated by semicolons (empty when there is none) |
#' | `es_summary*` | Main estimate and its interval, in words |
#' | `es_consistency*` | Agreement between the methods of the row, in words |
#' | `es_guidance*` | For a row without an effect size, the closest methods and the columns they still need |
#' | `adjusted_input` | With `format_adjusted = "long"`, `TRUE` on rows that contain the adjusted estimate |
#'
#' @seealso
#' \code{\link{data_extraction_sheet}} for the expected format of the dataset\cr
#' \code{\link{convert_df}} for estimating effect sizes from a dataset\cr
#'
#' @exportS3Method
#' @export summary.metaConvert
#'
#' @md
#' @examples
#' ### generate a summary of the results of a metaConvert object
#' # (df.haza contains unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid: see ?df.haza)
#' summary(
#'   convert_df(df.haza, measure = "g"),
#'   digits = 5)
summary.metaConvert <- function(object, digits = 3, flags = TRUE, flag_options = list(), guidance = TRUE, include_raw = TRUE, formulas = FALSE, ...) {
  # object = convert_df(dat, verbose = FALSE,
  #                     or_to_rr = "dipietrantonj", measure="nnt")
  # digits = 3
  # object = convert_df(subset(df.haza, !is.na(n_cases_exp) & !is.na(n_cases_nexp) &
  #                              !is.na(n_controls_exp) & !is.na(n_controls_nexp)),
  #                     verbose = FALSE, hierarchy = "2x2", measure = "nnt")
  # rio::export(data.frame(do.call(rbind, lapply(object, function(x) x[1, "info_used"]))),
  #             "possible_inputs.xlsx", overwrite = TRUE)
  # Every argument under its own name (broad audit of 59f8bb0, hX-04, interface I-5):
  # flags = NA stopped on an internal error of R, digits = NA wrote "d = NA [NA, NA]" and
  # include_raw = 'zzz' was read as FALSE, without a word
  digits <- .validate_number_argument(digits, "digits", lower = 0, whole = TRUE)
  flags <- .validate_flag_argument(flags, "flags")
  guidance <- .validate_flag_argument(guidance, "guidance")
  include_raw <- .validate_flag_argument(include_raw, "include_raw")
  formulas <- .validate_flag_argument(formulas, "formulas")
  raw_data <- attr(object, "raw_data")
  hierarchy <- attr(object, "hierarchy")
  exp <- attr(object, "exp")
  measure <- attr(object, "measure")
  split_adjusted <- attr(object, "split_adjusted")
  es_selected <- attr(object, "es_selected")
  format <- attr(object, "format_adjusted")
  main_es <- attr(object, "main_es")

  # add missing columns to each dataset (used to easily detect information leading to an ES)
  list_df_es_enh <- lapply(object, .add_columns, y = c(
    "d", "d_se",
    "g", "g_se",
    "md", "md_se",
    "r", "r_se",
    "z", "z_se",
    "logor", "logor_se",
    "logrr", "logrr_se",
    "logirr", "logirr_se",
    "logcvr", "logcvr_se",
    "logvr", "logvr_se",
    "rp", "rp_se",
    "zp", "zp_se",
    "nnt", "nnt_se", "nnt_ci_lo", "nnt_ci_up",
    "rd", "rd_se", "rd_ci_lo", "rd_ci_up",
    "prop", "prop_se", "prop_ci_lo", "prop_ci_up",
    "alpha", "alpha_se", "alpha_ci_lo", "alpha_ci_up",
    "omega", "omega_se", "omega_ci_lo", "omega_ci_up",
    "icc", "icc_se", "icc_ci_lo", "icc_ci_up",
    "sem", "sem_se", "sem_ci_lo", "sem_ci_up"
  ))

  # extract the values for the correct effect measure
  df_es <- lapply(object, .extract_es, measure = measure, exp = exp)

  # name of all information that could lead to an ES
  list_order <- as.character(sapply(df_es, function(x) x$info_used[1]))
  # rio::export(list_order, "list_possible_inputs.xlsx")

  # hierarchy indicated by user
  if (es_selected == "auto") {
    ordering_full <- list_order
  } else {
    ordering_raw <- gsub(" ", "", unlist(strsplit(hierarchy, split = ">", fixed = TRUE)))
    ordering_raw <- ordering_raw[nzchar(ordering_raw)]
    # A route name that exists nowhere used to be ignored in silence, so a typo
    # ('studnt_t > means_sd') selected a DIFFERENT estimation route with no
    # condition signalled. The guard meant to catch it tested hierarchy ==
    # "hierarchy" (never true here) and mis-parenthesised length(v > 0), so it could
    # not fire (AUDIT-2026-09-07). Tested on the user's own tokens: ordering_full
    # legitimately holds every route.
    bad <- setdiff(ordering_raw, list_order)
    # Only a hierarchy the user wrote, under es_selected = "hierarchy", is checked.
    # minimum/maximum do not read it, and the default one stored by convert_df() names
    # three SMD routes: for 12 of the 27 measures summary() used to stop on routes the
    # user never named (audit 2026-10-07). Unknown default tokens are dropped.
    supplied <- attr(object, "hierarchy_supplied")
    if (is.null(supplied)) supplied <- TRUE
    if (length(bad) > 0 && !(es_selected == "hierarchy" && isTRUE(supplied))) {
      ordering_raw <- setdiff(ordering_raw, bad)
      bad <- character(0)
    }
    if (length(bad) > 0) {
      stop(paste0(
        "Watch out! You have indicated elements that do not exist in the hierarchy. ",
        "Please discard and replace the following elements: ",
        paste(bad, collapse = " + ")
      ), call. = FALSE)
    }
    # A repeated token restricted the frames to the UNIQUE routes while the
    # info_measure loop ran over the un-deduplicated list, and indexed past the end
    # ("subscript out of bounds"). First occurrence wins, as in a hierarchy.
    ordering_raw <- unique(ordering_raw)
    ordering_full <- append(ordering_raw, list_order[!list_order %in% ordering_raw])
  }

  # final list of hierarchy properly organized
  ordering_tot <- unique(ordering_full[ordering_full %in% list_order])

  adj_list <- ordering_tot[which(grepl("adj", ordering_tot, fixed = TRUE) |
    grepl("ancova", ordering_tot, fixed = TRUE))]

  idx_adj <- which(ordering_tot %in% adj_list)
  ordering_crude <- if (length(idx_adj) > 0) as.character(ordering_tot[-idx_adj]) else as.character(ordering_tot)
  ordering_adj <- as.character(ordering_tot[idx_adj])
  # The rows whose mean changes are read before their pre/post means (maintainer, QH6 of the
  # broad audit of 59f8bb0, hE-04; attr(, "prefer_change"), .prefer_change_record()), with the
  # ordering they take: the routes a user hierarchy names stay first, in the user's order. Both
  # families are crude routes. An object of an earlier version has no record: nothing moves.
  pc <- attr(object, "prefer_change")
  n_named <- if (es_selected == "auto") 0L else sum(ordering_tot %in% ordering_raw)
  prefer_rows <- if (is.null(pc)) NULL else pc$rows
  ordering_crude_alt <- .change_first(ordering_crude, pc, sum(ordering_crude %in% ordering_tot[seq_len(n_named)]))
  ordering_tot_alt <- .change_first(ordering_tot, pc, n_named)

  # -----------------------------------------------------------------------

  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    res1 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_crude, exp = exp,
      digits = digits, suffix = "_crude", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      ordering_alt = ordering_crude_alt, prefer = prefer_rows
    )
    # x = raw_data; list_df = df_es; ordering = ordering_crude; exp = exp;
    # digits = 3; suffix = "_crude"; measure = measure; main_es=TRUE
    res <- .generate_df(
      x = res1, list_df = df_es, ordering = ordering_adj, exp = exp,
      digits = digits, suffix = "_adjusted", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh
    )
    # x = res1; list_df = df_es; ordering = ordering_adj; exp = exp;
    # digits = 3; suffix = "_adjusted"; measure = measure
  } else if (split_adjusted == TRUE & format == "long" & main_es == TRUE) {
    res1 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_crude, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      main_es = TRUE, ordering_alt = ordering_crude_alt, prefer = prefer_rows
    )
    res1$adjusted_input = FALSE
    # x = raw_data; list_df = df_es; ordering = ordering_crude; exp = exp;
    # digits = 3; suffix = ""; measure = measure; es_selected = "hierarchy"; list_df_es_enh = list_df_es_enh

    res2 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_adj, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      main_es = TRUE
    )
    res2$adjusted_input = TRUE

    res1_sub = subset(res1, !is.na(res1$measure))
    res2_sub = subset(res2, !is.na(res2$measure))
    res_transit <- .retain_unestimable(rbind(res1_sub, res2_sub), res1)
    res <- res_transit[order(res_transit$row_id), ]

  } else if (split_adjusted == FALSE & main_es == TRUE) {
    res <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_tot, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      ordering_alt = ordering_tot_alt, prefer = prefer_rows
    )

    res = subset(res, select = -c(adjusted_input))
  } else if (main_es == FALSE & split_adjusted == FALSE) {
    # split_adjusted = FALSE was previously ignored in the route view: crude and
    # adjusted routes were always built as two separate pools, so a comparison
    # offering both never had them compared against each other. Honour it here by
    # running the routes through a single ordering, as main_es = TRUE does.
    res <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_tot, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      main_es = FALSE
    )
    res <- .retain_unestimable(subset(res, !is.na(res$measure)), res)
    res <- res[order(res$row_id), ]
    res = subset(res, select = -c(adjusted_input))
    res$es_selected = rep("no selection", nrow(res))
  } else if (main_es == FALSE) {
    res1 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_crude, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      main_es = FALSE
    )
    res1$adjusted_input = FALSE
    # x = raw_data; list_df = df_es; ordering = ordering_crude; exp = exp;
    # digits = 3; suffix = ""; measure = measure; es_selected = "hierarchy"; list_df_es_enh = list_df_es_enh

    res2 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_adj, exp = exp,
      digits = digits, suffix = "", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh,
      main_es = FALSE
    )
    res2$adjusted_input = TRUE

    res1_sub = subset(res1, !is.na(res1$measure))
    res2_sub = subset(res2, !is.na(res2$measure))
    res_transit <- .retain_unestimable(rbind(res1_sub, res2_sub), res1)
    res <- res_transit[order(res_transit$row_id), ]
    # rep() rather than a scalar: assigning a length-1 value to a 0-row
    # data.frame is an error, and res can legitimately be empty when the input
    # contains no estimable comparison at all.
    res$es_selected = rep("no selection", nrow(res))
  } else {
    stop("The combination of 'main_es', 'format_adjusted' and 'split_adjusted' is incorrect. Check documentation for more info.")
  }

  # compact summary columns. The transform is measure-specific and lives on the object;
  # without it the string cannot say which scale it is on (roadmap 2.3).
  rel_method <- switch(measure,
    alpha = attr(object, "alpha_to_es"),
    omega = attr(object, "omega_to_es"),
    icc   = attr(object, "icc_to_es"),
    prop  = attr(object, "prop_to_es"),
    sem   = attr(object, "sem_to_es"),
    NULL)
  if (is.null(rel_method)) {
    rel_method <- switch(measure, alpha = , omega = , icc = "bonett", prop = "raw",
                         sem = "log", NULL)
  }
  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    res <- .make_es_summary(res, measure, exp, digits, "_crude", rel_method)
    res <- .make_es_consistency(res, digits, "_crude")
    res <- .make_es_summary(res, measure, exp, digits, "_adjusted", rel_method)
    res <- .make_es_consistency(res, digits, "_adjusted")
  } else {
    res <- .make_es_summary(res, measure, exp, digits, "", rel_method)
    res <- .make_es_consistency(res, digits, "")
  }

  # quality flags
  if (flags) {
    # Roadmap 2.5: a mistyped option name, or a Tier-1 option arriving here after the
    # input-data checks already ran inside convert_df(), used to be accepted in silence.
    # Drop the entries it rejected, so the default really is what gets used.
    .bad_fo <- .validate_flag_options(flag_options, context = "summary")
    if (length(.bad_fo)) flag_options <- flag_options[setdiff(names(flag_options), .bad_fo)]
    stored_opts <- attr(object, "flag_options")
    # Start from the defaults: an object saved by an earlier version does not hold the
    # options added since, and a check comparing against a missing option stops with
    # "argument is of length zero". An object of the current version holds them all, so
    # nothing moves for it.
    opts <- .default_flag_options()
    if (!is.null(stored_opts)) opts[names(stored_opts)] <- stored_opts
    opts[names(flag_options)] <- flag_options
    # A flag_group given here, other than the one convert_df() read (and named there when a
    # column was absent), is checked against the data once (broad audit of 59f8bb0, hX-11,
    # K3's handoff): a column it names that the data do not have was read as no grouping
    if ("flag_group" %in% names(flag_options) &&
        !identical(flag_options$flag_group, stored_opts$flag_group)) {
      invisible(.build_group_key(raw_data, opts$flag_group, warn_absent = TRUE))
    }
    input_val <- attr(object, "input_validation")
    r_def <- attr(object, "r_defaulted")
    alpha_method <- attr(object, "alpha_to_es")
    if (is.null(alpha_method)) alpha_method <- "bonett"
    omega_method <- attr(object, "omega_to_es")
    if (is.null(omega_method)) omega_method <- "bonett"
    icc_method <- attr(object, "icc_to_es")
    if (is.null(icc_method)) icc_method <- "bonett"
    prop_method <- attr(object, "prop_to_es")
    if (is.null(prop_method)) prop_method <- "raw"
    pp_method <- attr(object, "pre_post_to_smd")
    if (is.null(pp_method)) pp_method <- "bonett"
    pool_sd_used <- attr(object, "pool_sd")
    if (is.null(pool_sd_used)) pool_sd_used <- FALSE
    smd_denom_used <- attr(object, "smd_denom_used")
    # Which transform each route put in the z column (E8). Derived in convert_df()
    # from the frames themselves; see .z_transform_by_route().
    z_transform_used <- attr(object, "z_transform")
    # the SEM's analysis scale: on "raw" the cross-method checks E1/E3 treat it as
    # score units, as they do md
    sem_method <- attr(object, "sem_to_es")
    if (is.null(sem_method)) sem_method <- "log"
    # The estimate of every route, by route name and aligned with the rows of raw_data.
    # The within-group check reads the entered effect and the pre/post route from it: the
    # min / max columns do not say which is which once a row has three routes.
    route_es <- lapply(df_es, function(d) {
      d[, intersect(c("value", "se_value", "value_ci_lo", "value_ci_up"), names(d)), drop = FALSE]
    })
    names(route_es) <- list_order
    # The d and d_se of every route, under every measure: under r and z a correlation
    # converted from an adjusted SMD carries the variance ratio of its d, which the comparison
    # of a crude and an adjusted route reads (audit 2026-11-07, mE-01); under r, z and the log
    # odds ratio two estimands of one row are compared on their d, and under md the magnitude
    # of a mean difference is read in the SD its route's d is standardized by (fD-04, fD-03 of
    # the verification of 2026-11-22); the md and md_se of every route too, on which a means /
    # medians pair is read under every measure (Q-M1-4 of the third round). The g, r, z and log
    # odds ratio of each route too: a value the user entered is compared with the routes of its
    # row on the scale of its own type (a d typed 'd' with the d of each route, whatever the
    # measure analysed; eA-01 of the verification of 2026-11-23), with their SEs: a value is
    # represented by the route that gives it back only when that route gives back its precision
    # too, read on the column of its type (cA-03 of the verification of 2026-11-26)
    route_d <- lapply(object, function(d) {
      d[, intersect(c("d", "d_se", "md", "md_se", "g", "g_se", "r", "r_se", "z", "z_se", "logor",
                      "logor_se"), names(d)), drop = FALSE]
    })
    names(route_d) <- list_order
    # the mean the median routes rebuilt (E14 reads its chance gap to the sample mean), the
    # routes of each scope, and the ratio the logistic-regression route read on each row
    med_mean_used <- attr(object, "conversion_args")$med_to_mean
    if (is.null(med_mean_used)) med_mean_used <- "luo"
    scope_routes_used <- list(crude = ordering_crude, adjusted = ordering_adj)
    lr_ratio_used <- attr(object, "logreg_ratio_read")
    r_def_exp <- attr(object, "r_defaulted_exp")
    pp_explicit <- attr(object, "pre_post_explicit")
    # the pre-post correlation convert_df() ran with (its argument, 0.8 when not passed)
    r_pp_value <- attr(object, "conversion_args")$r_pre_post
    # the user values without a usable SE or interval, and what the route gave them (Q6;
    # NULL on an object of an earlier version)
    user_no_se_rec <- attr(object, "user_no_se")
    # whether the 2x2 table a phi or chi-square route rebuilt has an empty cell (interface I-G1 of
    # the fourth round, eF-05, eF-06), and which arms' pre-post correlation the user entered
    # (I-G3, eD-04); NULL on an object of an earlier version (the checks then keep their reading)
    tec_used <- attr(object, "table_empty_cell")
    r_entered_used <- attr(object, "r_pre_post_entered")
    # the rows the SD route computed on mixed dispersions, and the SDs it read (interface I-H1 of
    # the fifth round, dF-02, dF-04): a check that calls such a route again calls the route that
    # computed the row on those SDs; NULL on an object of an earlier version
    mixed_used <- attr(object, "mixed_dispersion")
    # the |z| each route of a rank test read (E5 reads such a route where its test is significant)
    mw_z_used <- attr(object, "mann_whitney_z")

    # info_used values ranked by the hierarchy actually in force -- the same
    # ordering_crude / ordering_adj this function already uses to select the reported
    # effect size. The cross-row checks need it to pick, as a comparison's
    # representative, the route that would actually be selected (see .flag_es_quality).
    # NB the element order of the metaConvert list is fixed and does NOT track the
    # hierarchy, so it cannot be used for this.

    if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
      res <- .flag_es_quality(res, measure, exp, "_crude", raw_data, opts, input_val,
                              alpha_to_es = alpha_method, icc_to_es = icc_method, omega_to_es = omega_method,
                              prop_to_es = prop_method, pre_post_to_smd = pp_method,
                              pool_sd = pool_sd_used, r_defaulted = r_def,
                              smd_denom = smd_denom_used, es_order = ordering_crude,
                              z_transform = z_transform_used,
                              sem_to_es = sem_method,
                              route_es = route_es, r_defaulted_exp = r_def_exp,
                              pre_post_explicit = pp_explicit,
                              r_pre_post_value = r_pp_value, route_d = route_d,
                              user_no_se = user_no_se_rec, scope_routes = scope_routes_used,
                              med_to_mean = med_mean_used, logreg_ratio_read = lr_ratio_used,
                              table_empty_cell = tec_used, r_pre_post_entered = r_entered_used,
                              mixed_dispersion = mixed_used, mann_whitney_z = mw_z_used)
      res <- .flag_es_quality(res, measure, exp, "_adjusted", raw_data, opts, input_val,
                              alpha_to_es = alpha_method, icc_to_es = icc_method, omega_to_es = omega_method,
                              prop_to_es = prop_method, pre_post_to_smd = pp_method,
                              pool_sd = pool_sd_used, r_defaulted = r_def,
                              smd_denom = smd_denom_used, es_order = ordering_adj,
                              z_transform = z_transform_used,
                              sem_to_es = sem_method,
                              route_es = route_es, r_defaulted_exp = r_def_exp,
                              pre_post_explicit = pp_explicit,
                              r_pre_post_value = r_pp_value, route_d = route_d,
                              user_no_se = user_no_se_rec, scope_routes = scope_routes_used,
                              med_to_mean = med_mean_used, logreg_ratio_read = lr_ratio_used,
                              table_empty_cell = tec_used, r_pre_post_entered = r_entered_used,
                              mixed_dispersion = mixed_used, mann_whitney_z = mw_z_used)
    } else {
      res <- .flag_es_quality(res, measure, exp, "", raw_data, opts, input_val,
                              alpha_to_es = alpha_method, icc_to_es = icc_method, omega_to_es = omega_method,
                              prop_to_es = prop_method, pre_post_to_smd = pp_method,
                              pool_sd = pool_sd_used, r_defaulted = r_def,
                              smd_denom = smd_denom_used, es_order = ordering_tot,
                              z_transform = z_transform_used,
                              sem_to_es = sem_method,
                              route_es = route_es, r_defaulted_exp = r_def_exp,
                              pre_post_explicit = pp_explicit,
                              r_pre_post_value = r_pp_value, route_d = route_d,
                              user_no_se = user_no_se_rec, scope_routes = scope_routes_used,
                              med_to_mean = med_mean_used, logreg_ratio_read = lr_ratio_used,
                              table_empty_cell = tec_used, r_pre_post_entered = r_entered_used,
                              mixed_dispersion = mixed_used, mann_whitney_z = mw_z_used)
    }
  }

  # Sensitivity to the conversion formula: append a concise [FORMULA] message to
  # the flags column and attach the complete table of alternative estimates.
  # Disabled by default, since each alternative formula requires one additional
  # evaluation of convert_df(), and since this reports methodological uncertainty
  # rather than a data quality problem: it must not appear unrequested alongside
  # the metaDETECT flags.
  fx_store <- NULL
  if (isTRUE(formulas)) {
    fx <- try(es_formulas(object, digits = digits, verbose = FALSE), silent = TRUE)
    if (!inherits(fx, "try-error") && nrow(fx) > 0) {
      tokens <- .formula_tokens(fx, digits)
      if (!is.null(tokens)) {
        # es_formulas() re-runs convert_df() with main_es = TRUE under the
        # object's own split_adjusted, so a token describes one estimate of one
        # scope (crude / adjusted, or "all" for an unsplit object): the one
        # derived from the type of input data named in fx$info_used. Attach it to
        # that scope's flags column where that input data is the one reported, or
        # the disclosure lands on estimates it does not describe.
        described <- unique(paste(fx$row_id, fx$scope, as.character(fx$info_used), sep = "\r"))
        for (sfx in if (split_adjusted == TRUE & format == "wide" & main_es == TRUE)
                      c("_crude", "_adjusted") else "") {
          fcol <- paste0("flags", sfx)
          icol <- paste0("info_used", sfx)
          if (!fcol %in% colnames(res) || !icol %in% colnames(res)) next
          info_row <- as.character(res[[icol]])
          scope_row <- if (sfx == "_crude") "crude" else if (sfx == "_adjusted") "adjusted"
            else if ("adjusted_input" %in% colnames(res) && !"all" %in% fx$scope)
              ifelse(res$adjusted_input %in% TRUE, "adjusted", "crude")
            else "all"
          t_key <- paste(attr(tokens, "row_id"), attr(tokens, "scope"), sep = "\r")
          t_idx <- match(paste(res$row_id, scope_row, sep = "\r"), t_key)
          t_all <- match(paste(res$row_id, "all", sep = "\r"), t_key)
          t_idx[is.na(t_idx)] <- t_all[is.na(t_idx)]
          tok <- unname(tokens)[t_idx]
          add <- !is.na(tok) & !is.na(info_row) &
            paste(res$row_id, scope_row, info_row, sep = "\r") %in% described
          cur <- res[[fcol]]
          cur[is.na(cur)] <- ""
          res[[fcol]][add] <- ifelse(nchar(cur[add]) > 0,
                                     paste0(cur[add], "; ", tok[add]), tok[add])
        }
      }
      # attached at the very end: `[.data.frame` drops non-standard attributes,
      # and res is still reordered/subset below.
      fx_store <- fx
    }
  }

  # missing data guidance
  if (guidance) {
    if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
      res <- .add_es_guidance(res, "_crude", raw_data, measure, object)
      res <- .add_es_guidance(res, "_adjusted", raw_data, measure, object)
    } else {
      res <- .add_es_guidance(res, "", raw_data, measure, object)
    }
  }

  # rounding (flags above use full precision)
  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    res <- .round_numeric_cols(res, digits, "_crude")
    res <- .round_numeric_cols(res, digits, "_adjusted")
  } else {
    res <- .round_numeric_cols(res, digits, "")
  }

  # reorder columns
  all_cols <- colnames(res)

  identity_names   <- c("row_id", "study_id", "author", "year", "outcome",
                        "predictor", "info_expected", "adjusted_input")
  provenance_names <- c("all_info", "info_measure", "es_guidance", "es_selected")
  quality_names    <- c("flags")
  summary_names    <- c("es_summary", "es_consistency", "n_estimations",
                        "dispersion_es")
  primary_names    <- c("es", "se", "es_ci_lo", "es_ci_up",
                        "info_used", "se_source", "measure")
  minmax_names     <- c("overlap_min_max", "diff_min_max",
                        "min_info", "max_info",
                        "min_es_value", "min_es_se", "min_es_ci_lo", "min_es_ci_up",
                        "max_es_value", "max_es_se", "max_es_ci_lo", "max_es_ci_up")

  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    suffixes <- c("_crude", "_adjusted")
  } else {
    suffixes <- ""
  }

  ordered <- character(0)
  ordered <- c(ordered, identity_names[identity_names %in% all_cols])
  for (sfx in suffixes) {
    for (block in list(provenance_names, quality_names, summary_names,
                       primary_names, minmax_names)) {
      cols <- paste0(block, sfx)
      ordered <- c(ordered, cols[cols %in% all_cols])
    }
  }
  # dispersion_es_log* carries E1's exact log-scale statistic from .generate_df(), where
  # the per-method values live, to the flag layer -- which has already run by this
  # point. It is not a user-facing diagnostic (dispersion_es is the one es_consistency
  # reports, on the displayed scale), so it is dropped here rather than appended to the
  # output by include_raw, which defaults to TRUE.
  # .ci_crit* carries the quantile of each interval from the route to the CI-width check
  # (interface I-A6 of the second round of the broad audit of 59f8bb0), internal too.
  internal_only <- grep("^dispersion_es_log|^\\.ci_crit", all_cols, value = TRUE)
  if (length(internal_only)) {
    all_cols <- all_cols[!all_cols %in% internal_only]
    res <- res[, !colnames(res) %in% internal_only, drop = FALSE]
  }

  remaining <- all_cols[!all_cols %in% ordered]
  if (isTRUE(include_raw)) {
    ordered <- c(ordered, remaining)
  }
  res <- res[, ordered, drop = FALSE]

  if (all(is.na(res$author))) res = subset(res, select = -c(author))
  if (all(is.na(res$year))) res = subset(res, select = -c(year))
  if (all(is.na(res$predictor))) res = subset(res, select = -c(predictor))
  if (all(is.na(res$outcome))) res = subset(res, select = -c(outcome))
  if (all(is.na(res$info_expected))) res = subset(res, select = -c(info_expected))

  main_cols <- which(colnames(res) %in% c(
    "es", "se", "es_ci_lo", "es_ci_up",
    "es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude",
    "es_adjusted", "se_adjusted", "es_ci_lo_adjusted", "es_ci_up_adjusted"
  ))

  res[, main_cols] <- lapply(res[, main_cols], function(x) as.numeric(as.character(x)))

  # diagnostic overview
  .measure_label <- function(m) {
    # under exp = TRUE the es column holds the ratio itself, not its log (audit
    # 2026-10-07: the banner said "log(OR)" over natural-scale odds ratios)
    if (isTRUE(exp) && m %in% c("logor", "logrr", "logirr", "loghr")) {
      return(c(logor = "Odds ratio", logrr = "Risk ratio", logirr = "Incidence rate ratio",
               loghr = "Hazard ratio")[[m]])
    }
    labels <- c(d = "Cohen's d", g = "Hedges' g", md = "Mean difference",
                hr = "Hazard ratio", loghr = "log(HR)",
                r = "Pearson r", z = "Fisher's z", or = "Odds ratio",
                rr = "Risk ratio", irr = "Incidence rate ratio",
                logor = "log(OR)", logrr = "log(RR)", logirr = "log(IRR)",
                logvr = "log(VR)", logcvr = "log(CVR)",
                nnt = "NNT", rd = "Risk difference",
                dw = "Within-group d", gw = "Within-group g",
                mdw = "Within-group MD",
                rp = "Partial r", zp = "Fisher's z of partial r",
                prop = "Proportion", alpha = "Cronbach's alpha",
                omega = "McDonald's omega",
                icc = "ICC", sem = "Standard error of measurement")
    if (m %in% names(labels)) labels[m] else m
  }

  .summary_for_suffix <- function(res, suffix) {
    es_col <- paste0("es", suffix)
    info_col <- paste0("info_used", suffix)
    flags_col <- paste0("flags", suffix)
    if (!es_col %in% colnames(res)) return(NULL)

    n_total <- nrow(res)
    es_vals <- res[[es_col]]
    n_estimated <- sum(!is.na(es_vals))
    # floor, not round: 288/289 rounds up to a self-contradicting "100%"
    pct <- floor(100 * n_estimated / n_total)

    info_vals <- res[[info_col]]
    info_vals <- info_vals[!is.na(info_vals) & info_vals != ""]
    method_freq <- sort(table(info_vals), decreasing = TRUE)

    n_flags <- c(alerts = 0L, notes = 0L)
    if (flags_col %in% colnames(res)) {
      flag_vals <- res[[flags_col]]
      flag_vals[is.na(flag_vals)] <- ""
      # an alert asks for a check of the row, a note ([INFO]) does not
      n_alerts <- sum(grepl("\\[(INVALID|DISCORDANT|UNUSUAL)\\]", flag_vals))
      n_flags <- c(alerts = n_alerts, notes = sum(nzchar(flag_vals)) - n_alerts)
    }

    # the input row (row_id), not the position in res: the route view and the
    # long format hold several rows per comparison, so a position identifies no
    # study the reader can look up
    missing_rows <- unique(res$row_id[is.na(es_vals)])

    list(n_total = n_total, n_estimated = n_estimated, pct = pct,
         method_freq = method_freq, n_flags = n_flags,
         missing_rows = missing_rows)
  }

  .say_flags <- function(k) {
    if (sum(k) > 0) {
      message(k[["alerts"]], " row(s) with an alert, ", k[["notes"]], " with notes only",
              if (k[["alerts"]] > 0) " (review_flags() lists the rows to check)" else "")
    }
  }
  is_wide_split <- split_adjusted == TRUE & format == "wide" & main_es == TRUE

  if (is_wide_split) {
    info_crude <- .summary_for_suffix(res, "_crude")
    info_adj   <- .summary_for_suffix(res, "_adjusted")

    message("\n-- metaConvert summary --")
    message("Measure: ", .measure_label(measure), "  |  ", info_crude$n_total, " rows")

    # Crude
    message("\nCrude estimates: ", info_crude$n_estimated, "/", info_crude$n_total,
            " (", info_crude$pct, "%)")
    if (length(info_crude$method_freq) > 0) {
      top <- utils::head(info_crude$method_freq, 5)
      for (i in seq_along(top)) {
        message("  ", format(names(top)[i], width = 25), " ", top[i])
      }
    }
    .say_flags(info_crude$n_flags)
    if (length(info_crude$missing_rows) > 0 && length(info_crude$missing_rows) <= 10) {
      message("Missing ES in input rows: ", paste(info_crude$missing_rows, collapse = ", "))
    } else if (length(info_crude$missing_rows) > 10) {
      message(length(info_crude$missing_rows), " input rows with missing ES")
    }

    # Adjusted
    if (!is.null(info_adj)) {
      message("\nAdjusted estimates: ", info_adj$n_estimated, "/", info_adj$n_total,
              " (", info_adj$pct, "%)")
      if (length(info_adj$method_freq) > 0) {
        top <- utils::head(info_adj$method_freq, 5)
        for (i in seq_along(top)) {
          message("  ", format(names(top)[i], width = 25), " ", top[i])
        }
      }
      .say_flags(info_adj$n_flags)
    }
  } else {
    info <- .summary_for_suffix(res, "")
    if (!is.null(info)) {
      # In the route view a comparison occupies one row per estimation route,
      # and in the long format one row per populated scope, so nrow(res) counts
      # neither in studies. Report both, and do not claim a method was
      # "selected" when main_es = FALSE selects nothing.
      n_cmp <- length(unique(res$row_id))
      route_view <- isFALSE(main_es)
      message("\n-- metaConvert summary --")
      if (route_view || n_cmp != info$n_total) {
        unit <- if (route_view) "estimation routes" else "crude/adjusted rows"
        message("Measure: ", .measure_label(measure), "  |  ", n_cmp,
                " comparisons  |  ", info$n_total, " ", unit)
      } else {
        message("Measure: ", .measure_label(measure), "  |  ", info$n_total, " rows")
      }
      message("ES estimated: ", info$n_estimated, "/", info$n_total,
              " (", info$pct, "%)")
      if (length(info$method_freq) > 0) {
        message(if (route_view) "\nRoutes available:" else "\nMethods selected:")
        top <- utils::head(info$method_freq, 5)
        for (i in seq_along(top)) {
          message("  ", format(names(top)[i], width = 25), " ", top[i])
        }
      }
      .say_flags(info$n_flags)
      if (length(info$missing_rows) > 0 && length(info$missing_rows) <= 10) {
        message("Missing ES in input rows: ", paste(info$missing_rows, collapse = ", "))
      } else if (length(info$missing_rows) > 10) {
        message(length(info$missing_rows), " input rows with missing ES")
      }
    }
  }

  if (!is.null(fx_store)) attr(res, "formulas") <- fx_store

  # The merges above leave row names carried over from intermediate frames ('110',
  # '210', '88', ...), which are neither the input row numbers nor anything else
  # meaningful. Flag messages cite positions ("row 52"), so a reader matching a flag to
  # a printed row was reading two different numbering schemes. NULL restores 1..n.
  rownames(res) <- NULL

  return(res)
}


#' Print a summary of a \dQuote{metaConvert} object
#'
#' @param x An object of class \dQuote{metaConvert}
#' @param digits Number of decimals passed to [summary.metaConvert()] (default 3)
#' @param ... Other arguments passed to [summary.metaConvert()]
#'
#' @details
#' Prints the data frame returned by [summary.metaConvert()].
#'
#' @return
#' `x`, invisibly
#'
#' @export
#'
#' @md
#'
#' @seealso
#' \code{\link{summary.metaConvert}}
#'
#' @examples
#' ### print the results of an object of class metaConvert
#' # (df.haza contains unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid: see ?df.haza)
#' convert_df(df.haza, measure = "g")
print.metaConvert <- function(x, digits = 3, ...) {
  # digits is a formal here: passed through '...', it collided with the digits = 3
  # this method set itself ("matched by multiple actual arguments"; audit 2026-10-07)
  y <- summary.metaConvert(x, digits = digits, ...)
  print(y)
  invisible(x)
}

#' Convert a \dQuote{metaConvert} object into a data frame
#'
#' @param x An object of class \dQuote{metaConvert}
#' @param ... Other arguments passed to [summary.metaConvert()]
#'
#' @details
#' Calls `summary.metaConvert(x, ...)` and returns its data frame
#'
#' @return
#' The data frame of [summary.metaConvert()] (effect sizes, quality flags and guidance,
#' and the input columns with `include_raw = TRUE`)
#'
#' @seealso
#' \code{\link{summary.metaConvert}}
#'
#' @exportS3Method
#'
#' @md
#'
#' @examples
#' ### get the full output as a dataframe
#' # (df.haza contains unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid: see ?df.haza)
#' as.data.frame(convert_df(df.haza, measure = "g"))
as.data.frame.metaConvert <- function(x, ...) {
  summary.metaConvert(x, ...)
}
