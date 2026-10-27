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

  res[[out_col]] <- ifelse(
    is.na(res[[es_col]]), NA_character_,
    paste0(label, " = ",
           round(as.numeric(as.character(res[[es_col]])), digits),
           " [",
           round(as.numeric(as.character(res[[ci_lo_col]])), digits),
           ", ",
           round(as.numeric(as.character(res[[ci_up_col]])), digits),
           "]")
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
             ", overlap: ", round(overlap_raw * 100), "%",
             # 'dispersion_es' is .dispersion_stat() = max|v - median(v)|, not a
             # sample SD (see the rationale at internal_generate_df.R). Label it
             # for what it is; this string is the one place a user reads it.
             ", max dev: ", round(disp_raw, digits)),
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

#' Summarise a metaConvert object into a data frame of effect sizes
#'
#' Turns the object returned by [convert_df()] into a data frame ready for
#' meta-analysis. By default, it has one row per comparison, with the main effect
#' size, its standard error and 95% CI, columns comparing the calculation methods,
#' quality flags, and guidance for rows where no effect size could be computed.
#'
#' @param object an object of class `metaConvert`, returned by [convert_df()].
#' @param digits number of decimal places in the `es_summary` and `es_consistency`
#'   text columns and in the diagnostic min/max/dispersion columns (default 3). The
#'   analysis columns `es`, `se`, `es_ci_lo` and `es_ci_up` are never rounded:
#'   `se` becomes an inverse-variance weight, and rounding it would bias every
#'   pooled estimate.
#' @param flags whether to add the quality flags (default `TRUE`). The `flags`
#'   column (`flags_crude` / `flags_adjusted` when `split_adjusted = TRUE` and
#'   `format_adjusted = "wide"` in [convert_df()]) holds the messages of the checks
#'   run on the input data by [convert_df()] and of the checks run on the computed
#'   effect sizes.
#' @param flag_options a named list of thresholds for the quality flags, overriding
#'   the defaults and any values set in [convert_df()]. The options and their
#'   defaults are listed under "Flag options" in Details. Options that tune the
#'   checks of the input data must be passed to [convert_df()]: given to
#'   `summary()`, they have no effect.
#' @param guidance whether to add, for rows without an effect size, the closest
#'   calculation methods and the input columns they still need (default `TRUE`).
#'   The column is `es_guidance`, or `es_guidance_crude` / `es_guidance_adjusted`.
#' @param include_raw whether the input columns are appended after the effect size
#'   columns (default `TRUE`).
#' @param formulas whether to report how much each effect size depends on the
#'   choice of conversion formula (`or_to_rr`, `cor_to_smd`, `pre_post_to_smd`,
#'   ...). Default `FALSE`. When `TRUE`, a `[FORMULA]` message is added to the
#'   flags column of each row whose estimate depends on such a choice, and the full
#'   table of alternative estimates (as returned by [es_formulas()]) is attached as
#'   the `"formulas"` attribute. [es_formulas()] re-estimates one effect size per
#'   comparison, so the message appears only on rows whose `info_used` is the
#'   input data of that estimate. A `[FORMULA]` message describes a difference in
#'   statistical assumptions; it does not suggest an extraction error. Each
#'   alternative formula requires one more run of [convert_df()] on the whole
#'   dataset (about 30 runs for an SMD or an odds ratio), so on a few hundred rows
#'   this can take a minute or more.
#' @param ... not used.
#'
#' @details
#' For each row, `summary()` gathers the effect sizes that [convert_df()] computed
#' from the available input data, and:
#' 1. keeps a main effect size when requested (`main_es = TRUE` in
#'    [convert_df()]), following the `es_selected` argument of [convert_df()];
#' 1. reports the smallest and the largest estimate, their difference and the
#'    percentage of overlap of their 95% confidence intervals;
#' 1. adds the quality flags (`flags = TRUE`) and, for rows without an effect
#'    size, the missing-data guidance (`guidance = TRUE`).
#'
#' ## Flag options
#' `flag_options` is a named list; options you leave out keep their default.
#' `enable_cross_row`, `enable_informational` and `flag_group` act both on the
#' checks of the input data, run by [convert_df()], and on the checks of the
#' computed effect sizes, run by `summary()`: pass them to [convert_df()] to
#' change both.
#'
#' **Plausibility of each effect size.**
#'
#' - `smd_max` (default 3): an SMD between two groups (d, g) whose absolute value
#'   exceeds this value is flagged.
#' - `smd_within_max` (default `Inf`): same, for a within-group SMD (dw, gw). It
#'   is not checked by default: the change of one group over time is often several
#'   standard deviations (a pain score falling from 7 to 2 with an SD of 1 gives a
#'   within-group SMD of 5), so no single limit separates plausible from
#'   implausible values. The checks that compare each row with the rest of its
#'   pool still apply.
#' - `r_max` (default 0.95): same, for the absolute value of r.
#' - `log_or_max` (default 5): same, for the log-ratio measures (logOR, logRR,
#'   logIRR, logHR).
#' - `n_min` (default 10): sample sizes below this value are flagged (a note shown
#'   only with `enable_informational = TRUE`).
#' - `group_ratio_max` (default 10): an n_exp/n_nexp imbalance above this ratio is
#'   flagged.
#' - `alpha_max`, `icc_max`, `omega_max` (default 0.99 each): reliability
#'   coefficients above this value are flagged as near-perfect.
#' - `se_event_floor` (default TRUE), `se_event_floor_margin` (default 0.75),
#'   `se_event_floor_min_events` (default 10) and `se_event_floor_min_n` (default
#'   20): for an odds ratio or a hazard ratio from binary data, the standard error
#'   of the log ratio is flagged when it is below `se_event_floor_margin` times the
#'   smallest value a comparison of two groups allows. With E events in all, that
#'   value is `2 / sqrt(E)`; for an odds ratio it is also `2 / sqrt(N - E)` with the
#'   N - E non-events, `2 * sqrt(1 / n_exp + 1 / n_nexp)` with the group sizes and
#'   `4 / sqrt(N)` with the total N, the largest applying; for a hazard ratio with
#'   neither the events nor the group sizes, it is `2 / sqrt(N)`. Fewer than
#'   `se_event_floor_min_events` events or `se_event_floor_min_n` participants are
#'   not used, nor is a 2x2 table with an empty cell. The usual cause is the
#'   estimate of a continuous exposure per unit pooled with comparisons of two
#'   groups.
#'
#' **Agreement between the methods of one row.**
#'
#' - `dispersion_max_smd` / `dispersion_max_r` / `dispersion_max_logor` (defaults
#'   0.5 / 0.15 / 1.0): largest accepted absolute deviation of the per-method
#'   estimates from their median, for the standardized mean differences (d, g, dw,
#'   gw), for r, and for the log-ratio family (logOR, logRR, logIRR, logHR). Other
#'   measures use the SMD value, except md, mdw and nnt, whose units are each study's
#'   own and which are not checked.
#' - `diff_max_smd` / `diff_max_r` / `diff_max_logor` (defaults 1.0 / 0.3 / 2.0):
#'   largest accepted difference between the smallest and the largest estimate (not
#'   checked for md, mdw and nnt).
#' - `overlap_min` (default 0.85): smallest accepted overlap between the
#'   confidence intervals of the smallest and the largest estimate (0-1 scale). A low
#'   overlap is reported only when the two estimates differ by at least a quarter of
#'   the standard error of their difference, come from the same kind of data (two
#'   endpoint statistics, or two pre-post change statistics, for a between-group
#'   effect) and are not two different estimators of the same data (two of the
#'   conversions of a median with its quartiles, its range or both, or a Pearson
#'   and a converted Spearman correlation). Intervals that do not overlap at all
#'   are reported whatever these conditions. The intervals of a proportion with no
#'   event, or with events only, are not compared when the proportion entered is
#'   itself 0 or 1 (within its printed precision): the method computed from the
#'   counts applies a continuity correction, and the two intervals differ for that
#'   reason alone. An entered proportion that is not the one the counts give is
#'   still compared.
#' - `overlap_min_diff_smd` / `overlap_min_diff_r` / `overlap_min_diff_logor` /
#'   `overlap_min_diff_prop` / `overlap_min_diff_rel` (defaults 0.1 / 0.03 / 0.05 /
#'   0.01 / 0.05): smallest difference between the smallest and the largest
#'   estimate for their confidence intervals to be compared at all (no overlap or
#'   low overlap). With a few hundred participants, two intervals can overlap
#'   little around estimates that differ in the second decimal. The values apply
#'   to the standardized mean differences (d, g, dw, gw), to correlations (r, z,
#'   rp, zp), to the ratio measures on the log scale, to proportions (raw scale)
#'   and risk differences and, for a mean difference (md, mdw), as a share of the
#'   larger of the two absolute values. Other measures have no minimum.
#' - `se_route_ratio_max` (default 2): a row is flagged when two of its methods
#'   give standard errors that differ by at least this ratio, whether or not their
#'   estimates agree. A standard error taken for a standard deviation, for
#'   example, leaves a mean difference unchanged and changes its precision by the
#'   square root of the sample size. The comparison is not made when one of the
#'   two methods relies on an assumed pre-post correlation, when the larger
#'   standard error comes from a p-value (a p-value reported as "p < 0.001" gives
#'   a standard error that is too large) or from an odds ratio reported without
#'   its interval and group sizes, nor for `nnt`, `icc` and `sem`, nor for a
#'   proportion with no event or with events only, whose standard error depends
#'   entirely on the method used. Two situations
#'   can produce such a ratio on correct data: a confidence interval adjusted for
#'   clustering beside the unadjusted summary data (in simulations, almost always
#'   once the design effect reaches 4), and a 2x2 table with an empty cell analysed
#'   with a continuity correction other than 0.5 in every cell.
#' - `se_route_ratio_max_empty_cell` (default 3): the ratio used in place of
#'   `se_route_ratio_max` when the 2x2 table of the row has an empty cell. The
#'   standard error of such a table is that of its continuity correction, and the
#'   usual corrections give standard errors up to about 3 times apart on correct
#'   tables.
#' - `r_implied_range` (default `c(0, 0.95)`) and `r_implied_tolerance` (default
#'   0.2): for a within-group effect (dw, gw or mdw) entered with `user_es_crude`
#'   on a row that also reports the pre/post means and SDs of the group, without a
#'   pre-post correlation. A within-group SMD depends on the standardizer and on
#'   the pre-post correlation that were used, which reviews rarely report, so the
#'   entered effect is not compared with the one computed at the assumed
#'   correlation. The check asks whether the entered effect can be reproduced from
#'   the means and SDs of the row with a usual standardizer (the baseline SD, the
#'   follow-up SD, their mean, their pooled value, the pooled value with the two
#'   time points entered as two groups, or the SD of the change, with or without
#'   rescaling to the raw-score metric) and a pre-post correlation within
#'   `r_implied_range`. If it can, an `[INFO]` note gives the standardizer and the
#'   correlation it implies; if it cannot, the row is flagged with the range of
#'   values the means and SDs allow. A meta-analysis usually applies one formula
#'   to all its rows: when at least three rows of a pool, and at least a share
#'   `r_implied_share` (default 0.75) of those the means and SDs can reproduce,
#'   follow the same convention (the same standardizer, or the same correlation
#'   within 0.03), a note on the first of them states it, with the arguments of
#'   [convert_df()] that reproduce the entered effects. The rows that follow the
#'   convention then carry no note of their own, and a row that is more than
#'   `r_implied_tolerance` away from it in correlation, or more than
#'   `r_implied_rel_tolerance` (default 0.10, that is 10%) in effect for a
#'   standardizer without correlation, is flagged. An effect entered without a
#'   standard error or a confidence interval gives no estimate, and a note says
#'   so; it is still compared with the means and SDs of its row and with the
#'   convention of its pool. For mdw, the entered mean change is compared with the difference
#'   between the two means, and the correlation is the one implied by the entered
#'   confidence interval. An interval that implies a correlation of 0, or a
#'   within-group SMD computed as the SMD of two groups, means that the two time
#'   points were analysed as two independent groups, which gives the study the
#'   wrong weight: such rows are flagged when their pool reads that way (at least
#'   three quarters of its rows, or all of them in a pool of one or two rows).
#'   Rows that report `r_pre_post_exp` are compared with the effect computed at
#'   that correlation instead, and so are all rows when both `r_pre_post` and
#'   `pre_post_to_smd` were passed to [convert_df()].
#' - `r_row_range` (default `c(0, 0.99)`) and `r_row_rel_tolerance` (default
#'   0.05): for a within-group row (dw, gw or mdw) that reports the pre and post
#'   SDs of the group together with a statistic of its change: the SD, the
#'   standard error or the confidence interval of the mean change, a paired t, F
#'   or p-value, or a within-group d or g of the change-score type. These data
#'   determine the pre-post correlation of the row (the SD of the change is the
#'   mean change times the square root of n divided by t, and the correlation
#'   follows from that SD and the two SDs). The methods of such a row differ
#'   only by the correlation each was computed with, so their estimates and
#'   intervals are not compared with one another. A statistic that no correlation
#'   between -1 and 1 can produce from the two SDs, rounding included, is
#'   flagged: the usual causes are a standard error entered as an SD, a statistic
#'   or SDs that belong to another outcome or time point, and a wrong sample
#'   size. A correlation that is possible but outside what a sample of that size
#'   gives for a true correlation within `r_row_range` is flagged as unusual.
#'   Otherwise an `[INFO]` note gives the correlation of the row, which can be
#'   entered in `r_pre_post_exp` for the row to be computed with it; the
#'   estimates are not changed. A p-value of 0.001 or less, or equal to a usual
#'   threshold (0.05, 0.01), may be a bound and gives no correlation. Two change
#'   statistics of one row are still compared when they do not give the same SD
#'   of the change, and a within-group d or g of the raw-score type is compared
#'   with what the means and SDs give for the usual standardizers. When the row
#'   also holds an effect entered with `user_es_crude`, an entered effect (for
#'   mdw, an entered interval) within `r_row_rel_tolerance` of what the change
#'   statistic of the row gives, or within the rounding of the printed values,
#'   is explained by the data of the row itself: a review may use the SD of the
#'   change where a study reports one and assume a correlation for its other
#'   studies only. Such a row is not held against the convention of its pool
#'   when that convention uses a correlation in the same way; it is when the
#'   pool is standardized without any correlation. In simulations, about 2
#'   erroneous effects in 100 matched the change statistic of their row by
#'   chance and were explained in this way; a smaller `r_row_rel_tolerance`
#'   makes the match stricter.
#' - `direction_disagreement_min` (default 0.1): the smallest and the largest
#'   estimate are reported as pointing in opposite directions only when both are
#'   at least this far from the null (analysis scale).
#' - `ignore_sign_reversal` (default FALSE): when, in every row with several
#'   estimates, the smallest and the largest are exact sign reversals of each
#'   other, treat this as a coding-direction issue, not a disagreement.
#'
#' **Comparison between rows.**
#'
#' - `enable_cross_row` (default TRUE): run the checks that compare rows with each
#'   other.
#' - `flag_group` (default NULL): one or more column names (e.g. `"outcome"` or
#'   `c("outcome", "subgroup")`) defining the groups of comparable rows within
#'   which the cross-row checks run (outliers, direction conflict, duplicated
#'   `study_id`, mixed NNT types or standardizers). With `NULL`, the whole dataset
#'   is one pool. Set it for multi-outcome data: a study contributing several
#'   outcomes is then no longer flagged as a duplicate, and outliers are judged
#'   against rows of the same group. Checks within a row, and the checks for
#'   identical statistics or results across studies, are unaffected.
#' - `iqr_mult` (default 3): IQR multiplier of the outlier checks. The outlier
#'   checks are not run for `nnt`, whose values span orders of magnitude between
#'   ordinary studies (an RD of 0.35 is an NNT of 3, an RD of 0.02 an NNT of 50).
#' - `outlier_min_deviation` (default `NULL`, which uses 1.0 for d, g, dw, gw and the
#'   log-ratio families, 0.3 for r, rp and rd, 0.5 for z and zp, 0.5 for the SEM on the
#'   log scale, and for alpha, the ICC and omega 0.5 on the Bonett and Fisher scales,
#'   0.08 on the Hakstian-Whalen scale and 0.05 on the raw scale; no minimum for the
#'   other measures, such as md, mdw and proportions): smallest absolute deviation
#'   from the pool median for an effect size to be reported as an outlier.
#' - `se_outlier_min_ratio` (default 3): smallest ratio between a size-normalised
#'   standard error and the pool median for the SE to be reported as an outlier;
#'   `se_ratio_extreme` (default 10): ratio above which it is reported as extreme.
#' - `se_outlier_missing_n` (default FALSE) and `se_missing_n_ratio` (default 5):
#'   the SE outlier checks normalise each SE by the sample size, so a row that
#'   reports an SE but no sample size is left out of them without any message.
#'   With `se_outlier_missing_n = TRUE`, such a row is flagged when its raw SE is
#'   more than `se_missing_n_ratio` times smaller than the pool median. This can
#'   add a flag but never change another one. It is off by default because it is
#'   the only check that compares standard errors not adjusted for sample size.
#' - `sd_outlier_ratio` (default 5) and `sd_outlier_smd` (default FALSE): flag a
#'   row whose SD is at least `sd_outlier_ratio` times below the pool median. The
#'   check runs by default for `md` and `mdw` only; `sd_outlier_smd = TRUE`
#'   extends it to the standardized measures.
#' - `direction_conflict_min` (default 2), `direction_conflict_pct` (default 10),
#'   `direction_conflict_lone_pct` (default 20) and `direction_conflict_info`
#'   (default TRUE): a pool is flagged when it holds both significantly positive
#'   and significantly negative studies. Each side needs at least
#'   `direction_conflict_min` studies and `direction_conflict_pct` percent of the
#'   pool, unless it is a single significant row making up at least
#'   `direction_conflict_lone_pct` percent of the pool (`Inf` disables this
#'   exception). With `direction_conflict_info = TRUE`, the majority side is
#'   reported as `[INFO]` and the minority side as `[UNUSUAL]`; with `FALSE`, only
#'   the minority side is flagged.
#'
#' **Checks of the input data (pass these to [convert_df()]).**
#'
#' - `sd_ratio_max` (default 10): SD ratio between arms above which a row is
#'   flagged.
#' - `sd_ratio_bl_ep_min` (default 0.7): baseline/endpoint SD ratio below which a
#'   row is flagged.
#' - `baseline_imbalance_max` (default 0.30): standardised baseline imbalance above
#'   which a row is flagged.
#' - `templated_min_match` (default 3): number of non-integer values that a block
#'   of statistics identical across studies must share to be flagged.
#' - `identical_es_n_ratio` (default 1.5): two different studies reporting the same
#'   effect size and the same confidence interval (`user_es_crude`, `user_ci_lo_crude`
#'   and `user_ci_up_crude`, or their adjusted twins) are flagged `[UNUSUAL]` when
#'   their sample sizes differ by at least this ratio, since an interval reflects the
#'   precision of its study, and noted `[INFO]` otherwise. Two studies reporting the
#'   same four counts of a 2x2 table (at least 30 participants and two different
#'   non-zero counts) are flagged `[UNUSUAL]`.
#' - `paired_as_indep_tol` (default 0.07): tolerance on the implied critical value
#'   when testing whether a within-subject CI was built with the
#'   independent-groups SE.
#' - `range_sd_lo_mult` / `range_sd_hi_mult` (defaults 0.5 / 2.5): band, in
#'   multiples of Wan's expected range/SD ratio, outside which a reported range
#'   and SD are flagged as inconsistent. The lower limit never exceeds 3: on a
#'   bounded scale the range cannot grow beyond the width of the scale, so a large
#'   sample spread evenly across it keeps a range of about 3.5 SDs, and a limit
#'   still growing with the sample size would flag it.
#' - `margin_range_min` (default 0.3): for `measure = "r"` or `"z"` pools built
#'   from 2x2 tables, the spread of event rates across the pool above which, when
#'   the pool also reaches below 0.10 or above 0.90, an `[INFO]` note says that the
#'   tetrachoric correlation is weakly identified at extreme margins.
#' - `floor_position_severe` / `floor_position_mild` (defaults 0.20 / 0.28):
#'   standardised floor positions below which the reliability standard error
#'   computed from n and k (the number of items) is reported as unreliable
#'   (`[UNUSUAL]` / `[INFO]`).
#' - `omega_hs_suspect_max` (default 0.40): an omega recorded as
#'   `omega_type = "total"` or `"subscale"` at or below this value is flagged
#'   `[UNUSUAL]` as a possible omega_hierarchical_subscale (the specific factor's
#'   share of a subscale score) entered under the wrong label; `0` disables the
#'   check.
#' - `overlap_tol` (default 0.02): used only when the data contain a `cohort_id`
#'   column (an identifier shared by every row and every paper that describe the
#'   same participants). Within a pool, the check flags one cohort reported by two
#'   papers, and a row whose `n_sample` equals, within `max(2, overlap_tol x n)`,
#'   the sum of other rows of the same cohort (a sample beside its subgroups).
#' - `reliability_se_min_ratio` (default 0.5): a reported standard error of alpha,
#'   omega or an ICC, or the one implied by its reported interval, below this
#'   multiple of the standard error computed from n and k (the number of items or
#'   measurements) is flagged `[UNUSUAL]` as narrower than the sample size allows,
#'   since it sets the row's weight. Under `measure = "sem"`, the same ratio
#'   applies to a reported SEM or SDC standard error or interval, read on the log
#'   scale against \eqn{\sqrt{1/(2\,df)}} with the largest df the design allows,
#'   \eqn{(n - 1)(k - 1)}.
#'
#' **Optional notes.**
#'
#' - `enable_informational` (default FALSE): also show the optional `[INFO]` notes
#'   (small sample size, identical SDs in both arms, identical means in both arms, a
#'   zero cell in a 2x2 table, a possible change score entered as an endpoint, and a
#'   user-entered CI whose width matches a t but not a z critical value).
#'
#' @return
#' A data frame with, by default, one row per comparison (see `main_es` and
#' `format_adjusted` in [convert_df()] for the other layouts). Columns marked `*`
#' below carry the suffix `_crude` or `_adjusted` when crude and adjusted
#' estimates are shown in separate columns (`split_adjusted = TRUE` with
#' `format_adjusted = "wide"` in [convert_df()]), and no suffix otherwise.
#'
#' **1. Row identifiers.**
#' The first columns copy the identifiers of each row from the input data. A
#' column absent from the input is absent from the output.
#'
#' \tabular{ll}{
#'  \code{row_id} \tab Row number in the original dataset.\cr
#'  \tab \cr
#'  \code{study_id} \tab Identifier of the study.\cr
#'  \tab \cr
#'  \code{author} \tab Name of the author of the study.\cr
#'  \tab \cr
#'  \code{year} \tab Year of publication of the study.\cr
#'  \tab \cr
#'  \code{predictor} \tab Name of the predictor (intervention, risk factor, etc.).\cr
#'  \tab \cr
#'  \code{outcome} \tab Name of the outcome.\cr
#'  \tab \cr
#'  \code{info_expected} \tab Types of input data users expect to be used to estimate their effect size measure.\cr
#'  \tab \cr
#' }
#'
#' **2. Information on generated effect sizes.**
#' These columns describe the calculations: the measure estimated, the number and
#' types of input data available for it, and the method that gave the main effect
#' size.
#'
#' \tabular{ll}{
#'  \code{all_info*} \tab list of input data available in the dataset that was used to estimate any effect size measure.\cr
#'  \tab \cr
#'  \code{measure*} \tab effect size measure requested by the user. On a \code{user_input_*} row it is the measure the value was entered as (\code{user_es_original_measure_*}), which records where the conversion started; the effect size itself is always on the requested scale.\cr
#'  \tab \cr
#'  \code{info_measure*} \tab input data available to estimate the requested effect size measure.\cr
#'  \tab \cr
#'  \code{n_estimations*} \tab number of input data available to estimate the requested effect size measure.\cr
#'  \tab \cr
#'  \code{es_selected*} \tab method chosen by users to estimate the main effect size when overlapping data are present.\cr
#'  \tab \cr
#'  \code{info_used*} \tab type of input data used to estimate the main effect size.\cr
#'  \tab \cr
#' }
#'
#' **3. Main effect size.**
#' The main effect size, its standard error and its 95% CI.
#'
#' \tabular{ll}{
#'  \code{es*} \tab main effect size value.\cr
#'  \tab \cr
#'  \code{se*} \tab standard error of the effect size.\cr
#'  \tab \cr
#'  \code{es_ci_lo*} \tab lower bound of the 95% CI around the effect size.\cr
#'  \tab \cr
#'  \code{es_ci_up*} \tab upper bound of the 95% CI around the effect size.\cr
#'  \tab \cr
#'  \code{se_source*} \tab for \code{measure = "alpha"}, \code{"omega"}, \code{"icc"} and \code{"sem"} only: where the standard error came from, \code{"closed_form"} (computed from the sample size and the number of items or measurements; \code{"df"} for an SEM, computed from its degrees of freedom), \code{"reported_se"}, \code{"reported_ci"} or \code{"user_input"}. Reviews following the COSMIN guidance for systematic reviews of measurement instruments report which estimates rely on a computed standard error.\cr
#'  \tab \cr
#' }
#'
#' **4. Overlapping effect sizes.**
#' These columns are useful only when a row has several types of input data for
#' the requested measure. They identify the smallest and the largest effect size
#' of the row, with indicators of their agreement.
#'
#' \tabular{ll}{
#'  \code{min_info*} \tab type of input data leading to the smallest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{min_es_value*} \tab smallest effect size value for the comparison.\cr
#'  \tab \cr
#'  \code{min_es_se*} \tab standard error of the smallest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{min_es_ci_lo*} \tab lower bound of the 95% CI of the smallest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{min_es_ci_up*} \tab upper bound of the 95% CI of the smallest effect size for the comparison.\cr
#'  \tab \cr
#' }
#'
#' \tabular{ll}{
#'  \code{max_info*} \tab type of input data leading to the largest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{max_es_value*} \tab largest effect size value for the comparison.\cr
#'  \tab \cr
#'  \code{max_es_se*} \tab standard error of the largest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{max_es_ci_lo*} \tab lower bound of the 95% CI of the largest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{max_es_ci_up*} \tab upper bound of the 95% CI of the largest effect size for the comparison.\cr
#'  \tab \cr
#' }
#'
#' \tabular{ll}{
#'  \code{diff_min_max*} \tab difference between the smallest and largest effect size for the comparison.\cr
#'  \tab \cr
#'  \code{overlap_min_max*} \tab % of overlap between the 95% CIs of the largest/smallest effect sizes for the comparison.\cr
#'  \tab \cr
#'  \code{dispersion_es*} \tab maximum absolute deviation of the effect sizes from their median for the comparison (used by the check of agreement between methods).\cr
#'  \tab \cr
#' }
#'
#' **5. Quality flags.**
#' When `flags = TRUE` (the default), a `flags*` column lists the issues detected
#' for the row, separated by semicolons (empty when none).
#'
#' \tabular{ll}{
#'  \code{flags*} \tab quality flags for the effect size in this row.\cr
#'  \tab \cr
#' }
#'
#' The checks cover:
#' - numeric integrity: Inf/NaN values, negative SE, inverted CI, effect size
#'   outside its CI, a CI whose width does not match the SE (allowing for the
#'   rounding of the values a study printed), a standard error of zero, whether
#'   entered as such or implied by a CI whose two bounds are equal or by a
#'   correlation of exactly 1 or -1;
#' - bounds: correlation outside -1 to 1, non-positive OR/RR, NNT between -1 and 1,
#'   proportion outside 0 to 1, RD outside -1 to 1, and a reported CI bound outside
#'   the range of its measure (a proportion, a correlation, a risk difference or a
#'   reliability coefficient entered with `user_es_crude` or `user_es_adj`);
#' - plausibility: unusually large SMD, zero SE, high correlation, large logOR or
#'   logRR, small sample size;
#' - outliers: an effect size or SE far from those of the other rows (IQR method);
#' - agreement between methods: high dispersion, low or zero CI overlap, large
#'   min-max difference, opposite directions, standard errors that differ by a
#'   factor of two or more, a within-group effect that the pre/post means and SDs
#'   of its row cannot reproduce or that does not follow the convention of its
#'   pool, an interval that treats the two time points of a group as independent
#'   groups, and rows that mix standardizers, z-transforms or NNT types. When one
#'   of the two estimates compared is converted from a median with its quartiles
#'   or range, the message says so, and gives the ratio of the two halves of the
#'   interquartile range (or of the range) when it is below 0.67 or above 1.5:
#'   the converted mean is then unreliable;
#' - standard error versus sample size: an SE implausibly small or large for the
#'   sample size (for a within-group effect, the sample size is that of the group,
#'   the lower limit allows for the pre-post correlation and the upper limit for
#'   the size of the effect), and, for an odds
#'   ratio or a hazard ratio, an SE below the smallest value a comparison of two
#'   groups allows given its number of events or participants;
#' - direction conflict: significantly positive and significantly negative studies
#'   in the same pool;
#' - duplication: several rows sharing the same `study_id`, and two different
#'   studies reporting the same effect size and CI, or the same 2x2 table;
#' - columns that are not read: a within-group d or g reported by a study
#'   (`paired_d_exp`, `paired_g_exp`) without `paired_d_type`, which says how the
#'   value was standardized and has no default, and a `cohen_d` or `hedges_g`
#'   entered under a within-group measure (dw, gw or mdw).
#'
#' Every message starts with a severity tag: `[INVALID]` (arithmetically
#' impossible), `[UNUSUAL]` (verify the extraction), `[DISCORDANT]` (calculation
#' methods disagree) or `[INFO]` (a disclosure, nothing to fix). Messages from the
#' checks of the input data, run by [convert_df()], appear in the same column.
#'
#' Two further columns summarise the row in words: `es_summary*` (the selected
#' estimate, its interval and the method it came from) and `es_consistency*` (the
#' agreement between the calculation methods available for the row); `digits`
#' sets their rounding. With `format_adjusted = "long"`, an `adjusted_input`
#' column (TRUE/FALSE) says whether the row holds the adjusted or the crude
#' estimate.
#'
#' **6. Missing data guidance.**
#' When `guidance = TRUE` (the default), an `es_guidance*` column gives, for rows
#' without an effect size, the closest calculation methods and the input columns
#' they still need (empty otherwise).
#'
#' \tabular{ll}{
#'  \code{es_guidance*} \tab guidance on which columns to add to obtain an effect size.\cr
#'  \tab \cr
#' }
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

  # -----------------------------------------------------------------------

  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    res1 <- .generate_df(
      x = raw_data, list_df = df_es, ordering = ordering_crude, exp = exp,
      digits = digits, suffix = "_crude", measure = measure,
      es_selected = es_selected, list_df_es_enh = list_df_es_enh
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
      main_es = TRUE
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
      es_selected = es_selected, list_df_es_enh = list_df_es_enh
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
    r_def_exp <- attr(object, "r_defaulted_exp")
    pp_explicit <- attr(object, "pre_post_explicit")
    # the pre-post correlation convert_df() ran with (its argument, 0.8 when not passed)
    r_pp_value <- attr(object, "conversion_args")$r_pre_post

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
                              r_pre_post_value = r_pp_value)
      res <- .flag_es_quality(res, measure, exp, "_adjusted", raw_data, opts, input_val,
                              alpha_to_es = alpha_method, icc_to_es = icc_method, omega_to_es = omega_method,
                              prop_to_es = prop_method, pre_post_to_smd = pp_method,
                              pool_sd = pool_sd_used, r_defaulted = r_def,
                              smd_denom = smd_denom_used, es_order = ordering_adj,
                              z_transform = z_transform_used,
                              sem_to_es = sem_method,
                              route_es = route_es, r_defaulted_exp = r_def_exp,
                              pre_post_explicit = pp_explicit,
                              r_pre_post_value = r_pp_value)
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
                              r_pre_post_value = r_pp_value)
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
  internal_only <- grep("^dispersion_es_log", all_cols, value = TRUE)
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

    n_flags <- 0
    if (flags_col %in% colnames(res)) {
      flag_vals <- res[[flags_col]]
      n_flags <- sum(!is.na(flag_vals) & nchar(flag_vals) > 0)
    }

    # the input row (row_id), not the position in res: the route view and the
    # long format hold several rows per comparison, so a position identifies no
    # study the reader can look up
    missing_rows <- unique(res$row_id[is.na(es_vals)])

    list(n_total = n_total, n_estimated = n_estimated, pct = pct,
         method_freq = method_freq, n_flags = n_flags,
         missing_rows = missing_rows)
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
    if (info_crude$n_flags > 0) message(info_crude$n_flags, " row(s) with quality flags")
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
      if (info_adj$n_flags > 0) message(info_adj$n_flags, " row(s) with quality flags")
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
      if (info$n_flags > 0) message(info$n_flags, " row(s) with quality flags")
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


#' Print a summary of an object of class \dQuote{metaConvert}
#'
#' @param x an object of class \dQuote{metaConvert}
#' @param digits number of decimal places in the printed summary columns (default 3),
#'   passed to [summary.metaConvert()].
#' @param ... further arguments passed to [summary.metaConvert()].
#'
#' @details
#' Prints the data frame returned by [summary.metaConvert()].
#'
#' @return
#' \code{x}, invisibly. Called for its side effect: the summary produced by
#' \code{\link{summary.metaConvert}} is printed.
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
#' convert_df(df.haza, measure = "g")
print.metaConvert <- function(x, digits = 3, ...) {
  # digits is a formal here: passed through '...', it collided with the digits = 3
  # this method set itself ("matched by multiple actual arguments"; audit 2026-10-07)
  y <- summary.metaConvert(x, digits = digits, ...)
  print(y)
  invisible(x)
}

#' Convert a \dQuote{metaConvert} object to a dataframe
#'
#' @param x an object of class \dQuote{metaConvert}
#' @param ... other arguments passed to \code{\link{summary.metaConvert}}
#'
#' @details
#' Convenience wrapper around \code{summary.metaConvert(x, ...)}.
#'
#' @return
#' A dataframe containing the effect size results, diagnostics, and all input data columns.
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
#' as.data.frame(convert_df(df.haza, measure = "g"))
as.data.frame.metaConvert <- function(x, ...) {
  summary.metaConvert(x, ...)
}
