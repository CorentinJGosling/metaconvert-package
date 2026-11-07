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
#'   ...). Default `FALSE`. When `TRUE`, a `[FORMULA]` message is added to the rows
#'   whose estimate depends on such a choice, and the table of alternative estimates
#'   returned by [es_formulas()] is attached as the `"formulas"` attribute. The
#'   message describes a choice of statistical assumptions, not an extraction error.
#'   Each alternative formula requires one more run of [convert_df()] (about 30 for
#'   an SMD or an odds ratio), so on a few hundred rows this can take a minute or
#'   more.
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
#' computed effect sizes, run by `summary()`: pass them to [convert_df()] to change
#' both.
#'
#' ### Plausibility of each effect size
#' - `smd_max` (default 3): largest accepted absolute d or g.
#' - `smd_within_max` (default `Inf`, so not checked): the same for dw and gw. The
#'   change of one group over time is often several SDs (a pain score falling from 7
#'   to 2 with an SD of 1 gives 5), so no default limit would be useful.
#' - `r_max` (default 0.95): largest accepted absolute r.
#' - `log_or_max` (default 5): largest accepted absolute logOR, logRR, logIRR or
#'   logHR.
#' - `n_min` (default 10): smaller samples get a note when
#'   `enable_informational = TRUE`.
#' - `group_ratio_max` (default 10): largest accepted n_exp/n_nexp ratio.
#' - `alpha_max`, `icc_max`, `omega_max` (default 0.99 each): reliability
#'   coefficients above this value are flagged as near-perfect.
#' - `se_event_floor` (default `TRUE`), `se_event_floor_margin` (0.75),
#'   `se_event_floor_min_events` (10) and `se_event_floor_min_n` (20): flag a log
#'   odds ratio or log hazard ratio from binary data whose SE is below
#'   `se_event_floor_margin` times the smallest SE a comparison of two groups
#'   allows, such as \eqn{2/\sqrt{E}} with E events (the group sizes and, for an odds
#'   ratio, the non-events give other limits). Counts below the two minimums are not
#'   used. The usual cause is a per-unit estimate of a continuous exposure pooled
#'   with comparisons of two groups.
#' - `se_two_group_floor` (default `TRUE`), `se_two_group_floor_margin` (0.6) and
#'   `se_two_group_floor_info` (0.8): compare the SE of a d or g entered by the user
#'   with the smallest SE two independent groups allow,
#'   \eqn{J\sqrt{1/n_{exp} + 1/n_{nexp}}} (\eqn{2J/\sqrt{N}} when only the total
#'   is known), J being Hedges' correction. Below `se_two_group_floor_margin` times
#'   this value the row is flagged as unusual; below `se_two_group_floor_info` times
#'   it, a note names the designs that can give such an SE: an analysis adjusted
#'   for a baseline covariate, change scores, or a crossover trial.
#'
#' ### Agreement between the methods of one row
#' - `dispersion_max_smd`, `dispersion_max_r`, `dispersion_max_logor` (defaults
#'   0.5, 0.15, 1.0): largest accepted deviation of the per-method estimates from
#'   their median, for the SMDs, r and the log ratios. Other measures use the SMD
#'   value; md, mdw and nnt are not checked, their units being each study's own.
#' - `diff_max_smd`, `diff_max_r`, `diff_max_logor` (defaults 1.0, 0.3, 2.0):
#'   largest accepted difference between the smallest and the largest estimate.
#' - `overlap_min` (default 0.85): smallest accepted overlap of their confidence
#'   intervals (0 to 1). A low overlap is reported only when the two estimates come
#'   from the same kind of data and differ by at least a quarter of the standard
#'   error of their difference. Intervals that do not overlap at all are reported
#'   without these two conditions.
#' - `overlap_min_diff_smd`, `overlap_min_diff_r`, `overlap_min_diff_logor`,
#'   `overlap_min_diff_prop`, `overlap_min_diff_rel` (defaults 0.1, 0.03, 0.05,
#'   0.01, 0.05): smallest difference between the two estimates for their intervals
#'   to be compared at all, for SMDs, correlations, log ratios, proportions and risk
#'   differences, and mean differences (as a share of the larger value). With a few
#'   hundred participants, intervals can overlap little around estimates that differ
#'   in the second decimal.
#' - `se_route_ratio_max` (default 2) and `se_route_ratio_max_empty_cell` (default
#'   3, for a 2x2 table with an empty cell): largest accepted ratio between the
#'   standard errors of two methods of a row. A standard error entered as an SD, for
#'   example, leaves a mean difference unchanged and changes its standard error by a
#'   factor of the square root of n. The ratio is not checked when one of the
#'   standard errors relies on an assumed pre-post correlation, when the larger one
#'   comes from a p-value or from an odds ratio entered without the sizes of the two
#'   groups, between a method based on binary data and one based on continuous data
#'   (dichotomising an outcome costs precision), when one of the two estimates is
#'   converted at a fixed baseline risk (a risk difference from an odds or risk ratio,
#'   the reverse, or an odds ratio and a risk ratio converted into each other with
#'   `or_to_rr = "grant"` or `rr_to_or = "grant"`), for a proportion with no event or
#'   with events only, and for nnt, icc and sem. For a mean difference, the part of
#'   the ratio that comes from unequal SDs in the two groups (a standard error that
#'   adds the two variances beside one built on the pooled SD) is set aside. With
#'   `split_adjusted = FALSE`, an adjusted estimate is compared with a crude one only
#'   when `cov_outcome_r` is known, its standard error being first brought back to the
#'   scale of the crude one: for a standardized mean difference, and for a correlation,
#'   a Fisher's z or a log odds ratio converted from one, only the part of its variance
#'   that does not depend on the effect is divided by \eqn{1 - R^2}{1 - R^2}; for the
#'   other estimates the whole standard error is divided by
#'   \eqn{\sqrt{1 - R^2}}{sqrt(1 - R^2)}. The ratio reported is the one compared with
#'   the threshold. A confidence interval adjusted for clustering, beside unadjusted
#'   summary data, can also produce such a ratio.
#' - `pool_sd_diff_max` (default 0.2, `Inf` to switch it off): with `pool_sd = FALSE`,
#'   a d or g computed from the pre/post means or the mean changes of two groups
#'   divides each group's change by its own SD before taking the difference, whereas
#'   most reviews divide the difference by one SD pooled across the groups
#'   (`pool_sd = TRUE`). When the two values differ in sign or by more than
#'   `pool_sd_diff_max`, a note gives both.
#' - `r_implied_range` (default `c(0, 0.95)`), `r_implied_tolerance` (0.2),
#'   `r_implied_share` (0.75) and `r_implied_rel_tolerance` (0.10): for a
#'   within-group effect (dw, gw, mdw) entered in `user_es_crude` beside the pre/post
#'   means and SDs of its group, the check asks whether a usual standardizer and a
#'   pre-post correlation within `r_implied_range` reproduce it. A note gives the
#'   standardizer and the correlation it implies, and a row that nothing reproduces
#'   is flagged. When at least three rows, and a share `r_implied_share` of the pool,
#'   follow one convention, a single note states it, and a row more than
#'   `r_implied_tolerance` away from it in correlation (or `r_implied_rel_tolerance`
#'   in effect) is flagged. An interval that treats the two time points as two
#'   independent groups is flagged when most of the pool reads that way. Rows with
#'   `r_pre_post_exp`, and all rows when both `r_pre_post` and `pre_post_to_smd` are
#'   passed to [convert_df()], are compared with the effect computed at that
#'   correlation instead.
#' - `r_row_range` (default `c(0, 0.99)`) and `r_row_rel_tolerance` (0.05): for a
#'   within-group row that reports the pre and post SDs and a statistic of the change
#'   (its SD, SE or CI, a paired t, F or p-value, or a change-score d or g), these
#'   data give the pre-post correlation of the row. The methods of such a row differ
#'   only by the correlation each assumes, so they are not compared with one another.
#'   A statistic that no correlation can produce is flagged (the usual causes are an
#'   SE entered as an SD, data from another outcome or time point, and a wrong sample
#'   size), and so, as unusual, is a correlation outside what `r_row_range` allows at
#'   that sample size. Otherwise a note gives the correlation, which you can enter in
#'   `r_pre_post_exp`. A p-value of 0.001 or less, or equal to 0.05 or 0.01, may be a
#'   bound and gives no correlation. An effect in `user_es_crude` within
#'   `r_row_rel_tolerance` of what the change statistic gives is treated as computed
#'   from it.
#' - `direction_disagreement_min` (default 0.1): two estimates are reported as
#'   pointing in opposite directions only when both are at least this far from the
#'   null (analysis scale).
#' - `ignore_sign_reversal` (default `FALSE`): when the smallest and the largest
#'   estimates of every row are exact sign reversals of each other, read this as a
#'   difference in the coding of direction and do not report it.
#'
#' ### Comparison between rows
#' - `enable_cross_row` (default `TRUE`): run the checks that compare rows.
#' - `flag_group` (default `NULL`, the whole dataset): one or more columns (for
#'   example `"outcome"` or `c("outcome", "subgroup")`) defining the pools within
#'   which rows are compared. Set it for multi-outcome data, so that a study with
#'   several outcomes is not flagged as a duplicate and outliers are judged within
#'   an outcome. The search for statistics identical across studies always covers
#'   the whole dataset: two studies of one pool sharing them are flagged, two
#'   studies of different pools only noted, since one trial can appear in two pools
#'   under two labels. When one sheet holds several meta-analyses, set `flag_group`
#'   to the column that names each of them.
#' - `iqr_mult` (default 3): IQR multiplier of the outlier checks, which are not run
#'   for nnt.
#' - `outlier_min_deviation` (default `NULL`): smallest deviation from the pool
#'   median for an effect size to be an outlier. By default 1.0 for the SMDs and the
#'   log ratios, 0.3 for r, rp and rd, 0.5 for z, zp and the log SEM, and for the
#'   reliability coefficients 0.5 on the Bonett and Fisher scales, 0.08 on the
#'   Hakstian-Whalen scale and 0.05 on the raw scale; no minimum for md, mdw and
#'   proportions.
#' - `se_outlier_min_ratio` (default 3) and `se_ratio_extreme` (default 10): ratios
#'   to the pool median above which a standard error, normalised by sample size, is
#'   an outlier and an extreme one.
#' - `se_outlier_missing_n` (default `FALSE`) and `se_missing_n_ratio` (default 5):
#'   a row with a standard error but no sample size is left out of those checks.
#'   With `se_outlier_missing_n = TRUE`, it is flagged when its standard error is more
#'   than `se_missing_n_ratio` times below the pool median.
#' - `sd_outlier_ratio` (default 5) and `sd_outlier_smd` (default `FALSE`): flag an
#'   SD at least `sd_outlier_ratio` times below the pool median, for md and mdw, and
#'   also for the SMDs with `sd_outlier_smd = TRUE` (off by default because SMD pools
#'   mix instruments). In an SMD pool, rows whose `instrument` column names the same
#'   instrument, three at least, have their SDs compared with each other in the same
#'   way, whatever the values of `sd_outlier_smd` and `sd_cv_outlier`;
#'   `sd_outlier_ratio = Inf` turns this comparison off.
#' - `sd_cv_outlier` (default `TRUE`) and `sd_cv_outlier_ratio` (default 3): in a d or
#'   g pool, flag an SD that is at least `sd_cv_outlier_ratio` times below the pool
#'   median both as it is and divided by its mean (the endpoint means). A standard
#'   error entered as an SD is far too small on both counts, whereas another instrument
#'   changes only the first. Rows compared within their instrument (see
#'   `sd_outlier_ratio`) are not flagged by this check.
#' - `direction_conflict_min` (2), `direction_conflict_pct` (10),
#'   `direction_conflict_lone_pct` (20) and `direction_conflict_info` (`TRUE`): flag
#'   a pool holding both significantly positive and significantly negative studies,
#'   when each side has at least `direction_conflict_min` studies and
#'   `direction_conflict_pct` percent of the pool, or is a single study making up at
#'   least `direction_conflict_lone_pct` percent of it (`Inf` disables this case).
#'   With `direction_conflict_info = TRUE`, the majority side gets an `[INFO]` note
#'   and the minority side an `[UNUSUAL]` flag; with `FALSE`, only the minority side
#'   is flagged.
#'
#' ### Checks of the input data (pass these to [convert_df()])
#' - `sd_ratio_max` (default 10): largest accepted ratio between the SDs of two
#'   arms.
#' - `sd_ratio_bl_ep_min` (default 0.7): smallest accepted ratio of the baseline SD
#'   to the endpoint SD.
#' - `baseline_imbalance_max` (default 0.30): largest accepted standardized
#'   difference between the arms at baseline.
#' - `templated_min_match` (default 3): number of non-integer values that a block of
#'   statistics identical across studies must share to be flagged.
#' - `identical_es_n_ratio` (default 1.5): two studies reporting the same effect size
#'   and confidence interval are flagged when their sample sizes differ by at least
#'   this ratio, or when they belong to one pool and the three values are printed to
#'   three decimals or more, and noted otherwise. The precision rule does not apply
#'   to proportions, odds ratios, risk ratios, risk differences and numbers needed to
#'   treat, whose interval follows from the counts. Two studies reporting the same
#'   2x2 table are flagged too.
#' - `paired_as_indep_tol` (default 0.07): tolerance used to detect a within-subject
#'   CI built with the standard error of two independent groups.
#' - `range_sd_lo_mult`, `range_sd_hi_mult` (defaults 0.5, 2.5): band, in multiples
#'   of the range/SD ratio expected for normal data of that sample size, outside
#'   which a reported range and SD are flagged as inconsistent. The lower limit never
#'   exceeds 3, the ratio a bounded scale can stay at in a large sample.
#' - `margin_range_min` (default 0.3): for r or z pools built from 2x2 tables, the
#'   spread of event rates above which, with rates below 0.10 or above 0.90, a note
#'   says that the tetrachoric correlation is weakly identified.
#' - `floor_position_severe`, `floor_position_mild` (defaults 0.20, 0.28): floor
#'   positions of the scale mean below which the reliability standard error computed
#'   from n and k is flagged as unreliable (`[UNUSUAL]`, `[INFO]`). The position of
#'   `scale_mean` is read on the possible range of the score (`score_min_possible`,
#'   `score_max_possible`) when `scale_metric` is 'sum' (the default) or not reported,
#'   and otherwise on the range of one item (`item_min` and `item_max`, with `n_items`
#'   for a sum score). Under 'item_mean', when the range of one item is not given, the
#'   possible range of the score is read as the range of one item if `scale_mean` lies
#'   inside it, and the check is not run if it does not. Under '0-100', the position is
#'   `scale_mean` divided by 100. The distance of that position to the nearer end of the
#'   range is used, so a mean near the top of the scale counts as a floor effect too.
#' - `omega_hs_suspect_max` (default 0.40): a total or subscale omega at or below
#'   this value is flagged as a possible omega_hierarchical_subscale under the wrong
#'   label (`0` disables the check).
#' - `overlap_tol` (default 0.02): with a `cohort_id` column (one identifier for each
#'   set of participants), flags a cohort reported by two papers, and a row whose
#'   `n_sample` is the sum of other rows of the same cohort within
#'   `max(2, overlap_tol x n)`.
#' - `reliability_se_min_ratio` (default 0.5): a reported standard error of alpha,
#'   omega or an ICC (or of an SEM or SDC under `measure = "sem"`), or the one implied
#'   by its interval, below this multiple of the one computed from n and k is flagged
#'   as narrower than the sample size allows.
#' - Without an option: with `score_min_possible` and `score_max_possible` (the lowest
#'   and highest score the reported score can take, not the values observed in the
#'   sample), a mean, a median, a quartile or an observed minimum or maximum outside
#'   that range, and an SD larger than such a range allows for its mean and sample
#'   size, are flagged as invalid. When the range of the items (`item_min`,
#'   `item_max`, `n_items`) is given too, the two are compared.
#'
#' ### Optional notes
#' - `enable_informational` (default `FALSE`): also show the optional `[INFO]` notes:
#'   small sample, identical SDs or means in both arms, a zero cell in a 2x2 table, a
#'   possible change score entered as an endpoint, and a user CI whose width matches a
#'   t but not a z critical value.
#'
#' @return
#' A data frame with, by default, one row per comparison (see `main_es` and
#' `format_adjusted` in [convert_df()] for the other layouts). Columns marked `*`
#' below carry the suffix `_crude` or `_adjusted` when crude and adjusted
#' estimates are shown in separate columns (`split_adjusted = TRUE` with
#' `format_adjusted = "wide"` in [convert_df()]), and no suffix otherwise.
#'
#' ## Row identifiers
#' The first columns copy the identifiers of each row from the input data. A
#' column absent from the input is absent from the output.
#'
#' \tabular{ll}{
#'  \code{row_id} \tab Row number in the dataset passed to \code{convert_df()}, once the rows marked in its \code{discard} column are removed. Flag messages that refer to another row ("row 3") give this number.\cr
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
#' ## Information on generated effect sizes
#' These columns describe the calculations: the measure estimated, the number and
#' types of input data available for it, and the method that gave the main effect
#' size.
#'
#' \tabular{ll}{
#'  \code{all_info*} \tab list of input data available in the dataset that was used to estimate any effect size measure.\cr
#'  \tab \cr
#'  \code{measure*} \tab effect size measure requested by the user. On a \code{user_input_*} row it is the measure the value was entered as (\code{user_es_original_measure_*}, read as the conversion reads it: 'OR' and 'odds ratio' are or), or the requested measure when that label is empty, which records where the conversion started; the effect size itself is always on the requested scale. A log ratio (logor, logrr, logirr, loghr) is named by its ratio (or, rr, irr, hr) when the effect size is shown on the natural scale.\cr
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
#' ## Main effect size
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
#' ## Overlapping effect sizes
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
#' ## Quality flags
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
#'   rounding of the printed values), and a standard error of zero, entered as such
#'   or implied by a CI with equal bounds or by a correlation of 1 or -1;
#' - bounds: correlation outside -1 to 1, non-positive OR/RR, NNT between -1 and 1,
#'   proportion outside 0 to 1, RD outside -1 to 1, and a reported CI bound outside
#'   the range of its measure;
#' - plausibility: unusually large SMD, high correlation, large logOR or logRR,
#'   small sample size;
#' - outliers: an effect size or SE far from those of the other rows (IQR method);
#' - agreement between methods: high dispersion, low or zero CI overlap, large
#'   min-max difference, opposite directions, standard errors that differ by a
#'   factor of two or more, within-group effects that the pre/post data of their row
#'   cannot reproduce or that depart from the convention of their pool, and pools
#'   that mix standardizers or NNT types. When one of the two
#'   estimates compared is converted from a median, the message says so, and warns
#'   when the quartiles or the range are skewed;
#' - standard error versus sample size: an SE implausibly small or large for the
#'   sample size, and, for an odds ratio or a hazard ratio, an SE below what its
#'   number of events allows;
#' - direction conflict: significantly positive and significantly negative studies
#'   in the same pool;
#' - duplication: several rows sharing the same `study_id`, and two studies
#'   reporting the same effect size and CI, or the same 2x2 table;
#' - columns that are not read: a within-group d or g (`paired_d_exp`,
#'   `paired_g_exp`) without `paired_d_type`, and a `cohen_d` or `hedges_g` entered
#'   under a within-group measure (dw, gw or mdw).
#'
#' Every message starts with a severity tag: `[INVALID]` (arithmetically
#' impossible), `[UNUSUAL]` (verify the extraction), `[DISCORDANT]` (calculation
#' methods disagree) or `[INFO]` (a disclosure, nothing to fix). Messages from the
#' checks of the input data, run by [convert_df()], appear in the same column.
#'
#' Two further columns summarise the row in words: `es_summary*` (the selected
#' estimate and its interval; the method it came from is in `info_used*`) and
#' `es_consistency*` (the agreement between the calculation methods available for the
#' row); `digits`
#' sets their rounding. With `format_adjusted = "long"`, an `adjusted_input`
#' column (TRUE/FALSE) says whether the row holds the adjusted or the crude
#' estimate.
#'
#' ## Missing data guidance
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
#' # (df.haza holds unsigned statistics, hence the reminder about the reverse_* columns,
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
    # Under r and z, the d and d_se of every route: a correlation converted from an
    # adjusted SMD carries the variance ratio of its d, which the comparison of a crude
    # and an adjusted route reads (audit 2026-11-07, mE-01)
    route_d <- if (measure %in% c("r", "z")) {
      rd_l <- lapply(object, function(d) d[, intersect(c("d", "d_se"), names(d)), drop = FALSE])
      names(rd_l) <- list_order
      rd_l
    } else NULL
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
                              r_pre_post_value = r_pp_value, route_d = route_d)
      res <- .flag_es_quality(res, measure, exp, "_adjusted", raw_data, opts, input_val,
                              alpha_to_es = alpha_method, icc_to_es = icc_method, omega_to_es = omega_method,
                              prop_to_es = prop_method, pre_post_to_smd = pp_method,
                              pool_sd = pool_sd_used, r_defaulted = r_def,
                              smd_denom = smd_denom_used, es_order = ordering_adj,
                              z_transform = z_transform_used,
                              sem_to_es = sem_method,
                              route_es = route_es, r_defaulted_exp = r_def_exp,
                              pre_post_explicit = pp_explicit,
                              r_pre_post_value = r_pp_value, route_d = route_d)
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
                              r_pre_post_value = r_pp_value, route_d = route_d)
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
#' # (df.haza holds unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid: see ?df.haza)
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
#' # (df.haza holds unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid: see ?df.haza)
#' as.data.frame(convert_df(df.haza, measure = "g"))
as.data.frame.metaConvert <- function(x, ...) {
  summary.metaConvert(x, ...)
}
