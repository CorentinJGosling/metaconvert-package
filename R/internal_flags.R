#' default flag options
#' @noRd
.default_flag_options <- function() {
  list(
    smd_max = 3, # C1 (d, g)
    # C1 for the within-group SMDs. A pain score going from 7 to 2 on a 0-10 scale with
    # an SD of 1 is a within-group SMD of 5, so the between-group ceiling says nothing
    # about dw / gw: on the 2026-10 audit set it fired on 15 dw / gw rows, 9 of them
    # correct (7 with no other flag), against 11 d / g rows of which 1 was correct. Inf =
    # not checked, the pool-relative checks (D1, G) doing the work.
    smd_within_max = Inf, # C1 (dw, gw)
    r_max = 0.95, # C4
    log_or_max = 5, # C5
    n_min = 10, # C6
    iqr_mult = 3, # D1/D2
    dispersion_max_smd = 0.5, # E1
    dispersion_max_r = 0.15, # E1
    dispersion_max_logor = 1.0, # E1
    diff_max_smd = 1.0, # E3
    diff_max_r = 0.3, # E3
    diff_max_logor = 2.0, # E3
    overlap_min = 0.85, # E2b
    # E2/E2b: the smallest difference between the two estimates worth reporting, on the
    # analysis scale. E2b already needs a quarter of the standard error of the difference;
    # with large samples that is still a difference of no consequence (a Spearman rho of
    # 0.764 converted to 0.779 against a reported r of 0.79, n = 300). Set by convention,
    # not tuned: SMDs, correlations (r, z and their partial forms), log ratios, proportions
    # and risk differences, and a share of the larger absolute value for a mean difference,
    # whose units are the study's own.
    overlap_min_diff_smd = 0.1, # E2/E2b
    overlap_min_diff_r = 0.03, # E2/E2b
    overlap_min_diff_logor = 0.05, # E2/E2b
    overlap_min_diff_prop = 0.01, # E2/E2b
    overlap_min_diff_rel = 0.05, # E2/E2b (md, mdw)
    # E14: an endpoint against a change estimate, or a mean against a median one, under d, g,
    # md, r, z and the log odds ratio (the last three read on the d of the two routes, fD-04 of
    # the verification of 2026-11-22), are reported beyond this many standard errors of their
    # chance gap (QH14 and QH16 of the broad audit of 59f8bb0). 3.29, decided by the maintainer on 2026-11-22 after the measure: on
    # correct trials of 15 to 150 per group under g, 3.4-5.9% of rows at 2.58 (the pre/post routes that read
    # an imposed r, and the extremes of several routes, widen the gap beyond a baseline difference), 1.2-1.7%
    # at 3.29, 0.2% at 4; under md below 0.7% at 2.58. No detection of the bench of metaDETECT lost at 3.29.
    estimand_gap_z = 3.29, # E14
    # E14 on small trials (fD-07 of the verification of 2026-11-22, decided by the maintainer the
    # same evening): below estimand_gap_small_n participants in all (n_exp + n_nexp, else
    # n_sample) the gap is read at estimand_gap_z_small. At 3.29 an endpoint SE entered as an SD
    # was seen on 56% of trials of 5 to 20 per group (68% before QH14), at 2.58 on 64%, for 8.5%
    # of correct rows flagged against 7.2%.
    estimand_gap_z_small = 2.58, # E14
    estimand_gap_small_n = 40, # E14
    # E14, a mean against a median route (eD-06 and eD-07 of the verification of 2026-11-23,
    # decided by the maintainer on 2026-11-24): the group sizes the chance gap of the mean rebuilt
    # from the quantiles reads are capped here (that gap has a part, skewness or scores printed as
    # integers, that does not shrink with n: 32% of correct rows of a length of stay of 500 to 2000
    # per group were reported, none once capped at 100), and such a pair is read at estimand_gap_z
    # at every size (estimand_gap_z_small is for an endpoint against a change). Inf leaves the
    # sizes as they are.
    estimand_gap_med_n_max = 100, # E14
    # E10: two routes of one row whose standard errors differ by this ratio or more. An SE
    # taken for an SD leaves a raw mean difference where it was and changes its precision
    # by sqrt(n), which no check of the estimates can see. The pairs whose standard errors
    # differ legitimately by more are not compared (see .flag_internal_consistency()):
    # Welch against pooled SD reaches the arms' SD ratio under unbalanced arms, a binary
    # route against a continuous one the cost of dichotomising, a delta-method conversion
    # at a fixed baseline risk against a table sqrt(TR(1 - TR) / (BR(1 - BR))).
    se_route_ratio_max = 2, # E10
    # E11: the pre-post correlations under which a within-group effect entered by the
    # user counts as reproduced from the pre/post means and SDs of its row. The upper
    # bound matters: under d_rm a correlation of 0.995 "explains" almost any small value.
    # The lower one stays at 0, the standard error of two independent groups: such rows
    # are read (and reported for what they are) rather than called unattainable.
    # r_implied_tolerance is the distance from the correlation of the pool's convention
    # beyond which a row is reported.
    r_implied_range = c(0, 0.95), # E11
    r_implied_tolerance = 0.2, # E11
    # The convention of a pool: the share of its readable rows a candidate has to give
    # back (three rows at least), and the relative distance from a standardizer without
    # r beyond which a row is reported (r_implied_tolerance is that distance for a
    # convention with a correlation).
    r_implied_share = 0.75, # E11
    r_implied_rel_tolerance = 0.10, # E11
    # The pre-post correlation a row states itself (its pre/post SDs and a statistic of
    # its change) is reported when no correlation between -1 and 1 gives it, and called
    # unusual when it is possible but outside what a sample of that size gives for a true
    # correlation in this range (Fisher z, one-sided 0.999). The upper limit is 0.99 and
    # not the 0.95 of r_implied_range: body weight or height measured twice correlate
    # above 0.95, and 45% of correct rows at a true correlation of 0.98 were outside a
    # band built on 0.95 (0.02% on 0.99; simulated, n = 8 to 200).
    r_row_range = c(0, 0.99), # E12
    # An entered effect (or interval) is the row's own when it is within this share of
    # what the change statistic of the row gives, or within the rounding of the printed
    # values. 5% as for the standardizers without r: it covers Hedges' correction taken
    # on another number of degrees of freedom down to n = 9.
    r_row_rel_tolerance = 0.05, # E11
    # E10 on a row whose 2x2 table has an empty cell: the SE of such a table is that of
    # its continuity correction (0.5 in every cell here), and the ratio to another
    # correction reaches 2.8 on correct tables.
    se_route_ratio_max_empty_cell = 3, # E10
    enable_cross_row = TRUE, # D1/D2
    # One or more raw-data column names to scope the cross-row checks by. It now
    # reaches BOTH tiers: the post-computation ones (D1/D2/D3, G, H, E4/E6/E7/E8) via
    # .by_group() in summary(), and the input-data ones (V35, V36, V37, V38, V39, V42,
    # V43, V45, V54) via the matching .build_group_key() call inside .validate_input_data().
    # V23 is the single exception and stays dataset-wide on purpose: it hunts for a
    # statistics block cloned from one paper into another, so confining that search to
    # one outcome or subgroup would hide the case it exists for.
    # NULL (the default) treats the whole dataset as one pool.
    # Set it (for example "outcome", or c("outcome", "subgroup")) for multivariate or
    # multi-outcome extraction sheets, where deviations are only meaningful within a
    # group of comparable rows. Per-row and cross-method checks are unaffected.
    flag_group = NULL,
    alpha_max = 0.99, # C7
    icc_max = 0.99, # C8
    omega_max = 0.99, # C9
    group_ratio_max = 10, # C10
    direction_conflict_min = 2, # G1
    direction_conflict_pct = 10, # G1
    direction_conflict_lone_pct = 20, # G1, Inf to disable the lone tier
    direction_conflict_info = TRUE, # G1
    direction_disagreement_min = 0.1, # E5, in SDs for md/mdw (QH13)
    enable_informational = FALSE, # V8
    ignore_sign_reversal = FALSE, # E1-E3
    outlier_min_deviation = NULL, # D1
    se_outlier_min_ratio = 3, # D2
    se_ratio_extreme = 10, # D2b
    # D2c: opt-in. Flags a row that carries an SE but no sample size, whose RAW SE is
    # more than se_ratio_extreme-fold tighter than the pool median. Off by default: it
    # is the only check comparing un-normalised SEs, and is sound only because it is
    # confined to rows the normalised checks already dropped.
    se_outlier_missing_n = FALSE, # D2c
    se_missing_n_ratio = 5, # D2c fold threshold, on the RAW SE scale
    # F4: the smallest SE a two-group comparison allows for a log OR or a log HR, from the
    # number of events (2/sqrt(E)) and, for the OR, the non-events, the arms and N (see
    # .flag_se_sample_size). The margin covers rounded CI bounds, profile-likelihood
    # intervals and adjusted models; the two minima keep the bounds away from tables too
    # small for the asymptotic variance to mean anything. Prototyped on 151 analyses of
    # 47 published meta-analyses (audit 2026-10-09): 4 errors missed by every other
    # check, 11 of 1226 clean rows flagged (9 of them per-unit HRs of a continuous score).
    se_event_floor = TRUE, # F4
    se_event_floor_margin = 0.75, # F4
    se_event_floor_min_events = 10, # F4
    se_event_floor_min_n = 20, # F4
    # F5: the smallest SE a d or g of two independent groups allows, read on the d or g
    # the user entered (crude scope). [UNUSUAL] below the margin, [INFO] below the
    # second threshold: an ANCOVA (SE x sqrt(1 - R^2)), change scores (x sqrt(2 (1 - r))
    # at equal SDs) or a crossover trial reach the band between them legitimately.
    # Measured on the metaDETECT bench (91 forests, audit/2026-11-03-metadetect): one
    # error below 0.6 (SE 0.34 of the floor), two errors and one unannotated row
    # between 0.6 and 0.8; on simulations 07b / 08b no correct ANCOVA (R <= 0.7) or
    # pre/post g (r <= 0.8) below 0.6, 77% of the ANCOVA rows at R = 0.7 below 0.75.
    se_two_group_floor = TRUE, # F5
    se_two_group_floor_margin = 0.6, # F5
    se_two_group_floor_info = 0.8, # F5
    sd_ratio_max = 10, # V12
    sd_ratio_bl_ep_min = 0.7, # V18
    baseline_imbalance_max = 0.30, # V21
    templated_min_match = 3, # V23
    # V65: two studies sharing an entered effect size and both CI bounds are [UNUSUAL]
    # when their sample sizes differ by at least this ratio (one interval cannot fit two
    # precisions), [INFO] otherwise.
    identical_es_n_ratio = 1.5, # V65
    paired_as_indep_tol = 0.07, # V26
    sd_outlier_ratio = 5, # V27/D3
    sd_outlier_smd = FALSE, # V27/D3, off: smd pools mix instrument scales
    # V27/D3 for d / g: the SD and its ratio to the mean both this many times below the
    # pool medians (metaDETECT bench, 2026-11-03); rows naming one instrument compare
    # their raw SDs instead, at sd_outlier_ratio
    sd_cv_outlier = TRUE, # V27/D3
    sd_cv_outlier_ratio = 3, # V27/D3
    # E13: a two-group pre/post SMD whose per-arm standardization (pool_sd = FALSE)
    # and pooled one differ in sign or by more than this; Inf switches the note off
    pool_sd_diff_max = 0.2, # E13
    # V29: the DISTRIBUTIONAL band on (max - min)/SD, in multiples of xi(n), emitted
    # as [UNUSUAL]. The ceiling is scaled with n inside the check (see V29), because
    # no FLAT multiplier is simultaneously sensitive below n = 30 and specific above
    # n = 500. These two multipliers do not govern the whole check: V29 tests an
    # assumption-free arithmetic pair FIRST and emits [INVALID] on it, and only a row
    # that clears those bounds is compared against this band.
    range_sd_lo_mult = 0.5, # V29
    range_sd_hi_mult = 2.5, # V29
    # V68: the range against the interquartile range of the same group, (max - min) /
    # (q3 - q1), in multiples of the ratio a normal sample of that size gives,
    # xi(n) / 1.349. The ceiling is widened below 20 participants inside the check
    # (.range_iqr_band()). A floor of 0 means no floor, Inf for the ceiling no ceiling.
    range_iqr_lo_mult = 0, # V68
    range_iqr_hi_mult = 8, # V68
    margin_range_min = 0.30, # V35
    # V44: floor_position bands. Measured in simulations/studies/11_reliability_se.R
    # (11e, 20 response distributions x C in {2,3,5,7}): the variance error c is
    # 1.56-4.28 below 0.20 and 0.92-1.03 above 0.28, and the bands hold across every
    # category count. Spearman rho(floor_position, c) = -0.96 against -0.16 for the
    # category count alone, so this is the gate and the category count is not.
    floor_position_severe = 0.20, # V44
    floor_position_mild = 0.28, # V44
    # V55: an omega labelled 'total' or 'subscale' at or below this is in the range of
    # omega_hierarchical_subscale (the specific factor's share of a subscale score,
    # typically .05-.30; Rodriguez, Reise & Haviland 2016), where omega_S and omega_total
    # usually sit near .80. Measured on the COLIVE RCADS sheet: the ten omegas coded
    # 'subscale' (McKenzie 2019) are all .04-.25, i.e. omega_HS entered as omega_S, which
    # V38 cannot see because both carry the same label.
    omega_hs_suspect_max = 0.40, # V55
    # V58: relative tolerance when a row's n_sample is compared with the sum of other
    # rows of the same cohort (a total beside its subgroups). Floor of 2 participants.
    # Measured on the COLIVE RCADS sheet: 0 false alarms keyed on cohort_id at 0.02.
    overlap_tol = 0.02, # V58
    # V60: a reported reliability SE (or the SE its interval implies) below this multiple
    # of the (n, k) closed form is narrower than the sample size allows. On the COLIVE
    # RCADS sheet the printed ICC intervals of one study sit at 0.31-0.41 of the closed
    # form (n = 55) and every other reported interval at 0.92-1.47.
    reliability_se_min_ratio = 0.5 # V60
  )
}


#' Warn about flag_options entries that will not do what the caller expects.
#'
#' Two failures pass unnoticed, and both leave the user believing they tuned
#' something:
#'
#'  1. A misspelled name. `flag_options` is a plain list merged by name, so
#'     `alpha_maxx = 0.5` is accepted everywhere and simply never read.
#'  2. A Tier-1 option passed to `summary()`. The input-data checks run inside
#'     `convert_df()`, before `summary()` is ever called, so an option only they
#'     consume arrives too late. Eleven options are Tier-1 only and have no effect at
#'     all this way. `enable_cross_row`, `enable_informational` and `flag_group` are
#'     read by both tiers, so passing them to `summary()` half-works: it retunes the
#'     post-computation checks while the input-data ones have already run on the old
#'     value. That partial effect is the more confusing of the two, so it is named
#'     separately.
#'
#' Warns rather than errors, matching the package convention for user input: one
#' mistyped option must not abort an analysis.
#'
#' @param flag_options the user's list
#' @param context "convert_df" or "summary"
#' @noRd
.validate_flag_options <- function(flag_options, context = "summary") {
  if (is.null(flag_options) || length(flag_options) == 0) return(invisible(NULL))
  nms <- names(flag_options)
  if (is.null(nms)) nms <- rep("", length(flag_options))
  nms[is.na(nms)] <- ""

  # An element without a name names no option (broad audit of 59f8bb0, hH-05 / hX-04):
  # flag_options = 7, "smd_max" or list(3) was accepted and ignored without a word. It is
  # ignored with a warning, and "" is returned with the rejected names so that the callers,
  # which keep flag_options[setdiff(names(flag_options), <returned>)], drop it.
  unnamed <- !nzchar(nms)
  if (any(unnamed)) {
    shown <- vapply(which(unnamed), function(j) {
      v <- flag_options[[j]]
      if (is.atomic(v) && length(v) <= 3L) paste(format(v), collapse = ", ") else class(v)[1]
    }, character(1))
    warning(paste0(
      "flag_options takes named options, for example list(smd_max = 2): ",
      sum(unnamed), " element(s) without a name (", paste(shown, collapse = " | "),
      ") are ignored. See ?summary.metaConvert for the available options."), call. = FALSE)
  }

  known <- names(.default_flag_options())
  unknown <- setdiff(nms[nzchar(nms)], known)
  if (length(unknown)) {
    warning(paste0(
      "Unrecognised flag_options name(s): '", paste(unknown, collapse = "', '"),
      "'. They are ignored. See ?summary.metaConvert for the available options."), call. = FALSE)
  }

  if (identical(context, "summary")) {
    # read by convert_df() only -- passing them to summary() does nothing
    tier1_only <- c("sd_ratio_max", "sd_ratio_bl_ep_min", "baseline_imbalance_max",
                    "templated_min_match", "identical_es_n_ratio",
                    "paired_as_indep_tol", "margin_range_min",
                    # V44 and V29 are input-data checks too, and were missing here, so
                    # passing their thresholds to summary() failed silently.
                    "floor_position_severe", "floor_position_mild",
                    "range_sd_lo_mult", "range_sd_hi_mult",
                    "range_iqr_lo_mult", "range_iqr_hi_mult",
                    "omega_hs_suspect_max", "overlap_tol", "reliability_se_min_ratio")
    # read by BOTH tiers -- passing them to summary() retunes only the second
    # flag_group joined this list when convert_df() began passing it to
    # .validate_input_data(): it now scopes the Tier-1 cross-row checks (V35-V43) as
    # well as the Tier-2 ones, so handing it to summary() alone silently groups half of
    # them. That is exactly the partial effect this warning exists to name.
    both_tiers <- c("enable_cross_row", "enable_informational", "flag_group")

    late <- intersect(nms, tier1_only)
    if (length(late)) {
      warning(paste0(
        "flag_options passed to summary() cannot reach the input-data checks, which ",
        "already ran inside convert_df(): '", paste(late, collapse = "', '"),
        "' had no effect. Pass them to convert_df() instead."), call. = FALSE)
    }
    partial <- intersect(nms, both_tiers)
    if (length(partial)) {
      warning(paste0(
        "'", paste(partial, collapse = "', '"), "' is read by both the input-data and ",
        "the post-computation checks. Passing it to summary() retunes only the latter; ",
        "the input-data checks already ran inside convert_df(). Pass it to convert_df() ",
        "to change both."), call. = FALSE)
    }
  }
  # Names were checked above; the VALUES were not. A character threshold made every
  # numeric comparison against it NA, silently disabling the check the user was trying
  # to tighten, and NA/NULL/length > 1 aborted the run inside a comparison with an
  # error naming neither the option nor the value. Warn and fall back to the default,
  # which is what the rest of this validator does for a name it does not recognise.
  defaults <- .default_flag_options()
  bad <- character(0)
  nulls <- character(0)
  # a threshold below 0 (hX-04): every numeric option is a size, a count, a share, a ratio or
  # a distance, so a negative value turns its check on every row (smd_max = -1) or off
  negative <- character(0)
  for (nm in intersect(nms[nzchar(nms)], known)) {
    v <- flag_options[[nm]]
    dflt <- defaults[[nm]]
    ok <- if (is.null(v)) {
      # An explicit NULL reads as "use the default", but modifyList() DELETES the key
      # rather than leaving the default in place, so the option arrives as NULL and the
      # first comparison against it returns logical(0) -- `if (logical(0))` is an error
      # with no mention of the option. Dropped here so the default survives. Silent:
      # the user asked for the default and gets it.
      nulls <- c(nulls, nm)
      TRUE
    } else if (is.logical(dflt)) {
      is.logical(v) && length(v) == 1L && !is.na(v)
    } else if (nm %in% c("r_implied_range", "r_row_range")) {
      # the one option that is a pair: the lower and the upper correlation, both inside
      # (-1, 1) since a change SD does not exist at +/-1
      is.numeric(v) && length(v) == 2L && !anyNA(v) && v[1] > -1 && v[2] < 1 && v[1] < v[2]
    } else if (is.numeric(dflt) || identical(nm, "outlier_min_deviation")) {
      # +Inf is a documented value (direction_conflict_lone_pct = Inf disables the
      # lone tier), so finiteness is not required; NaN is excluded by !is.na().
      # outlier_min_deviation is named explicitly: its default is NULL (D1 picks a
      # measure-aware floor), so typing it off its default sent the documented
      # numeric override to the character arm, where it was rejected as "the wrong
      # type" and dropped, while a character value passed (AUDIT-2026-09-07).
      ok_num <- is.numeric(v) && length(v) == 1L && !is.na(v) && v > -Inf
      # overlap_min is a proportion: 50, read as a percentage, printed "threshold:
      # 5000%" and flagged every row with two routes (audit 2026-10-07)
      if (ok_num && identical(nm, "overlap_min")) ok_num <- v >= 0 && v <= 1
      # a share of the rows of a pool, above 0 and at most 1
      if (ok_num && identical(nm, "r_implied_share")) ok_num <- v > 0 && v <= 1
      if (ok_num && nm %in% c("r_implied_rel_tolerance", "r_row_rel_tolerance",
                              "se_two_group_floor_margin", "se_two_group_floor_info",
                              "pool_sd_diff_max")) ok_num <- v >= 0
      if (ok_num && identical(nm, "sd_cv_outlier_ratio")) ok_num <- v > 0
      if (ok_num && v < 0) negative <- c(negative, nm)
      ok_num
    } else if (identical(nm, "flag_group")) {
      # flag_group names one OR MORE grouping columns: c("outcome", "subgroup") is a
      # documented, tested use. Only the element type and NA-freeness are constrained.
      is.null(v) || (is.character(v) && length(v) >= 1L && !anyNA(v))
    } else if (is.character(dflt) || is.null(dflt)) {
      is.null(v) || (is.character(v) && length(v) == 1L && !is.na(v))
    } else TRUE
    if (!ok) bad <- c(bad, nm)
  }
  if (length(bad)) {
    warning(paste0(
      "flag_options value(s) of the wrong type or length: '", paste(bad, collapse = "', '"),
      "'. Each threshold must be a single number, each switch a single TRUE/FALSE",
      if ("r_implied_range" %in% bad)
        " ('r_implied_range' takes two increasing correlations between -1 and 1)",
      if ("r_row_range" %in% bad)
        " ('r_row_range' takes two increasing correlations between -1 and 1)",
      ". The default is used instead."), call. = FALSE)
  }
  if (length(negative)) {
    warning(paste0(
      "flag_options threshold(s) below 0: ",
      paste(sprintf("'%s' = %s", negative, vapply(negative, function(nm) format(flag_options[[nm]]),
                                                  character(1))), collapse = ", "),
      ". A threshold cannot be negative, so the default is used instead."), call. = FALSE)
  }

  invisible(c(bad, nulls, negative, if (any(unnamed)) ""))
}


#' Build a per-row grouping key for the cross-row checks from opts$flag_group.
#'
#' Returns a length-n character vector used to scope the cross-row checks of BOTH
#' tiers: D1/D2/D3, G, H and E4/E6/E7/E8 in summary(), and V35, V36, V37, V38, V39,
#' V42 and V43 in .validate_input_data(), which calls this helper on the raw input
#' data and splits on the result exactly as .by_group() does. Every one of those
#' messages asserts something about "the rest of the pool", so leaving a Tier-1 check
#' unscoped would state a pool composition the user has already told the package is
#' wrong -- and for the majority-guarded V37/V42 the grouping IS the remedy their own
#' comments describe.
#' V23 is the one cross-row check deliberately left unscoped: it hunts for a
#' statistics block cloned from one paper into another, so restricting the search to
#' one outcome or subgroup would hide the case it exists for.
#' When flag_group is NULL, absent, or names no present column, every row gets the
#' same key ("__all__"), so the whole dataset forms one pool. Rows with an NA in a
#' grouping column fall into a shared "<NA>" level.
#'
#' Multi-column keys are joined with "\r" rather than with the " / " shown to the
#' user, because a grouping value can itself contain " / ". Joining on it would let
#' distinct rows collide into one pool: `(g1 = "x / y", g2 = "z")` and
#' `(g1 = "x", g2 = "y / z")` both produce "x / y / z", merging their D1/D2/D3, G, H,
#' E4 and E6/E7/E8 comparison sets. "\r" cannot occur in a value read from a
#' spreadsheet cell, so it is collision-proof, and it is the separator `cmp_key` and
#' `dup_key` already use. .group_label() renders it back as " / " for display, and
#' every message that shows a key routes through it.
#'
#' @param data data.frame the group column(s) are read from (the raw input data)
#' @param flag_group NULL, or one or more column names in `data`
#' @param idx integer row map (length n) from result rows to rows of `data`; NULL
#'   means `data` is already row-aligned
#' @param n number of rows the key must cover (defaults to length(idx) / nrow(data))
#' @param warn_absent TRUE to warn when flag_group names a column absent from `data`
#'   (broad audit of 59f8bb0, hX-11: flag_group = 'Pool' beside a column 'pool', or a typo,
#'   was read as no grouping, and two pools of opposite sign received 16 "Direction
#'   conflict" flags, without a word). Set by the one call that runs once per analysis
#'   (.validate_input_data(), inside convert_df()), so the warning is given once.
#' @noRd
.build_group_key <- function(data, flag_group, idx = NULL, n = NULL, warn_absent = FALSE) {
  if (is.null(n)) n <- if (!is.null(idx)) length(idx) else nrow(data)
  if (is.null(flag_group) || length(flag_group) == 0) return(rep("__all__", n))
  absent <- setdiff(as.character(flag_group), colnames(data))
  if (isTRUE(warn_absent) && length(absent)) {
    warning(paste0(
      "flag_options$flag_group names column(s) absent from the data: '",
      paste(absent, collapse = "', '"), "' (column names are case-sensitive). ",
      if (length(absent) == length(flag_group)) "The cross-row checks compare the whole dataset as one pool."
      else "The pools are built from the other column(s) only."), call. = FALSE)
  }
  cols <- intersect(as.character(flag_group), colnames(data))
  if (length(cols) == 0) return(rep("__all__", n))
  parts <- lapply(cols, function(cn) {
    v <- as.character(data[[cn]])
    if (!is.null(idx)) v <- v[idx]
    v[is.na(v)] <- "<NA>"
    v
  })
  do.call(paste, c(parts, sep = "\r"))
}


#' Split rows by group_key, run a cross-row flag function within each group, and
#' reassemble a length-n list of flag vectors (global row order preserved).
#'
#' `fn` receives a vector of global row indices for one group and must return a
#' list of character vectors of the same length, in that index order. When more than
#' one group is present, each emitted flag gets a " (within group '<g>')" suffix so
#' the reviewer knows the comparison set; the suffix contains no "; ", so the
#' downstream flag merge is unaffected. Messages must be self-contained, with no
#' absolute row-number references, which holds for the D-family and G checks.
#'
#' @param group_key length-n character vector from .build_group_key()
#' @param n total number of rows
#' @param fn function(idx) -> list of length(idx) character vectors
#' @noRd
.by_group <- function(group_key, n, fn) {
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  groups <- split(seq_len(n), group_key)
  multi <- length(groups) > 1L
  # Iterate positionally, NOT over names(groups): a group whose key is the empty
  # string cannot be reached with groups[[""]] (it returns NULL) and its rows would
  # silently lose every cross-row flag.
  for (k in seq_along(groups)) {
    idx <- groups[[k]]
    sub <- fn(idx)
    for (j in seq_along(idx)) {
      msgs <- sub[[j]]
      if (length(msgs) && multi) {
        msgs <- paste0(msgs, " (within group '", .group_label(names(groups)[k]), "')")
      }
      flags[[idx[j]]] <- msgs
    }
  }
  flags
}


#' Make a group key or study_id safe to interpolate into a flag message.
#'
#' Two substitutions, in this order:
#'
#' 1. "\r" -> " / ". .build_group_key() joins multi-column keys with "\r" so that
#'    a value containing " / " cannot make two distinct rows share a pool; this
#'    renders the key back into the form the user is meant to read.
#' 2. "; " -> ", ". The merged flag string is split on "; ", so a value containing
#'    that sequence (an outcome named "HAM-D; total score", a study_id like
#'    "Huang; 2017") would create an untagged token downstream -- and for the
#'    re-split Tier-1 messages it does worse than that, truncating the message and
#'    mis-routing the fragment into both the crude and adjusted scopes, because a
#'    fragment carrying no quoted column name matches every scope.
#'
#' Applied to grouping values at every display site and to study_id inside
#' .row_ref(), which is what V23, V36 and Category H interpolate.
#'
#' @param g character vector, a raw group key or study_id
#' @noRd
.group_label <- function(g) {
  g <- gsub("\r", " / ", as.character(g), fixed = TRUE)
  gsub("; ", ", ", g, fixed = TRUE)
}


#' max absolute deviation from the median (used by E1)
#' for two values equals |a - b| / 2, so E1 == E3 at k = 2
#' @param v numeric vector of per-method effect-size estimates for one row
#' @return numeric scalar max(|v - median(v)|), or NA if < 2 finite values
#' @noRd
.dispersion_stat <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 2) return(NA_real_)
  max(abs(v - stats::median(v)))
}

#' note for r-sensitive flags (A6, E2, E2b), which depend on a defaulted r_pre_post
#' @param is_def logical scalar (TRUE when this row's r_pre_post was defaulted)
#' @return character scalar (empty string when not r-sensitive)
#' @noRd
.r_sensitive_note <- function(is_def, note = NULL) {
  # `note` replaces the text when the correlation is not the package default but the one
  # the user passed to convert_df(): "the default r_pre_post" would misname it
  if (isTRUE(is_def) && !is.null(note)) return(note)
  if (isTRUE(is_def)) {
    # no "; " here, the flag merge splits on it
    " (r-sensitive: depends on the default r_pre_post - re-check with the true pre-post correlation)"
  } else {
    ""
  }
}


#########

#' Count the number of decimal places in a numeric value
#'
#' Used by the CI asymmetry check to estimate rounding precision.
#' @param x numeric scalar
#' @return integer, number of decimal places (1 for an integer, which is read as printed to
#'   one decimal, 2 for a missing or non-finite value, max 10)
#' @noRd
.count_decimals <- function(x) {
  if (is.na(x) || !is.finite(x)) return(2L)
  # digits is pinned rather than left to getOption("digits"): the default 7 makes the
  # decimal count depend on the MAGNITUDE of the value (1234.5678 reads as 3 dp) and on
  # a global display option the caller never set for this purpose, so the same study
  # could be flagged or not according to the console's print settings. 15 is inside
  # binary64's ~15.95 significant decimal digits, so it does not resurrect
  # representation noise: .count_decimals(0.1 + 0.2) stays 1.
  s <- format(x, scientific = FALSE, drop0trailing = TRUE, digits = 15)
  if (!grepl("\\.", s)) return(1L)  # integers assumed at least 1dp precision
  dp <- nchar(sub(".*\\.", "", s))
  min(dp, 10L)
}


#' Rounding pad of a printed value in an arithmetic [INVALID] check
#'
#' Half a unit of the coarsest printed precision the stored value is compatible with:
#' 0.5 for a value stored as an integer, 0.5 x 10^-d for one with d decimals.
#' .count_decimals() reads an integer as one decimal (a pad of 0.05), the right reading
#' for the warn-only checks that use it, but a check that calls a value impossible must
#' allow the whole rounding of a value printed as an integer: an SD printed 32 is an SD
#' in [31.5, 32.5) (audit 2026-11-06, nD-01 / nD-02: V67 (c) and V29's arithmetic tier).
#' @param v numeric vector
#' @return numeric vector of pads (a non-finite value gets the pad of .count_decimals())
#' @noRd
.print_pad <- function(v) {
  # A value near 0 is an integer only when it is 0: a p-value of 1e-12 is not a 0 printed
  # as an integer (audit 2026-11-07, V48's chi-square p-value with mD-04)
  vapply(v, function(z) {
    int_z <- is.finite(z) && (z == 0 || (round(z) != 0 && abs(z - round(z)) < 1e-9))
    if (int_z) 0.5 else 0.5 * 10^(-.count_decimals(z))
  }, numeric(1))
}


#' The SD and SE columns whose value of 0 the input checks name (V10)
#'
#' A function rather than a list local to .validate_input_data() (proposed by K5 in the
#' corrections of the broad audit of 59f8bb0, with hC-04), so that pool_arms() can read the
#' same columns. The list itself is unchanged.
#' @return list(sd = the SD columns, se = the SE columns)
#' @noRd
.zero_dispersion_columns <- function() {
  list(
    sd = c("mean_sd_exp", "mean_sd_nexp", "mean_sd_pooled",
           "mean_pre_sd_exp", "mean_pre_sd_nexp",
           "mean_change_sd_exp", "mean_change_sd_nexp",
           "ancova_mean_sd_exp", "ancova_mean_sd_nexp", "ancova_mean_sd_pooled",
           "md_sd", "ancova_md_sd",
           # an SEM (or SDC, or SD of differences) of 0 has no logarithm, and a
           # zero scale SD makes SD x sqrt(1 - reliability) zero whatever the
           # reliability
           "sem", "sdc", "sd_diff", "scale_sd",
           # the SDs of the outcome and of the predictor that the regression and
           # correlation routes divide by or scale with (.positive_or_na() refused a
           # zero there and the row left the pool with an empty flag string)
           "sd_dv", "sd_iv"),
    se = c("mean_se_exp", "mean_se_nexp",
           "mean_change_se_exp", "mean_change_se_nexp",
           "ancova_mean_se_exp", "ancova_mean_se_nexp",
           # omega_se is the ONLY route by which an omega row gets a weight,
           # so a zero there silently removes the study.
           "omega_se",
           # a zero sem_se would otherwise be dropped by .positive_or_na() and
           # the row would fall back to the df-based SE without a word
           "sem_se",
           "ancova_md_se",
           # Every other standard error a route reads (2026-10-09). Each route
           # passes it through .positive_or_na(), so a zero dropped the row with an
           # empty flag string (alpha and the ICC fell back to the closed form,
           # just as silently): the Tier-2 "SE is zero" check only sees an SE a
           # route returns, never an input a guard has already refused.
           "mean_pre_se_exp", "mean_pre_se_nexp",
           "md_se", "logor_se", "logrr_se", "rd_se", "linreg_b_se",
           "cronbach_alpha_se", "icc_se",
           # the standard error of the difference of the mean changes (2026-12-01)
           "md_change_se",
           "user_se_crude", "user_se_adj"))
}


#' Reporting precision of a (value, lower, upper) triplet
#'
#' .count_decimals() reads the decimals R actually stores, and R does not store
#' trailing zeros: a bound printed as 0.90 arrives as 0.9 and is read as 1 dp. Pricing
#' each member's rounding pad from its own decimals therefore makes V2/V3 behave
#' differently depending on whether a reported digit happened to be a zero. On a
#' [0, 1] reliability column the pad becomes +/- 0.05, wider than most real CI
#' half-widths, so an arithmetically impossible interval survives validation while the
#' identical error one digit over is caught and the row removed.
#'
#' A study printing 0.85 and 0.86 is printing to 2 dp, so its 0.90 is 0.90 and not
#' 0.9. Take the precision of the most precisely printed member of the triplet as the
#' row's reporting precision, and build every pad from that one number.
#'
#' @param val,lo,up numeric scalars (the point estimate and its two bounds)
#' @return integer, the number of decimals the rounding error is priced at
#' @noRd
.triplet_precision <- function(val, lo, up) {
  # an absent (NA / non-finite) member is not a printed member: .count_decimals(NA)
  # is 2, which shrank the rounding pad of a 1-dp interval whenever the point
  # estimate was missing
  m <- c(val, lo, up)
  m <- m[is.finite(m)]
  if (length(m) == 0) return(2L)
  max(vapply(m, .count_decimals, integer(1)))
}


#' The two refusals of a reported interval (V2 and V3)
#'
#' One rule for the input checks of convert_df() (V2 and V3 of .validate_input_data()) and
#' for pool_arms(), which reads an arm's interval as its SD when the arms report different
#' kinds of dispersion (bF-06) and must not read an interval convert_df() refuses (aE-01 of
#' the verification of the seventh correction round of the broad audit). The two readings
#' were one copy apart, so they could drift.
#'
#' .ci_inverted_beyond_rounding(): lower bound above the upper bound by more than one unit of
#' the triplet's printed precision (.triplet_precision(), half a unit for each bound).
#' .ci_value_outside_beyond_rounding(): an interval in order (lower <= upper) that excludes
#' its point value by more than one unit of that precision (half a unit for the value, half
#' for the offending bound). The 1e-12 keeps the boundary from being decided by floating
#' point. V3's exception for the disjoint NNT interval of a user value stays in V3.
#'
#' @param val,lo,up numeric vectors of one length (the point value and its two bounds)
#' @return logical vector, FALSE where a member is missing
#' @noRd
.ci_inverted_beyond_rounding <- function(val, lo, up) {
  out <- rep(FALSE, length(lo))
  idx <- which(!is.na(lo) & !is.na(up) & lo > up)
  out[idx] <- vapply(idx, function(i) {
    lo[i] - up[i] > 10^(-.triplet_precision(val[i], lo[i], up[i])) + 1e-12
  }, logical(1))
  out
}

.ci_value_outside_beyond_rounding <- function(val, lo, up) {
  out <- rep(FALSE, length(lo))
  idx <- which(!is.na(val) & !is.na(lo) & !is.na(up) & lo <= up & (val < lo | val > up))
  out[idx] <- vapply(idx, function(i) {
    pad <- 10^(-.triplet_precision(val[i], lo[i], up[i]))
    (val[i] < lo[i] - pad - 1e-12) || (val[i] > up[i] + pad + 1e-12)
  }, logical(1))
  out
}


#' Print a value beside the threshold it was compared with
#'
#' A value just below a threshold printed at the threshold's two decimals read as
#' "0.20, below 0.20" (V44, V21; audit 2026-11-02b, E-18). The value gets the fewest
#' decimals, two at least, that keep it on its side of the threshold.
#'
#' @param v numeric scalar, the value compared
#' @param thr numeric scalar, the threshold
#' @param below logical, TRUE when v was found below thr, FALSE when above
#' @param min_digits integer, the fewest decimals printed (2 by default; .fmt_thr_pair()
#'   passes the threshold's own decimals, so that "0.10, below 0.1025" cannot occur)
#' @return character scalar
#' @noRd
.fmt_beside <- function(v, thr, below = TRUE, min_digits = 2L) {
  for (d in max(2L, min_digits):8) {
    r <- round(v, d)
    if ((below && r < thr) || (!below && r > thr)) return(formatC(v, digits = d, format = "f"))
  }
  format(v, digits = 15)
}

#' The columns of a row whose calculation reads the SD of one group (V16)
#'
#' A dispersion of the group (an SD, an SE, a confidence interval, an error bar, a quartile or an
#' end of its range), endpoint, baseline, change or ANCOVA-adjusted, or a paired statistic of the
#' group (a paired t, F, d or g and their p-values, the p-value of its mean change). A group of
#' one participant has no SD, which matters only where the row reports such a value: a row that
#' gives only statistics comparing the groups (a t, an F, a rank test, a point-biserial r, a 2x2
#' table) reads no SD of the group (Mann-Whitney batch, question 5, 2026-11-29), and neither does
#' a mean or a median alone, whose routes read the SD from the dispersion beside it. The columns
#' are those of the table of the methods (.method_required_columns()), so a column outside the
#' extraction sheet (a mean age) is none of them (yG-04 of the verification of the change-t and
#' Mann-Whitney batches, the maintainer's answer A of 2026-12-02: means, medians and such a column
#' carried the [INVALID] on an SD the row does not have). The sizes, the counts, the proportion of
#' cases, the person-time, the pre-post correlation and the reverse_* flags are not such values.
#' @param cn the column names of the data
#' @param g "exp" or "nexp"
#' @return the column names, possibly empty
#' @noRd
.v16_group_summary_cols <- function(cn, g) {
  if (is.null(.guidance_cache$v16_cols)) {
    .guidance_cache$v16_cols <- unique(unlist(lapply(.method_required_columns(), .guidance_method_cols)))
  }
  own <- .guidance_cache$v16_cols
  own <- own[endsWith(own, paste0("_", g))]
  sfx <- paste0("_", g, "$")
  read_sd <- grepl(paste0("_(sd|se|ci_lo|ci_up)", sfx), own) |
    grepl(paste0("_(sd|se)_(lo|up)", sfx), own) |
    grepl(paste0("^(q1|q3|min|max)", sfx), own) |
    grepl(paste0("^paired_[a-z_]+", sfx), own) |
    grepl(paste0("^mean_change_pval", sfx), own)
  intersect(own[read_sd], cn)
}

#' A value and the threshold it was compared with, each printed (V18, V21, V44)
#'
#' The threshold is printed with its own decimals, two at least (a user threshold of
#' 0.1025 printed with two decimals read "0.10, below 0.10" beside a value of 0.1022:
#' audit 2026-11-06, nD-07, the case E-18 left), and the value with at least as many,
#' and more when it needs them to stay on its side of the threshold (.fmt_beside()).
#' @param v,thr numeric scalars, the value and the threshold
#' @param below logical, TRUE when v was found below thr
#' @return character vector of length 2: the value, the threshold
#' @noRd
.fmt_thr_pair <- function(v, thr, below = TRUE) {
  dt <- min(8L, max(2L, .count_decimals(thr)))
  c(.fmt_beside(v, thr, below = below, min_digits = dt), formatC(thr, digits = dt, format = "f"))
}

#' A value and a COMPUTED bound it crossed, printed at one precision (V29, V12)
#'
#' .fmt_thr_pair() prints a threshold at its own decimals, the right reading for a user
#' option (0.20, 10), but a bound computed from the data (0.5 x xi(30) = 2.0403...) has
#' fifteen. Both are printed with the fewest decimals, two at least, at which the value
#' stays strictly on its side of the bound: "2.02 ... band 2.04 to 10.20", where the
#' message printed "2.02 ... band 2.0 to 10.2" (audit 2026-11-07, mD-05, the defect of
#' nD-07 in two more messages).
#' @param v,thr numeric scalars, the value and the bound it crossed
#' @param below logical, TRUE when v was found below thr
#' @return integer, the number of decimals
#' @noRd
.cross_digits <- function(v, thr, below = TRUE) {
  for (d in 2:8) {
    rv <- round(v, d); rt <- round(thr, d)
    if ((below && rv < rt) || (!below && rv > rt)) return(d)
  }
  8L
}


#' The band of the range against the interquartile range of a group (V68)
#'
#' R = (max - min) / (q3 - q1). A normal sample of n values gives about xi(n) / 1.349, with
#' xi(n) = 2 qnorm((n - 0.375) / (n + 0.25)), V29's constant (the expected range in SDs), and
#' 1.349 the interquartile range of a normal distribution in SDs. The ceiling is hi_mult times
#' that ratio, widened by sqrt(20 / n) below 20 participants, where the two quartiles of a
#' sample are few order statistics apart and their difference is imprecise: on correct
#' lognormal scores (sdlog 0.8) the ratio the rounding leaves stays below 8 times the normal
#' value in 99.75% of groups from 20 to 2000 participants, and below 8 sqrt(20 / n) times
#' from 6 to 20 (audit/2026-11-24-change-t/range_iqr). V29's widening with n, a factor of 2
#' from 400 participants, is not taken: what a skewed score needs is flat from 50 to 2000,
#' and a maximum typed 10 times too large on a mildly skewed score sits at 13 times the
#' normal value at 1000 participants, under a doubled ceiling. A group of fewer than
#' .range_iqr_min_n participants is not read (with five values the quartiles are the second
#' and the fourth, and the ratio of a correct group has no useful upper limit).
#' @param n numeric vector, the group sizes
#' @param lo_mult,hi_mult the multipliers of the floor (0: none) and of the ceiling
#' @return list(expect, lo, hi), in units of R
#' @noRd
.range_iqr_band <- function(n, lo_mult, hi_mult) {
  e <- 2 * stats::qnorm((n - 0.375) / (n + 0.25)) / 1.349
  list(expect = e, lo = lo_mult * e, hi = hi_mult * e * pmax(1, sqrt(20 / n)))
}
.range_iqr_min_n <- 6


#' Input columns whose presence means a row feeds an r_pre_post-consuming route
#'
#' A row is "r-consuming" when it carries pre/post, mean-change or paired data, that
#' is, when it reaches one of the 23 exported routes that take \code{r_pre_post_exp}
#' or \code{r_pre_post_nexp}. Those routes impute \code{r_pre_post} when the user
#' leaves it blank, which is a substantive assumption: under the change-SD
#' standardizers (\code{morris_dz}, \code{cooper}/\code{morris_drm}) the assumed
#' correlation scales the point estimate, not merely the SE.
#'
#' This is the single source of truth for that test. \code{convert_df()} consumes it
#' twice -- for the \code{verbose} note and for flag V6, which also sets the
#' \code{r_defaulted} attribute driving the \code{(r-sensitive: ...)} annotations on
#' A6/E2/E2b in \code{summary()} -- through the arm-aware \code{.r_consuming_arms()}
#' closure defined in \code{convert_df()}, which reports r-consuming data per ARM so
#' that each mask can be ANDed with its own arm's defaulted-r flag. (A plain row-level
#' OR reported an imputation on single-group rows, and on two-group rows whose
#' pre/post data sits in one arm only, that had actually supplied their correlation.)
#'
#' \code{.r_consuming_arms()} is evaluated separately at each of those two sites
#' rather than computed once and reused: \code{x} is reassigned by
#' \code{.validate_input_data()} in between, and under \code{correct_inputs = TRUE}
#' that step may set an invalid pre/post value to NA. A row whose only pre/post datum
#' was just invalidated no longer feeds an r-consuming route, so V6 must see the
#' post-validation data while the verbose note sees the input as the user supplied it.
#'
#' Keeping one list matters because \code{intersect(., colnames(x))} drops any name
#' that does not exist, so a list naming a column that was never created fails quietly
#' rather than erroring.
#'
#' Single-group routes: there are no \code{*_single_group} columns. The single-group
#' entry points reuse the \code{_exp} columns (see the \code{es_from_*_single_group}
#' calls in \code{convert_df()}), so they are already covered here.
#'
#' Endpoint columns: \code{mean_exp} and \code{mean_sd_exp} are excluded on purpose.
#' They are populated on ordinary two-group rows that never touch an r-consuming
#' route, so keying on them would make the note and V6 fire on data with no pre/post
#' component at all. The discriminating signal is the baseline (\code{mean_pre_*}),
#' change (\code{mean_change_*}) and paired (\code{paired_*}) columns.
#'
#' @return character vector of column names
#' @noRd
.r_consuming_columns <- function() {
  c(
    # Baseline arm statistics -- es_from_means_{sd,se,ci}_pre_post and their
    # single-group twins
    "mean_pre_exp", "mean_pre_nexp",
    "mean_pre_sd_exp", "mean_pre_sd_nexp",
    "mean_pre_se_exp", "mean_pre_se_nexp",
    "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
    "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp",
    # Change scores -- es_from_mean_change_{sd,se,ci,pval} and single-group twins
    "mean_change_exp", "mean_change_nexp",
    "mean_change_sd_exp", "mean_change_sd_nexp",
    "mean_change_se_exp", "mean_change_se_nexp",
    "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
    "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp",
    "mean_change_pval_exp", "mean_change_pval_nexp",
    # Paired test statistics -- es_from_paired_{t,f}, their p-value variants and
    # es_from_paired_t_single_group
    "paired_t_exp", "paired_t_nexp",
    "paired_t_pval_exp", "paired_t_pval_nexp",
    "paired_f_exp", "paired_f_nexp",
    "paired_f_pval_exp", "paired_f_pval_nexp",
    # Within-group d / g reported by the study -- es_from_paired_{d,g} and their
    # single-group twins, which read the value as the paired t that gives it
    "paired_d_exp", "paired_d_nexp",
    "paired_g_exp", "paired_g_nexp",
    # The t or F that compares the changes of the two groups, and their p-values --
    # es_from_student_t_change() and its three siblings, which bring d_z to the raw-score
    # metric with the two correlations under "cooper". Statistics of the comparison, without
    # a group suffix: .r_consuming_arms() counts them for both groups.
    "student_t_change", "student_t_change_pval",
    "anova_f_change", "anova_f_change_pval",
    # the z of a Mann-Whitney test of the changes, read as the t of the changes it gives
    # (es_from_mann_whitney_z_change()), and its U and p-value (2026-12-01)
    "mann_whitney_z_change", "mann_whitney_u_change", "mann_whitney_pval_change",
    # the difference of the mean changes of the two groups and a d or g of their changes,
    # read as the t of the changes they give (R/es_from_CHANGE_D.R; a d or g counts only with
    # its cohen_d_change_type, .r_consuming_arms())
    "md_change", "cohen_d_change", "hedges_g_change"
  )
}


#' Columns that must be non-negative in the input data
#' @return character vector of column names
#' @noRd
.positive_columns <- function() {
  c(
    # Sample sizes
    "n_exp", "n_nexp", "n_sample", "n_cases", "n_controls",
    "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp",
    # SDs
    "mean_sd_exp", "mean_sd_nexp", "mean_sd_pooled",
    "mean_pre_sd_exp", "mean_pre_sd_nexp",
    "mean_change_sd_exp", "mean_change_sd_nexp",
    "ancova_mean_sd_exp", "ancova_mean_sd_nexp", "ancova_mean_sd_pooled",
    "md_sd", "ancova_md_sd",
    # Regression standardisers. A negative sd_dv sign-flips d/g through
    # es_from_beta_std() while d_se stays positive, which is the exact failure class
    # the input guards exist to close, and neither column was checked here.
    "sd_dv", "sd_iv",
    # SEs
    "mean_se_exp", "mean_se_nexp", "mean_pre_se_exp", "mean_pre_se_nexp",
    "mean_change_se_exp", "mean_change_se_nexp",
    "ancova_mean_se_exp", "ancova_mean_se_nexp",
    "md_se", "ancova_md_se", "logor_se", "logrr_se", "logirr_se", "md_change_se",
    "rd_se", "omega_se", "icc_se", "cronbach_alpha_se", "linreg_b_se",
    "user_se_crude", "user_se_adj",
    # Psychometric counts
    "n_items", "n_measurements",
    # Statistics & other
    "anova_f", "chisq", "etasq", "etasq_adj",
    "time_exp", "time_nexp", "baseline_rate",
    # F statistics and counts that were missing here: a negative value reached sqrt()
    # or a df expression with no flag (AUDIT-2026-09-07)
    "ancova_f", "paired_f_exp", "paired_f_nexp", "n_response_categories",
    "n_covariates", "n_cov_ancova",
    # the F of the group by time interaction (its p-value is in .bounded_columns())
    "anova_f_change",
    # the U of a Mann-Whitney test, a count of pairs (its upper bound, n_exp x n_nexp, is V69's),
    # on the scores and on the changes
    "mann_whitney_u", "mann_whitney_u_change",
    # Standard error of measurement (measure = "sem"): an SEM, an SDC and the SD of
    # test-retest differences are spreads, and so are their standard errors and
    # interval bounds. The limits of agreement are not here: a lower limit is
    # ordinarily negative.
    "sem", "sem_se", "sem_ci_lo", "sem_ci_up", "sdc", "sdc_ci_lo", "sdc_ci_up",
    "sd_diff", "scale_sd",
    # the sample size behind scale_sd (V62). retest_mean_diff is NOT here: a mean
    # difference between occasions has either sign
    "scale_sd_n"
    # sdc_level is deliberately NOT here: blanking a negative level would make the SDC
    # route read it as 95%, whereas V57 names it [INVALID] and the route returns NA
    # p-values checked in .bounded_columns
  )
}

#' CI triplets to check for consistency in the input data
#'
#' Each triplet has val/lo/up column names and a scale indicator: "additive"
#' (symmetric CIs), "exp" (natural-scale OR/RR, checked on the log scale), or
#' "user" (detected at runtime from the original measure).
#'
#' @return list of lists, each with val/lo/up/scale
#' @noRd
.ci_triplets <- function() {
  list(
    # Means (additive scale)
    list(val = "mean_exp",         lo = "mean_ci_lo_exp",         up = "mean_ci_up_exp",         scale = "additive"),
    list(val = "mean_nexp",        lo = "mean_ci_lo_nexp",        up = "mean_ci_up_nexp",        scale = "additive"),
    list(val = "mean_pre_exp",     lo = "mean_pre_ci_lo_exp",     up = "mean_pre_ci_up_exp",     scale = "additive"),
    list(val = "mean_pre_nexp",    lo = "mean_pre_ci_lo_nexp",    up = "mean_pre_ci_up_nexp",    scale = "additive"),
    list(val = "mean_change_exp",  lo = "mean_change_ci_lo_exp",  up = "mean_change_ci_up_exp",  scale = "additive"),
    list(val = "mean_change_nexp", lo = "mean_change_ci_lo_nexp", up = "mean_change_ci_up_nexp", scale = "additive"),
    list(val = "ancova_mean_exp",  lo = "ancova_mean_ci_lo_exp",  up = "ancova_mean_ci_up_exp",  scale = "additive"),
    list(val = "ancova_mean_nexp", lo = "ancova_mean_ci_lo_nexp", up = "ancova_mean_ci_up_nexp", scale = "additive"),
    # Mean differences (additive scale)
    list(val = "md",               lo = "md_ci_lo",               up = "md_ci_up",               scale = "additive"),
    list(val = "md_change",        lo = "md_change_ci_lo",        up = "md_change_ci_up",        scale = "additive"),
    list(val = "ancova_md",        lo = "ancova_md_ci_lo",        up = "ancova_md_ci_up",        scale = "additive"),
    # User input (scale depends on user_es_original_measure - detected at runtime)
    list(val = "user_es_crude",    lo = "user_ci_lo_crude",       up = "user_ci_up_crude",       scale = "user"),
    list(val = "user_es_adj",      lo = "user_ci_lo_adj",         up = "user_ci_up_adj",         scale = "user"),
    # Log-scale ratios (additive on log scale)
    list(val = "logor",            lo = "logor_ci_lo",            up = "logor_ci_up",            scale = "additive"),
    list(val = "logrr",            lo = "logrr_ci_lo",            up = "logrr_ci_up",            scale = "additive"),
    list(val = "logirr",           lo = "logirr_ci_lo",           up = "logirr_ci_up",           scale = "additive"),
    list(val = "loghr",            lo = "loghr_ci_lo",            up = "loghr_ci_up",            scale = "additive"),
    # Risk difference (additive scale)
    list(val = "rd",        lo = "rd_ci_lo",        up = "rd_ci_up",        scale = "additive"),
    # omega is the one measure whose standard error comes entirely from the reported
    # interval, since there is no (n, k) variance for it, so an unvalidated CI is an
    # unvalidated weight. Without this entry a transposed interval, a point estimate
    # outside its own interval, or bounds outside [0, 1] would each produce a
    # plausible omega with a wrong SE and an empty flag string. .ci_lower() and
    # .ci_upper() absorb the transposition, so this is the last chance to notice.
    #
    # keep_val: what V3 ("value outside its own CI") destroys. Everywhere else the
    # interval is the row's only dispersion source, so a value that contradicts it
    # leaves nothing usable and the whole triplet goes. The three reliability
    # coefficients are the exception: each has an interval-FREE standard error (the
    # (n, k) closed form for alpha and icc; se = NA, row visible but unpooled, for
    # omega), so refusing the interval alone keeps a study whose weight then comes
    # from n and k, which no mis-transcription of the interval can corrupt. V2 is not
    # given this treatment: an inverted interval cannot even be read bound-for-bound,
    # and a transposition that severe usually means the whole block was taken off the
    # wrong row, so the coefficient is not above suspicion either.
    # skip_asym: exact F-based ICC intervals are asymmetric by construction (proposal P4), and so
    # are the usual intervals of alpha and omega on the coefficient scale (Feldt's exact one, from
    # the same F law, Bonett's 1 - exp(ln(1 - alpha) -/+ 1.96 se), the bootstrap of omega): the
    # note fell on 79% of correct Bonett intervals of an alpha at n = 20 and on none of the same
    # numbers entered as an ICC (maintainer, QH12 of the broad audit of 59f8bb0, hG-10)
    list(val = "omega",     lo = "omega_ci_lo",     up = "omega_ci_up",     scale = "additive", keep_val = TRUE, skip_asym = TRUE),
    list(val = "icc",       lo = "icc_ci_lo",       up = "icc_ci_up",       scale = "additive", keep_val = TRUE, skip_asym = TRUE),
    list(val = "cronbach_alpha", lo = "cronbach_alpha_ci_lo", up = "cronbach_alpha_ci_up", scale = "additive", keep_val = TRUE, skip_asym = TRUE),
    # The SEM and the SDC get keep_val for the same reason: an interval-free standard
    # error (df = n - 1) is there to fall back on. skip_asym: their intervals are
    # asymmetric by construction on every scale -- an exact chi-square interval for a
    # standard deviation is ~14% asymmetric on the LOG scale at n = 100 and ~31% at
    # n = 21, and one propagated from an ICC interval is more so -- so V4 would fire an
    # [INFO] on every correctly reported interval.
    list(val = "sem", lo = "sem_ci_lo", up = "sem_ci_up", scale = "exp", keep_val = TRUE, skip_asym = TRUE),
    list(val = "sdc", lo = "sdc_ci_lo", up = "sdc_ci_up", scale = "exp", keep_val = TRUE, skip_asym = TRUE),
    # Regression coefficient (additive scale)
    list(val = "linreg_b",  lo = "linreg_b_ci_lo",  up = "linreg_b_ci_up",  scale = "additive"),
    # Natural-scale ratios (exp scale - inherently asymmetric CIs)
    list(val = "or",               lo = "or_ci_lo",               up = "or_ci_up",               scale = "exp"),
    list(val = "rr",               lo = "rr_ci_lo",               up = "rr_ci_up",               scale = "exp"),
    # Plot-extracted means (additive scale)
    list(val = "plot_mean_exp",         lo = "plot_mean_ci_lo_exp",         up = "plot_mean_ci_up_exp",         scale = "additive"),
    list(val = "plot_mean_nexp",        lo = "plot_mean_ci_lo_nexp",        up = "plot_mean_ci_up_nexp",        scale = "additive"),
    list(val = "plot_ancova_mean_exp",  lo = "plot_ancova_mean_ci_lo_exp",  up = "plot_ancova_mean_ci_up_exp",  scale = "additive"),
    list(val = "plot_ancova_mean_nexp", lo = "plot_ancova_mean_ci_lo_nexp", up = "plot_ancova_mean_ci_up_nexp", scale = "additive")
  )
}

#' Input columns bounded to a range by the input checks (V11)
#'
#' One entry per column: its lower and upper bounds (`open_lo = TRUE` when the lower
#' bound itself is not admissible) and the label the message names it by. A value outside
#' is set to missing by .validate_input_data() under correct_inputs = TRUE. A function, like
#' .positive_columns(), so that pool_arms() can read the same bounds (H-C5-3 of the
#' corrections of the audit of the diff 0e78fae..0222fd2): it was a list local to
#' .validate_input_data().
#' @return list of lists (col, lo, up, open_lo, label)
#' @noRd
.bounded_columns <- function() {
  list(
    # alpha can be negative, only > 1 impossible (V25 warns on negatives)
    list(col = "cronbach_alpha",  lo = -Inf, up = 1, label = "alpha"),
    # omega = (sum lambda)^2 / ((sum lambda)^2 + sum theta) is a square divided by
    # itself plus a sum of variances, so unlike alpha it is structurally non-negative.
    # No measurement pattern produces a negative omega, and a 1.34M-run simulation
    # found no negative omega_total against 107 negative alphas. Its lower bound is
    # therefore 0, rather than the -Inf alpha gets, since a negative average inter-item
    # covariance really can drive alpha below zero (see V25). The upper bound stays 1:
    # an estimate above it is a Heywood case, which es_from_omega() preserves on the
    # raw scale.
    list(col = "omega",           lo = 0,    up = 1, label = "omega"),
    # Single-measure ICCs are bounded below by -1/(k-1) >= -1. Average inputs
    # are exempted from this lower bound in the loop of .validate_input_data(),
    # including their CIs.
    list(col = "icc",             lo = -1, up = 1, label = "ICC"),
    list(col = "prop",            lo = 0, up = 1, label = "proportion"),
    # Arm-level proportions consumed by es_from_2x2_prop()
    list(col = "prop_cases_exp",  lo = 0, up = 1, label = "proportion"),
    list(col = "prop_cases_nexp", lo = 0, up = 1, label = "proportion"),
    # Reliability CI bounds. The point estimate is bounded here; the bounds it is read
    # between were not, so a mistyped bound reached the SE cascade unchecked.
    list(col = "icc_ci_lo",       lo = -1, up = 1, label = "ICC CI bound"),
    list(col = "icc_ci_up",       lo = -1, up = 1, label = "ICC CI bound"),
    # Pre-post correlations: a correlation, and consumed as one by 23 routes
    list(col = "r_pre_post_exp",  lo = -1, up = 1, label = "correlation"),
    list(col = "r_pre_post_nexp", lo = -1, up = 1, label = "correlation"),
    # small_margin_prop is the SMALLER of the two 2x2 margin proportions, so its domain
    # is (0, 0.5]: at 0 the Bonett correction divides by zero and above 0.5 it is not
    # the smaller margin at all, which silently flips the sign of the correlation and
    # returns a negative standard error. open_lo because this list is otherwise
    # inclusive and 0 is not admissible here.
    list(col = "small_margin_prop", lo = 0, up = 0.5, open_lo = TRUE,
         label = "small margin proportion"),
    list(col = "pearson_r",       lo = -1, up = 1, label = "correlation"),
    list(col = "spearman_r",      lo = -1, up = 1, label = "correlation"),
    # phi is a 2x2 correlation coefficient in [-1, 1]; an out-of-range value
    # otherwise reaches metafor::conv.2x2(), which raises a HARD ERROR that would
    # abort the whole convert_df() run (violating the one-bad-cell-cannot-abort rule)
    list(col = "phi",             lo = -1, up = 1, label = "phi (correlation)"),
    # p-values must be in [0, 1]
    list(col = "student_t_pval",        lo = 0, up = 1, label = "p-value"),
    list(col = "anova_f_pval",          lo = 0, up = 1, label = "p-value"),
    list(col = "ancova_t_pval",         lo = 0, up = 1, label = "p-value"),
    list(col = "ancova_f_pval",         lo = 0, up = 1, label = "p-value"),
    list(col = "chisq_pval",            lo = 0, up = 1, label = "p-value"),
    list(col = "paired_t_pval_exp",     lo = 0, up = 1, label = "p-value"),
    list(col = "paired_t_pval_nexp",    lo = 0, up = 1, label = "p-value"),
    list(col = "paired_f_pval_exp",     lo = 0, up = 1, label = "p-value"),
    list(col = "paired_f_pval_nexp",    lo = 0, up = 1, label = "p-value"),
    list(col = "mean_change_pval_exp",  lo = 0, up = 1, label = "p-value"),
    list(col = "mean_change_pval_nexp", lo = 0, up = 1, label = "p-value"),
    list(col = "student_t_change_pval", lo = 0, up = 1, label = "p-value"),
    list(col = "anova_f_change_pval",   lo = 0, up = 1, label = "p-value"),
    list(col = "mann_whitney_pval",     lo = 0, up = 1, label = "p-value"),
    list(col = "mann_whitney_pval_change", lo = 0, up = 1, label = "p-value"),
    list(col = "md_change_pval",        lo = 0, up = 1, label = "p-value"),
    list(col = "rr_pval",               lo = 0, up = 1, label = "p-value"),
    list(col = "rd_pval",               lo = 0, up = 1, label = "p-value"),
    list(col = "linreg_b_pval",         lo = 0, up = 1, label = "p-value"),
    list(col = "or_pval",               lo = 0, up = 1, label = "p-value"),
    list(col = "md_pval",               lo = 0, up = 1, label = "p-value"),
    list(col = "ancova_md_pval",        lo = 0, up = 1, label = "p-value"),
    list(col = "pt_bis_r_pval",         lo = 0, up = 1, label = "p-value"),
    # Baseline risk must be a proportion (0-1), not a percentage
    list(col = "baseline_risk",          lo = 0, up = 1, label = "baseline risk (proportion)"),
    # Covariate-outcome (multiple) correlation of an ANCOVA. |R| = 1 is handled
    # separately in .validate_input_data(), because it is in range but still degenerate.
    list(col = "cov_outcome_r",   lo = -1, up = 1, label = "covariate-outcome correlation"),
    # The point-biserial correlation, bounded like every other correlation here; it
    # was the one correlation column missing, so |r| > 1 reached sqrt(1 - r^2), leaked
    # a bare NaN warning and dropped the row with an empty flag (AUDIT-2026-09-07).
    list(col = "pt_bis_r",        lo = -1, up = 1, label = "correlation"),
    # A ratio and its bounds are strictly positive (every route takes their log). A
    # non-positive one used to drop the row with an empty flag string and a guidance
    # line calling the input complete; Tier-2 category B cannot reach it because the
    # computed ES is already NA (AUDIT-2026-09-07).
    list(col = "or",       lo = 0, up = Inf, open_lo = TRUE, label = "odds ratio"),
    list(col = "or_ci_lo", lo = 0, up = Inf, open_lo = TRUE, label = "odds ratio CI bound"),
    list(col = "or_ci_up", lo = 0, up = Inf, open_lo = TRUE, label = "odds ratio CI bound"),
    list(col = "rr",       lo = 0, up = Inf, open_lo = TRUE, label = "risk ratio"),
    list(col = "rr_ci_lo", lo = 0, up = Inf, open_lo = TRUE, label = "risk ratio CI bound"),
    list(col = "rr_ci_up", lo = 0, up = Inf, open_lo = TRUE, label = "risk ratio CI bound"),
    # The alpha and omega CI bounds, mirroring icc_ci_lo/up above with each
    # coefficient's own bounds. Unbounded, a mistyped bound was read at its value by
    # the SE cascade (a reported CI beats the closed form): omega_ci_lo = -3 gave a
    # 5.3x SE and carried +1.386 into the interval; omega_ci_up = 1.5 NA'd the row
    # with no [INVALID] at all (AUDIT-2026-09-07).
    list(col = "cronbach_alpha_ci_lo", lo = -Inf, up = 1, label = "alpha CI bound"),
    list(col = "cronbach_alpha_ci_up", lo = -Inf, up = 1, label = "alpha CI bound"),
    list(col = "omega_ci_lo",          lo = 0,    up = 1, label = "omega CI bound"),
    list(col = "omega_ci_up",          lo = 0,    up = 1, label = "omega CI bound"),
    # A risk difference is a difference of two proportions (audit 2026-11-02b, B-03): an
    # RD of 15 entered as a percentage took 99.99% of the weight of an NNT pool. Its CI
    # bounds are named in .validate_input_data() with the data kept (S9).
    list(col = "rd",       lo = -1, up = 1, label = "risk difference"),
    # The contrast of Mathur's conversion is an increase in the predictor (audit
    # 2026-11-02b, C-12): 0 gave d = 0 with a zero standard error, a negative value
    # reversed the sign of d with no flag.
    list(col = "unit_increase_iv", lo = 0, up = Inf, open_lo = TRUE,
         label = "predictor contrast")
  )
}

#' Validate input data before effect size computation
#'
#' Sets invalid values to NA and records per-row issues. When
#' \code{correct_inputs = FALSE}, invalid values are flagged but preserved.
#'
#' @param x data.frame, the input data after .check_data()
#' @param max_asymmetry numeric, percentage threshold for CI asymmetry detection (default 10)
#' @param verbose logical, if TRUE emit console messages for detected issues (default TRUE)
#' @param correct_inputs logical, if TRUE (default) invalid values are set to missing;
#'   if FALSE, values are flagged but preserved in the returned data.
#' @return list with $data (cleaned data.frame) and $issues (character vector, one per row)
#' @noRd
.validate_input_data <- function(x, max_asymmetry = 10, verbose = TRUE,
                                  icc_type_unrecognised = NULL,
                                  icc_k_label = NULL,
                                  label_unrecognised = NULL,
                                  enable_informational = FALSE,
                                  sd_ratio_max = 10,
                                  sd_ratio_bl_ep_min = 0.7,
                                  baseline_imbalance_max = 0.30,
                                  enable_cross_row = TRUE,
                                  alpha_to_es = "bonett",
                                  icc_to_es = "bonett",
                                  omega_to_es = "bonett",
                                  templated_min_match = 3,
                                  identical_es_n_ratio = 1.5,
                                  measure = NULL,
                                  paired_as_indep_tol = 0.07,
                                  floor_position_severe = 0.20,
                                  floor_position_mild = 0.28,
                                  margin_range_min = 0.30,
                                  alpha_se_source = "closed_form",
                                  omega_se_source = "reported",
                                  range_sd_lo_mult = 0.5,
                                  range_sd_hi_mult = 2.5,
                                  range_iqr_lo_mult = 0,
                                  range_iqr_hi_mult = 8,
                                  omega_hs_suspect_max = 0.40,
                                  overlap_tol = 0.02,
                                  reliability_se_min_ratio = 0.5,
                                  flag_group = NULL,
                                  sem_to_es = "log",
                                  sem_df = "n",
                                  icc_agreement_se = "compute",
                                  correct_inputs = TRUE) {
  n <- nrow(x)
  row_issues <- vector("list", n)
  for (i in seq_len(n)) row_issues[[i]] <- character(0)
  .cov_r_raw <- if ("cov_outcome_r" %in% colnames(x)) x$cov_outcome_r else NULL   # V22
  # n_measurements as entered, for the ICC label check, which prints it after the negative
  # check below may have set it to missing (audit 2026-11-07, mD-11)
  .k_raw <- if ("n_measurements" %in% colnames(x)) suppressWarnings(as.numeric(x$n_measurements)) else rep(NA_real_, n)
  # n_sample as it reaches the checks, for the note of a SEM without degrees of freedom, which
  # leaves to the other checks an n_sample they set to missing (hG-08)
  .ns_in <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x$n_sample)) else rep(NA_real_, n)
  # The canonical type of an entered user measure, read as the user routes read it
  # (case, spaces, punctuation and synonyms folded; NA for a blank or unread label), so
  # that a check and the route agree on what 'OR ' or 'odds ratio' is (FX2 handoff, C-02).
  .utype <- function(col) {
    if (!col %in% colnames(x)) return(rep(NA_character_, n))
    .user_normalise_type(x[[col]])$type
  }
  # the measure requested, folded (NA when none is given, as in a direct call)
  .m_req <- if (is.null(measure) || !length(measure) || is.na(measure[1])) NA_character_ else
    tolower(trimws(as.character(measure[1])))

  # Comparison sets for the Tier-1 CROSS-ROW checks (V35, V36, V37, V38, V39, V42,
  # V43, V45, V54), scoped by flag_group exactly as the Tier-2 ones are by .by_group(). Every
  # one of those messages asserts a fact about "the rest of the pool", so computing
  # them over the whole dataset states a pool composition the user has explicitly told
  # the package is wrong -- and for the majority-guarded checks (V37, V42) grouping is
  # the very remedy their own comments describe: two strata each with a constant k
  # have no minority to flag, while their union does.
  #
  # V23 stays deliberately dataset-wide: it looks for a block of numbers cloned from
  # one paper into another, and confining that search to one outcome or subgroup would
  # hide the case it exists for.
  v_group_key <- .build_group_key(x, flag_group, n = n, warn_absent = TRUE)
  v_groups <- split(seq_len(n), v_group_key)
  v_multi <- length(v_groups) > 1L
  # The same suffix .by_group() appends, for the same reason. It contains no "; ", so
  # the downstream flag merge is unaffected, and it is appended AFTER the message's own
  # leading quoted column name, so .v_flag_matches_scope() still routes on that.
  v_grp_note <- function(gk) {
    if (v_multi) paste0(" (within group '", .group_label(names(v_groups)[gk]), "')") else ""
  }

  # The sizes .check_data() derived from other sizes (interface I-4 of the corrections of the
  # audit of the diff 0e78fae..0222fd2, jC-01): "cells" for an arm or a margin drawn from its two
  # cells, "arms" or "margins" for a total, "" for a size entered or left missing. A check below
  # that sets an arm, a margin or a cell to missing sets what was derived from it to missing
  # too, and its message says so (.drop_derived()): an n_exp of 300 set aside against its cells
  # (10 + 15) left the n_sample of 330 derived from it, and a Pearson r came back with the
  # standard error of n = 330 beside "all three set to missing"; cells 0 / 0 beside an n_exp of
  # 30 left a total of 60 and a g at N = 60. A size the user entered stays. Absent (a direct
  # call): nothing is taken as derived. Removed from the data returned.
  .dsz <- attr(x, "derived_sizes")
  attr(x, "derived_sizes") <- NULL
  if (!is.data.frame(.dsz) || nrow(.dsz) != n) .dsz <- NULL
  .dsz_from <- list(n_exp = c("n_cases_exp", "n_controls_exp"),
                    n_nexp = c("n_cases_nexp", "n_controls_nexp"),
                    n_cases = c("n_cases_exp", "n_cases_nexp"),
                    n_controls = c("n_controls_exp", "n_controls_nexp"),
                    arms = c("n_exp", "n_nexp"), margins = c("n_cases", "n_controls"))
  # Sets to missing, on `rows`, every derived size whose sources are no longer all present (in
  # the order of the derivation: a cell takes its arm and its margin, an arm or a margin its
  # total), and returns per row the clause to append to the message of the check that set the
  # source to missing ("" when nothing was derived from it). The derived sizes are named without
  # quotes, as V7 names its triple: the guidance reads a quoted column of a "set to missing"
  # message as a value the user entered.
  .drop_derived <- function(rows) {
    txt <- rep("", length(rows))
    if (is.null(.dsz) || !correct_inputs) return(txt)
    for (k in seq_along(rows)) {
      i <- rows[k]
      gone <- character(0)
      for (cc in c("n_exp", "n_nexp", "n_cases", "n_controls", "n_sample")) {
        tg <- .dsz[[cc]][i]
        if (!cc %in% colnames(x) || !nzchar(tg) || is.na(x[[cc]][i])) next
        src <- .dsz_from[[if (cc == "n_sample") tg else cc]]
        if (!all(src %in% colnames(x)) || !anyNA(c(x[[src[1]]][i], x[[src[2]]][i]))) next
        x[[cc]][i] <<- NA_real_
        .dsz[[cc]][i] <<- ""
        gone <- c(gone, sprintf("%s (derived from %s + %s)", cc, src[1], src[2]))
      }
      ng <- length(gone)
      if (ng) txt[k] <- paste0(if (ng == 1L) ", as is " else ", as are ",
                               if (ng == 1L) gone else paste(paste(gone[-ng], collapse = ", "), "and", gone[ng]))
    }
    txt
  }
  # A person-time (IRR) design counts events in n_cases, which can exceed the participants (read
  # by the part-total check below)
  pt_rows <- rep(FALSE, n)
  for (tc in c("time_exp", "time_nexp"))
    if (tc %in% colnames(x)) pt_rows <- pt_rows | !is.na(x[[tc]])
  # The 2x2 cells as entered, for the check of the margins beside them (Q-F2-1), which runs
  # after the non-finite check below has set an infinite cell to missing (jC-05).
  .cells_entered <- lapply(c(n_cases_exp = "n_cases_exp", n_controls_exp = "n_controls_exp",
                             n_cases_nexp = "n_cases_nexp", n_controls_nexp = "n_controls_nexp"),
                           function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n))

  # The margins and the two arms give the same total and only the 'n_sample' entered differs:
  # the total of the arms replaces it, and the message says so (decided by the maintainer:
  # QC of 2026-11-07 and question 1 of F3 of 2026-11-13, kB-10; QJ24 and QJ5 of 2026-11-16,
  # jB-01 and jB-12). Two independent sources agree against one value. Before, the 'n_sample'
  # entered was only set to missing, and the phi and chi-square routes, which read the total
  # and not the arms, lost their estimate (OR 3.34 from phi 0.3 at arms 60 / 40, margins 50 /
  # 50); the rule ran only where an arm exceeded the total, so an n_sample below a margin, or
  # one larger than the arms (150, the total of a three-arm trial, beside 60 + 40), lost the
  # margins with it and the risk ratio converted from the odds ratio. Run first, so that one
  # message says what becomes of the value whatever check it would have failed (an arm or a
  # margin above it, a sum that differs, a total of 0, a negative or non-finite one).
  if (correct_inputs && all(c("n_exp", "n_nexp", "n_cases", "n_controls", "n_sample") %in% colnames(x))) {
    num <- function(cc) suppressWarnings(as.numeric(x[[cc]]))
    ne_a <- num("n_exp"); nn_a <- num("n_nexp"); mc_a <- num("n_cases"); mk_a <- num("n_controls")
    ns_a <- num("n_sample"); tot_a <- ne_a + nn_a
    agree <- which(is.finite(ne_a) & is.finite(nn_a) & ne_a > 0 & nn_a > 0 & is.finite(mc_a) &
                     is.finite(mk_a) & mc_a >= 0 & mk_a >= 0 & abs(mc_a + mk_a - tot_a) < 1e-9 &
                     !is.na(ns_a) & !(is.finite(ns_a) & abs(ns_a - tot_a) < 1e-9))
    for (i in agree) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] Inconsistent input: 'n_sample' = %s, but 'n_cases' + 'n_controls' = %s = ",
        "'n_exp' + 'n_nexp'. The margins and the two arms agree, so the 'n_sample' entered is set ",
        "aside and the total of the arms is used"), format(ns_a[i], scientific = FALSE),
        format(tot_a[i], scientific = FALSE)))
    }
    x$n_sample[agree] <- tot_a[agree]
    if (!is.null(.dsz)) .dsz$n_sample[agree] <- "arms"
  }

  # Check non-negative columns
  # V51: a non-finite number in any numeric input. .check_data() no longer blanks
  # "Inf" spellings in silence (it ate labels and hid the cell), so +/-Inf reach this
  # point as numbers: set to missing under correct_inputs = TRUE, and named either way.
  # A user value that is not finite takes its interval with it (broad audit of 59f8bb0, hB-05),
  # as a value outside its domain or a perfect correlation does below: the user route reads an
  # estimate from the two bounds alone, so d = Inf [0.1, 0.9] was pooled at 0.5 (SE 0.204)
  # beside "set to missing".
  for (col in colnames(x)) {
    v <- x[[col]]
    if (!is.numeric(v)) next
    bad <- which(is.infinite(v))
    if (length(bad) == 0) next
    ci51 <- if (col %in% c("user_es_crude", "user_es_adj")) {
      intersect(paste0(c("user_ci_lo_", "user_ci_up_"), sub("^user_es_", "", col)), colnames(x))
    } else character(0)
    for (i in bad) {
      has_ci <- any(vapply(ci51, function(cc) is.finite(suppressWarnings(as.numeric(x[[cc]][i]))),
                           logical(1)))
      # under correct_inputs = FALSE the value is kept in the data but no route reads it:
      # convert_df() hands the routes NA in its place (QH18 of the broad audit of 59f8bb0, hX-05)
      row_issues[[i]] <- c(row_issues[[i]],
        sprintf("[INVALID] Non-finite input: '%s' = %s%s", col, format(v[i]),
                if (!correct_inputs) {
                  if (has_ci) ", kept in the data but not read, nor its interval" else
                    ", kept in the data but not read"
                } else if (has_ci) ", set to missing with its interval" else
                  ", set to missing"))
    }
    if (correct_inputs) {
      x[[col]][bad] <- NA_real_
      # a bound that is not finite either is named by its own pass of this loop
      for (cc in ci51) x[[cc]][bad[is.finite(suppressWarnings(as.numeric(x[[cc]][bad])))]] <- NA_real_
    }
  }

  # Margins beside 2x2 cells that describe no table (decided by the maintainer, 2026-11-13,
  # Q-F2-1 of the corrections of the audit of 2026-11-07b): on a row whose cells show a
  # negative count or a group of two zero cells, the margins 'n_cases' / 'n_controls' are
  # set to missing under correct_inputs = TRUE, and said so. The OR and RR routes do not
  # see the cells: they read the margins, complete the missing arm from their total and
  # computed J and the df from it (cells -2 / 30 and 10 / 40 beside margins 8 / 70 gave a g
  # at N = 78, the margin 8 being the sum taken on the wrong cell). Read on the cells as
  # entered, before the negative check below sets a negative one to missing.
  # A cell that is not a finite number describes no table either (jC-05): it is read as entered,
  # before the non-finite check above set it to missing, and margins beside it were kept where a
  # negative cell had them set to missing. Only margins the user entered reach this check:
  # .check_data() draws none from such cells (jB-05). Margins that the two arms entered confirm
  # (n_cases + n_controls = n_exp + n_nexp, both arms above 0) are kept, as under QC: two sources
  # agree against one wrong cell (decided by the maintainer, 2026-11-16, QJ4, jB-02); the row of
  # kA-08 had no arm entered, its arm being rebuilt from the margins, and stays covered.
  # The rows whose margins confirm the two arms, for V7 below (hC-02).
  .qj4_confirmed <- rep(FALSE, n)
  if (correct_inputs && any(c("n_cases", "n_controls") %in% colnames(x))) {
    cell_cols <- names(.cells_entered)
    cv <- .cells_entered
    mg_c <- if ("n_cases" %in% colnames(x)) x$n_cases else rep(NA_real_, n)
    mg_k <- if ("n_controls" %in% colnames(x)) x$n_controls else rep(NA_real_, n)
    # An arm that .check_data() drew from its own two valid cells counts as entered: the cells
    # are the user's values, and the agreement of the margins with the two arms is the same
    # (decided by the maintainer, 2026-11-16, Q-C3-1: cells -12 / 20 and 8 / 42 beside
    # n_exp = 32 and margins 20 / 62 lost the margins unless n_nexp = 50 was typed too).
    arm_entered <- function(cc) {
      v <- if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
      if (!is.null(.dsz)) v[nzchar(.dsz[[cc]]) & !.dsz[[cc]] %in% "cells"] <- NA_real_
      v
    }
    ne_q <- arm_entered("n_exp"); nn_q <- arm_entered("n_nexp")
    confirmed <- is.finite(ne_q) & is.finite(nn_q) & ne_q > 0 & nn_q > 0 & is.finite(mg_c) &
      is.finite(mg_k) & abs(mg_c + mg_k - ne_q - nn_q) < 1e-9
    .qj4_confirmed <- confirmed
    for (i in which((!is.na(mg_c) | !is.na(mg_k)) & !confirmed)) {
      neg <- cell_cols[vapply(cv, function(v) is.finite(v[i]) && v[i] < 0, logical(1))]
      inf <- cell_cols[vapply(cv, function(v) !is.na(v[i]) && !is.finite(v[i]), logical(1))]
      void <- c(if (isTRUE(cv$n_cases_exp[i] == 0 && cv$n_controls_exp[i] == 0)) "exp",
                if (isTRUE(cv$n_cases_nexp[i] == 0 && cv$n_controls_nexp[i] == 0)) "nexp")
      if (!length(neg) && !length(inf) && !length(void)) next
      cells_txt <- function(cc) paste(sprintf("'%s' = %g", cc, vapply(cc, function(z) cv[[z]][i], numeric(1))),
                                      collapse = ", ")
      why <- c(if (length(neg)) sprintf("a negative count (%s)", cells_txt(neg)),
               if (length(inf)) sprintf("a count that is not a finite number (%s)", cells_txt(inf)),
               if (length(void)) sprintf("a group of two zero cells (%s)", paste(sprintf(
                 "'n_cases_%s' = 0 and 'n_controls_%s' = 0", void, void), collapse = ", ")))
      if ("n_cases" %in% colnames(x)) x$n_cases[i] <- NA_real_
      if ("n_controls" %in% colnames(x)) x$n_controls[i] <- NA_real_
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] '%s' and '%s' set to missing: the 2x2 cells of this row show %s, so they ",
        "describe no table, and margins entered beside them would give a total and a table ",
        "they cannot confirm%s"), "n_cases", "n_controls", paste(why, collapse = " and "),
        .drop_derived(i)))
    }
  }

  for (col in .positive_columns()) {
    if (!col %in% colnames(x)) next
    bad <- which(x[[col]] < 0 & !is.na(x[[col]]) & is.finite(x[[col]]))
    if (length(bad) > 0) {
      if (correct_inputs) {
        x[[col]][bad] <- NA_real_
        for (i in bad) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Negative input: '%s' set to missing", col))
        }
      } else {
        for (i in bad) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Negative input: '%s' = %g", col, x[[col]][i]))
        }
      }
    }
  }

  # An arm whose two 2x2 cells are both 0 has no participant. .check_data() no longer
  # derives an n_exp / n_nexp of 0 from them (audit 2026-11-06, nD-10), which V52 named
  # although the user never entered it, so the cells are named themselves where the arm
  # size was not entered (an entered 0 is V52's, an entered size V7's). Read before V52
  # can set an entered 0 to missing (P1 handoff).
  for (sd in c("exp", "nexp")) {
    a <- paste0("n_cases_", sd); b <- paste0("n_controls_", sd); nn <- paste0("n_", sd)
    if (!all(c(a, b) %in% colnames(x))) next
    nn_v <- if (nn %in% colnames(x)) x[[nn]] else rep(NA_real_, nrow(x))
    bad <- which(!is.na(x[[a]]) & !is.na(x[[b]]) & x[[a]] == 0 & x[[b]] == 0 & is.na(nn_v))
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INVALID] Empty group: '%s' = 0 and '%s' = 0, a group with no participant, so the 2x2 table gives no effect size and no margin is taken from its cells",
        a, b))
    }
  }

  # V52: a sample size of exactly zero. The non-negative check above accepts 0, and a
  # count of 0 is legitimate for every event column (n_cases, n_cases_*, n_controls_*:
  # a double-zero trial exists) -- but an arm or a sample with NO participants is not a
  # study. Left alone, n_exp = 0 reached es_from_2x2_sum() as a 0/0 arm and came back
  # as a null effect with a finite SE (the +0.5 correction made it 0.5/0.5), flag-free.
  for (col in c("n_exp", "n_nexp", "n_sample")) {
    if (!col %in% colnames(x)) next
    bad <- which(!is.na(x[[col]]) & x[[col]] == 0)
    if (length(bad) == 0) next
    # .check_data() no longer derives a total from a group of 0 or fewer participants
    # (S12, 2026-11-05), so an n_sample of 0 here is one the user entered (MAIN-03).
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]],
        sprintf("[INVALID] Zero sample size: '%s' = 0%s", col,
                if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs) x[[col]][bad] <- NA_real_
  }
  # V52, person-time (audit 2026-11-02b, E-12): a follow-up time of 0 has no rate, and
  # es_from_cases_time() refuses it, so the row left the pool with an empty flag string.
  for (col in c("time_exp", "time_nexp")) {
    if (!col %in% colnames(x)) next
    bad <- which(!is.na(x[[col]]) & x[[col]] == 0)
    if (length(bad) == 0) next
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]],
        sprintf("[INVALID] Zero person-time: '%s' = 0%s", col,
                if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs) x[[col]][bad] <- NA_real_
  }

  # V53: an ANCOVA covariate count that leaves no residual degrees of freedom. The
  # adjusted df is n_exp + n_nexp - 2 - q; with q >= n_exp + n_nexp - 2 the ANCOVA
  # routes return NA and nothing said why (a negative q is V-checked above as a
  # negative input). Data preserved: the row cannot be computed either way, and the
  # message names the arithmetic. Only rows carrying an adjusted input are read, since
  # q means nothing on a crude row.
  if (all(c("n_cov_ancova", "n_exp", "n_nexp") %in% colnames(x))) {
    q_a <- suppressWarnings(as.numeric(x$n_cov_ancova))
    # the count the routes receive: an infinite one, kept under correct_inputs = FALSE, is handed
    # to them as missing and read as q = 0 (QH18), so it leaves the row its adjusted estimate and
    # the check of non-finite inputs names it (fE-04 of the verification of 2026-11-22)
    q_a[!is.finite(q_a)] <- NA_real_
    df_a <- suppressWarnings(as.numeric(x$n_exp) + as.numeric(x$n_nexp) - 2)
    df_lab <- rep("n_exp + n_nexp - 2", n)
    # The adjusted Cohen's d reads n_sample too (QA of the audit of 2026-11-07b): its groups are
    # completed by the helper its route uses, so a row sized by n_sample alone, or by n_sample
    # and one group, is read with the df the route computes (jA-10: cohen_d_adj = 0.5,
    # n_sample = 6 and four covariates left the pool with an empty flag string, where the same
    # design entered as two groups of 3 was named).
    if (all(c("cohen_d_adj", "n_sample") %in% colnames(x))) {
      ar_a <- .smd_native_arms(suppressWarnings(as.numeric(x$cohen_d_adj)),
                               suppressWarnings(as.numeric(x$n_exp)),
                               suppressWarnings(as.numeric(x$n_nexp)),
                               suppressWarnings(as.numeric(x$n_sample)))
      from_ns <- is.na(df_a) & !is.na(x$cohen_d_adj) & !is.na(ar_a$n_exp) & !is.na(ar_a$n_nexp)
      df_a[from_ns] <- ar_a$n_exp[from_ns] + ar_a$n_nexp[from_ns] - 2
      df_lab[from_ns] <- "n_sample - 2"
    }
    adj_in <- intersect(c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled",
                          "ancova_md", "ancova_t", "ancova_f", "ancova_t_pval",
                          "ancova_f_pval", "etasq_adj", "cohen_d_adj",
                          "plot_ancova_mean_exp"), colnames(x))
    has_adj <- rep(FALSE, n)
    for (cc in adj_in) has_adj <- has_adj | !is.na(x[[cc]])
    # user_es_adj is not read here (audit 2026-11-07b, F1 handoff, not applied): whether an
    # adjusted user d or g with its SE loses its estimate at q >= N - 2 depends on the type
    # and the measure (a g typed under g keeps its value, a d under g does not), which only
    # the route knows; the route warning names those rows, and the note convert_df() sets
    # from the route's record names the rows without an SE.
    bad <- which(has_adj & !is.na(q_a) & !is.na(df_a) & q_a >= df_a)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]],
        sprintf(paste0("[INVALID] ANCOVA residual df <= 0: 'n_cov_ancova' = %g with ",
                       "%s = %g, so no adjusted estimate can be computed ",
                       "from this row"), q_a[i], df_lab[i], df_a[i]))
    }
    # Exactly one residual degree of freedom (broad audit of 59f8bb0, hC-10, interface I-2):
    # Hedges' correction J(1) does not exist, so under measure = "g" the adjusted inputs give
    # no g (their d, r, z and log OR are computed). The row left the pool with an empty flag
    # string and the guidance "No partial input data found", where the same d entered as a
    # user value has its note. Under "g" only, where the row loses its estimate.
    if (identical(.m_req, "g")) {
      for (i in which(has_adj & !is.na(q_a) & !is.na(df_a) & df_a - q_a == 1)) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[INFO] ANCOVA residual df = 1: 'n_cov_ancova' = %g with %s = %g leaves one degree ",
          "of freedom, where Hedges' correction J(1) does not exist, so the adjusted inputs of ",
          "this row give no g (their d is computed under measure = 'd')"),
          q_a[i], df_lab[i], df_a[i]))
      }
    }
  }

  # V10: Zero SD/SE (impossible for real data, indicates data entry error). The columns are
  # those of .zero_dispersion_columns(), which pool_arms() can read too.
  .sd_columns <- .zero_dispersion_columns()$sd
  .se_columns <- .zero_dispersion_columns()$se
  # An endpoint SD of 0 beside equal quartiles (or an equal minimum and maximum) of the same
  # group on the same row is a group without spread, a floor effect (median 0, quartiles 0 to 0),
  # which the median routes read with an SD of 0 and pool_arms() converts into one: it is kept,
  # with a note (the maintainer's answer Q-L2-1 of 2026-11-21 to gE-07 of the second correction
  # round of the broad audit). Every other SD or SE of 0 stays refused. The rule is .flat_arm()
  # (R/internal_guards.R), which pool_arms() reads too: every quantile the group gives must be
  # equal, so equal quartiles beside a range of 0 to 12 are refused (fB-01, verification of
  # 2026-11-22).
  .v10_num <- function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  .v10_flat <- function(sd_col) {
    arm <- sub("^mean_sd_", "", sd_col)
    q1 <- .v10_num(paste0("q1_", arm)); lo <- .v10_num(paste0("min_", arm))
    # the endpoint mean of the group is read too (Q-M3-3, third correction round)
    fl <- .flat_arm(q1, .v10_num(paste0("q3_", arm)), .v10_num(paste0("med_", arm)), lo,
                    .v10_num(paste0("max_", arm)), m = .v10_num(paste0("mean_", arm)))
    by_q <- fl$by_q; by_r <- fl$by_r
    fmt <- function(v) vapply(v, function(z) format(z, digits = 7), character(1))
    txt <- ifelse(by_q, sprintf("equal quartiles ('q1_%s' = 'q3_%s' = %s)", arm, arm, fmt(q1)),
           ifelse(by_r, sprintf("an equal minimum and maximum ('min_%s' = 'max_%s' = %s)", arm, arm,
                                fmt(lo)), NA_character_))
    list(flat = by_q | by_r, txt = txt)
  }
  for (col in c(.sd_columns, .se_columns)) {
    if (!col %in% colnames(x)) next
    zeros <- which(x[[col]] == 0 & !is.na(x[[col]]))
    if (col %in% c("mean_sd_exp", "mean_sd_nexp") && length(zeros) > 0) {
      fl10 <- .v10_flat(col)
      kept <- zeros[fl10$flat[zeros]]
      for (i in kept) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[INFO] '%s' = 0 beside %s: a group without spread, kept as the median methods keep it"),
          col, fl10$txt[i]))
      }
      zeros <- setdiff(zeros, kept)
    }
    if (length(zeros) > 0) {
      type_label <- if (col %in% .sd_columns) "SD" else "SE"
      if (correct_inputs) {
        x[[col]][zeros] <- NA_real_
        # the message says what was done with the value (Q4, audit 2026-11-02b)
        for (i in zeros) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Zero %s: '%s' = 0 (the effect size or its precision cannot be validly computed), set to missing",
                    type_label, col))
        }
      } else {
        for (i in zeros) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Zero %s: '%s' = 0 (the effect size or its precision cannot be validly computed)",
                    type_label, col))
        }
      }
    }
  }

  # Average-measures ICC estimates and CI bounds are not bounded below by -1.
  # Determine the reported unit before applying V11, which precedes step-down.
  icc_average_input <- if ("icc_type" %in% colnames(x)) {
    .icc_is_average(.normalise_icc_type(x$icc_type, warn = FALSE))
  } else rep(FALSE, n)

  # V11: Bounded columns - values outside theoretical range set to missing
  # Correlations must be in [-1, 1]; reliability/proportion must be in [0, 1] (the bounds of
  # each column, .bounded_columns(), above)
  bounded_cols <- .bounded_columns()
  # A ratio's lower CI bound printed as 0 (0.00 in a table) is a small positive bound
  # rounded to zero, not an impossible value: with the estimate and an upper bound
  # above it, es_from_or_ci() / es_from_rr_ci() read the standard error from the upper
  # bound alone. Such a bound is kept and named in an [INFO] note below; any other
  # non-positive bound stays [INVALID] (audit 2026-10-07).
  .lo_zero_usable <- function(est_col, log_col, lo_col, up_col, logup_col) {
    pick <- function(col, logcol) {
      v <- if (col %in% colnames(x)) x[[col]] else rep(NA_real_, nrow(x))
      if (logcol %in% colnames(x)) v <- ifelse(is.na(v), exp(x[[logcol]]), v)
      v
    }
    est <- pick(est_col, log_col)
    up <- pick(up_col, logup_col)
    lo <- if (lo_col %in% colnames(x)) x[[lo_col]] else rep(NA_real_, nrow(x))
    !is.na(est) & est > 0 & !is.na(lo) & lo == 0 & !is.na(up) & up > est
  }
  lo_zero_ok <- list(
    or_ci_lo = .lo_zero_usable("or", "logor", "or_ci_lo", "or_ci_up", "logor_ci_up"),
    rr_ci_lo = .lo_zero_usable("rr", "logrr", "rr_ci_lo", "rr_ci_up", "logrr_ci_up")
  )
  for (bc in bounded_cols) {
    if (!bc$col %in% colnames(x)) next
    vals <- x[[bc$col]]
    lo_bad <- if (isTRUE(bc$open_lo)) vals <= bc$lo else vals < bc$lo
    if (!is.null(lo_zero_ok[[bc$col]])) lo_bad[lo_zero_ok[[bc$col]]] <- FALSE
    is_icc <- bc$col %in% c("icc", "icc_ci_lo", "icc_ci_up")
    if (is_icc) lo_bad[icc_average_input] <- FALSE
    bad <- which(!is.na(vals) & (lo_bad | vals > bc$up))
    if (length(bad) > 0) {
      # Describe the valid range; one-sided when a bound is infinite
      range_txt <- if (isTRUE(bc$open_lo) && is.infinite(bc$up)) {
        sprintf("> %g", bc$lo)
      } else if (is.infinite(bc$lo)) {
        sprintf("<= %g", bc$up)
      } else if (is.infinite(bc$up)) {
        sprintf(">= %g", bc$lo)
      } else if (isTRUE(bc$open_lo)) {
        sprintf("(%g, %g]", bc$lo, bc$up)
      } else {
        sprintf("[%g, %g]", bc$lo, bc$up)
      }
      if (correct_inputs) {
        x[[bc$col]][bad] <- NA_real_
        for (i in bad) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Out-of-range %s: '%s' = %g (valid: %s), set to missing",
                    bc$label, bc$col, vals[i],
                    if (is_icc && icc_average_input[i]) "<= 1" else range_txt))
        }
      } else {
        for (i in bad) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Out-of-range %s: '%s' = %g (valid: %s)",
                    bc$label, bc$col, vals[i],
                    if (is_icc && icc_average_input[i]) "<= 1" else range_txt))
        }
      }
    }
  }

  # A standardized coefficient of 1 or more in absolute value (decided by the maintainer,
  # 2026-11-05, S5). The route reads the coefficient of a model whose only predictor is the
  # group, where it is the point-biserial correlation, so such a value comes from another
  # model or is not standardized; es_from_beta_std() returned NA for it with nothing said.
  if ("beta_std" %in% colnames(x)) {
    vals <- x$beta_std
    bad <- which(!is.na(vals) & abs(vals) >= 1)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INVALID] 'beta_std' = %g: with the group as the only predictor a standardized coefficient is a correlation, inside (-1, 1)%s - check that it comes from a model without other predictors and that it is standardized",
        vals[i], if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(bad) > 0) x$beta_std[bad] <- NA_real_
  }

  for (zc in names(lo_zero_ok)) {
    for (i in which(lo_zero_ok[[zc]])) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INFO] '%s' = 0 is read as a lower bound rounded to zero: the standard error comes from the upper bound alone",
        zc))
    }
  }
  # The same reading on the user-input routes, for a natural-scale ratio entered with its
  # estimate and no standard error.
  for (sfx in c("crude", "adj")) {
    ucols <- paste0(c("user_es_", "user_ci_lo_", "user_ci_up_"), sfx)
    mcol <- paste0("user_es_original_measure_", sfx)
    if (!all(c(ucols, mcol) %in% colnames(x))) next
    use <- paste0("user_se_", sfx)
    u_se <- if (use %in% colnames(x)) x[[use]] else rep(NA_real_, nrow(x))
    u_es <- x[[ucols[1]]]; u_lo <- x[[ucols[2]]]; u_up <- x[[ucols[3]]]
    is_ratio <- .utype(mcol) %in% c("or", "rr", "irr", "hr")
    for (i in which(is_ratio & is.na(u_se) & !is.na(u_es) & u_es > 0 &
                    !is.na(u_lo) & u_lo == 0 & !is.na(u_up) & u_up > u_es)) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INFO] '%s' = 0 is read as a lower bound rounded to zero: the standard error comes from the upper bound alone",
        ucols[2]))
    }
  }

  # V11 for a value entered through the user columns (audit 2026-11-06, nB-03 / nD-13, and
  # nB-01): outside the range of the type it is entered as, read by .utype() as the route
  # reads it. The user routes refuse an r, rp or rd beyond +-1 and an NNT inside (-1, 1)
  # (|NNT| < 1 is |RD| > 1), which removed the Tier-2 [INVALID] that used to name the row,
  # and nothing named it at Tier 1: the row left the pool without a word. A proportion
  # outside [0, 1] and an alpha, omega or ICC above 1 are as impossible, and were pooled.
  # The message is V11's (the guidance reads its "(valid: "), the column quoted first so
  # that it routes to its scope. A Fisher z has no range, and a correlation of exactly
  # +-1 is V64's. Under correct_inputs = TRUE the interval goes with the value: the user
  # routes read an estimate from an interval alone (a proportion of 1.2 [1.08, 1.32] came
  # back as 1.2 from its bounds), and V66 below then has nothing to describe. Before V66
  # so that it does not describe an interval set to missing here.
  #
  # A blank label is read as the measure requested, as the user routes read it (they pass
  # such a value through to that measure, audit 2026-11-07, mD-01): rd = 15 with no label
  # under measure = "rd" was pooled with its SE while the same value typed 'rd' was set to
  # missing. Only the measures whose blank value the routes pass through (the ratios are
  # refused there with a warning, a blank label cannot be right in a log column), and in the
  # adjusted scope only where the measure reads the adjusted user columns. An unreadable
  # label is refused by the route and has no type here. Omega is bounded below by 0 and an
  # ICC by -1 (by the floor of V41 with its number of measurements), as V11 bounds the
  # native columns: the user route never steps an ICC down (mD-02). A natural-scale ratio is
  # positive (mD-03): one of 0 or less left the pool with no message.
  .blank_reads <- c("r", "z", "rp", "zp", "rd", "nnt", "prop", "alpha", "omega", "icc")
  .no_adj_user <- c("dw", "gw", "mdw", "prop", "alpha", "omega", "icc", "rp", "zp", "sem")
  # the type each row's value is read as, and whether it comes from a blank label
  .utype_eff <- function(col, sfx) {
    ut <- .utype(col)
    blank <- if (col %in% colnames(x)) .user_normalise_type(x[[col]])$blank %in% TRUE else rep(TRUE, n)
    use_m <- blank & !is.na(.m_req) & .m_req %in% .blank_reads &
      !(identical(sfx, "adj") && .m_req %in% .no_adj_user)
    ut[use_m] <- .m_req
    list(type = ut, blank = use_m)
  }
  # The rows whose user value is pooled as the reliability coefficient `m` (alpha, omega or
  # icc): typed so, or blank under that measure, with the coefficient scale analysed
  # (*_to_es = "raw"), where the user route passes the value through with its standard error
  # or interval (.user_passthrough_blocked(), R/es_from_USER.R: on any other scale it refuses
  # it). The reliability checks read these rows like the native column (broad audit of
  # 59f8bb0, hG-09). Crude scope only: these measures have no adjusted user entry.
  .user_rel <- function(m) {
    if (is.na(.m_req) || !identical(.m_req, m) || !"user_es_crude" %in% colnames(x) ||
        .user_passthrough_blocked(m, alpha_to_es = alpha_to_es, icc_to_es = icc_to_es,
                                  omega_to_es = omega_to_es)) return(rep(FALSE, n))
    .utype_eff("user_es_original_measure_crude", "crude")$type %in% m &
      is.finite(suppressWarnings(as.numeric(x$user_es_crude)))
  }
  # the lower bound of a user ICC: V41's floor where the row gives its number of
  # measurements, -1 otherwise, and never below -1 (audit 2026-11-07b, kB-03, interface I-3
  # with the user route): the agreement floor -1/(k - 1 - k/n) is below -1 at k = 2 for any n
  # (-1/(1 - 2/n)), where V41 itself reads only an ICC of -1 or more and V11 bounds the
  # native column at [-1, 1]; an ICC of -1.05 entered there was refused by the route with no
  # message, and the bound printed "[-1.071, 1]". One copy of the rule, the route's
  # (.user_icc_floor(), R/es_from_USER.R; kB-06 is the same bound on the route side).
  .u_num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
  icc_lo_u <- .user_icc_floor(.u_num("n_measurements"), .u_num("n_sample"),
                              if ("icc_type" %in% colnames(x)) x[["icc_type"]] else rep(NA_character_, n))
  rng_u <- list(r     = list(lab = "correlation",            lo = -1, up = 1),
                rp    = list(lab = "partial correlation",    lo = -1, up = 1),
                rd    = list(lab = "risk difference",        lo = -1, up = 1),
                prop  = list(lab = "proportion",             lo = 0,  up = 1),
                alpha = list(lab = "alpha coefficient",      lo = -Inf, up = 1),
                omega = list(lab = "omega coefficient",      lo = 0, up = 1),
                icc   = list(lab = "ICC",                    lo = -1, up = 1),
                nnt   = list(lab = "number needed to treat", lo = NA_real_, up = NA_real_),
                or    = list(lab = "odds ratio",             lo = 0, up = Inf, open_lo = TRUE),
                rr    = list(lab = "risk ratio",             lo = 0, up = Inf, open_lo = TRUE),
                irr   = list(lab = "incidence rate ratio",   lo = 0, up = Inf, open_lo = TRUE),
                hr    = list(lab = "hazard ratio",           lo = 0, up = Inf, open_lo = TRUE))
  # the rows this check names, per scope: the negative-coefficient note (V25) of a user value is
  # not written beside it, as V41 retires V25 on the native column (gC-04)
  .u_dom_bad <- list(crude = integer(0), adj = integer(0))
  for (sfx in c("crude", "adj")) {
    ucol <- paste0("user_es_", sfx)
    if (!ucol %in% colnames(x)) next
    ute <- .utype_eff(paste0("user_es_original_measure_", sfx), sfx)
    ut <- ute$type
    uv <- suppressWarnings(as.numeric(x[[ucol]]))
    lo_i <- function(i) if (identical(ut[i], "icc")) icc_lo_u[i] else rng_u[[ut[i]]]$lo
    bad <- which(vapply(seq_len(n), function(i) {
      if (!is.finite(uv[i]) || !ut[i] %in% names(rng_u)) return(FALSE)
      if (identical(ut[i], "nnt")) return(abs(uv[i]) < 1)
      rg <- rng_u[[ut[i]]]
      (if (isTRUE(rg$open_lo)) uv[i] <= lo_i(i) else uv[i] < lo_i(i)) || uv[i] > rg$up
    }, logical(1)))
    .u_dom_bad[[sfx]] <- bad
    ci_u <- intersect(paste0(c("user_ci_lo_", "user_ci_up_"), sfx), colnames(x))
    for (i in bad) {
      rg <- rng_u[[ut[i]]]
      lo_v <- lo_i(i)
      valid <- if (identical(ut[i], "nnt")) "<= -1 or >= 1" else if (isTRUE(rg$open_lo))
        sprintf("> %g", lo_v) else if (is.infinite(lo_v))
        sprintf("<= %g", rg$up) else sprintf("[%s, %g]", format(signif(lo_v, 4)), rg$up)
      has_ci <- any(vapply(ci_u, function(cc) !is.na(x[[cc]][i]), logical(1)))
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INVALID] Out-of-range %s: '%s' = %g %s (valid: %s)%s",
        rg$lab, ucol, uv[i],
        if (ute$blank[i]) sprintf("with no type entered, read as '%s', the measure requested", ut[i]) else
          sprintf("entered as '%s'", ut[i]),
        valid,
        if (!correct_inputs) "" else if (has_ci) ", set to missing with its interval" else
          ", set to missing"))
    }
    if (correct_inputs && length(bad) > 0) {
      x[[ucol]][bad] <- NA_real_
      for (cc in ci_u) x[[cc]][bad] <- NA_real_
    }
  }

  # The direction of a value entered (reverse_user_es_crude / _adj, 2.0.2, the maintainer's
  # answers of 2026-12-03): a reliability coefficient and a standard error of measurement have
  # none, so the user route leaves such a value as it is (and warns). The row says so, under the
  # measure that reads the value (a value of another measure gives nothing). A blank label is read
  # as the measure requested, as the route reads it.
  lab_rev <- c(alpha = "an alpha coefficient", omega = "an omega coefficient", icc = "an ICC",
               sem = "a standard error of measurement")
  for (sfx in c("crude", "adj")) {
    rcol <- paste0("reverse_user_es_", sfx); ucol <- paste0("user_es_", sfx)
    if (!all(c(rcol, ucol) %in% colnames(x))) next
    ute <- .utype_eff(paste0("user_es_original_measure_", sfx), sfx)
    on <- which(as.logical(x[[rcol]]) %in% TRUE & !is.na(x[[ucol]]) & ute$type %in% names(lab_rev) &
                  (is.na(.m_req) | ute$type %in% .m_req))
    for (i in on) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[INFO] '%s' is TRUE beside a value %s, and %s has no direction, so the flag is not applied",
        rcol, if (ute$blank[i]) sprintf("with no type entered, read as '%s'", ute$type[i]) else
          sprintf("entered as '%s'", ute$type[i]), lab_rev[[ute$type[i]]]))
    }
  }

  # V66: a CI bound entered through the user columns outside the range of the measure
  # entered (audit of 47 meta-analyses, 2026-10-09). .bounded_columns cannot hold these:
  # the range of user_ci_lo_* / user_ci_up_* depends on user_es_original_measure_*. The
  # user route reads such an interval as it is, with no message: a proportion of 0.882
  # [0.729, 1.036] is returned with that interval and an SE of its width / 3.92. The
  # Tier-2 checks saw the r, rd and raw-scale reliability bounds only when the row kept
  # its measure (B1b, B6b, B7b, B8b, B9b on the output interval), and nothing saw a
  # proportion. Where one of them names the bound, summary() keeps its message and drops
  # this one (see the merge in .flag_es_quality()). [UNUSUAL] and data preserved: the
  # estimate is valid and the interval is
  # usually an untransformed Wald one, whose SE is the one the pipeline would compute
  # anyway. Refusing the interval would drop the row (r, rd) or move it to another route
  # (a proportion with its counts). Upper bound only for the reliability coefficients:
  # alpha has no lower bound, and an average-measures ICC can sit below -1 before its
  # step-down.
  rng66 <- list(prop  = list(lo = 0,    up = 1, lab = "a proportion"),
                r     = list(lo = -1,   up = 1, lab = "a correlation"),
                rp    = list(lo = -1,   up = 1, lab = "a partial correlation"),
                rd    = list(lo = -1,   up = 1, lab = "a risk difference"),
                # no apostrophe in a label: .v_flag_matches_scope() routes on the first
                # quoted token, which "Cronbach's" opened before the column (E-03)
                alpha = list(lo = -Inf, up = 1, lab = "an alpha coefficient"),
                # omega is structurally non-negative, as V11 bounds the native omega and its
                # interval (audit 2026-11-07, mD-02)
                omega = list(lo = 0,    up = 1, lab = "an omega coefficient"),
                icc   = list(lo = -Inf, up = 1, lab = "an ICC"))
  # Scoped to the measure analysed, as V46 / V47 are: only rows whose entered measure
  # the user route converts to the requested one (measured on the route, 2026-11-02),
  # or the requested measure itself, whose transformed scale refuses the passthrough (a
  # reliability on the Bonett scale) and leaves this the only message. A row of another
  # measure yields no estimate in the run and its interval is not read.
  # rp reaches zp: the route converts a partial r into its Fisher z (Q6), and a bound
  # beyond +-1 entered that pool without a word (audit 2026-11-06, nD-04).
  # What a type gives is read from the table of the user routes (.user_type_gives,
  # R/es_from_USER.R), the one copy the route, its record and the help page read (broad audit
  # of 59f8bb0, hB-08: a list written here still said that an r gives dw and gw, and the
  # message described the interval of an r under dw, a row with no estimate). A ratio measure
  # is read by the name of its log, as the routes are called.
  in_scope66 <- function(m) {
    if (is.null(measure) || !length(measure) || is.na(measure[1]) || !nzchar(measure[1])) return(TRUE)
    tgt <- tolower(trimws(as.character(measure[1])))
    if (tgt %in% c("or", "rr", "irr", "hr")) tgt <- paste0("log", tgt)
    .user_type_gives_target(m, tgt)
  }
  # The measures whose hierarchy has no adjusted user entry: their 'user_*_adj' columns
  # are not read, so V66 does not describe them (E-03, the verifier's reading).
  no_adj66 <- .no_adj_user
  for (sfx in c("crude", "adj")) {
    mcol <- paste0("user_es_original_measure_", sfx)
    bcols <- paste0(c("user_ci_lo_", "user_ci_up_"), sfx)
    # a blank label is read as the measure requested (mD-01), so the label column itself
    # need not exist
    if (!any(bcols %in% colnames(x))) next
    if (identical(sfx, "adj") && !is.null(measure) && length(measure) &&
        isTRUE(measure[1] %in% no_adj66)) next
    m66 <- .utype_eff(mcol, sfx)$type
    b66 <- lapply(bcols, function(cc)
      if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n))
    for (i in which(m66 %in% names(rng66))) {
      if (!in_scope66(m66[i])) next
      rg <- rng66[[m66[i]]]
      out <- vapply(b66, function(v) is.finite(v[i]) && (v[i] < rg$lo || v[i] > rg$up),
                    logical(1))
      if (!any(out)) next
      valid <- if (is.infinite(rg$lo)) sprintf("<= %g", rg$up) else sprintf("[%g, %g]", rg$lo, rg$up)
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] Reported CI bound outside the valid range of %s: %s (valid: %s) - likely ",
        "an untransformed (Wald) interval or a transcription error, and an SE derived from ",
        "this interval may be biased"), rg$lab,
        paste(sprintf("'%s' = %g", bcols[out], vapply(b66[out], `[`, numeric(1), i)),
              collapse = ", "),
        valid))
    }
  }
  # The same message for the CI bounds of an entered risk difference (decided by the
  # maintainer, 2026-11-05, S9; [INVALID] and set to missing before): a Wald interval of
  # a risk difference near 1 can end beyond it, and the estimate and the width are valid.
  # Under measure = "rd" the output interval is that interval, and B6b's message replaces
  # this one in summary(), as for V66.
  bcols_rd <- c("rd_ci_lo", "rd_ci_up")
  if (any(bcols_rd %in% colnames(x)) && in_scope66("rd")) {
    b_rd <- lapply(bcols_rd, function(cc)
      if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n))
    for (i in seq_len(n)) {
      out <- vapply(b_rd, function(v) is.finite(v[i]) && abs(v[i]) > 1, logical(1))
      if (!any(out)) next
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] Reported CI bound outside the valid range of a risk difference: %s ",
        "(valid: [-1, 1]) - likely an untransformed (Wald) interval or a transcription ",
        "error, and an SE derived from this interval may be biased"),
        paste(sprintf("'%s' = %g", bcols_rd[out], vapply(b_rd[out], `[`, numeric(1), i)),
              collapse = ", ")))
    }
  }

  # V34: |cov_outcome_r| == 1 is inside the [-1, 1] bound checked above but is still
  # a non-identified input for every ANCOVA route, exactly as eta-squared = 1 is for
  # V32. Cooper eq. 12.24 divides the residual SD by sqrt(1 - R^2) and eq. 12.26
  # multiplies the leading variance term by (1 - R^2), so at |R| = 1 the marginal SD
  # is infinite and the sampling variance collapses: 13 of the 14 ANCOVA routes return
  # ES = 0 with SE = 0 (infinite meta-analytic weight), and the two that build the
  # SMD from an already-marginal SD (ancova_means_sd_pooled_crude, cohen_d_adj) return
  # a perfectly plausible ES with a silently deflated SE and no other flag. Handled
  # here rather than by widening the bound so the message names the real problem.
  if ("cov_outcome_r" %in% colnames(x)) {
    vals <- x$cov_outcome_r
    bad <- which(!is.na(vals) & abs(vals) == 1)
    if (length(bad) > 0) {
      if (correct_inputs) x$cov_outcome_r[bad] <- NA_real_
      for (i in bad) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[INVALID] Degenerate covariate-outcome correlation: 'cov_outcome_r' = %g implies a residual SD of zero, so the marginal-scale back-transformation 1/sqrt(1 - R^2) diverges and the sampling variance collapses to zero%s",
          vals[i], if (correct_inputs) ", set to missing" else ""))
      }
    }
  }

  # V64: a perfect correlation (2026-10-09), inside V11's [-1, 1] but with no sampling
  # variance: (1 - r^2)^2 / (n - 1) is 0 and the Fisher z infinite. The routes keep r
  # without a standard error (es_from_pearson_r() and es_from_spearman_rho() since the
  # 2026-10-07 audit, es_from_pt_bis_r() before), so the row left the pool with an empty
  # flag string, where it used to carry the Tier-2 "SE is zero" flag: the regression of
  # the zero-width interval (V63), on another route. A Fisher z is read as the
  # correlation its route computes, tanh(z), which is 1 to machine precision from about
  # z = 19.
  for (pc in c("pearson_r", "spearman_r", "pt_bis_r", "fisher_z")) {
    if (!pc %in% colnames(x)) next
    vals <- suppressWarnings(as.numeric(x[[pc]]))
    r64 <- if (pc == "fisher_z") tanh(vals) else vals
    bad <- which(is.finite(vals) & abs(r64) == 1)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], if (pc == "fisher_z") {
        sprintf(paste0("[INVALID] Perfect correlation: 'fisher_z' = %g gives r = tanh(z) = %g to ",
                       "machine precision, which implies SE = 0 (infinite precision)%s"),
                vals[i], r64[i], if (correct_inputs) ", set to missing" else "")
      } else {
        sgn <- if (vals[i] < 0) "-" else ""
        sprintf(paste0("[INVALID] Perfect correlation: '%s' = %g implies SE = 0 (infinite ",
                       "precision)%s. Verify the value - a reported %s1.00 is usually a ",
                       "rounded %s0.99x"),
                pc, vals[i], if (correct_inputs) ", set to missing" else "", sgn, sgn)
      })
    }
    if (correct_inputs && length(bad) > 0) x[[pc]][bad] <- NA_real_
  }
  # V64 for a correlation entered through the user columns (FX2 handoff, C-05): the user
  # route keeps r = +-1 (or a Fisher z whose tanh is +-1) without a standard error, so the
  # row left the pool as a 'pearson_r' of 1 did before V64. A partial correlation and its
  # z are guarded the same way by the route (Q6), and left the pool without a word (audit
  # 2026-11-06, nD-05).
  # The interval goes with the value under correct_inputs = TRUE, as for a value outside
  # its domain (audit 2026-11-07, mE-09): the user route rebuilt r from the two bounds
  # alone (1 [0.85, 0.99] was pooled at 0.9604, SE 0.0275), where the same row under FALSE
  # gives nothing. A blank label is read as the measure requested (mD-01).
  for (sfx in c("crude", "adj")) {
    ucol <- paste0("user_es_", sfx)
    if (!ucol %in% colnames(x)) next
    ute <- .utype_eff(paste0("user_es_original_measure_", sfx), sfx)
    ut <- ute$type
    uv <- suppressWarnings(as.numeric(x[[ucol]]))
    ur <- ifelse(ut %in% c("z", "zp"), tanh(uv), uv)
    bad <- which(ut %in% c("r", "z", "rp", "zp") & is.finite(uv) & abs(ur) == 1)
    ci_u <- intersect(paste0(c("user_ci_lo_", "user_ci_up_"), sfx), colnames(x))
    for (i in bad) {
      has_ci <- any(vapply(ci_u, function(cc) !is.na(x[[cc]][i]), logical(1)))
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] Perfect correlation: '%s' = %g (%s) implies SE = 0 (infinite ",
        "precision)%s"), ucol, uv[i],
        if (ute$blank[i]) sprintf("no type entered, read as '%s', the measure requested", ut[i]) else
          sprintf("entered as '%s'", ut[i]),
        if (!correct_inputs) "" else if (has_ci) ", set to missing with its interval" else
          ", set to missing"))
    }
    if (correct_inputs && length(bad) > 0) {
      x[[ucol]][bad] <- NA_real_
      for (cc in ci_u) x[[cc]][bad] <- NA_real_
    }
  }

  # V64 for the pre-post correlation (audit 2026-11-02b, E-10). At |r| = 1 the pre/post,
  # change and paired routes return d without a standard error (the kernel's variance
  # carries 1 - r), so the row left the pool with an empty flag string, while the same
  # value passed as convert_df(r_pre_post = 1) is an error. Set to missing, convert_df()
  # then gives the row the r_pre_post it was called with, as for any voided value.
  for (pc in c("r_pre_post_exp", "r_pre_post_nexp")) {
    if (!pc %in% colnames(x)) next
    vals <- suppressWarnings(as.numeric(x[[pc]]))
    bad <- which(is.finite(vals) & abs(vals) == 1)
    for (i in bad) {
      sgn <- if (vals[i] < 0) "-" else ""
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] Perfect correlation: '%s' = %g leaves the pre/post and paired routes ",
        "without a standard error%s. Verify the value - a reported %s1.00 is usually a ",
        "rounded %s0.99x"), pc, vals[i],
        if (correct_inputs) ", set to missing, so the row uses the r_pre_post of convert_df()" else "",
        sgn, sgn))
    }
    if (correct_inputs && length(bad) > 0) x[[pc]][bad] <- NA_real_
  }

  # A p-value no route can invert (audit 2026-11-02b, E-11). V11 accepts [0, 1], and
  # every p-value route refuses p = 0 (an infinite test statistic, .pval_or_na()), so the
  # row left the pool with an empty flag string. A p of 1 is refused too where the
  # standard error is |estimate| / z, since z is then 0; the routes that invert p into a
  # test statistic keep it (t = 0). Set to missing, which is what the route does.
  for (bc in bounded_cols) {
    if (!identical(bc$label, "p-value") || !bc$col %in% colnames(x)) next
    pv <- suppressWarnings(as.numeric(x[[bc$col]]))
    bad <- which(!is.na(pv) & pv == 0)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] '%s' = 0: a p-value of 0 inverts to an infinite test statistic, so no ",
        "effect size can be computed from it%s. A printed 0.000 means p < 0.0005: enter the ",
        "test statistic or another result of the study instead"), bc$col,
        if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(bad) > 0) x[[bc$col]][bad] <- NA_real_
  }
  ratio_p <- list(md_pval = "md", ancova_md_pval = "ancova_md", rd_pval = "rd",
                  or_pval = c("or", "logor"), rr_pval = c("rr", "logrr"),
                  linreg_b_pval = "linreg_b", mean_change_pval_exp = "mean_change_exp",
                  mean_change_pval_nexp = "mean_change_nexp", md_change_pval = "md_change")
  for (pc in names(ratio_p)) {
    if (!pc %in% colnames(x)) next
    est_cols <- intersect(ratio_p[[pc]], colnames(x))
    if (!length(est_cols)) next
    has_est <- Reduce(`|`, lapply(est_cols, function(cc) is.finite(suppressWarnings(as.numeric(x[[cc]])))))
    pv <- suppressWarnings(as.numeric(x[[pc]]))
    bad <- which(!is.na(pv) & pv == 1 & has_est)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] '%s' = 1: the standard error is read as |estimate| / z, and a p-value of ",
        "1 gives z = 0, so no standard error can be computed from it%s. A printed 1.00 is ",
        "a rounded p of 0.995 or more: enter the interval or the standard error instead"),
        pc, if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(bad) > 0) x[[pc]][bad] <- NA_real_
  }

  # V32: eta-squared must lie in [0, 1). A value >= 1 makes the Cohen's d conversion
  # diverge, whether through d = 2*sqrt(eta2 / (1 - eta2)) for a raw eta-squared or
  # through the implied ANCOVA F = eta2 * df / (1 - eta2) for an adjusted one, so such
  # a row is set to missing (correct_inputs = TRUE) or flagged (FALSE). Negatives are
  # already caught by the non-negative-column check above. A large but valid
  # eta-squared that implies a huge SMD is surfaced downstream by the
  # post-computation Large-SMD check, so no separate plausibility tier is added here.
  for (col in c("etasq", "etasq_adj")) {
    if (!col %in% colnames(x)) next
    vals <- x[[col]]
    bad <- which(!is.na(vals) & vals >= 1)
    if (length(bad) == 0) next
    if (correct_inputs) {
      x[[col]][bad] <- NA_real_
      for (i in bad) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INVALID] Out-of-range eta-squared: '%s' = %g (valid: [0, 1)), set to missing",
                  col, vals[i]))
      }
    } else {
      for (i in bad) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INVALID] Out-of-range eta-squared: '%s' = %g (valid: [0, 1))",
                  col, vals[i]))
      }
    }
  }

  # ICC facts every ICC-scoped check below needs, computed once and above the first
  # of them. icc_measure_ok and icc_type_eff used to be local to V31, which sits
  # below V40 and V41 -- and both of those need them: V40 to know whether the route
  # actually drops a 1.00, V41 to know that its single-measures floor does not apply
  # to an average-measures value.
  #
  # icc_measure_ok scopes the ICC-named checks to an ICC run. Tier-1 checks key on
  # which columns exist rather than on the requested measure, so a COSMIN-style sheet
  # holding alpha, omega and ICC side by side (one sheet, several properties, one pool
  # per property) would otherwise carry ICC pooling advice into every run. A NULL or
  # empty measure leaves direct callers unaffected.
  icc_measure_ok <- is.null(measure) || !nzchar(measure) || identical(measure, "icc")
  # icc_read_ok: the runs whose routes READ the ICC and its type. measure = "sem" does
  # (sd_icc: SD x sqrt(1 - ICC), with the Spearman-Brown step-down of an average-measures
  # ICC), so the checks about the value and its label (V40, V49, the average-measures
  # block) run there too; the pool-of-ICC checks (V31, V42, V43) keep icc_measure_ok
  # (audit 2026-11-02b, E-20 / D-12).
  icc_read_ok <- is.null(measure) || !nzchar(measure) || measure %in% c("icc", "sem")
  # An average-measures icc_type label whose number of measurements (the b of ICC(a,b))
  # disagrees with n_measurements, or a label naming two numbers (Q-P3-1 of the audit of
  # 2026-11-06, decided by the maintainer on 2026-11-07). The two entries contradict each
  # other on the k of the Spearman-Brown step-down and nothing says which is wrong, so
  # under correct_inputs = TRUE the ICC gives no estimate (V7's rule); under FALSE the value
  # is kept and the route uses it. Here, above the ICC facts below, so that every later
  # check reads the cleaned row. convert_df() has already filled a blank n_measurements
  # from the label (icc_k_label$filled).
  #
  # Under correct_inputs = TRUE the ICC is set to missing, not n_measurements (audit
  # 2026-11-07, mD-08): the ICC route and the SD x sqrt(1 - ICC) route read the ICC, and a
  # reported SEM or SDC of the same row reads n_measurements for its degrees of freedom
  # under sem_df = 'nk', where the blanked k fell back to 2 (SE 0.1010 for 0.0714 at
  # n = 50, k = 3). The entered value is printed as entered, before the negative check set
  # it to missing (mD-11), the label through .group_label() (mD-13), and under FALSE a k
  # below 2 is not said to be converted.
  icc_k_clash <- rep(FALSE, n)
  if (!is.null(icc_k_label) && "icc" %in% colnames(x) && icc_read_ok) {
    icc_k_clash <- icc_k_label$clash & !is.na(x[["icc"]])
    km_now <- if ("n_measurements" %in% colnames(x))
      suppressWarnings(as.numeric(x[["n_measurements"]])) else rep(NA_real_, n)
    sem_on_row <- rep(FALSE, n)
    if (is.null(measure) || !nzchar(measure[1]) || identical(measure, "sem")) {
      for (cc in intersect(c("sem", "sdc"), colnames(x)))
        sem_on_row <- sem_on_row | !is.na(suppressWarnings(as.numeric(x[[cc]])))
    }
    for (i in which(icc_k_clash)) {
      km <- .k_raw[i]
      lab <- .group_label(icc_k_label$raw[i])
      txt <- icc_k_label$label_txt[i]
      multi <- grepl(" and ", txt, fixed = TRUE)
      msg_head <- if (multi) {
        sprintf("[INVALID] 'icc_type' value '%s' names two numbers of measurements (%s)", lab, txt)
      } else {
        sprintf(paste0("[INVALID] 'n_measurements' = %s disagrees with the 'icc_type' value '%s', ",
                       "which names the mean of %s measurements"), format(km), lab, txt)
      }
      msg_tail <- if (!correct_inputs && is.finite(km) && km >= 2) {
        sprintf(paste0(" - kept as entered: the average-measures ICC is converted to a ",
                       "single measurement with 'n_measurements' = %s"), format(km))
      } else if (!correct_inputs && !is.na(km)) {
        sprintf(paste0(" - kept as entered, but with 'n_measurements' = %s the average-measures ",
                       "ICC cannot be converted to a single measurement (that needs 2 or more) ",
                       "and gives no estimate"), format(km))
      } else {
        paste0(" - which one is right cannot be told, so the average-measures ICC is not ",
               "converted to a single measurement and gives no estimate",
               if (correct_inputs) " ('icc' set to missing)" else "",
               if (correct_inputs && sem_on_row[i] && !is.na(km_now[i])) sprintf(paste0(
                 ", while the SEM or SDC reported on the row keeps 'n_measurements' = %s"),
                 format(km_now[i])) else "")
      }
      row_issues[[i]] <- c(row_issues[[i]], paste0(msg_head, msg_tail))
    }
    if (correct_inputs && any(icc_k_clash)) x$icc[icc_k_clash] <- NA_real_
  }
  icc_k_filled <- if (!is.null(icc_k_label)) icc_k_label$filled else rep(FALSE, n)
  # .normalise_icc_type() rather than bare string equality: es_from_icc() resolves ten
  # spellings to "agreement" ("Agreement", "ICC(2,1)", "absolute agreement", "ICC(A,1)",
  # ...), and comparing the raw cell against the literal "agreement" matches
  # only two of them. A two-way model name alone ('two-way random') no longer resolves
  # (D-02): it does not say which definition was computed, and V49 names it. convert_df()
  # normalises the column as well, but this call is kept
  # so that direct callers of .validate_input_data() get the same answer from one
  # definition across three call sites. warn = FALSE because es_from_icc() owns the
  # user-facing warning.
  icc_type_eff <- if ("icc_type" %in% colnames(x)) {
    tt <- as.character(x[["icc_type"]])
    tt[is.na(tt)] <- "agreement"
    .normalise_icc_type(tt, warn = FALSE)
  } else {
    rep("agreement", nrow(x))
  }
  icc_k_col <- if ("n_measurements" %in% colnames(x)) {
    suppressWarnings(as.numeric(x[["n_measurements"]]))
  } else {
    rep(NA_real_, nrow(x))
  }
  icc_is_avg_col <- if ("icc" %in% colnames(x)) {
    !is.na(x[["icc"]]) & .icc_is_average(icc_type_eff)
  } else {
    rep(FALSE, nrow(x))
  }

  # V50: impossible reliability design counts. The closed-form variance gates
  # (n_items >= 2, n_measurements >= 2, n_sample > 2 for alpha / omega, > 1 for the
  # ICC) return se = NA in silence: summary() drops the row, the flag string is empty
  # and guidance calls the input "[complete input]: only add <coef>_se" -- while an
  # alpha of exactly 1 (V40) or an ICC below -1/(k-1) (V41) in the same position is
  # explained (AUDIT-2026-09-07). An impossible count is [INVALID]; a sample too small
  # for the closed form is [UNUSUAL], since a study-reported SE or CI rescues it and
  # rows carrying one are left alone. Scoped to the measure analysed, like V46/V47;
  # omega only under omega_se_source = "closed_form", where the gates apply at all.
  #
  # Whether a row carries its own SE is read from the route itself, on the columns the
  # CI checks below have cleaned, as V40 is (audit 2026-11-02b, E-02 / E-07): an
  # interval V2, V63 or V3 refuses, or one the route does not read, rescues nothing, and
  # a count below its minimum does not stop a reported SE from being used, so the
  # message says which of the two happens. V50 therefore runs after the CI checks.
  #
  # .rel_src(m): the estimate and the se_source the reliability route gives each row
  # (NULL when the route cannot be called), so a Tier-1 message about the row's
  # standard error cannot disagree with the weight it gets.
  .rel_src <- function(m) {
    num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
    chr <- function(nm) if (nm %in% colnames(x)) as.character(x[[nm]]) else rep(NA_character_, n)
    if (!n) return(NULL)
    out <- tryCatch(suppressWarnings(switch(m,
      alpha = es_from_cronbach_alpha(
        cronbach_alpha = num("cronbach_alpha"), n_sample = num("n_sample"),
        n_items = num("n_items"), cronbach_alpha_se = num("cronbach_alpha_se"),
        cronbach_alpha_ci_lo = num("cronbach_alpha_ci_lo"),
        cronbach_alpha_ci_up = num("cronbach_alpha_ci_up"),
        alpha_to_es = alpha_to_es, alpha_se_source = alpha_se_source),
      omega = es_from_omega(
        omega = num("omega"), omega_se = num("omega_se"), omega_ci_lo = num("omega_ci_lo"),
        omega_ci_up = num("omega_ci_up"), n_sample = num("n_sample"), n_items = num("n_items"),
        omega_to_es = omega_to_es, omega_se_source = omega_se_source),
      icc = es_from_icc(
        icc = num("icc"), n_sample = num("n_sample"), n_measurements = num("n_measurements"),
        icc_type = chr("icc_type"), icc_se = num("icc_se"), icc_ci_lo = num("icc_ci_lo"),
        icc_ci_up = num("icc_ci_up"), icc_to_es = icc_to_es, agreement_se = "compute"))),
      error = function(e) NULL)
    if (is.null(out) || nrow(out) != n) return(NULL)
    list(es = out[[m]], src = as.character(out[[paste0(m, "_se_source")]]))
  }
  .v50_check <- function(row_issues) {
  for (rl in list(
    list(coef = "cronbach_alpha", k = "n_items", kmin = 2, nmin = 3, m = "alpha",
         lab = "alpha", se = "cronbach_alpha_se",
         cis = c("cronbach_alpha_ci_lo", "cronbach_alpha_ci_up"),
         what = "a scale needs at least two items to have an internal consistency"),
    list(coef = "omega", k = "n_items", kmin = 2, nmin = 3, m = "omega",
         lab = "omega", se = "omega_se", cis = c("omega_ci_lo", "omega_ci_up"),
         what = "a scale needs at least two items to have an internal consistency"),
    list(coef = "icc", k = "n_measurements", kmin = 2, nmin = 2, m = "icc",
         lab = "ICC", se = "icc_se", cis = c("icc_ci_lo", "icc_ci_up"),
         what = "an ICC needs at least two measurements per subject"))) {
    if (!(is.null(measure) || identical(measure, rl$m))) next
    if (!rl$coef %in% colnames(x)) next
    if (identical(rl$m, "omega") && !identical(as.character(omega_se_source), "closed_form")) next
    if (identical(rl$m, "icc") && !icc_measure_ok) next
    rho <- suppressWarnings(as.numeric(x[[rl$coef]]))
    has <- !is.na(rho)
    rs <- .rel_src(rl$m)
    own_se <- if (!is.null(rs)) {
      !is.na(rs$es) & rs$src %in% c("reported_se", "reported_ci")
    } else {
      # the route could not be called: fall back on the cleaned columns
      o <- rep(FALSE, n)
      for (cc in c(rl$se, rl$cis)) {
        if (cc %in% colnames(x)) o <- o | !is.na(suppressWarnings(as.numeric(x[[cc]])))
      }
      o
    }
    if (rl$k %in% colnames(x)) {
      kv <- suppressWarnings(as.numeric(x[[rl$k]]))
      for (i in which(has & !is.na(kv) & kv < rl$kmin)) {
        row_issues[[i]] <- c(row_issues[[i]], if (own_se[i]) sprintf(
          "[INVALID] '%s' = %g: %s. The row is pooled with the standard error the study reports, so verify the count",
          rl$k, kv[i], rl$what) else sprintf(
          "[INVALID] '%s' = %g: %s, so no standard error can be computed for this row and it drops out of the pool",
          rl$k, kv[i], rl$what))
      }
    }
    if ("n_sample" %in% colnames(x)) {
      nn <- suppressWarnings(as.numeric(x[["n_sample"]]))
      for (i in which(has & !own_se & !is.na(nn) & nn < rl$nmin)) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[UNUSUAL] 'n_sample' = %g: the closed-form %s variance needs n >= %d, so this row has no standard error and drops out of the pool - supply '%s' or a confidence interval from the study",
          nn[i], rl$lab, rl$nmin, rl$se))
      }
    }
  }
  row_issues
  }

  # V40 (a reliability coefficient of exactly 1) runs after the CI checks below, since
  # whether its row is pooled depends on the interval they leave (2026-11-02).
  .v40_check <- function(row_issues) {
  # V40: a reliability coefficient of exactly 1 has no transform, so the row is
  # dropped, and without this flag it is dropped without a message. V11 bounds alpha
  # at (-Inf, 1] and omega/icc at [0, 1] inclusive, so 1.00 passes validation; the
  # route then NAs it against a strict `< 1` gate, and es_guidance reports "No partial
  # input data found" on a fully populated row. Compare alpha = 1.02, one rounding
  # step away, which does get explained. alpha = 1.00 is a routine printed value, from
  # a short subscale or from a paper rounding .996.
  #
  # Warn-only and ROUTE-aware. Whether 1.00 survives is a property of the route, not
  # of the transform, and the three routes disagree:
  #
  #   es_from_cronbach_alpha()  keeps 1 on "raw" ONLY. Its se_defined gate refuses the
  #                             standard error on every non-raw scale at alpha = 1, so
  #                             hakstian_whalen returns es = 1 with se = NA and the row
  #                             leaves the pool just as the bonett one does -- it simply
  #                             leaves with an estimate attached.
  #                                                 (R/es_from_ALPHA.R, valid_es/se_defined)
  #   es_from_omega()           keeps 1 on "raw" only
  #                                                 (R/es_from_OMEGA.R, transformable)
  #   es_from_icc()             drops it on EVERY scale, its gate icc < 1 being
  #                             scale-independent   (R/es_from_ICC.R, valid_es)
  #
  # What a row needs in order to be POOLED is an estimate AND a standard error, so the
  # table is keyed on that, not on whether the transform exists. The
  # "log(0) is undefined" parenthetical is true only of the Bonett transform:
  # 1 - (1 - a)^(1/3) has no logarithm and is perfectly defined at a = 1, which is why
  # the hakstian_whalen row is described by its missing variance instead.
  #
  # An earlier version of this table asserted that hakstian_whalen "is in fact retained
  # at es = 1, se = 0". That was true before es_from_cronbach_alpha() gained se_defined
  # in the same release, and stopped being true when it did. V40 therefore stayed
  # silent on the HW boundary row -- the unexplained drop it exists to prevent -- while
  # its own bonett remedy string sent the reader to that very scale.
  #
  # Pre-release audit round 2: the raw scale no longer keeps the boundary either. Its map
  # is the identity, but the closed-form variance there is exactly 0, and a zero
  # sampling variance is not poolable (rma() aborts on it; Tier-2 flagged the row
  # [INVALID] "SE is zero" while V40 called it usable). es_from_cronbach_alpha() now
  # returns se = NA there as es_from_omega() and es_from_icc() do, so every route drops
  # the row on every scale, es_from_omega() keeps es = 1 on hakstian_whalen as alpha
  # does, and V40 fires everywhere with no scale to recommend.
  #
  # If either route changes its boundary convention, this table has to change with it.
  #
  # Scoped to the runs that read the coefficient (audit 2026-11-02b, E-01 / E-20): its own
  # measure, or "sem", whose SD x sqrt(1 - rho) routes read it, as V46 / V47 / V50 are.
  # Under measure = "icc" a row with cronbach_alpha = 1 was told it "drops out of the
  # pool" while its ICC was pooled. Under "sem" the coefficient enters SD x sqrt(1 - rho),
  # which is 0 at 1 and is refused by es_from_sd_reliability(): the message says so, on
  # the rows that give that route a scale SD.
  sem40 <- identical(measure, "sem")
  sd40 <- if ("scale_sd" %in% colnames(x)) suppressWarnings(as.numeric(x[["scale_sd"]])) else rep(NA_real_, n)
  sel40 <- NULL
  for (rel1 in list(c("cronbach_alpha", "alpha", "alpha"),
                    c("omega", "omega", "omega"),
                    c("icc", "ICC", "icc"))) {
    cl <- rel1[1]; lab <- rel1[2]; which_scale <- rel1[3]
    if (!cl %in% colnames(x)) next
    if (identical(which_scale, "icc") && !icc_read_ok) next
    if (!identical(which_scale, "icc") &&
        !(is.null(measure) || !nzchar(measure) || measure %in% c(which_scale, "sem"))) next
    if (sem40) {
      v1s <- suppressWarnings(as.numeric(x[[cl]]))
      hit40 <- which(!is.na(v1s) & v1s == 1 & is.finite(sd40) & sd40 > 0)
      if (length(hit40) && is.null(sel40)) {
        sel40 <- tryCatch(.sem_selected_route(x, sem_to_es = sem_to_es, sem_df = sem_df)$route,
                          error = function(e) rep("unknown", n))
      }
      for (i in hit40) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[UNUSUAL] '%s' = 1 exactly. SD x sqrt(1 - %s) is then 0, which the SEM routes ",
          "refuse, so the sd_%s route gives no SEM for this row%s. Verify the value - a ",
          "reported 1.00 is usually a rounded 0.99x"), cl, lab, which_scale,
          if (is.na(sel40[i])) " and it drops out of the pool" else ""))
      }
      next
    }
    sc <- as.character(switch(which_scale, "alpha" = alpha_to_es,
                              "omega" = omega_to_es, icc_to_es))
    fn <- switch(which_scale, "alpha" = "es_from_cronbach_alpha()",
                 "omega" = "es_from_omega()", "es_from_icc()")
    why <- if (identical(sc, "bonett")) {
      "has no bonett transform (log(0) is undefined)"
    } else if (identical(which_scale, "icc")) {
      "is refused by es_from_icc() on every analysis scale, its validity gate icc < 1 being scale-independent"
    } else if (identical(sc, "hakstian_whalen")) {
      sprintf(paste0("has no standard error on the hakstian_whalen scale: %s keeps the ",
                     "estimate (1 - (1 - 1)^(1/3) = 1 is defined) but refuses the variance ",
                     "at the boundary, where the delta map divides by zero and the closed ",
                     "form collapses to 0"), fn)
    } else {
      sprintf(paste0("keeps its estimate on the raw scale but its sampling variance there ",
                     "is exactly 0, which no inverse-variance model accepts, so %s ",
                     "returns se = NA"), fn)
    }
    # No scale rescues the boundary, so none is recommended.
    remedy <- ""
    v1 <- suppressWarnings(as.numeric(x[[cl]]))
    # On the raw scale a reported SE or CI is kept at the boundary (only the closed form
    # is zero there), so such a row IS pooled; the message said it drops out (audit
    # 2026-10-07).
    rep_cols <- paste0(cl, c("_se", "_ci_lo", "_ci_up"))
    rep_num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
    se40 <- rep_num(rep_cols[1]); lo40 <- rep_num(rep_cols[2]); up40 <- rep_num(rep_cols[3])
    # A zero (or negative) SE and a zero-width interval give the route no variance (V10,
    # V63), so such a row is dropped: counting them as reported told the user the row
    # entered the pool at 1 (2026-10-09). Read on the columns the CI checks have cleaned
    # (an inverted interval, or one the value lies outside, is set to missing there), and
    # with the route's own rule: an interval is read only when it brackets its estimate
    # (es_from_cronbach_alpha() and es_from_omega(), `contains`), so at 1 its upper bound
    # must be 1 (2026-11-02: alpha = 1 with [0.95, 0.98] was said to enter the pool).
    lo40c <- pmin(lo40, up40); up40c <- pmax(lo40, up40)
    reported <- (!is.na(se40) & se40 > 0) |
      (!is.na(lo40c) & !is.na(up40c) & lo40c != up40c & lo40c <= 1 & up40c >= 1)
    for (i in which(!is.na(v1) & v1 == 1)) {
      kept_raw <- identical(sc, "raw") && !identical(which_scale, "icc") && reported[i]
      row_issues[[i]] <- c(row_issues[[i]], if (kept_raw) {
        sprintf(paste0("[UNUSUAL] '%s' = 1 exactly. A perfect %s is kept on the raw scale ",
                       "with its reported standard error, so this row enters the pool at ",
                       "1. Verify the value - a reported 1.00 is usually a rounded 0.99x"),
                cl, lab)
      } else {
        sprintf(
          paste0("[UNUSUAL] '%s' = 1 exactly. A perfect %s %s, so this row yields no ",
                 "effect size and drops out of the pool. Verify the value - a reported ",
                 "1.00 is usually a rounded 0.99x%s"),
          cl, lab, why, remedy)
      })
    }
  }
  row_issues
  }

  # V41: the ICC's lower bound depends on k. An ICC is bounded below by -1/(k - 1)
  # rather than by -1, because with k measurements a negative correlation has to be
  # shared among the k - 1 others, so k = 3 cannot go below -0.5 and k = 6 cannot go
  # below -0.2. V11's .bounded_columns entry uses the loose -1 because that list holds
  # static scalar bounds and this one varies per row, so V41 is a separate check, in
  # the same way that V32 and V34 handle values inside the V11 range that are still
  # non-identified.
  #
  # It matters because the SE carries (1 + (k-1)rho), which shrinks as rho goes
  # negative: icc = -0.8 at k = 3 gives se = 0.0495 against 0.2144 for an ordinary
  # icc = 0.8, which is 18.8x the meta-analytic weight for an arithmetically
  # impossible value. k = 2 is unaffected, since -1/(k-1) is exactly -1 there, so the
  # common test-retest case is unchanged.
  #
  # The floor is the bound on a SINGLE-measurement ICC and must not be applied to an
  # average-measures one. For finite rho_k <= 1, the inverse Spearman-Brown map
  # rho_1 = rho_k / (k - (k-1)rho_k) stays above -1/(k-1), approaching that bound
  # as rho_k tends to -Inf. Applying the single-measures bound before conversion
  # would remove valid negative ANOVA estimates.
  icc_below_floor <- rep(FALSE, nrow(x))
  if ("icc" %in% colnames(x) && "n_measurements" %in% colnames(x)) {
    icc_v <- x[["icc"]]
    k_v   <- suppressWarnings(as.numeric(x[["n_measurements"]]))
    n_v   <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x[["n_sample"]]))
             else rep(NA_real_, nrow(x))
    # The bound depends on the ESTIMATOR (audit 2026-09-19 F6). -1/(k-1) is the
    # floor of the one-way and two-way CONSISTENCY estimators. The absolute-agreement
    # ICC(2,1) denominator also carries k(MSC - MSE)/n, which is negative when the
    # raters agree more than chance, so its finite-sample estimate can go below
    # -1/(k-1): the admissible floor is -1/(k - 1 - k/n), which needs n_sample and
    # tends to -1/(k-1) only as n grows. Ten subjects, three raters, ICC(2,1) = -0.55
    # (psych::ICC agrees) was deleted as impossible against -0.5. Without n_sample
    # the agreement floor is unknown and only V11's [-1, 1] applies.
    is_agreement <- !grepl("consistency", icc_type_eff, fixed = TRUE)
    floor_v <- ifelse(is_agreement,
                      ifelse(!is.na(n_v) & is.finite(n_v) & (k_v - 1 - k_v / n_v) > 0,
                             -1 / (k_v - 1 - k_v / n_v), -1),
                      -1 / (k_v - 1))
    floor_lab <- ifelse(is_agreement, "-1/(k-1-k/n)", "-1/(k-1)")
    icc_below_floor <- !is.na(icc_v) & !is.na(k_v) & is.finite(k_v) & k_v >= 2 &
      icc_v >= -1 & icc_v < floor_v &        # >= -1: below that is V11's job
      !icc_is_avg_col                        # average-measures: a different bound
    for (i in which(icc_below_floor)) {
      msg <- sprintf(
        "[INVALID] Impossible ICC for %g measurements: 'icc' = %g is below the lower bound %s = %g",
        k_v[i], icc_v[i], floor_lab[i], floor_v[i])
      if (correct_inputs) {
        x[["icc"]][i] <- NA_real_
        msg <- paste0(msg, ", set to missing")
      }
      row_issues[[i]] <- c(row_issues[[i]], msg)
    }
  }

  # An ICC exactly at -1/(k - 1) (audit 2026-11-02b, E-09): inside every bound V41 reads
  # (strict, the bound being attainable), but 1 + (k - 1) ICC is 0 there, so the
  # closed-form standard error is 0, which es_from_icc() refuses, and Fisher's
  # transformation is undefined. The row left the pool with V25's "mathematically
  # possible" alone. It is named after the CI checks (.v_icc_floor_check() below), with
  # what the route does with the row; V25 does not describe it.
  icc_at_floor <- rep(FALSE, n)
  if ("icc" %in% colnames(x) && "n_measurements" %in% colnames(x)) {
    iv_f <- suppressWarnings(as.numeric(x[["icc"]]))
    icc_at_floor <- is.finite(iv_f) & is.finite(icc_k_col) & icc_k_col >= 2 &
      !icc_is_avg_col & abs(iv_f + 1 / (icc_k_col - 1)) <= 1e-12
    icc_at_floor[is.na(icc_at_floor)] <- FALSE
  }
  if (!icc_measure_ok) icc_at_floor <- rep(FALSE, n)

  # V25: negative alpha/icc kept, warn only. Scoped to the runs that read the coefficient
  # (E-01): alpha under "alpha" (and "sem", whose sd_alpha route reads it), the ICC under
  # an ICC run, like V31.
  #
  # Under measure = "sem" (audit 2026-11-06, nD-11) a negative coefficient on a row that
  # gives the SEM routes a scale SD is told what the route does: SD x sqrt(1 - rho) needs
  # rho in [0, 1), so the sd_alpha / sd_icc route gives no SEM, and the row left the pool
  # with nothing said for an ICC (V25's ICC branch is an ICC run's) and "mathematically
  # possible" for alpha. V40 says the same of a coefficient of 1.
  sem25 <- identical(measure, "sem")
  sd25 <- if ("scale_sd" %in% colnames(x)) suppressWarnings(as.numeric(x[["scale_sd"]])) else rep(NA_real_, n)
  sel25 <- NULL
  for (rel in list(c("cronbach_alpha", "alpha", "alpha"), c("icc", "ICC", "icc"))) {
    if (!rel[1] %in% colnames(x)) next
    if (identical(rel[1], "icc") && !icc_measure_ok && !sem25) next
    if (identical(rel[1], "cronbach_alpha") &&
        !(is.null(measure) || !nzchar(measure) || measure %in% c("alpha", "sem"))) next
    # (a finite value only: -Inf is no coefficient, named by the check of non-finite inputs, and
    # "Mathematically possible" contradicted it under correct_inputs = FALSE, QH18 of the broad
    # audit of 59f8bb0, hX-05)
    neg <- which(is.finite(x[[rel[1]]]) & x[[rel[1]]] < 0)
    # An ICC below -1/(k-1) is not mathematically possible, so V25 must not describe
    # it as such; emitting both would put two contradictory flags on one row. V41 has
    # already reported it. An ICC at the bound has its own message.
    if (identical(rel[1], "icc")) neg <- neg[!icc_below_floor[neg] & !icc_at_floor[neg]]
    sem_neg <- if (sem25) neg[is.finite(sd25[neg]) & sd25[neg] > 0] else integer(0)
    # under "sem" the ICC is read only by the sd_icc route, which needs the scale SD
    if (identical(rel[1], "icc") && sem25) neg <- sem_neg
    if (length(sem_neg) && is.null(sel25)) {
      sel25 <- tryCatch(.sem_selected_route(x, sem_to_es = sem_to_es, sem_df = sem_df)$route,
                        error = function(e) rep("unknown", n))
    }
    for (i in neg) {
      row_issues[[i]] <- c(row_issues[[i]], if (i %in% sem_neg) {
        sprintf(paste0("[UNUSUAL] Negative %s: '%s' = %g. SD x sqrt(1 - %s) needs a reliability ",
                       "between 0 and 1, so the sd_%s route gives no SEM for this row%s. Verify ",
                       "the value against the primary report - a negative coefficient indicates ",
                       "serious measurement problems or an extraction error"),
                rel[2], rel[1], x[[rel[1]]][i], rel[2], rel[3],
                if (is.na(sel25[i])) " and it drops out of the pool" else "")
      } else {
        sprintf("[UNUSUAL] Negative %s: '%s' = %g. Mathematically possible but indicates serious measurement problems or an extraction error - verify against the primary report",
                rel[2], rel[1], x[[rel[1]]][i])
      })
    }
  }
  # The same for a reliability entered as a user value and pooled on the raw scale (hG-09,
  # see .user_rel()). Omega is never negative (its user range is [0, 1], above). A value below
  # the lower bound of its measure is named by the check of the range above, and "Mathematically
  # possible" would contradict it (V41's rule for the native column; under correct_inputs = TRUE
  # that value is already set to missing): it gets no note here (gC-04).
  for (rel in list(c("alpha", "alpha"), c("icc", "ICC"))) {
    ur25 <- .user_rel(rel[1])
    if (!any(ur25)) next
    uv25 <- suppressWarnings(as.numeric(x$user_es_crude))
    ub25 <- .utype_eff("user_es_original_measure_crude", "crude")$blank
    for (i in setdiff(which(ur25 & is.finite(uv25) & uv25 < 0), .u_dom_bad$crude)) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] Negative %s: 'user_es_crude' = %g (%s). Mathematically possible but ",
        "indicates serious measurement problems or an extraction error - verify against the ",
        "primary report"), rel[2], uv25[i],
        if (ub25[i]) sprintf("no type entered, read as '%s', the measure requested", rel[1]) else
          sprintf("entered as '%s'", rel[1])))
    }
  }

  # V49: an icc_type label the package could not read. convert_df() hands the raw
  # cells in (the column itself has already been normalised, the unknown ones to NA),
  # so the user is told which value was ignored instead of having it silently read as
  # single-measures agreement. [UNUSUAL] because the estimate is wrong for it if it
  # was an average-measures ICC (no Spearman-Brown step-down: up to 1.9 log units)
  # and the V31 note is wrong for it if it was a consistency ICC. No "; " inside the
  # message, and the leading quoted 'icc_type' routes it to the crude scope.
  #
  # A label naming a correlation ('Pearson', 'r test-retest') gets its own message
  # (audit 2026-09-27): coding a test-retest r as an ICC keeps the number (at k = 2 the
  # two variances coincide) but gives it the agreement note V31 and hides it from V43,
  # when the r is a different estimand that ignores systematic change between the two
  # occasions and belongs in its own pool.
  #
  # Scoped by icc_read_ok (E-20 / D-12): the sd_icc route of measure = "sem" reads the
  # type too, and an unread average-measures label there gave an SEM 37% too small with
  # no signal. The raw cell goes through .group_label(), as V61's does, so a '; ' inside
  # it cannot split the message (E-03). A label naming the two-way model and not the
  # definition (D-02) is told what is missing rather than called unrecognised alone.
  if (!is.null(icc_type_unrecognised) && "icc" %in% colnames(x) && icc_read_ok) {
    # a row whose ICC was set to missing just above for a label that disagrees with
    # n_measurements still has its label named (mD-08)
    for (i in which(icc_type_unrecognised$flag & (!is.na(x[["icc"]]) | icc_k_clash))) {
      raw49 <- icc_type_unrecognised$raw[i]
      # accents folded first, so the French 'correlation' (accented) is read too
      raw49_f <- chartr(.icc_accented, "aaaaeeeeiiiooouuuucn", tolower(raw49))
      is_cor <- grepl("pearson|spearman|kendall|correlation|\\br\\b|\\brho\\b", raw49_f,
                      perl = TRUE)
      is_model <- !is_cor && isTRUE(.icc_type_model_only(raw49))
      # a two-way model named with average measures and no definition is read (nC-01 of the
      # audit of 2026-11-06, Q4): agreement_average, stepped down, so the opening says what
      # is done with it (P1 and P3 handoffs); the sentence on the missing definition stays
      res49 <- if (is_model) .icc_type_resolve(raw49) else NA_character_
      is_read <- is_model && !is.na(res49)
      # The definition taken (decided by the maintainer, 2026-11-07, Q1, mC-04): consistency
      # for a two-way mixed model with average measures, the definition Shrout and Fleiss's
      # case 3 and the usual software defaults compute under that model; absolute agreement,
      # the package default, for a two-way random one. Read from the resolved level.
      cons49 <- is_read && grepl("consistency", res49, fixed = TRUE)
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        if (is_read) paste0(
          "[UNUSUAL] Incomplete 'icc_type' value '", .group_label(raw49),
          if (cons49) "' - it is read as a consistency ICC (the definition usually computed under a two-way mixed model) of " else
            "' - it is read as an absolute-agreement ICC (the default definition) of ",
          if (.icc_is_average(res49)) "average measures. " else "a single measurement. ") else paste0(
          "[UNUSUAL] Unrecognised 'icc_type' value '", .group_label(raw49),
          "' - it is treated as the default single-measures agreement ICC. "),
        if (is_cor) paste0(
          "It names a correlation, not an ICC type: a test-retest correlation does not ",
          "count systematic change between occasions as error, so it is a different ",
          "estimand. Enter it as 'pearson_r' (or 'spearman_r') and analyse it with ",
          "measure = 'r' or 'z', in a pool of its own") else if (is_model) paste0(
          "It names the model (two-way random or two-way mixed effects) but not the ",
          "definition, and both definitions can be computed under both models: add ",
          "'absolute agreement' or 'consistency' (for example 'two-way mixed effects, ",
          "consistency'), ",
          if (cons49) "so that an agreement ICC is not read as a consistency one" else
            "so that a consistency ICC is not given the agreement SE note") else paste0(
          "Use 'agreement' / 'consistency', ICC(2,1) / ICC(3,1), ICC(2,k) / ICC(3,k), ",
          "ICC(A,1) / ICC(C,1) / ICC(A,k) / ICC(C,k), or psych::ICC()'s row labels, so ",
          "that an average-measures ICC is stepped down and a consistency ICC is not ",
          "given the agreement SE note")))
    }
  }

  # V61: the twin of V49 for the other label columns (lot 3, 2026-09-28). convert_df()
  # normalises alpha_type, omega_type, omega_matrix, omega_estimator, sem_basis and
  # scale_metric with warn = FALSE, so an unreadable cell -- a typo ('hierarchcal',
  # 'polychorc', 'ordinl', 'bifactr') or a level the package does not know -- became
  # "unspecified" in silence and left the check that reads the column: V38/V39/V45/V54
  # count only known levels, V59 refuses an SEM only from a KNOWN latent or non-score
  # coefficient, E9 only a known basis, V44 needs the metric. The raw cells arrive in
  # label_unrecognised (read before normalisation); a cell saying the value was not
  # reported is a blank, not unreadable, and is not named. [UNUSUAL] like V49, scoped to
  # the measures whose checks read the column, only on rows that carry the coefficient.
  # The leading quoted column name routes the message to the crude scope; no "; ".
  #
  # The measures that the routes reading a within-group d or g of the study can produce
  # (their two messages, here and below, are scoped to them)
  pd_measures <- c("d", "g", "dw", "gw", "r", "z", "or", "logor")
  pd_measure_ok <- is.null(measure) || !nzchar(measure) || measure %in% pd_measures
  # the measures the routes of a d or g of the changes give (.change_t_measures(), with "or")
  cd_measures <- c("d", "g", "md", "r", "z", "or", "logor")
  cd_measure_ok <- is.null(measure) || !nzchar(measure) || measure %in% cd_measures
  if (!is.null(label_unrecognised) && length(label_unrecognised)) {
    num61 <- function(nm) {
      if (nm %in% colnames(x)) !is.na(suppressWarnings(as.numeric(x[[nm]]))) else rep(FALSE, n)
    }
    in61 <- function(ms) is.null(measure) || !nzchar(measure) || measure %in% ms
    spec61 <- list(
      alpha_type = list(ok = in61(c("alpha", "sem")), rows = num61("cronbach_alpha"),
        read = "unspecified",
        why = paste0("so the check for a meta-analysis mixing alpha types does not count it ",
                     "and, in an SEM analysis, an ordinal alpha under this label would not be refused"),
        use = "'covariance', 'correlation', 'polychoric' or 'observed' (see ?es_from_cronbach_alpha)"),
      omega_type = list(ok = in61(c("omega", "sem")), rows = num61("omega"),
        read = "unspecified",
        why = paste0("so the check for a meta-analysis mixing omega types does not count it ",
                     "and, in an SEM analysis, an omega_h or omega_HS under this label would not ",
                     "be refused"),
        use = "'total', 'hierarchical', 'asymptotic', 'subscale' or 'hierarchical_subscale' (see ?es_from_omega)"),
      omega_matrix = list(ok = in61(c("omega", "sem")), rows = num61("omega"),
        read = "unspecified",
        why = paste0("so the check for a meta-analysis mixing omega matrices does not count ",
                     "it and, in an SEM analysis, a polychoric omega under this label would not be ",
                     "refused"),
        use = "'pearson', 'polychoric' or 'categorical' (see ?es_from_omega)"),
      omega_estimator = list(ok = in61("omega"), rows = num61("omega"),
        read = "unspecified",
        why = "so the check for a meta-analysis mixing omega estimators does not count it",
        use = paste0("'cfa_bifactor', 'cfa_1factor', 'cfa_correlated', 'cfa_higher_order', ",
                     "'efa_schmid_leiman', 'first_pc' or 'first_pf' (see ?es_from_omega)")),
      sem_basis = list(ok = in61("sem"), rows = num61("sem") | num61("sdc"),
        read = "unspecified",
        why = paste0("so the check for a meta-analysis mixing SEM bases does not count it ",
                     "and, under ",
                     "sem_df = 'nk', its degrees of freedom use n_measurements"),
        use = "'test_retest' or 'internal_consistency' (see ?es_from_sem)"),
      scale_metric = list(ok = in61(c("alpha", "omega", "sem")), rows = num61("scale_mean"),
        read = "unspecified",
        why = paste0("so the floor-effect check cannot place 'scale_mean' on the item ",
                     "scale and skips this row"),
        use = "'sum' (the default), 'item_mean' or '0-100'"),
      # The standardizer of a within-group d or g reported by the study. It has no
      # "unspecified" level and no default: an unreadable label leaves the row without an
      # estimate from those columns, like a blank (`reads` replaces the "it is read as"
      # clause of the other columns).
      paired_d_type = list(ok = in61(pd_measures),
        rows = num61("paired_d_exp") | num61("paired_d_nexp") |
          num61("paired_g_exp") | num61("paired_g_nexp"),
        reads = "it is read as a blank, ",
        why = "so the within-group d or g of this row gives no effect size",
        use = paste0("'change_score' (standardized by the SD of the change, d_z) or ",
                     "'raw_score' (by an SD of the raw scores: baseline, follow-up, ",
                     "average or pooled SD, or d_rm), see ?es_from_paired_d_single_group")),
      # The standardizer of a d or g comparing the changes of two groups, with the labels and
      # the rule of paired_d_type (2026-12-01)
      cohen_d_change_type = list(ok = in61(cd_measures),
        rows = num61("cohen_d_change") | num61("hedges_g_change"),
        reads = "it is read as a blank, ",
        why = "so the d or g of the changes of this row gives no effect size",
        use = paste0("'change_score' (standardized by the SD of the change) or 'raw_score' ",
                     "(by an SD of the raw scores: baseline, follow-up, average or pooled SD, ",
                     "or d_rm), see ?es_from_cohen_d_change")))
    for (nm in intersect(names(spec61), names(label_unrecognised))) {
      sp <- spec61[[nm]]
      lu <- label_unrecognised[[nm]]
      if (!isTRUE(sp$ok) || length(lu$flag) != n) next
      for (i in which(lu$flag & sp$rows)) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[UNUSUAL] Unrecognised '", nm, "' value '", .group_label(lu$raw[i]), "' - ",
          if (is.null(sp$reads)) paste0("it is read as '", sp$read, "', ") else sp$reads,
          sp$why, ". Use ", sp$use))
      }
    }
  }

  # A within-group d or g reported by the study with no statement of its standardizer.
  # The four routes that read 'paired_d_exp' / 'paired_g_exp' (and the '_nexp' twins)
  # have no default for 'paired_d_type': the SD of the change and an SD of the raw
  # scores give values that differ by 1 / sqrt(2 (1 - r)), 37% at r = 0.8, and nothing
  # in the number says which was used. The row therefore gets no estimate from those
  # columns, and this says why (no silent drop). An unreadable label has been named
  # just above and is not named twice. [INFO]: nothing is wrong with the value. Scoped
  # to the measures those routes can produce; the leading quoted 'paired_d_type' routes
  # the message to the crude scope; no "; " inside.
  if (pd_measure_ok && "paired_d_type" %in% colnames(x)) {
    pd_cols <- intersect(c("paired_d_exp", "paired_d_nexp", "paired_g_exp", "paired_g_nexp"),
                         colnames(x))
    pd_unread <- if (!is.null(label_unrecognised$paired_d_type) &&
                     length(label_unrecognised$paired_d_type$flag) == n) {
      label_unrecognised$paired_d_type$flag %in% TRUE
    } else rep(FALSE, n)
    pd_type_na <- is.na(x[["paired_d_type"]])
    for (i in which(pd_type_na & !pd_unread)) {
      have <- pd_cols[vapply(pd_cols, function(cc) !is.na(x[[cc]][i]), logical(1))]
      if (!length(have)) next
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'paired_d_type' is missing: ", paste0("'", have, "'", collapse = " and "),
        if (length(have) > 1L) " give" else " gives", " no effect size until this column ",
        "says how the reported value was standardized, 'change_score' (by the SD of the ",
        "change, d_z) or 'raw_score' (by an SD of the raw scores: baseline, follow-up, ",
        "average or pooled SD, or d_rm). The two differ by 37% at a pre-post correlation ",
        "of 0.8, so no default is assumed"))
    }
  }

  # The same for a d or g comparing the changes of two groups without cohen_d_change_type
  # (R/es_from_CHANGE_D.R, 2026-12-01): no default, so no estimate from those columns, and this
  # says why. An unreadable label is named above (V61) and not twice. Scoped to the measures the
  # two routes give; the leading quoted column routes the message to the crude scope.
  if (cd_measure_ok && "cohen_d_change_type" %in% colnames(x)) {
    cd_cols <- intersect(c("cohen_d_change", "hedges_g_change"), colnames(x))
    cd_unread <- if (!is.null(label_unrecognised$cohen_d_change_type) &&
                     length(label_unrecognised$cohen_d_change_type$flag) == n) {
      label_unrecognised$cohen_d_change_type$flag %in% TRUE
    } else rep(FALSE, n)
    cd_type_na <- is.na(x[["cohen_d_change_type"]])
    for (i in which(cd_type_na & !cd_unread)) {
      have <- cd_cols[vapply(cd_cols, function(cc) !is.na(x[[cc]][i]), logical(1))]
      if (!length(have)) next
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'cohen_d_change_type' is missing: ", paste0("'", have, "'", collapse = " and "),
        if (length(have) > 1L) " give" else " gives", " no effect size until this column ",
        "says how the reported value was standardized, 'change_score' (by the SD of the ",
        "change) or 'raw_score' (by an SD of the raw scores: baseline, follow-up, average or ",
        "pooled SD, or d_rm). The two differ by 37% at a pre-post correlation of 0.8, so no ",
        "default is assumed"))
    }
  }

  # A between-group SMD entered under a within-group measure. Under dw / gw / mdw only
  # the user-input route and the single-group routes are read: a 'cohen_d' or a
  # 'hedges_g' was ignored without a word, although a reviewer who holds a within-group
  # d or g of the study and finds no other column for it puts it there. Those columns
  # hold the SMD between two groups (and their route needs both group sizes). The note
  # names the columns that do read a within-group d or g. [INFO]: nothing is computed
  # from the value, and nothing can be said about it. Crude scope (leading quoted
  # column); no "; " inside.
  if (!is.null(measure) && measure %in% c("dw", "gw", "mdw")) {
    for (cc in intersect(c("cohen_d", "hedges_g"), colnames(x))) {
      v_cc <- suppressWarnings(as.numeric(x[[cc]]))
      pd_col <- if (identical(cc, "cohen_d")) "paired_d_exp" else "paired_g_exp"
      for (i in which(!is.na(v_cc))) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[INFO] '", cc, "' is not read under a within-group measure: it holds the ",
          "standardized mean difference between two groups. A within-group ",
          if (identical(cc, "cohen_d")) "Cohen's d" else "Hedges' g",
          " reported by the study goes in '", pd_col, "', with 'paired_d_type' saying ",
          "how it was standardized",
          if (identical(measure, "mdw")) " (it gives a within-group SMD under 'dw' or 'gw', not a mean difference)" else ""))
      }
    }
  }

  # V31: agreement-type ICC rows use a one-way variance approximation that assumes
  # negligible between-rater variance, so the SE is anti-conservative when raters
  # differ systematically. Informational and always active, like V18 and V21. An
  # icc_type of NA, or an absent column, resolves to the package default "agreement".
  #
  # Scoped to measure = "icc". The note is about the ICC SE, so it does not belong on
  # an alpha or omega run, and a COSMIN-style extraction sheet holding alpha, omega
  # and ICC columns side by side (one sheet, several properties, one pool per
  # property) would otherwise carry it into every run. Tier-1 checks are keyed on
  # which columns exist rather than on the requested measure, so the measure test has
  # to be explicit here, as it already is for V26. A NULL or empty measure leaves
  # direct callers unaffected.
  #
  # The average-measures messages run under icc_read_ok, since the sd_icc route of
  # measure = "sem" steps the ICC down too (E-20); V31 itself, an ICC-pool note, keeps
  # icc_measure_ok and runs after the CI checks (.v31_check() below).
  dropped_avg <- rep(FALSE, n)
  if ("icc" %in% colnames(x) && icc_read_ok) {
    # icc_measure_ok, icc_type_eff, icc_k_col and icc_is_avg_col are computed once
    # above V40, which needs them too. Average-measures ICC is resolved first: whether
    # such a row survives at all decides whether the V31 SE note below is worth
    # emitting.
    k_col    <- icc_k_col
    icc_v    <- x[["icc"]]
    is_avg   <- icc_is_avg_col
    can_step <- is_avg & is.finite(k_col) & k_col >= 2 &
      is.finite(icc_v) & icc_v <= 1
    dropped  <- is_avg & !can_step        # es_from_icc() sets these to NA
    dropped_avg <- dropped

    for (i in which(can_step)) {
      rho1 <- .icc_step_down(icc_v[i], k_col[i])
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] Average-measures 'icc' (", round(icc_v[i], 4), ", k = ", k_col[i],
        if (isTRUE(icc_k_filled[i])) ", read from the 'icc_type' label" else "",
        ") stepped down to the single-measurement ICC ", round(rho1, 4),
        " with Spearman-Brown, so it is on the same scale as the rest of the pool"))
    }
    # a row whose label and n_measurements disagree has its own message above, and one
    # whose n_measurements is given is dropped for its ICC above 1, which V11 names (audit
    # 2026-11-07, mD-12: under correct_inputs = FALSE it was told it needs n_measurements)
    for (i in which(dropped & !icc_k_clash & !(is.finite(k_col) & k_col >= 2))) {
      # No "; " anywhere in this message: .flag_es_quality() splits the merged flag
      # string on that sequence, and a fragment carrying no quoted column name
      # matches every scope, so it would land in BOTH crude and adjusted (the V23
      # defect). The leading quoted 'n_measurements' is what routes this one.
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INVALID] Average-measures ICC needs 'n_measurements' to be stepped down ",
        "to a single-measurement ICC (Spearman-Brown) - set to NA rather than pooled ",
        "as if it were single-measures"))
    }
  }

  .v31_check <- function(row_issues) {
    if (!("icc" %in% colnames(x) && icc_measure_ok)) return(row_issues)
    icc_v <- suppressWarnings(as.numeric(x[["icc"]]))
    dropped <- dropped_avg
    # V31. Use .icc_is_agreement() rather than == "agreement": an ICC(2,k) row is
    # stepped down to single-measures and then computed with the same one-way
    # agreement SE, so it needs the same note. Rows dropped just above are excluded,
    # since there is no SE there to be anti-conservative about and the [INVALID] is
    # the only actionable message.
    #
    # Severity is [INFO], and the exact opening string "[INFO] ICC agreement-type SE"
    # is pinned by tests_save/checked/test-flags.R. The note is advisory because
    # icc_agreement_se defaults to "compute": the row keeps its computed SE and stays
    # in the pool unless the user opts into "drop". The coverage behind the note is the
    # shipped aggregate of study 10a (k = 2, ICC 0.80): 0.825 at n = 20 falling to 0.142
    # at n = 1000 with the rater share at half the non-subject variance, and 0.929 to
    # 0.419 at a fifth, the share test-retest data show (0 to 0.24 of it on the RCADS);
    # the note used to quote 0.82 / 0.32 / 0.14, from a run that is not in the aggregates.
    # No transformation fixes it: the Bonett, Fisher and COSMIN z variances lose coverage
    # alike on agreement data (audit 2026-09-27, script 24; simulation study 10c).
    #
    # Only on the rows whose standard error comes from that closed form (audit
    # 2026-11-02b, E-19), read from the route on the cleaned columns as V44 reads alpha:
    # a row weighted by the study's own SE or interval told to "supply the study's own
    # 'icc_se'" was being told to do what it had done. Under icc_agreement_se = 'drop'
    # the row has no standard error at all and is left out of the pool, which the note
    # says rather than advising 'drop'.
    rs <- .rel_src("icc")
    closed <- if (!is.null(rs)) rs$src %in% "closed_form" else rep(TRUE, n)
    agr <- which(!is.na(icc_v) & .icc_is_agreement(icc_type_eff) & !dropped & closed)
    drop31 <- identical(as.character(icc_agreement_se), "drop")
    for (i in agr) {
      row_issues[[i]] <- c(row_issues[[i]], if (drop31) {
        "[INFO] ICC agreement-type SE assumes negligible between-rater variance and can be anti-conservative when raters differ systematically, increasingly so at larger n. As icc_agreement_se = 'drop' asks, this row is given no standard error and is left out of the pool: supply the study's own 'icc_se' or 'icc_ci_lo'/'icc_ci_up' to keep it (see ?es_from_icc)"
      } else {
        "[INFO] ICC agreement-type SE assumes negligible between-rater variance and can be anti-conservative when raters differ systematically, increasingly so at larger n. No scale and no (n, k) variance corrects this, the Fisher transformation included. Supply the study's own 'icc_se' or 'icc_ci_lo'/'icc_ci_up', or set icc_agreement_se = 'drop' to leave such rows out of the pool (see ?es_from_icc)"
      })
    }
    row_issues
  }

  # The ICC at -1/(k - 1) (E-09, flagged above): what the route does with the row, read
  # from es_from_icc() on the cleaned columns. A study-reported SE or interval keeps it in
  # the pool on the Bonett and raw scales.
  .v_icc_floor_check <- function(row_issues) {
    if (!any(icc_at_floor)) return(row_issues)
    rs <- .rel_src("icc")
    iv <- suppressWarnings(as.numeric(x[["icc"]]))
    fisher_f <- identical(as.character(icc_to_es), "fisher_tf")
    for (i in which(icc_at_floor & !is.na(iv))) {
      kept <- !is.null(rs) && !is.na(rs$es[i]) && rs$src[i] %in% c("reported_se", "reported_ci")
      head <- sprintf(paste0("[UNUSUAL] 'icc' = %g is at the lower bound -1/(k-1) = %g for %g ",
                             "measurements, where 1 + (k - 1) ICC is 0. "),
                      iv[i], -1 / (icc_k_col[i] - 1), icc_k_col[i])
      row_issues[[i]] <- c(row_issues[[i]], paste0(head, if (fisher_f) {
        paste0("Fisher's transformation is undefined there, so this row yields no effect ",
               "size and drops out of the pool. Verify the value against the primary report")
      } else if (kept) {
        paste0("The closed-form standard error is zero there, and the row is pooled with ",
               "the standard error the study reports. Verify the value against the primary report")
      } else {
        paste0("The closed-form standard error is zero there, so this row has no weight and ",
               "drops out of the pool unless the study reports 'icc_se' or a confidence ",
               "interval. Verify the value against the primary report")
      }))
    }
    row_issues
  }

  # Check CI consistency
  for (tri in .ci_triplets()) {
    if (!all(c(tri$val, tri$lo, tri$up) %in% colnames(x))) next
    val <- x[[tri$val]]; lo <- x[[tri$lo]]; up <- x[[tri$up]]

    # V2: Inverted CI (lo > up) -- rounding-aware: only flag when the inversion
    # exceeds the combined rounding error of the two bounds (mirrors V4/V28), so a
    # borderline pair like lo = 0.15, up = 0.14 reported at different precisions is
    # preserved rather than destroyed.
    # One precision for the whole triplet (see .triplet_precision): pricing each
    # bound from its own stored decimals turns a printed 0.90 into 1 dp and inflates
    # the pad tenfold, which is what let [0.90, 0.86] through while the identical
    # inversion at [0.91, 0.87] was caught. The predicate is shared with pool_arms()
    # (.ci_inverted_beyond_rounding(), aE-01), so the two cannot read an interval apart.
    inverted <- which(.ci_inverted_beyond_rounding(val, lo, up))
    if (length(inverted) > 0) {
      if (correct_inputs) {
        x[[tri$val]][inverted] <- NA_real_
        x[[tri$lo]][inverted] <- NA_real_
        x[[tri$up]][inverted] <- NA_real_
        for (i in inverted) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Inverted CI for '%s' (lo > up) set to missing", tri$val))
        }
      } else {
        for (i in inverted) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Inverted CI for '%s': lo = %g > up = %g",
                    tri$val, lo[i], up[i]))
        }
      }
    }

    # V63: a zero-width interval (lo == up, 2026-10-09). The standard error a route reads
    # from it is 0, an infinite inverse-variance weight. The routes refuse that SE
    # (.positive_or_na(), and the user routes since the 2026-10-07 audit), which keeps the
    # row out of the pool but said nothing: the Tier-2 "SE is zero" check only sees an SE
    # a route returns, and once the user routes stopped returning this one the row lost
    # its only flag (d = 1.37 [1.37, 1.37] in the validation-set supplement). Named here,
    # before any effect size exists. Only the interval is set to missing: it does not
    # contradict the estimate, which another dispersion (a reported SE, a p-value) or, on
    # the keep_val triplets, the interval-free SE can still carry. Exact equality, as in
    # the route guards, so the flag and the refusal agree on every row.
    lo <- x[[tri$lo]]; up <- x[[tri$up]]
    zero_w <- which(is.finite(lo) & is.finite(up) & lo == up)
    if (length(zero_w) > 0) {
      keep_val <- isTRUE(tri$keep_val)
      for (i in zero_w) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[INVALID] Zero-width CI for '%s': lower = upper = %g implies SE = 0 (infinite precision)%s",
          tri$val, lo[i],
          if (!correct_inputs) "" else if (keep_val) paste0(
            ", so the interval is set to missing and the coefficient kept, since its ",
            "standard error does not have to come from the interval") else ", set to missing"))
      }
      if (correct_inputs) {
        x[[tri$lo]][zero_w] <- NA_real_
        x[[tri$up]][zero_w] <- NA_real_
      }
    }

    # V3: value outside its CI, re-read after the V2 and V63 cleanups, and rounding-aware. The
    # point value and the CI bounds may be reported to different decimal precisions,
    # so a value that merely rounds to a bound must not be destroyed: md = 0.1 at 1 dp
    # and lo = 0.15 at 2 dp are both consistent with a true md in [0.145, 0.155). Flag
    # the row, and NA it under correct_inputs, only when the value lies outside by
    # more than the combined rounding error of the value and the offending bound.
    val <- x[[tri$val]]; lo <- x[[tri$lo]]; up <- x[[tri$up]]
    # Same one-precision-per-triplet rule as V2 above: half a unit in the last place
    # for the value plus half a unit for the offending bound, both priced at the
    # triplet's precision. The predicate is shared with pool_arms()
    # (.ci_value_outside_beyond_rounding(), aE-01).
    cand <- which(.ci_value_outside_beyond_rounding(val, lo, up))
    # An NNT interval with bounds of opposite signs is Altman's disjoint interval
    # (NNTB up to infinity to NNTH lo): it holds the values OUTSIDE its bounds, so the
    # estimate is checked on the risk-difference scale, where the interval is ordinary
    # (audit 2026-10-07).
    if (identical(tri$scale, "user") && length(cand) > 0) {
      mcol <- if (grepl("crude$", tri$val)) "user_es_original_measure_crude" else
        "user_es_original_measure_adj"
      if (mcol %in% colnames(x)) {
        is_nnt3 <- .utype(mcol) %in% "nnt"
        dis_ok <- vapply(cand, function(i) {
          is_nnt3[i] && lo[i] < 0 && up[i] > 0 && val[i] != 0 &&
            1 / val[i] >= min(1 / lo[i], 1 / up[i]) && 1 / val[i] <= max(1 / lo[i], 1 / up[i])
        }, logical(1))
        cand <- cand[!dis_ok]
      }
    }
    outside <- cand
    if (length(outside) > 0) {
      if (correct_inputs) {
        # keep_val triplets (see .ci_triplets): refuse the interval, keep the
        # coefficient, which has an interval-free SE to fall back on.
        keep_val <- isTRUE(tri$keep_val)
        if (!keep_val) x[[tri$val]][outside] <- NA_real_
        x[[tri$lo]][outside] <- NA_real_
        x[[tri$up]][outside] <- NA_real_
        for (i in outside) {
          row_issues[[i]] <- c(row_issues[[i]], if (keep_val) {
            sprintf(paste0("[INVALID] Value outside CI for '%s': the interval is set to ",
                           "missing and the coefficient kept, since its standard error ",
                           "does not have to come from the interval"), tri$val)
          } else {
            sprintf("[INVALID] Value outside CI for '%s' set to missing", tri$val)
          })
        }
      } else {
        for (i in outside) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Value outside CI for '%s': %g not in [%g, %g]",
                    tri$val, val[i], lo[i], up[i]))
        }
      }
    }
  }

  # V46 for the SEM (broad audit of 59f8bb0, hG-08, interface I-2). Under measure = "sem" a
  # row whose routes give a SEM but no standard error left the pool with an empty flag string,
  # where alpha, omega and the ICC have the note of V46: the standard error of a SEM rests on
  # its degrees of freedom, which do not exist without 'n_sample', at n_sample = 1, or under
  # sem_df = "nk" with a count k of 1. Read from the routes (.sem_selected_route(), the route
  # each row ends with): a row with a SEM input and no route is read again with the sample size
  # (and then the counts) made usable, and a row that then gets a route is named, with the
  # input that is missing. An n_sample that another check set to missing is left to it. A
  # reported interval the SEM and SDC routes do not read, replaced by the degrees of freedom,
  # is said too, as .closed46() says it for the reliability coefficients.
  .v46_sem_check <- function(row_issues) {
    if (!identical(.m_req, "sem")) return(row_issues)
    num <- function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
    route_of <- function(x2) tryCatch(.sem_selected_route(x2, sem_to_es = sem_to_es, sem_df = sem_df),
                                      error = function(e) NULL)
    sel <- route_of(x)
    if (is.null(sel)) return(row_issues)
    has_in <- is.finite(num("sem")) | is.finite(num("sdc")) | is.finite(num("sd_diff")) |
      (is.finite(num("loa_lo")) & is.finite(num("loa_up"))) |
      (is.finite(num("scale_sd")) & (is.finite(num("icc")) | is.finite(num("cronbach_alpha")) |
                                       is.finite(num("omega"))))
    cand <- has_in & is.na(sel$route)
    in_col <- function(rt, i) switch(rt, sem = "sem", sdc = "sdc",
                                     sd_diff = if (is.finite(num("sd_diff")[i])) "sd_diff" else "loa_lo",
                                     "scale_sd")
    remedy <- function(rt) switch(rt, sem = ", or 'sem_se' or 'sem_ci_lo' + 'sem_ci_up' from the study",
                                  sdc = ", or 'sdc_ci_lo' + 'sdc_ci_up' from the study", "")
    if (any(cand)) {
      nn <- num("n_sample")
      n_bad <- cand & (is.na(nn) | nn <= 1) & !(is.na(nn) & !is.na(.ns_in))
      x1 <- x
      x1$n_sample <- nn
      x1$n_sample[n_bad] <- 1000
      r1 <- route_of(x1)$route
      if (is.null(r1)) r1 <- rep(NA_character_, n)
      done <- n_bad & !is.na(r1)
      for (i in which(done)) {
        why <- if (is.na(nn[i])) "'n_sample' is missing" else
          sprintf("'n_sample' = %g leaves no degree of freedom", nn[i])
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[INFO] '%s' gives a SEM without a standard error: %s, and the standard error of a SEM ",
          "rests on its degrees of freedom, so the row has no weight and is dropped from the pool ",
          "by summary(). %s 'n_sample'%s"), in_col(r1[i], i), why,
          if (is.na(nn[i])) "Add" else "Check", remedy(r1[i])))
      }
      # a count of 1 under sem_df = "nk", with the sample size made usable as above
      if (identical(as.character(sem_df), "nk")) {
        for (kc in c("n_measurements", "n_items")) {
          if (!kc %in% colnames(x)) next
          kv <- num(kc)
          kb <- cand & !done & is.finite(kv) & kv < 2
          if (!any(kb)) next
          x2 <- x1
          x2[[kc]][kb] <- 2
          r2 <- route_of(x2)$route
          if (is.null(r2)) next
          for (i in which(kb & !is.na(r2))) {
            # a row that also lacks a usable n_sample (read with one above) is told both, since
            # each remedy alone leaves it without a standard error (second correction round of
            # the broad audit, gC-05)
            row_issues[[i]] <- c(row_issues[[i]], if (n_bad[i]) {
              sprintf(paste0(
                "[INFO] '%s' gives a SEM without a standard error: %s, and '%s' = %g leaves no ",
                "degree of freedom under sem_df = 'nk', (n - 1)(k - 1) = 0, so the row has no weight ",
                "and is dropped from the pool by summary(). %s 'n_sample', and check '%s' or use the ",
                "default sem_df = 'n'"),
                in_col(r2[i], i),
                if (is.na(nn[i])) "'n_sample' is missing" else
                  sprintf("'n_sample' = %g leaves no degree of freedom", nn[i]),
                kc, kv[i], if (is.na(nn[i])) "Add" else "Check", kc)
            } else {
              sprintf(paste0(
                "[INFO] '%s' gives a SEM without a standard error: '%s' = %g leaves no degree of ",
                "freedom under sem_df = 'nk', (n - 1)(k - 1) = 0, so the row has no weight and is ",
                "dropped from the pool by summary(). Check '%s', or use the default sem_df = 'n'"),
                in_col(r2[i], i), kc, kv[i], kc)
            })
          }
          done <- done | (kb & !is.na(r2))
        }
      }
    }
    # an interval the SEM or SDC route does not read, replaced by the degrees of freedom
    for (rt in c("sem", "sdc")) {
      lo <- num(paste0(rt, "_ci_lo")); up <- num(paste0(rt, "_ci_up")); v <- num(rt)
      for (i in which(sel$route %in% rt & sel$se_source %in% "df" & (!is.na(lo) | !is.na(up)))) {
        what <- if (is.na(lo[i]) || is.na(up[i])) "with one confidence bound only" else
          if (lo[i] == up[i]) "with a confidence interval that has zero width" else
          if (min(lo[i], up[i]) <= 0) "with a confidence interval whose lower bound is 0 or below" else
          if (v[i] < min(lo[i], up[i]) || v[i] > max(lo[i], up[i])) "with a confidence interval that does not contain the estimate" else
          "with a confidence interval that the route does not read"
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[INFO] '%s' reported %s, which gives no standard error: the reported interval is not ",
          "used, and the standard error comes from the degrees of freedom of 'n_sample', with ",
          "which the row is pooled"), rt, what))
      }
    }
    row_issues
  }

  # V40, V50, the ICC at its lower bound and V31, on the intervals V2, V63 and V3 have
  # just cleaned (defined above), and the SEM without a standard error (hG-08)
  row_issues <- .v40_check(row_issues)
  row_issues <- .v50_check(row_issues)
  row_issues <- .v_icc_floor_check(row_issues)
  row_issues <- .v31_check(row_issues)
  row_issues <- .v46_sem_check(row_issues)

  # The note on a user value entered with neither a usable standard error nor a usable
  # interval (Q6 of 2026-11-07) is no longer written here: convert_df() writes it from what
  # the user route did (attr(, "user_no_se"), .user_no_se_notes()), after the checks below
  # that clear the group sizes (audit 2026-11-07b, kB-01, kB-02, kM-02, interface I-1).

  # V63, continued: the other intervals a route reads a dispersion from, refused just as
  # silently. A plotted error bar is read as the mean of its two half-widths
  # (es_from_plot_means(), es_from_plot_ancova_means()), so equal ends are a zero SE or SD
  # whatever the plotted mean; the limits of agreement give the SD of the differences as
  # their width / 3.92 (es_from_sd_diff()), the quantity V10 checks when it is entered.
  zero_w_pairs <- list(
    list(lo = "plot_mean_se_lo_exp", up = "plot_mean_se_up_exp", of = "plot_mean_exp", bar = "SE"),
    list(lo = "plot_mean_se_lo_nexp", up = "plot_mean_se_up_nexp", of = "plot_mean_nexp", bar = "SE"),
    list(lo = "plot_mean_sd_lo_exp", up = "plot_mean_sd_up_exp", of = "plot_mean_exp", bar = "SD"),
    list(lo = "plot_mean_sd_lo_nexp", up = "plot_mean_sd_up_nexp", of = "plot_mean_nexp", bar = "SD"),
    list(lo = "plot_ancova_mean_se_lo_exp", up = "plot_ancova_mean_se_up_exp",
         of = "plot_ancova_mean_exp", bar = "SE"),
    list(lo = "plot_ancova_mean_se_lo_nexp", up = "plot_ancova_mean_se_up_nexp",
         of = "plot_ancova_mean_nexp", bar = "SE"),
    list(lo = "plot_ancova_mean_sd_lo_exp", up = "plot_ancova_mean_sd_up_exp",
         of = "plot_ancova_mean_exp", bar = "SD"),
    list(lo = "plot_ancova_mean_sd_lo_nexp", up = "plot_ancova_mean_sd_up_nexp",
         of = "plot_ancova_mean_nexp", bar = "SD"),
    list(lo = "loa_lo", up = "loa_up", of = NA_character_, bar = NA_character_))
  for (zp in zero_w_pairs) {
    if (!all(c(zp$lo, zp$up) %in% colnames(x))) next
    lo <- suppressWarnings(as.numeric(x[[zp$lo]])); up <- suppressWarnings(as.numeric(x[[zp$up]]))
    zero_w <- which(is.finite(lo) & is.finite(up) & lo == up)
    for (i in zero_w) {
      # The leading quoted column routes the message to its scope (.v_flag_matches_scope():
      # the plot_ancova_* bars are adjusted, the rest crude).
      row_issues[[i]] <- c(row_issues[[i]], paste0(if (is.na(zp$bar)) {
        sprintf(paste0("[INVALID] Zero-width limits of agreement: 'loa_lo' = 'loa_up' = %g, ",
                       "which implies an SD of the differences of 0"), lo[i])
      } else {
        sprintf("[INVALID] Zero-width %s bar for '%s': lower = upper = %g implies %s",
                zp$bar, zp$of, lo[i],
                if (zp$bar == "SE") "SE = 0 (infinite precision)" else "SD = 0")
      }, if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(zero_w) > 0) {
      x[[zp$lo]][zero_w] <- NA_real_
      x[[zp$up]][zero_w] <- NA_real_
    }
    # A plotted bar is read as the mean of the half-widths it gives (one end alone gives one), so
    # a bar given by one end equal to the plotted mean is a zero SD or SE too, and a bar whose
    # mean half-width is negative (ends inverted, or the one end on the wrong side of the mean)
    # gives none: the routes read both as missing, which nothing said (the maintainer's answer of
    # 2026-11-21 to point 2 of L2's handoff, second correction round of the broad audit). Same
    # severity and treatment as the zero-width bar above.
    if (is.na(zp$bar) || !zp$of %in% colnames(x)) next
    m <- suppressWarnings(as.numeric(x[[zp$of]]))
    # (the ends as entered, before the zero-width bars above were set to missing)
    hw_lo <- ifelse(is.finite(lo) & is.finite(m), m - lo, NA_real_)
    hw_up <- ifelse(is.finite(up) & is.finite(m), up - m, NA_real_)
    one <- xor(is.finite(hw_lo), is.finite(hw_up))
    # the reading of the routes and of pool_arms(), on the finite ends (.bar_half_width())
    hw <- .bar_half_width(m, ifelse(is.finite(hw_lo), lo, NA_real_), ifelse(is.finite(hw_up), up, NA_real_))
    zero_one <- setdiff(which(one & hw %in% 0), zero_w)
    inv <- setdiff(which(is.finite(hw) & hw < 0), zero_w)
    implied <- if (zp$bar == "SE") "SE = 0 (infinite precision)" else "SD = 0"
    for (i in zero_one) {
      e_col <- if (is.finite(hw_lo[i])) zp$lo else zp$up
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] Zero-width %s bar for '%s': the only end given, '%s' = %g, equals the plotted ",
        "mean, which implies %s%s"), zp$bar, zp$of, e_col, x[[e_col]][i], implied,
        if (correct_inputs) ", set to missing" else ""))
    }
    for (i in inv) {
      ends <- if (one[i]) {
        e_col <- if (is.finite(hw_lo[i])) zp$lo else zp$up
        sprintf("the only end given, '%s' = %g, lies on the wrong side of the plotted mean %g", e_col,
                x[[e_col]][i], m[i])
      } else {
        sprintf("'%s' = %g lies above '%s' = %g", zp$lo, lo[i], zp$up, up[i])
      }
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] Inverted %s bar for '%s': %s, a negative half-width, so the bar gives no %s%s"),
        zp$bar, zp$of, ends, zp$bar, if (correct_inputs) ", set to missing" else ""))
    }
    # Two ends given, one at the plotted mean and the other not (12 / 12 / 14, the base of a bar
    # of a histogram taken for the hidden lower end): the bar is read as the mean of a half-width
    # of 0 and of the half-width shown, half the spread the figure shows, and nothing said so. The
    # maintainer's answer fB-03 = oui of 2026-11-22: named, the bar kept as entered.
    both <- is.finite(hw_lo) & is.finite(hw_up)
    # Only where the rounding of the three printed values cannot give the pair: a symmetric bar of
    # half-width h printed to a unit u shows one end at the mean only when h is at most u, and then
    # the other half-width shown is below 2u (equal at a tie only). u is the finest unit of the three
    # values (the precision of values printed together, .print_pad(), half a unit each): without
    # this, 8% of correct bars printed to 1 or 2 decimals carried the message (SE bars narrower than
    # the printed unit).
    u_bar <- 2 * pmin(.print_pad(m), .print_pad(lo), .print_pad(up))
    shown <- pmax(hw_lo, hw_up)
    half0 <- setdiff(which(both & xor(hw_lo == 0, hw_up == 0) & is.finite(hw) & hw > 0 &
                             shown >= 2 * u_bar - 1e-9), c(zero_w, inv))
    for (i in half0) {
      at_lo <- hw_lo[i] == 0
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] '%s' = %g equals the plotted mean while '%s' = %g does not: if only the %s end ",
        "is shown, leave the %s end blank"),
        if (at_lo) zp$lo else zp$up, if (at_lo) lo[i] else up[i],
        if (at_lo) zp$up else zp$lo, if (at_lo) up[i] else lo[i],
        if (at_lo) "upper" else "lower", if (at_lo) "lower" else "upper"))
    }
    bad_bar <- c(zero_one, inv)
    if (correct_inputs && length(bad_bar) > 0) {
      x[[zp$lo]][bad_bar] <- NA_real_
      x[[zp$up]][bad_bar] <- NA_real_
    }
  }

  # V4: ci asymmetry, warn only (rounding); or/rr checked on log scale
  for (tri in .ci_triplets()) {
    if (!all(c(tri$val, tri$lo, tri$up) %in% colnames(x))) next
    if (isTRUE(tri$skip_asym)) next
    val <- x[[tri$val]]; lo <- x[[tri$lo]]; up <- x[[tri$up]]

    # finite members only (jC-09): under correct_inputs = FALSE a bound or an estimate of Inf
    # is kept beside its [INVALID] Non-finite input, and its half-widths (Inf - Inf) stopped
    # the whole convert_df() run on an internal error, naming neither the row nor the column
    has_all <- which(is.finite(val) & is.finite(lo) & is.finite(up) & lo <= up)
    if (length(has_all) == 0) next

    # For exp-scale CIs, convert to log scale before checking asymmetry
    if (identical(tri$scale, "exp")) {
      # Need all values > 0 for log transform
      has_all <- has_all[val[has_all] > 0 & lo[has_all] > 0 & up[has_all] > 0]
      if (length(has_all) == 0) next
      check_val <- log(val[has_all])
      check_lo <- log(lo[has_all])
      check_up <- log(up[has_all])
      log_transformed <- rep(TRUE, length(has_all))
    } else if (identical(tri$scale, "user")) {
      # User-entered data: detect scale from user_es_original_measure column.
      # Ratio types (OR, RR, HR, IRR) need log-transform; others are additive.
      measure_col <- if (grepl("crude$", tri$val)) {
        "user_es_original_measure_crude"
      } else {
        "user_es_original_measure_adj"
      }
      if (!measure_col %in% colnames(x)) next
      # A user value of a type whose own column is not checked (skip_asym above: alpha, omega,
      # ICC, SEM), its label blank read as the measure requested, is not checked either: the same
      # Bonett or exact interval of a Cronbach's alpha entered as a user value carried the note
      # that its column no longer carries (fF-02 of the verification of 2026-11-22, QH12)
      asym_skip_types <- .user_normalise_type(vapply(Filter(function(t) isTRUE(t$skip_asym),
                                                            .ci_triplets()), function(t) t$val, ""))$type
      ut_nt <- .user_normalise_type(x[[measure_col]])
      ut_eff <- ifelse(ut_nt$blank, .m_req, ut_nt$type)
      has_all <- has_all[!(ut_eff[has_all] %in% asym_skip_types[!is.na(asym_skip_types)])]
      if (length(has_all) == 0) next
      ratio_types <- c("or", "rr", "hr", "irr")
      is_ratio <- .utype(measure_col) %in% ratio_types
      # an NNT interval is the inverse of an RD interval (Altman 1998): symmetric on the
      # RD scale, asymmetric by construction on the NNT scale, so it is checked as 1/x
      is_nnt <- .utype(measure_col) %in% "nnt"

      ratio_idx <- has_all[is_ratio[has_all]]
      nnt_idx <- has_all[is_nnt[has_all]]
      additive_idx <- has_all[!is_ratio[has_all] & !is_nnt[has_all]]

      if (length(ratio_idx) > 0) {
        ratio_idx <- ratio_idx[val[ratio_idx] > 0 & lo[ratio_idx] > 0 & up[ratio_idx] > 0]
      }
      if (length(nnt_idx) > 0) {
        # opposite signs included: Altman's disjoint interval is ordinary on the RD scale
        nnt_idx <- nnt_idx[val[nnt_idx] != 0 & lo[nnt_idx] != 0 & up[nnt_idx] != 0]
      }
      # Combine: ratio on log scale, additive on original scale
      check_val <- numeric(length(has_all))
      check_lo <- numeric(length(has_all))
      check_up <- numeric(length(has_all))
      # Map back to positions in has_all
      for (j in seq_along(has_all)) {
        idx <- has_all[j]
        if (idx %in% ratio_idx) {
          check_val[j] <- log(val[idx])
          check_lo[j] <- log(lo[idx])
          check_up[j] <- log(up[idx])
        } else if (idx %in% nnt_idx) {
          check_val[j] <- 1 / val[idx]
          check_lo[j] <- min(1 / lo[idx], 1 / up[idx])
          check_up[j] <- max(1 / lo[idx], 1 / up[idx])
        } else {
          check_val[j] <- val[idx]
          check_lo[j] <- lo[idx]
          check_up[j] <- up[idx]
        }
      }
      # Remove rows that were ratio but had non-positive values (couldn't log-transform)
      keep <- rep(TRUE, length(has_all))
      for (j in seq_along(has_all)) {
        idx <- has_all[j]
        if (is_ratio[idx] && !(idx %in% ratio_idx)) keep[j] <- FALSE
      }
      has_all <- has_all[keep]
      check_val <- check_val[keep]
      check_lo <- check_lo[keep]
      check_up <- check_up[keep]
      if (length(has_all) == 0) next
      # Track which rows were log-transformed or inverted (for rounding computation)
      log_transformed <- has_all %in% ratio_idx
      inv_transformed <- has_all %in% nnt_idx
    } else {
      check_val <- val[has_all]
      check_lo <- lo[has_all]
      check_up <- up[has_all]
      log_transformed <- rep(FALSE, length(has_all))
    }
    if (!identical(tri$scale, "user")) inv_transformed <- rep(FALSE, length(has_all))

    lower_dist <- check_val - check_lo
    upper_dist <- check_up - check_val
    avg_dist <- (lower_dist + upper_dist) / 2

    # Only check where avg_dist > 0 (non-zero CI width)
    pos <- avg_dist > 0
    if (!any(pos)) next

    checkable <- has_all[pos]
    is_log <- log_transformed[pos]
    is_inv <- inv_transformed[pos]
    asym_pct <- (abs(upper_dist[pos] - lower_dist[pos]) / avg_dist[pos]) * 100

    # per-row threshold: max asymmetry explainable by rounding at the reported precision
    # max rounding asymmetry = sum of the three rounding errors / avg half-width
    rounding_threshold <- rep(max_asymmetry, sum(pos))
    orig_val <- val[checkable]
    orig_lo  <- lo[checkable]
    orig_up  <- up[checkable]
    for (j in seq_along(checkable)) {
      # One precision for the triplet, at least 2 decimals (audit 2026-11-02b, E-05), the
      # rule of V2 / V3, A6 and V47: a stored 0.10 arrives as 0.1, and a pad read off each
      # stored value (0.05 for it) hid an RD of 0.10 [0.02, 0.30] that 0.11 [0.03, 0.31]
      # did not.
      dp <- max(2L, .triplet_precision(orig_val[j], orig_lo[j], orig_up[j]))
      re_val <- re_lo <- re_up <- 0.5 * 10^(-dp)
      # A triplet whose three members are stored as integers keeps the pad of an integer,
      # 0.5 per member (on the log scale divided by the value, on the 1/x scale of an NNT by
      # its square), on every branch (decided by the maintainer, 2026-11-07, Q2 = B, mD-06,
      # revising S11 entirely): the integer rounding of a symmetric interval is an asymmetry
      # of order 1/h on its own, and half of the correct mean-difference intervals printed in
      # integers (and 63% of the odds ratios) carried the note. One member with a decimal
      # keeps the two-decimal floor.
      int3 <- all(abs(c(orig_val[j], orig_lo[j], orig_up[j]) -
                        round(c(orig_val[j], orig_lo[j], orig_up[j]))) < 1e-9)
      if (int3) re_val <- re_lo <- re_up <- 0.5
      if (identical(tri$scale, "exp") || is_log[j]) {
        # On log scale, rounding error ~ re / value (first-order)
        if (orig_val[j] > 0 && orig_lo[j] > 0 && orig_up[j] > 0) {
          re_val <- re_val / orig_val[j]
          re_lo  <- re_lo  / orig_lo[j]
          re_up  <- re_up  / orig_up[j]
        }
      } else if (is_inv[j]) {
        # An NNT and its interval are printed as integers, and the integer rounding of a
        # symmetric RD interval is an asymmetry of its own on the 1/x scale: the integer pad
        # above (Q3 = B of 2026-11-06 for this branch first: 72% of correct integer-printed
        # NNT intervals carried the note).
        # An NNT is checked as 1/x, where a rounding error dx is dx / x^2 (first order):
        # the pad left on the NNT scale had raised the threshold by a factor of order NNT^2
        re_val <- re_val / orig_val[j]^2
        re_lo  <- re_lo  / orig_lo[j]^2
        re_up  <- re_up  / orig_up[j]^2
      }
      max_rounding_asym <- (re_val + re_lo + re_up) / avg_dist[pos][j] * 100
      rounding_threshold[j] <- max(max_asymmetry, max_rounding_asym * 2)
    }

    asymmetric <- checkable[asym_pct > rounding_threshold]
    if (length(asymmetric) > 0) {
      for (i in asymmetric) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INFO] Asymmetric CI for '%s' (>%g%% asymmetry)",
                  tri$val, max_asymmetry))
      }
    }
  }

  # V5: Logical consistency - cases cannot exceed total sample size
  # Each pair is (part, total): n_cases_exp <= n_exp, etc.
  # n_exp / n_sample and n_nexp / n_sample were absent: V15 documents n_exp + n_nexp
  # != n_sample as often legitimate (an arm pair out of a multi-arm total), but ONE arm
  # larger than the total is not, and such a row used to pass Tier-1 untouched and then
  # abort the whole convert_df() run inside metafor::conv.2x2() -- for every measure,
  # with no phi or chi-square in the data at all (AUDIT-2026-09-07).
  part_total_pairs <- list(
    c("n_cases_exp",  "n_exp"),
    c("n_cases_nexp", "n_nexp"),
    c("n_controls_exp",  "n_exp"),
    c("n_controls_nexp", "n_nexp"),
    # A margin is the sum of two cells that are not negative, so neither cell exceeds it
    # (jB-04): n_cases_nexp = 10 beside n_cases = 8, the other cell left blank, passed every
    # check, and the OR route completed the exposed arm from the margins and gave a g at N = 78
    # and a risk ratio. V7 reads the sum only where both cells are entered.
    c("n_cases_exp",  "n_cases"),
    c("n_cases_nexp", "n_cases"),
    c("n_controls_exp",  "n_controls"),
    c("n_controls_nexp", "n_controls"),
    c("n_cases",   "n_sample"),
    c("n_controls", "n_sample"),
    c("n_exp",  "n_sample"),
    c("n_nexp", "n_sample")
  )
  # A person-time (IRR) design counts EVENTS, and in a recurrent-event study the events
  # exceed the participants (300 events in 100 persons), so the pairs of an event count and a
  # number of participants (n_cases_* / n_*, and the derived n_cases / n_sample total) are not
  # read on a row carrying a person-time (pt_rows, above): they voided the only two columns
  # es_from_cases_time() needs, on the default path, with an [INVALID] that called a correct
  # design inconsistent (AUDIT-2026-09-07 round 2). The events of one arm never exceed the
  # events of both, so the pair of a cell and its margin is read there too.
  for (pair in part_total_pairs) {
    part_col <- pair[1]; total_col <- pair[2]
    if (!part_col %in% colnames(x) || !total_col %in% colnames(x)) next
    event_pair <- part_col %in% c("n_cases_exp", "n_cases_nexp", "n_cases") &&
      total_col %in% c("n_exp", "n_nexp", "n_sample")
    bad <- which(!is.na(x[[part_col]]) & !is.na(x[[total_col]]) &
                 x[[part_col]] > x[[total_col]] & !(event_pair & pt_rows))
    if (length(bad) > 0 && correct_inputs && identical(total_col, "n_sample") && !is.null(.dsz)) {
      # A total that .check_data() derived, from the two groups or from the two margins
      # (broad audit of 59f8bb0, hC-03, the rule V7 follows since Q-C3-2): the message compares
      # the columns the user entered and names the total without quotes, since the guidance
      # reads a quoted column of a "set to missing" message as a value the user entered and
      # set to missing ('n_sample' was listed as such on a row where it was never entered).
      # From the two groups: only the margin above their sum is set to missing, and the total
      # is kept, since the routes rebuild it from the groups (n_controls = 200 beside groups of
      # 40 and 40 gave a g at N = 80 beside "both set to missing"). From the two margins: the
      # group above their sum and the two margins are set to missing, and the total derived
      # from them goes with them.
      der <- bad[.dsz$n_sample[bad] %in% c("arms", "margins")]
      for (i in der) {
        by_arm <- identical(.dsz$n_sample[i], "arms")
        src <- if (by_arm) c("n_exp", "n_nexp") else c("n_cases", "n_controls")
        if (part_col %in% src) next   # a member of its own sum cannot exceed it
        tot_i <- x[[src[1]]][i] + x[[src[2]]][i]
        part_i <- x[[part_col]][i]
        gone <- if (by_arm) part_col else c(part_col, src)
        for (cc in gone) x[[cc]][i] <- NA_real_
        # the groups kept are named without quotes, the columns set to missing with them
        src_txt <- if (by_arm) paste(src, collapse = " + ") else paste0("'", src, "'", collapse = " + ")
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[INVALID] Inconsistent input: '%s' = %g exceeds %s = %g, the total of the table ",
          "(n_sample was not entered), so %s%s"), part_col, part_i, src_txt, tot_i,
          if (by_arm) sprintf("'%s' is set to missing and the two groups are kept", part_col) else
            sprintf("'%s', 'n_cases' and 'n_controls' are set to missing", part_col),
          .drop_derived(i)))
      }
      bad <- setdiff(bad, der)
    }
    if (length(bad) > 0) {
      if (correct_inputs) {
        # A total refused here comes back in the routes that rebuild it from the margins
        # (es_from_or_se() and its siblings: n_sample = n_cases + n_controls), which then
        # computed J and the df from the total just refused (audit 2026-11-07, mB-04). The
        # two margins go with it when an arm is larger than the total, and the message
        # says so. Margins that add up to the two arms never reach this point: the total of
        # the arms has replaced the 'n_sample' entered (QC, QJ24, above).
        mg_bad <- integer(0)
        if (identical(total_col, "n_sample") && part_col %in% c("n_exp", "n_nexp") &&
            all(c("n_cases", "n_controls") %in% colnames(x))) {
          mg_bad <- bad[!is.na(x$n_cases[bad]) & !is.na(x$n_controls[bad])]
        }
        x[[part_col]][bad] <- NA_real_
        x[[total_col]][bad] <- NA_real_
        if (length(mg_bad)) {
          x$n_cases[mg_bad] <- NA_real_
          x$n_controls[mg_bad] <- NA_real_
        }
        sfx <- .drop_derived(bad)
        for (k in seq_along(bad)) {
          i <- bad[k]
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Inconsistent input: '%s' > '%s', both set to missing%s%s",
                    part_col, total_col,
                    if (i %in% mg_bad) ", as are 'n_cases' and 'n_controls', from which a total would be rebuilt" else "",
                    sfx[k]))
        }
      } else {
        for (i in bad) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Inconsistent input: '%s' = %g > '%s' = %g",
                    part_col, x[[part_col]][i], total_col, x[[total_col]][i]))
        }
      }
    }
  }

  # V48: a phi (or the phi = sqrt(chisq / N) a 1-df chi-square implies) that its own
  # margins cannot attain. For row margin p1 = n_exp / N and column margin
  # p2 = n_cases / N the largest |phi| any 2x2 table admits is
  #   sqrt(p_min (1 - p_max) / ((1 - p_min) p_max)),  p_min = min(p1, p2), p_max = max,
  # reached when the smaller margin is entirely inside the larger one. Beyond it the
  # quadruple describes no table: metafor::conv.2x2() returns NA cells, and the route
  # used to convert the row as a Pearson r under a message claiming the margins were
  # missing, with no flag (a phi of 0.6 against a bound of 0.33 gave d = 1.10, se 0.15,
  # i.e. a large effect with a high weight). Same logic as V7 for cell triples: which
  # member is wrong cannot be inferred, so the statistic is set to missing and the
  # margins (shared with the other routes) are left alone. Rounding-aware: a value that
  # rounds to the bound is attainable. A Yates-corrected chi-square is smaller than the
  # uncorrected one, so the bound holds for both.
  #
  # The bound depends on the SIGN of the association (audit 2026-11-02b, B-01). The bound
  # above is the largest POSITIVE phi. The most negative one puts the empty cell on the
  # other diagonal: -min(sqrt(p1 p2 / ((1 - p1)(1 - p2))), sqrt((1 - p1)(1 - p2) / (p1 p2))).
  # Read against the positive bound, a valid phi of -0.6 at 30 / 60 out of 100 (attainable
  # down to -0.802) was set to missing, and an impossible -0.6 at 30 / 40 (bounded at
  # -0.535) passed in silence and left the row NA. A negative phi, a chi-square with
  # reverse_chisq = TRUE and a chi-square p-value with reverse_chisq_pval = TRUE (both
  # signed before the table is rebuilt, decided on 2026-09-24) take the negative bound.
  # A chi-square p-value is read as the route reads it, qchisq(p, 1, lower.tail = FALSE),
  # at the largest p its rounding allows, so the implied chi-square is the smallest one.
  #
  # The margins are those of the table the routes rebuild, completed by the one rule of the
  # margins (.complete_margins(), R/internal_or_rr_fit.R, interface I-1 of the broad audit of
  # 59f8bb0): the total of the table is the sum of the two groups when both are known, and a
  # margin written through n_nexp or n_controls is read too. Before, the check read n_exp,
  # n_cases and n_sample as entered, so a total of a trial with more groups bounded the phi of
  # another table than the route's, and a margin of 0 written as n_controls = 0 was not seen.
  if (any(c("phi", "chisq", "chisq_pval") %in% colnames(x))) {
    num48 <- function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
    cm48 <- .complete_margins(num48("n_exp"), num48("n_nexp"), num48("n_cases"), num48("n_controls"),
                              num48("n_sample"))
    p1 <- cm48$n_exp / cm48$n_sample
    p2 <- cm48$n_cases / cm48$n_sample
    ok_m <- !is.na(p1) & !is.na(p2) & p1 > 0 & p1 < 1 & p2 > 0 & p2 < 1
    # A margin of 0 or of the whole sample (broad audit of 59f8bb0, hC-08, interface I-3): every
    # participant is on one side of that margin, the table has no association and phi (ad - bc
    # over the square root of the four margins) is not defined, so the bound is 0, the limit of
    # the bound above as the margin empties. Any phi other than 0 and any chi-square above 0
    # beyond its rounding comes from no table: phi = +0.3 or -0.3 beside n_cases = 0 gave the
    # same odds ratio of 0.669, that of the continuity corrections of the empty table, with no
    # message (a margin of 1 out of 100 was already refused, max phi 0.082).
    void_m <- !is.na(p1) & !is.na(p2) & is.finite(p1) & is.finite(p2) & !ok_m &
      (p1 == 0 | p1 == 1 | p2 == 0 | p2 == 1)
    # the total of the table, named n_sample when it is the value entered
    ns_lab <- function(i) {
      if (isTRUE(abs(num48("n_sample")[i] - cm48$n_sample[i]) < 1e-9)) sprintf("n_sample = %g", cm48$n_sample[i])
      else sprintf("a table of %g", cm48$n_sample[i])
    }
    void_txt <- function(i) {
      if (p2[i] == 0) sprintf("no case, n_cases = 0 of %s", ns_lab(i))
      else if (p2[i] == 1) sprintf("no control, n_cases = %g of %s", cm48$n_cases[i], ns_lab(i))
      else if (p1[i] == 0) sprintf("no exposed participant, n_exp = 0 of %s", ns_lab(i))
      else sprintf("no unexposed participant, n_exp = %g of %s", cm48$n_exp[i], ns_lab(i))
    }
    p_min <- pmin(p1, p2); p_max <- pmax(p1, p2)
    phi_pos <- suppressWarnings(sqrt(p_min * (1 - p_max) / ((1 - p_min) * p_max)))
    phi_neg <- suppressWarnings(pmin(sqrt(p1 * p2 / ((1 - p1) * (1 - p2))),
                                     sqrt((1 - p1) * (1 - p2) / (p1 * p2))))
    rev48 <- function(nm) {
      if (!nm %in% colnames(x)) return(rep(FALSE, n))
      r <- suppressWarnings(as.logical(x[[nm]]))
      r[is.na(r)] <- FALSE
      r
    }
    margins_txt <- function(i) sprintf("n_exp = %g, n_cases = %g, %s",
                                       cm48$n_exp[i], cm48$n_cases[i], ns_lab(i))
    for (stat in intersect(c("phi", "chisq", "chisq_pval"), colnames(x))) {
      v <- suppressWarnings(as.numeric(x[[stat]]))
      # half a unit of the printed precision, 0.5 for a value stored as an integer: an
      # [INVALID] arithmetic check (audit 2026-11-07, mD-04, the rule of nD-01 / nD-02). A
      # chi-square of 11.613 printed 12 was read as 12 +/- 0.05 and its table, whose empty
      # cell attains the bound, called impossible (42% of correct integer-printed
      # chi-squares on a table with an empty cell).
      pad <- .print_pad(v)
      if (stat == "phi") {
        # A phi stored as an integer is -1, 0 or 1: an association printed 1.00 arrives as 1,
        # an exact value and not a rounded one, so it keeps the pad of its decimals, as a
        # proportion of 0 or 1 does in V33a (audit 2026-11-07b, kB-04). With the integer pad
        # of 0.5 a phi of 1 was compared with the bound + 0.5 >= 1 and could never be called
        # impossible: 1 at 30 / 50 out of 100 (max 0.655) left the pool with no message.
        pad <- 0.5 * 10^(-vapply(v, .count_decimals, integer(1)))
        neg <- !is.na(v) & v < 0
        bound <- ifelse(neg, phi_neg, phi_pos)
        bad <- which(ok_m & !is.na(v) & abs(v) <= 1 & abs(v) > bound + pad)
        msg_i <- function(i, set_txt) {
          paste0(if (neg[i]) sprintf(paste0(
            "[INVALID] 'phi' = %g is below the most negative value a 2x2 table with these ",
            "margins admits (min phi = %.3f at %s)"), v[i], -phi_neg[i], margins_txt(i))
          else sprintf(paste0(
            "[INVALID] 'phi' = %g exceeds the largest value a 2x2 table with these margins ",
            "admits (max phi = %.3f at %s)"), v[i], phi_pos[i], margins_txt(i)), set_txt)
        }
      } else {
        neg <- rev48(if (stat == "chisq") "reverse_chisq" else "reverse_chisq_pval")
        bound <- ifelse(neg, phi_neg, phi_pos)
        other <- ifelse(neg, phi_pos, phi_neg)
        chisq_max <- cm48$n_sample * bound^2
        chisq_oth <- cm48$n_sample * other^2
        chi <- if (stat == "chisq") {
          ifelse(!is.na(v) & v >= 0, v - pad, NA_real_)
        } else {
          ifelse(!is.na(v) & v > 0 & v <= 1,
                 stats::qchisq(pmin(1, v + pad), df = 1, lower.tail = FALSE), NA_real_)
        }
        bad <- which(ok_m & !is.na(chi) & chi > chisq_max * (1 + 1e-12) + 1e-12)
        msg_i <- function(i, set_txt) {
          rev_col <- if (stat == "chisq") "reverse_chisq" else "reverse_chisq_pval"
          sign_txt <- if (neg[i]) sprintf(" for a negative association, as '%s' = TRUE", rev_col)
                      else " for a positive association"
          head <- if (stat == "chisq") sprintf("[INVALID] 'chisq' = %g exceeds", v[i]) else
            sprintf("[INVALID] 'chisq_pval' = %g implies a chi-square of at least %.3f, above", v[i], chi[i])
          paste0(head, sprintf(
            " the largest value a 2x2 table with these margins admits%s (max chisq = %.3f, phi = %s%.3f, at %s)",
            sign_txt, chisq_max[i], if (neg[i]) "-" else "", bound[i], margins_txt(i)),
            set_txt,
            if (is.finite(chisq_oth[i]) && chi[i] <= chisq_oth[i] * (1 + 1e-12) + 1e-12)
              paste0(". The opposite direction admits it: check '", rev_col, "'")
            else "")
        }
      }
      for (i in bad) {
        row_issues[[i]] <- c(row_issues[[i]],
                             msg_i(i, if (correct_inputs) ", set to missing" else ""))
      }
      # the empty margin (hC-08): a phi beyond its rounding from 0, a chi-square above 0
      # beyond its rounding (the smallest chi-square a p-value's rounding allows)
      beyond0 <- if (stat == "phi") ifelse(!is.na(v) & abs(v) <= 1, abs(v) - pad, NA_real_) else chi
      bad_void <- which(void_m & !is.na(beyond0) & beyond0 > 1e-12)
      for (i in bad_void) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          switch(stat,
                 phi = sprintf("[INVALID] 'phi' = %g beside an empty margin", v[i]),
                 chisq = sprintf("[INVALID] 'chisq' = %g beside an empty margin", v[i]),
                 sprintf("[INVALID] 'chisq_pval' = %g implies a chi-square of at least %.3f beside an empty margin",
                         v[i], chi[i])),
          sprintf(paste0(" of the 2x2 table (%s): every participant is on one side of that margin, ",
                         "so the table has no association, phi is not defined and no %s other than ",
                         "%s can come from it%s"),
                  void_txt(i), if (stat == "phi") "phi" else "chi-square",
                  if (stat == "chisq_pval") "0 (p = 1)" else "0",
                  if (correct_inputs) ", set to missing" else "")))
      }
      bad <- c(bad, bad_void)
      if (correct_inputs && length(bad) > 0) x[[stat]][bad] <- NA_real_
    }
  }

  # V15: warn only, mismatch is often legitimate (multi-arm trial, analysis subset)
  if (all(c("n_exp", "n_nexp", "n_sample") %in% colnames(x))) {
    ne <- x[["n_exp"]]; nn <- x[["n_nexp"]]; ns <- x[["n_sample"]]
    mismatch <- which(!is.na(ne) & !is.na(nn) & !is.na(ns) &
                      (ne + nn) != ns)
    if (length(mismatch) > 0) {
      for (i in mismatch) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[UNUSUAL] Sample size mismatch: n_exp + n_nexp = %g != n_sample = %g. Often legitimate (multi-arm trial, or n_sample is an analysis subset) - verify these refer to the same pool",
                  ne[i] + nn[i], ns[i]))
      }
    }
  }

  # V7: a + b must equal the margin; all three set to NA (cannot tell which is wrong)
  additive_triples <- list(
    list(a = "n_cases_exp",  b = "n_controls_exp",  total = "n_exp"),
    list(a = "n_cases_nexp", b = "n_controls_nexp", total = "n_nexp"),
    list(a = "n_cases",      b = "n_controls",      total = "n_sample"),
    # row margins
    list(a = "n_cases_exp",  b = "n_cases_nexp",    total = "n_cases"),
    list(a = "n_controls_exp", b = "n_controls_nexp", total = "n_controls")
  )
  # An arm size a few units away from the sum of its two cells, on a row that gives the
  # four cells: the table is whole without that size (the 2x2 route reads the cells), and
  # the difference is usually a few participants without the outcome, or the randomised
  # size printed beside the analysed counts. Up to 2 participants or 2% of the arm the row
  # keeps its three values and is told so; beyond, nothing says which of the three is wrong.
  # Case: 35 / 212 against 13 / 237 with arms entered as 249 and 251, a published risk
  # ratio of 2.39 that the cells give as 2.72, and that no route could be compared with.
  cells_v7 <- c("n_cases_exp", "n_controls_exp", "n_cases_nexp", "n_controls_nexp")
  four_cells <- if (all(cells_v7 %in% colnames(x))) {
    Reduce(`&`, lapply(cells_v7, function(nm) !is.na(x[[nm]])))
  } else rep(FALSE, n)
  # what was let through on the arms of a row: its total (n_sample is n_exp + n_nexp when
  # it was not entered, the cases and controls the sums of the cells) is then off by as
  # much, which is the same difference and not a second one
  let_through <- rep(0, n)
  for (triple in additive_triples) {
    if (!all(c(triple$a, triple$b, triple$total) %in% colnames(x))) next
    a <- x[[triple$a]]; b <- x[[triple$b]]; total <- x[[triple$total]]
    mismatch <- which(!is.na(a) & !is.na(b) & !is.na(total) &
                      (a + b) != total)
    if (triple$total %in% c("n_exp", "n_nexp") && length(mismatch) > 0) {
      gap_v7 <- abs(a + b - total)
      small <- mismatch[four_cells[mismatch] &
                          gap_v7[mismatch] <= pmax(2, 0.02 * total[mismatch])]
      for (i in small) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[UNUSUAL] Sample size and 2x2 cells differ by %g: '%s' + '%s' = %g against '%s' = %g (within 2 participants or 2%% of the arm). The 2x2 table is read from its cells - verify which of the two the analysis used",
                  gap_v7[i], triple$a, triple$b, a[i] + b[i], triple$total, total[i]))
      }
      let_through[small] <- let_through[small] + gap_v7[small]
      mismatch <- setdiff(mismatch, small)
    }
    if (identical(triple$total, "n_sample") && length(mismatch) > 0) {
      mismatch <- mismatch[!(four_cells[mismatch] & let_through[mismatch] > 0 &
                               abs(a + b - total)[mismatch] <= let_through[mismatch])]
    }
    if (length(mismatch) > 0) {
      # The overall triple beside an n_sample that .check_data() derived from the two groups
      # (Q-C3-2 and C4's handoff H-C4-3 of the corrections of the audit of the diff
      # 0e78fae..0222fd2): the user entered two margins and two groups that disagree, and no
      # total. The margins are set to missing and the groups kept, and the message compares the
      # two sums rather than calling three values "set to missing", one of them never entered
      # (the routes rebuilt that total from the groups anyway).
      by_arms <- if (identical(triple$total, "n_sample") && !is.null(.dsz)) {
        mismatch[.dsz$n_sample[mismatch] %in% "arms"]
      } else integer(0)
      # A group of two zero cells beside an entered group size that the margins confirm with
      # the other group (QJ4 above, .qj4_confirmed): the two cells are set to missing and the
      # size is kept (broad audit of 59f8bb0, hC-02). QJ4 keeps the margins of such a row for
      # its estimate, and the routes rebuilt the group size from them: "all three set to
      # missing, as is n_sample" beside a g and a risk ratio computed at n_exp = 30 and N = 80,
      # while summary() showed n_exp and n_sample missing.
      kept_arm <- if (triple$total %in% c("n_exp", "n_nexp")) {
        mismatch[.qj4_confirmed[mismatch] & a[mismatch] == 0 & b[mismatch] == 0]
      } else integer(0)
      if (correct_inputs) {
        x[[triple$a]][mismatch] <- NA_real_
        x[[triple$b]][mismatch] <- NA_real_
        x[[triple$total]][setdiff(mismatch, c(by_arms, kept_arm))] <- NA_real_
        # the message says what is set to missing (Q4, audit 2026-11-02b: the three
        # values stay set to missing, as decided), the sizes derived from them included (I-4)
        sfx <- .drop_derived(mismatch)
        for (k in seq_along(mismatch)) {
          i <- mismatch[k]
          row_issues[[i]] <- c(row_issues[[i]], if (i %in% kept_arm) {
            # the group size is not quoted: the guidance reads a quoted column of a "set to
            # missing" message as a value set to missing
            sprintf(paste0("[INVALID] 2x2 inconsistency: '%s' = 0 and '%s' = 0, a group with no ",
                           "participant, against %s = %g, which the margins confirm (n_cases + ",
                           "n_controls = %g = n_exp + n_nexp), so the two cells are set to missing ",
                           "and %s is kept%s"),
                    triple$a, triple$b, triple$total, total[i],
                    x$n_cases[i] + x$n_controls[i], triple$total, sfx[k])
          } else if (i %in% by_arms) {
            sprintf(paste0("[INVALID] 2x2 inconsistency: %s + %s != n_exp + n_nexp (sum=%g, total=%g), ",
                           "%s and %s set to missing and the two groups kept%s"),
                    triple$a, triple$b, a[i] + b[i], total[i], triple$a, triple$b, sfx[k])
          } else {
            sprintf("[INVALID] 2x2 inconsistency: %s + %s != %s (sum=%g, total=%g), all three set to missing%s",
                    triple$a, triple$b, triple$total, a[i] + b[i], total[i], sfx[k])
          })
        }
      } else {
        for (i in mismatch) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] 2x2 inconsistency: %s + %s != %s (sum=%g, total=%g)",
                    triple$a, triple$b, if (i %in% by_arms) "n_exp + n_nexp" else triple$total,
                    a[i] + b[i], total[i]))
        }
      }
    }
  }

  # V33: reported proportion against its own counts. Rounding-aware and warn only,
  # with the data preserved, because two independently transcribed values disagree and
  # neither can be shown to be the wrong one. Both prop routes still compute, and the
  # generic cross-method discordance thresholds are far too coarse on the [0, 1] scale
  # to catch this.
  #
  # V33a: prop differs from n_cases/n_sample by more than the rounding error of the
  # reported prop. V33b, which runs only when n_cases is absent, is the count analogue
  # of the mean-granularity (GRIM) test: prop is not achievable as k/n_sample for any
  # integer k, again beyond the reported rounding. Messages carry the quoted 'prop' so
  # .v_flag_matches_scope routes them to the crude scope only.
  if (all(c("prop", "n_sample") %in% colnames(x))) {
    p_v  <- suppressWarnings(as.numeric(x[["prop"]]))
    ns_v <- suppressWarnings(as.numeric(x[["n_sample"]]))
    nc_v <- if ("n_cases" %in% colnames(x)) {
      suppressWarnings(as.numeric(x[["n_cases"]]))
    } else {
      rep(NA_real_, n)
    }
    for (i in seq_len(n)) {
      # a value that is not finite is the non-finite check's (kept under correct_inputs =
      # FALSE): n_sample = Inf stopped the whole run in the if () below (broad audit of
      # 59f8bb0, hC-01, the class of jC-09)
      if (!is.finite(p_v[i]) || !is.finite(ns_v[i]) || ns_v[i] <= 0) next
      if (p_v[i] < 0 || p_v[i] > 1) next  # V11's job
      tol <- 0.5 * 10^(-.count_decimals(p_v[i])) + 1e-12
      if (!is.na(nc_v[i]) && !is.finite(nc_v[i])) next
      if (!is.na(nc_v[i])) {
        # V33a: direct consistency against the reported counts
        if (nc_v[i] > ns_v[i]) next  # V5's job
        computed <- nc_v[i] / ns_v[i]
        if (abs(p_v[i] - computed) > tol) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[INVALID] Proportion inconsistent with counts: 'prop' = %g but n_cases/n_sample = %g/%g = %.4g. One of the three values is wrong - verify against the primary report",
                    p_v[i], nc_v[i], ns_v[i], computed))
        }
      } else {
        # V33b: achievable-fraction (GRIM-style) check, integer N only
        if (ns_v[i] < 2 || ns_v[i] != round(ns_v[i])) next
        k <- max(0, min(ns_v[i], round(p_v[i] * ns_v[i])))
        nearest <- k / ns_v[i]
        if (abs(p_v[i] - nearest) > tol) {
          row_issues[[i]] <- c(row_issues[[i]],
            sprintf("[UNUSUAL] Proportion not achievable for any integer count: 'prop' = %g with n_sample = %d (nearest achievable: %d/%d = %.4g). The proportion, the sample size, or both may be wrong - verify against the primary report",
                    p_v[i], as.integer(ns_v[i]), as.integer(k),
                    as.integer(ns_v[i]), nearest))
        }
      }
    }
  }

  # V33b for the proportion of events of one group (broad audit of 59f8bb0, hX-06, interface
  # I-2): 'prop_cases_exp' / 'prop_cases_nexp' beside the group size, where the group's count
  # of events is not entered. A proportion no integer count of the group gives (0.25 of a
  # group of 2) rebuilds the 2x2 table on a rounded count: under measure = "r" or "z" the row
  # gave no estimate and was told nothing, under "or" an odds ratio on that count. Same rule,
  # severity and wording as V33b, data preserved.
  for (sd in c("exp", "nexp")) {
    pc <- paste0("prop_cases_", sd); nc <- paste0("n_", sd); cc <- paste0("n_cases_", sd)
    if (!all(c(pc, nc) %in% colnames(x))) next
    p_g <- suppressWarnings(as.numeric(x[[pc]])); n_g <- suppressWarnings(as.numeric(x[[nc]]))
    c_g <- if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
    for (i in which(is.finite(p_g) & p_g >= 0 & p_g <= 1 & is.finite(n_g) & n_g >= 2 &
                    n_g == round(n_g) & is.na(c_g))) {
      tol <- 0.5 * 10^(-.count_decimals(p_g[i])) + 1e-12
      k <- max(0, min(n_g[i], round(p_g[i] * n_g[i])))
      if (abs(p_g[i] - k / n_g[i]) > tol) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[UNUSUAL] Proportion not achievable for any integer count: '%s' = %g with %s = %d (nearest achievable: %d/%d = %.4g). The proportion, the group size, or both may be wrong - verify against the primary report",
          pc, p_g[i], nc, as.integer(n_g[i]), as.integer(k), as.integer(n_g[i]), k / n_g[i]))
      }
    }
  }

  # A 2x2 table with an empty cell under measure = "r" or "z" (broad audit of 59f8bb0, hF-07) is
  # named by convert_df() after the routes, from what the 2x2 routes returned (interface I-N of the
  # second correction round, R/internal_no_estimate.R): written here, on the table as entered, the
  # note fell on rows that kept a z from another route (gG-02) and missed the tables that lose
  # their estimate under "r" (gD-06).

  # V8: Zero cell in 2x2 table (warn only - continuity correction will be applied)
  # Controlled by enable_informational (default FALSE: suppressed)
  cell_cols <- c("n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp")
  present_cells <- cell_cols[cell_cols %in% colnames(x)]
  if (length(present_cells) == 4) {
    # V8b: Double-zero studies - both arms have zero events (degenerate OR/RR)
    cases_exp <- x[["n_cases_exp"]]; cases_nexp <- x[["n_cases_nexp"]]
    double_zero <- which(!is.na(cases_exp) & !is.na(cases_nexp) &
                         cases_exp == 0 & cases_nexp == 0)
    if (length(double_zero) > 0) {
      for (i in double_zero) {
        row_issues[[i]] <- c(row_issues[[i]],
          "[INFO] Double-zero study: both arms have zero events (n_cases_exp = 0, n_cases_nexp = 0). OR/RR are degenerate even with continuity correction")
      }
    }
    # Also check double-zero on the controls side
    if (all(c("n_controls_exp", "n_controls_nexp") %in% colnames(x))) {
      ctrl_exp <- x[["n_controls_exp"]]; ctrl_nexp <- x[["n_controls_nexp"]]
      double_zero_ctrl <- which(!is.na(ctrl_exp) & !is.na(ctrl_nexp) &
                                ctrl_exp == 0 & ctrl_nexp == 0)
      if (length(double_zero_ctrl) > 0) {
        for (i in double_zero_ctrl) {
          row_issues[[i]] <- c(row_issues[[i]],
            "[INFO] Double-zero study: both arms have zero non-events (n_controls_exp = 0, n_controls_nexp = 0). OR/RR are degenerate even with continuity correction")
        }
      }
    }

    # V8: Individual zero cells (informational)
    if (isTRUE(enable_informational)) {
      for (col in present_cells) {
        zero_rows <- which(!is.na(x[[col]]) & x[[col]] == 0)
        if (length(zero_rows) > 0) {
          for (i in zero_rows) {
            row_issues[[i]] <- c(row_issues[[i]],
              sprintf("[INFO] Zero cell in 2x2 table ('%s' = 0): OR/RR/RD use +0.5 continuity correction",
                      col))
          }
        }
      }
    }
  }

  # V16: n = 1 in an arm, whose SD is undefined (df = 0). "SMD cannot be estimated" was
  # false on the endpoint routes, where d is standardized by the other arm's SD alone
  # (audit 2026-11-02b, A-02); the pre/post and change routes give no SMD and no standard
  # error for such an arm. The endpoint routes do not read the SD of a group of 1 (weight
  # n - 1 = 0, even when its cell is blank) and give the mean difference no standard error
  # (broad audit of 59f8bb0, hE-09 and hE-05, interface I-4): the message says what the row
  # becomes there too, and the guidance reads it (a mean difference without a standard error).
  # Two groups of one participant (K6's handoff, point 3): no group gives an SD, so the endpoint
  # routes give no SMD at all, and the message says that instead of "standardized by the SD of
  # the other group alone".
  # The message now names the property of the input only (second correction round of the broad
  # audit, gC-03): what the row becomes depends on the route (a pooled SD entered beside the
  # means gives the mean difference its standard error and the SMD its standardizer, 1 / 1
  # included; under Glass's delta a control group of one gives no SMD), and the sentence that
  # said it restated the endpoint routes and was false on those two.
  # The SD sentence is written only where the row reports a value of that group whose calculation
  # reads its SD (a dispersion or a paired statistic of the group, among the columns of the table of
  # the methods: .v16_group_summary_cols(); a mean or a median alone, or a column outside the sheet,
  # reads none, yG-04, lot 3 of 2.0.2). A row that gives only statistics comparing
  # the groups (a t, an F, a rank test, a point-biserial r, a 2x2 table) reads no SD of that group,
  # and a group of one is legal for most of them: the message says only that the group has one
  # participant, as [UNUSUAL] (question 5 of the Mann-Whitney batch, the maintainer's answer of
  # 2026-11-29: a Mann-Whitney z beside groups of 1 and 5 keeps its estimate, and the row carried
  # an [INVALID] about an SD it does not have).
  for (ncol in c("n_exp", "n_nexp")) {
    if (!ncol %in% colnames(x)) next
    one_rows <- which(!is.na(x[[ncol]]) & x[[ncol]] == 1)
    if (length(one_rows) > 0) {
      g <- sub("^n_", "", ncol)
      sum_cols <- .v16_group_summary_cols(colnames(x), g)
      for (i in one_rows) {
        has_sum <- length(sum_cols) > 0 &&
          any(vapply(sum_cols, function(cc) !is.na(x[[cc]][i]), logical(1)))
        row_issues[[i]] <- c(row_issues[[i]], if (has_sum) {
          sprintf("[INVALID] %s = 1: the SD of a single participant is undefined (df = 0) - verify the group size",
                  ncol)
        } else {
          sprintf("[UNUSUAL] %s = 1: a group of a single participant - verify the group size", ncol)
        })
      }
    }
  }

  # A group of 2 under a within-group g, under gw, and under g for the change and paired routes of
  # two groups (broad audit of 59f8bb0, hX-06, hE-11): Hedges' correction J(n - 1) does not
  # exist at one degree of freedom. Named by convert_df() after the routes, on the routes that
  # give their d and not their g (interface I-N of the second correction round,
  # R/internal_no_estimate.R): written here, on the group sizes as entered, the note fell on a
  # pre/post row that keeps its g under morris_dav (gC-01), promised a g under pool_sd = TRUE
  # that the paired statistics do not give (gC-02), and named statistics no within-group route
  # reads (gC-06).

  # V24: min <= q1 <= median <= q3 <= max. Under correct_inputs = TRUE every quantile of
  # the group is set to missing (decided by the maintainer, 2026-11-05, S1): which value is
  # wrong cannot be told, and a route reading part of the cells (the quartiles beside a
  # minimum above Q1) still gave an estimate from a summary known to be wrong. They are set
  # to missing at the end of the checks (.v24_blank), so that V28, V29 and V67 still
  # describe the values as entered.
  # reverse_med flips sign at computation, raw cells stay ascending
  .v24_blank <- list()
  .quantile_groups <- list(
    list(suffix = "exp",
         cols  = c("min_exp",  "q1_exp",  "med_exp",  "q3_exp",  "max_exp")),
    list(suffix = "nexp",
         cols  = c("min_nexp", "q1_nexp", "med_nexp", "q3_nexp", "max_nexp"))
  )
  .quantile_labels <- c(min_exp = "min", q1_exp = "Q1", med_exp = "median",
                        q3_exp = "Q3", max_exp = "max",
                        min_nexp = "min", q1_nexp = "Q1", med_nexp = "median",
                        q3_nexp = "Q3", max_nexp = "max")
  for (qg in .quantile_groups) {
    present <- qg$cols[qg$cols %in% colnames(x)]
    if (length(present) < 2) next
    for (i in seq_len(n)) {
      vals <- vapply(present, function(cc) {
        v <- x[[cc]][i]; if (is.null(v)) NA_real_ else suppressWarnings(as.numeric(v))
      }, numeric(1))
      ok <- !is.na(vals)
      if (sum(ok) < 2) next
      pv <- vals[ok]; pn <- present[ok]   # canonical min->max order preserved
      bad <- which(diff(pv) < 0)
      if (length(bad) > 0) {
        bp <- bad[1]
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INVALID] Non-monotonic quantile summary for '%s' (need min<=Q1<=median<=Q3<=max): %s (%g) < %s (%g)%s",
                  qg$suffix,
                  .quantile_labels[[pn[bp + 1]]], pv[bp + 1],
                  .quantile_labels[[pn[bp]]],     pv[bp],
                  if (correct_inputs) ", the quantiles of this group set to missing" else ""))
        if (correct_inputs) .v24_blank[[length(.v24_blank) + 1]] <- list(i = i, cols = pn)
      }
    }
  }

  # arms used by V28 and V29 (endpoint only, no min_pre/max_pre columns)
  .range_arms <- list(
    list(sfx = "exp",  mean = "mean_exp",  min = "min_exp",  max = "max_exp",
         sd = "mean_sd_exp",  n = "n_exp"),
    list(sfx = "nexp", mean = "mean_nexp", min = "min_nexp", max = "max_nexp",
         sd = "mean_sd_nexp", n = "n_nexp")
  )

  # V28: mean must lie in [min, max], warn only; tolerance for rounding of both values
  for (arm in .range_arms) {
    if (!all(c(arm$mean, arm$min, arm$max) %in% colnames(x))) next
    mv <- suppressWarnings(as.numeric(x[[arm$mean]]))
    lo <- suppressWarnings(as.numeric(x[[arm$min]]))
    hi <- suppressWarnings(as.numeric(x[[arm$max]]))
    chk <- which(!is.na(mv) & !is.na(lo) & !is.na(hi) & lo <= hi)
    for (i in chk) {
      # half a unit of the printed precision, 0.5 for a value printed as an integer, as in
      # V67 and V29's arithmetic tier (audit 2026-11-06, with nD-01 / nD-02: a mean printed
      # 10 beside a minimum printed 10.3 was [INVALID], while a mean of 10.4 fits both)
      re_mean <- .print_pad(mv[i])
      pad_lo <- re_mean + .print_pad(lo[i])
      pad_hi <- re_mean + .print_pad(hi[i])
      # The same 1e-12 slack V2/V3/V33 carry. Without it a value sitting EXACTLY on the
      # pad fires or stays silent according to binary representation rather than
      # anything about the data; with it the boundary case is uniformly silent, which
      # is the conservative direction for a warn-only check.
      if (mv[i] < lo[i] - pad_lo - 1e-12 || mv[i] > hi[i] + pad_hi + 1e-12) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INVALID] Mean outside its reported range for '%s': mean = %g not in [min = %g, max = %g]",
                  arm$sfx, mv[i], lo[i], hi[i]))
      }
    }
  }

  # V67 (metaDETECT bench, 2026-11-03, point 3): the possible range of the score the
  # means are on, score_min_possible and score_max_possible (the lowest and highest score
  # the reported score can take, not the observed min_exp / max_exp). Four checks:
  #  (a) bounds inverted or equal: [INVALID], both set to missing under correct_inputs;
  #  (b) a mean, a median, a quartile or an observed minimum or maximum outside the
  #      range, or a mean change beyond +/-(max - min), by more than the rounding of the
  #      value: [INVALID], data kept, since which of the two is wrong cannot be told (the
  #      usual cause is the range of one item entered beside total scores);
  #  (c) an SD above the largest SD n values in [lo, hi] with mean m can have,
  #      sqrt((hi - m)(m - lo) n / (n - 1)) (the Bhatia-Davis bound on the variance of
  #      any distribution on [lo, hi], applied to the sample's own, times n / (n - 1)
  #      for the sample SD), read at the rounding of the mean that maximises it and the
  #      rounding of the SD that lowers it; (hi - lo) / 2 sqrt(n / (n - 1)) without the
  #      mean (Popoviciu); nothing without n. A mean change is a score in [-(hi - lo),
  #      hi - lo]. [INVALID], data kept. An SD can always be too SMALL for its range:
  #      this catches only the too large one (a variance entered as an SD, the SD of
  #      another score), never a standard error entered as an SD.
  #  (d) the item format given beside the range (item_min, item_max or
  #      n_response_categories, n_items) agrees with neither one item nor the sum of the
  #      items: [UNUSUAL], skipped under scale_metric = '0-100'.
  # The bounds are exact (no rounding pad on them). Arithmetic, so no false alarm on
  # correct data: a wrong range can only be read as too wide (safe) or caught by (b).
  num67 <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
  lo67 <- num67("score_min_possible"); hi67 <- num67("score_max_possible")
  fmt67 <- function(v) format(v, scientific = FALSE, trim = TRUE)
  bad67 <- which(!is.na(lo67) & !is.na(hi67) & hi67 <= lo67)
  for (i in bad67) {
    row_issues[[i]] <- c(row_issues[[i]], sprintf(
      "[INVALID] Possible score range empty or inverted: 'score_min_possible' = %s, 'score_max_possible' = %s%s",
      fmt67(lo67[i]), fmt67(hi67[i]), if (correct_inputs) ", both set to missing" else ""))
  }
  if (length(bad67)) {
    lo67[bad67] <- NA_real_; hi67[bad67] <- NA_real_
    if (correct_inputs) {
      x$score_min_possible[bad67] <- NA_real_
      x$score_max_possible[bad67] <- NA_real_
    }
  }
  # (a) for the range of one item (audit 2026-11-06, nD-12): item_min and item_max swapped
  # or equal, or fewer than two response categories where they give the item range. The
  # floor check (V44) and (d) skipped such a row without a word.
  imin_a <- num67("item_min"); imax_a <- num67("item_max"); ncg_a <- num67("n_response_categories")
  bad_it <- which(!is.na(imin_a) & !is.na(imax_a) & imax_a <= imin_a)
  for (i in bad_it) {
    row_issues[[i]] <- c(row_issues[[i]], sprintf(
      "[INVALID] Item score range empty or inverted: 'item_min' = %s, 'item_max' = %s%s",
      fmt67(imin_a[i]), fmt67(imax_a[i]), if (correct_inputs) ", both set to missing" else ""))
  }
  if (correct_inputs && length(bad_it)) {
    x$item_min[bad_it] <- NA_real_
    x$item_max[bad_it] <- NA_real_
  }
  bad_nc <- which(is.na(imax_a) & !is.na(ncg_a) & ncg_a < 2)
  for (i in bad_nc) {
    row_issues[[i]] <- c(row_issues[[i]], sprintf(
      "[INVALID] 'n_response_categories' = %s: an item needs at least two response categories%s",
      fmt67(ncg_a[i]), if (correct_inputs) ", set to missing" else ""))
  }
  if (correct_inputs && length(bad_nc)) x$n_response_categories[bad_nc] <- NA_real_
  if (any(!is.na(lo67) | !is.na(hi67))) {
    # half a unit of the printed precision, 0.5 for a value printed as an integer (audit
    # 2026-11-06, nD-01: an SD printed 32 beside the bound 31.62 it attains was [INVALID]
    # with the pad of .count_decimals(), 0.05)
    pad67 <- function(v) .print_pad(v)
    # (b) the values on the score's own metric, then the mean changes
    level_cols <- c("mean_exp", "mean_nexp", "mean_pre_exp", "mean_pre_nexp",
                    "min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp",
                    "min_nexp", "q1_nexp", "med_nexp", "q3_nexp", "max_nexp")
    change_cols <- c("mean_change_exp", "mean_change_nexp")
    for (i in which(!is.na(lo67) | !is.na(hi67))) {
      out <- character(0)
      for (cc in intersect(level_cols, colnames(x))) {
        v <- num67(cc)[i]
        if (is.na(v)) next
        p <- pad67(v)
        if ((!is.na(lo67[i]) && v < lo67[i] - p - 1e-12) || (!is.na(hi67[i]) && v > hi67[i] + p + 1e-12)) {
          out <- c(out, sprintf("'%s' = %s", cc, fmt67(v)))
        }
      }
      if (length(out)) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[INVALID] Value outside the possible range of the score: %s not within [%s, %s] given by 'score_min_possible' and 'score_max_possible' - check that the range is that of the score entered (a total or a subscale, not one item)",
          paste(out, collapse = ", "),
          if (is.na(lo67[i])) "-Inf" else fmt67(lo67[i]), if (is.na(hi67[i])) "Inf" else fmt67(hi67[i])))
      }
      if (!is.na(lo67[i]) && !is.na(hi67[i])) {
        R67 <- hi67[i] - lo67[i]
        outc <- character(0)
        for (cc in intersect(change_cols, colnames(x))) {
          v <- num67(cc)[i]
          if (is.na(v)) next
          if (abs(v) > R67 + pad67(v) + 1e-12) outc <- c(outc, sprintf("'%s' = %s", cc, fmt67(v)))
        }
        if (length(outc)) {
          row_issues[[i]] <- c(row_issues[[i]], sprintf(
            "[INVALID] Mean change beyond the possible range of the score: %s exceeds +/-%s, the largest change on [%s, %s] given by 'score_min_possible' and 'score_max_possible'",
            paste(outc, collapse = ", "), fmt67(R67), fmt67(lo67[i]), fmt67(hi67[i])))
        }
      }
    }
    # (c) the SDs
    sd_sets <- list(
      list(m = "mean_exp", s = "mean_sd_exp", n = "n_exp", chg = FALSE),
      list(m = "mean_nexp", s = "mean_sd_nexp", n = "n_nexp", chg = FALSE),
      list(m = "mean_pre_exp", s = "mean_pre_sd_exp", n = "n_exp", chg = FALSE),
      list(m = "mean_pre_nexp", s = "mean_pre_sd_nexp", n = "n_nexp", chg = FALSE),
      list(m = "mean_change_exp", s = "mean_change_sd_exp", n = "n_exp", chg = TRUE),
      list(m = "mean_change_nexp", s = "mean_change_sd_nexp", n = "n_nexp", chg = TRUE))
    for (st in sd_sets) {
      if (!st$s %in% colnames(x)) next
      sdv <- num67(st$s); mv <- num67(st$m); nv <- num67(st$n)
      # finite values only (hC-01): an n of Inf, kept under correct_inputs = FALSE, gave
      # n / (n - 1) = NaN and stopped the whole run in the if () below
      for (i in which(is.finite(lo67) & is.finite(hi67) & is.finite(sdv) & sdv > 0 &
                      is.finite(nv) & nv >= 2)) {
        lo <- if (st$chg) -(hi67[i] - lo67[i]) else lo67[i]
        hi <- if (st$chg) hi67[i] - lo67[i] else hi67[i]
        m <- mv[i]
        if (!is.na(m) && (m < lo || m > hi)) next  # (b) names it
        mid <- (lo + hi) / 2
        m_adj <- if (is.na(m)) mid else if (m < mid) min(mid, m + pad67(m)) else max(mid, m - pad67(m))
        bound <- sqrt(max(0, (hi - m_adj) * (m_adj - lo)) * nv[i] / (nv[i] - 1))
        if (sdv[i] - pad67(sdv[i]) > bound + 1e-12) {
          row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
            "[INVALID] SD larger than the possible range of the score allows: '%s' = %s with %s ",
            "and n = %s on [%s, %s]%s, whose largest possible SD is %s - check the SD (a ",
            "variance, or the SD of another score), the mean or 'score_min_possible' and ",
            "'score_max_possible'"),
            st$s, fmt67(sdv[i]), if (is.na(m)) "no mean" else sprintf("mean %s", fmt67(m)),
            fmt67(nv[i]), fmt67(lo), fmt67(hi), if (st$chg) " (a change)" else "",
            formatC(bound, digits = 3, format = "fg", flag = "#")))
        }
      }
    }
    # (d) the item format beside the range
    ki67 <- num67("n_items"); imin67 <- num67("item_min"); imax67 <- num67("item_max")
    ncg67 <- num67("n_response_categories")
    imax67[is.na(imax67)] <- (imin67 + ncg67 - 1)[is.na(imax67)]
    met67 <- if ("scale_metric" %in% colnames(x)) {
      .normalise_scale_metric(x[["scale_metric"]], warn = FALSE)
    } else rep("sum", n)
    for (i in which(!is.na(lo67) & !is.na(hi67) & !is.na(imin67) & !is.na(imax67) & imax67 > imin67 &
                    !met67 %in% c("0-100", "unspecified"))) {
      eq <- function(a, b) abs(a - b) < 1e-9
      one_item <- eq(lo67[i], imin67[i]) && eq(hi67[i], imax67[i])
      k_ok <- !is.na(ki67[i]) && ki67[i] >= 1
      sum_items <- k_ok && eq(lo67[i], ki67[i] * imin67[i]) && eq(hi67[i], ki67[i] * imax67[i])
      if (one_item) next
      # the range of the sum of the items beside an item-mean scale_mean (Q2 = B, nD-08):
      # the floor check reads 'scale_mean' as an item mean on the item range, and the
      # range is read for the other means
      if (sum_items && met67[i] == "item_mean") {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[UNUSUAL] Possible score range and scale_metric disagree: 'score_min_possible' = %s, 'score_max_possible' = %s is the range of the sum of the %s items over [%s, %s], while scale_metric = 'item_mean' says 'scale_mean' is the mean of one item - 'scale_mean' is read on [%s, %s] and the range is read for the other means: check which score each mean is on",
          fmt67(lo67[i]), fmt67(hi67[i]), fmt67(ki67[i]), fmt67(imin67[i]), fmt67(imax67[i]),
          fmt67(imin67[i]), fmt67(imax67[i])))
        next
      }
      if (sum_items) next
      if (met67[i] == "sum" && !k_ok) next   # a sum of an unknown number of items
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "[UNUSUAL] Possible score range and item format disagree: 'score_min_possible' = %s, 'score_max_possible' = %s, while one item ranges over [%s, %s]%s - check which score the means are on",
        fmt67(lo67[i]), fmt67(hi67[i]), fmt67(imin67[i]), fmt67(imax67[i]),
        if (k_ok) sprintf(" and the sum of the %s items over [%s, %s]", fmt67(ki67[i]),
                          fmt67(ki67[i] * imin67[i]), fmt67(ki67[i] * imax67[i])) else ""))
    }
  }

  # V29: two nested gates on (max - min)/SD, in an if/else, so at most one of them
  # fires on a row:
  #
  #  (a) [INVALID], tested first -- the ratio is outside the bounds that hold for ANY
  #      n numbers whatsoever, whatever their distribution (derived at the test site
  #      below). Not implausible, arithmetically impossible.
  #  (b) [UNUSUAL], reached only when (a) passed -- the ratio is outside
  #      range_sd_lo_mult*xi .. hi_mult_n*xi, where xi(n) = 2*qnorm((n - .375)/(n + .25))
  #      is the Wan (2014) expectation for roughly normal data.
  #
  # Which gate is the binding one depends on n, and the two are not redundant because
  # they answer different questions. Measured over 2 <= n <= 1200 at the default
  # multipliers: the arithmetic CEILING sqrt(2(n-1)) is the tighter for n <= 71 -- at
  # n = 5 it is 2.83 against 2.5*xi = 5.90, so the band's ceiling is provably inert
  # there -- and again over n = 263-448, where the 2.5 -> 5 ramp below is
  # mid-interpolation. The arithmetic FLOOR is the tighter only for n <= 24: it tends
  # to 2 as n grows (1.99 at n = 500) while 0.5*xi keeps climbing past it (3.02 at
  # n = 500), so above n = 24 the distributional floor is what catches a collapsed
  # ratio.
  #
  # The CEILING of (b) has to grow with n. xi(n) grows like 2*qnorm(1 - 1/n) while the
  # studentised range of skewed or heavy-tailed data grows much faster, so a flat 2.5
  # is not distribution-free: measured over 1000 replicates of error-free data it fires
  # on 0.000 of every distribution tested at n <= 100, but on 6.0% / 50.2% of
  # lognormal(sigma = 2) and 2.7% / 16.5% of t(3) samples at n = 200 / 500. Simply
  # widening it is not the answer either -- a flat 2.5 -> 5 clears those false alarms
  # through n = 1000 but collapses detection of a genuine SD-as-SE from 0.997 to 0.000
  # at n = 10 and from 1.000 to 0.806 at n = 30. No flat multiplier is both.
  #
  # So: keep the validated 2.5 up to n = 100, and interpolate to 5 by n = 400, where
  # the heavy-tail false alarms measure 0.000. Detection is untouched, because the
  # errors this check names inflate the ratio by a factor of sqrt(n) -- about 22 x xi
  # at n = 500 against a ceiling of 5 x xi -- so the gap between the null and the error
  # widens far faster than the ceiling does.
  for (arm in .range_arms) {
    if (!all(c(arm$min, arm$max, arm$sd, arm$n) %in% colnames(x))) next
    lo  <- suppressWarnings(as.numeric(x[[arm$min]]))
    hi  <- suppressWarnings(as.numeric(x[[arm$max]]))
    sdv <- suppressWarnings(as.numeric(x[[arm$sd]]))
    nv  <- suppressWarnings(as.numeric(x[[arm$n]]))
    chk <- which(!is.na(lo) & !is.na(hi) & !is.na(sdv) & !is.na(nv) &
                 hi > lo & sdv > 0 & nv >= 2)
    for (i in chk) {
      xi <- 2 * stats::qnorm((nv[i] - 0.375) / (nv[i] + 0.25))
      if (!is.finite(xi) || xi <= 0) next
      r_obs <- (hi[i] - lo[i]) / sdv[i]
      hi_mult_n <- range_sd_hi_mult * max(1, min(2, sqrt(nv[i] / 100)))
      # (max - min)/SD has EXACT bounds for any n values whatsoever, independent of
      # any distribution: it is maximised by one value at each extreme with the other
      # n-2 at the mean (one outlier against n-1 equal values reaches only sqrt(n)) and
      # minimised by a half-and-half two-point split (David, Hartley & Pearson 1954).
      #   upper  sqrt(2(n-1))          lower  sqrt(n(n-1) / (floor(n/2) ceiling(n/2)))
      # A ratio outside those is not implausible, it is arithmetically impossible, so
      # it is [INVALID] rather than [UNUSUAL]. This matters most at small n, where the
      # multiplier band below is provably inert: at n = 5 the upper gate 2.5*xi is 5.90
      # but the arithmetic maximum is only 2.83, so no value could ever trip it.
      hard_hi <- sqrt(2 * (nv[i] - 1))
      hard_lo <- sqrt(nv[i] * (nv[i] - 1) / (floor(nv[i] / 2) * ceiling(nv[i] / 2)))
      # The bounds are exact but min, max and SD are printed rounded: values {3, 4} have
      # SD 0.7071, printed 0.71, so 1/0.71 = 1.408 fell below the n = 2 bound sqrt(2) =
      # 1.414 and a correct arm was called impossible (about 99% of correct n = 2 arms,
      # 13% at n = 3; audit 2026-10-07). Half a unit in the last printed decimal of each
      # value is allowed before the ratio is declared impossible: 0.5 for a value printed
      # as an integer (audit 2026-11-06, nD-02: five scores at 0 and five at 100 have SD
      # 52.70, printed 53, and the pad of .count_decimals(), 0.05, called the arm impossible).
      .pad29 <- function(v) .print_pad(v)
      rng_pad <- .pad29(hi[i]) + .pad29(lo[i])
      sd_pad <- .pad29(sdv[i])
      r_max_possible <- (hi[i] - lo[i] + rng_pad) / max(sdv[i] - sd_pad, .Machine$double.eps)
      r_min_possible <- max(hi[i] - lo[i] - rng_pad, 0) / (sdv[i] + sd_pad)
      if (r_min_possible > hard_hi * (1 + 1e-8) || r_max_possible < hard_lo * (1 - 1e-8)) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INVALID] Range/SD ratio arithmetically impossible for '%s': (max - min)/SD = %.3f, but for n = %d it must lie in [%.3f, %.3f] whatever the distribution. One of min, max, SD or n is wrong",
                  arm$sfx, r_obs, as.integer(nv[i]), hard_lo, hard_hi))
      } else if (r_max_possible < min(range_sd_lo_mult * xi, 3) ||
                 r_min_possible > hi_mult_n * xi) {
        # the floor is capped at 3, its value near n = 400: a bounded scale cannot exceed
        # sqrt(12) = 3.46 (uniform data), so a floor still rising with n flagged clean
        # large samples of a 0-100 scale; the errors it targets fall far below 3
        # (proposal P8)
        # The band is read with the rounding of min, max and SD, as the arithmetic tier
        # above (decided by the maintainer, 2026-11-13, question 3 of F3): the ratio the
        # rounding allows that is closest to the band must lie outside it. An SD of 0.55
        # printed 1 beside a range of 1 at n = 5 gave 1.00 below a floor of 1.16 although
        # the true ratio, 1.83, is inside the band.
        # The ratio and the band are printed at the precision that keeps the ratio outside
        # the band it crossed (audit 2026-11-07, mD-05): "2.02 ... band 2.0 to 10.2" read
        # as a ratio inside its own band.
        b_lo29 <- min(range_sd_lo_mult * xi, 3); b_hi29 <- hi_mult_n * xi
        below29 <- r_obs < b_lo29
        d29 <- .cross_digits(r_obs, if (below29) b_lo29 else b_hi29, below = below29)
        f29 <- function(v) formatC(v, digits = d29, format = "f")
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[UNUSUAL] Range/SD ratio implausible for '%s': (max - min)/SD = %s (expected ~%.1f for n = %d, accepted band %s to %s). Possible SD-as-SE, variance-as-SD, or range/IQR mix-up",
                  arm$sfx, f29(r_obs), xi, as.integer(nv[i]),
                  f29(b_lo29), f29(b_hi29)))
      }
    }
  }

  # V68: the range against the interquartile range of the same group (decided by the
  # maintainer on 2026-11-25, Q-N1-1 of the fourth correction round of the broad audit, and
  # extended on 2026-11-28). Since E1, E3, E2 and E5 no longer oppose two estimates rebuilt
  # from the medians of one row (eA-08, dH-04, cA-01, cH-02: they differ by the estimator and
  # by the skew of the scores), a minimum or a maximum typed with a misplaced decimal in a
  # five-number summary was seen by nothing under the standardized measures. This reads it
  # on the inputs, so under every measure: R = (max - min) / (q3 - q1) against the band of
  # .range_iqr_band(). [UNUSUAL], data kept. The rounding is taken off as in V29: the check
  # fires only when the smallest R the printed decimals allow is above the ceiling (or the
  # largest below the floor, when one is set). Not read: a group whose quantiles are out of
  # order (V24 names it), a group whose printed interquartile range is 0 (R does not
  # exist, V10 and the rule of a group without spread read it), a group of fewer than
  # .range_iqr_min_n participants. No [INVALID] tier: R below 1 is V24's, and R has no upper
  # arithmetic bound.
  .riqr_arms <- list(
    list(min = "min_exp",  q1 = "q1_exp",  med = "med_exp",  q3 = "q3_exp",  max = "max_exp",  n = "n_exp"),
    list(min = "min_nexp", q1 = "q1_nexp", med = "med_nexp", q3 = "q3_nexp", max = "max_nexp", n = "n_nexp"))
  for (arm in .riqr_arms) {
    if (!all(c(arm$min, arm$q1, arm$q3, arm$max, arm$n) %in% colnames(x))) next
    num68 <- function(cc) suppressWarnings(as.numeric(x[[cc]]))
    lo <- num68(arm$min); hi <- num68(arm$max); q1v <- num68(arm$q1); q3v <- num68(arm$q3)
    nv <- num68(arm$n)
    medv <- if (arm$med %in% colnames(x)) num68(arm$med) else rep(NA_real_, n)
    chk <- which(is.finite(lo) & is.finite(hi) & is.finite(q1v) & is.finite(q3v) & is.finite(nv) &
                 lo <= q1v & q1v < q3v & q3v <= hi &
                 (!is.finite(medv) | (q1v <= medv & medv <= q3v)) & nv >= .range_iqr_min_n)
    for (i in chk) {
      b68 <- .range_iqr_band(nv[i], range_iqr_lo_mult, range_iqr_hi_mult)
      if (!is.finite(b68$expect) || b68$expect <= 0) next
      rng <- hi[i] - lo[i]; iqr <- q3v[i] - q1v[i]
      rng_pad <- .print_pad(hi[i]) + .print_pad(lo[i])
      iqr_pad <- .print_pad(q3v[i]) + .print_pad(q1v[i])
      r_obs <- rng / iqr
      r_min_possible <- max(rng - rng_pad, 0) / (iqr + iqr_pad)
      r_max_possible <- (rng + rng_pad) / max(iqr - iqr_pad, .Machine$double.eps)
      above68 <- is.finite(b68$hi) && r_min_possible > b68$hi
      below68 <- b68$lo > 0 && r_max_possible < b68$lo
      if (!above68 && !below68) next
      thr68 <- if (above68) b68$hi else b68$lo
      d68 <- .cross_digits(r_obs, thr68, below = below68)
      f68 <- function(v) formatC(v, digits = d68, format = "f")
      row_issues[[i]] <- c(row_issues[[i]], if (above68) {
        sprintf("[UNUSUAL] Range/IQR ratio implausible: ('%s' - '%s') / ('%s' - '%s') = %s (expected ~%.1f for n = %d, accepted up to %s). Possible misplaced decimal in the minimum or the maximum, or a very skewed score",
                arm$max, arm$min, arm$q3, arm$q1, f68(r_obs), b68$expect, as.integer(nv[i]), f68(thr68))
      } else {
        sprintf("[UNUSUAL] Range/IQR ratio implausible: ('%s' - '%s') / ('%s' - '%s') = %s (expected ~%.1f for n = %d, accepted from %s). The range is hardly wider than the interquartile range - check that the minimum and the maximum are those of the whole group",
                arm$max, arm$min, arm$q3, arm$q1, f68(r_obs), b68$expect, as.integer(nv[i]), f68(thr68))
      })
    }
  }

  # V69: the statistics of a Mann-Whitney test against what two groups of their sizes allow (decisions
  # of the maintainer, 2026-11-25, audit/2026-11-25-mann-whitney/DECISIONS.md). One function for
  # each bound, read by the routes too (R/es_from_MANN_WHITNEY.R), never a copy of it:
  #   - a U above n_exp x n_nexp: [INVALID], set to missing (the route gives nothing from it). A
  #     sum of ranks, such as the Wilcoxon W of SPSS, entered as U is the probable cause;
  #   - a z (or a z of the changes) whose |z| is above sqrt(N - 1), at the end of the rounding of
  #     its printing nearer to 0: [INVALID], set to missing. No Mann-Whitney z without the
  #     continuity correction exceeds it, ties included;
  #   - a p-value whose |z| is above sqrt(N - 1): [UNUSUAL], data kept, the route gives nothing
  #     (an exact p-value near complete separation is a true value the normal approximation
  #     cannot read); above the |z| of complete separation without ties: [UNUSUAL], data kept,
  #     the estimate kept and said to be overstated (decision 7).
  num69 <- function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
  ne69 <- num69("n_exp"); nn69 <- num69("n_nexp")
  b69 <- .mann_whitney_z_bounds(ne69, nn69)
  fmt69 <- function(v) format(signif(v, 7), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  sz69 <- function(i) sprintf("%s and %s", fmt69(ne69[i]), fmt69(nn69[i]))
  # (the U, the z and the p-value of a test of the changes are read the same way, 2026-12-01)
  for (uc69 in intersect(c("mann_whitney_u", "mann_whitney_u_change"), colnames(x))) {
    u69 <- num69(uc69)
    bad <- which(is.finite(u69) & is.finite(ne69) & is.finite(nn69) & ne69 > 0 & nn69 > 0 &
                 u69 > ne69 * nn69)
    for (i in bad) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] '%s' = %s is above n_exp x n_nexp = %s, the largest U two groups of ",
        "%s allow%s. A sum of ranks, such as the Wilcoxon W of SPSS, entered as U gives such a value"),
        uc69, fmt69(u69[i]), fmt69(ne69[i] * nn69[i]), sz69(i), if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(bad)) x[[uc69]][bad] <- NA_real_
  }
  for (zc in intersect(c("mann_whitney_z", "mann_whitney_z_change"), colnames(x))) {
    az69 <- .mann_whitney_abs_z(x[[zc]], "z", ne69, nn69)
    bad <- which(.mann_whitney_z_zone(az69$low, ne69, nn69) %in% "above_max")
    for (i in bad) {
      dz <- .cross_digits(az69$z[i], b69$max[i], below = FALSE)
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] '%s' = %s: |z| is above sqrt(N - 1) = %s, the largest Mann-Whitney z two groups ",
        "of %s allow%s"), zc, fmt69(num69(zc)[i]), formatC(b69$max[i], digits = dz, format = "f"),
        sz69(i), if (correct_inputs) ", set to missing" else ""))
    }
    if (correct_inputs && length(bad)) x[[zc]][bad] <- NA_real_
  }
  for (pp69 in list(c("mann_whitney_pval", "mann_whitney_pval_exact"),
                    c("mann_whitney_pval_change", "mann_whitney_pval_change_exact"))) {
    pc69 <- pp69[1]
    ec69 <- pp69[2]
    if (!pc69 %in% colnames(x)) next
    # the messages are written for the p-value of the scores and renamed for that of the changes
    ren69 <- function(msg) {
      gsub("'mann_whitney_pval_exact'", paste0("'", ec69, "'"),
           gsub("'mann_whitney_pval'", paste0("'", pc69, "'"), msg, fixed = TRUE), fixed = TRUE)
    }
    az69 <- .mann_whitney_abs_z(x[[pc69]], "p", ne69, nn69)
    zone69 <- .mann_whitney_z_zone(az69$low, ne69, nn69)
    # A p-value said to be exact (mann_whitney_pval_exact, question 7 of the batch, the
    # maintainer's answer of 2026-11-29) is read through the exact distribution of U by the route,
    # with the function read here (.mann_whitney_exact_u()): such a row is not read through the
    # normal approximation, so the two notes below do not concern it, and a p-value below the
    # smallest exact p-value of the two groups gives no effect size. Above
    # .mann_whitney_exact_max_n per group ("not_read") the normal reading and its notes stay.
    # (.check_data() has typed the column logical, a blank FALSE: read as it stands, so that the
    # input checks take no dependency on the reading of the cells)
    exact69 <- if (ec69 %in% colnames(x)) {
      x[[ec69]] %in% TRUE
    } else rep(FALSE, n)
    ex69 <- list(status = rep(NA_character_, n))
    if (any(exact69)) {
      ex69 <- .mann_whitney_exact_u(ifelse(exact69, x[[pc69]], NA_real_), ne69, nn69)
    }
    read_exact69 <- ex69$status %in% c("ok", "below_min")
    # The two notes below advise 'mann_whitney_pval_exact' = TRUE only where the exact
    # distribution of U gives the p-value back ("ok"). Below the smallest exact p-value of the two
    # groups the p-value cannot be exact, and the notes say so; above .mann_whitney_exact_max_n
    # per group the column changes nothing (yG-06 of the verification of the change-t and
    # Mann-Whitney batches, 2026-11-29: at 5 and 5, p = 0.0036, the advice followed removed the
    # estimate)
    zone_rows69 <- !is.na(zone69) & !read_exact69 & !exact69
    exn69 <- list(status = rep(NA_character_, n))
    if (any(zone_rows69)) {
      exn69 <- .mann_whitney_exact_u(ifelse(zone_rows69, x[[pc69]], NA_real_), ne69, nn69)
    }
    advice69 <- ifelse(zone_rows69 & exn69$status %in% "ok",
                       ", or set 'mann_whitney_pval_exact' to TRUE if the p-value is exact", "")
    p_min69 <- function(i) format(signif(2 / choose(round(ne69[i]) + round(nn69[i]), round(ne69[i])), 3),
                                  trim = TRUE, scientific = FALSE)
    for (i in which(!is.na(zone69) & !read_exact69)) {
      thr <- if (zone69[i] == "above_max") b69$max[i] else b69$no_ties[i]
      dz <- .cross_digits(az69$z[i], thr, below = FALSE)
      fz <- function(v) formatC(v, digits = dz, format = "f")
      row_issues[[i]] <- c(row_issues[[i]], ren69(if (exn69$status[i] %in% "below_min") {
        if (zone69[i] == "above_max") {
          sprintf(paste0(
            "[UNUSUAL] 'mann_whitney_pval' = %s gives |z| = %s, above sqrt(N - 1) = %s, the largest z ",
            "the normal approximation of a Mann-Whitney test of two groups of %s reaches, and it is ",
            "below %s, the smallest exact p-value of these groups. It gives no effect size, check ",
            "the p-value and the group sizes, or enter U or z if the study reports them"),
            fmt69(x[[pc69]][i]), fz(az69$z[i]), fz(thr), sz69(i), p_min69(i))
        } else {
          sprintf(paste0(
            "[UNUSUAL] 'mann_whitney_pval' = %s gives |z| = %s, above %s, the largest z a ",
            "Mann-Whitney test of two groups of %s reaches without tied scores, and it is below %s, ",
            "the smallest exact p-value of these groups, so it is not exact: probably a p-value ",
            "corrected for many tied scores. Enter U or z if the study reports them"),
            fmt69(x[[pc69]][i]), fz(az69$z[i]), fz(thr), sz69(i), p_min69(i))
        }
      } else if (zone69[i] == "above_max") {
        sprintf(paste0(
          "[UNUSUAL] 'mann_whitney_pval' = %s gives |z| = %s, above sqrt(N - 1) = %s, the largest z ",
          "the normal approximation of a Mann-Whitney test of two groups of %s reaches: probably an ",
          "exact p-value near complete separation. It gives no effect size, enter U or z if the ",
          "study reports them%s"), fmt69(x[[pc69]][i]), fz(az69$z[i]), fz(thr), sz69(i),
          advice69[i])
      } else {
        sprintf(paste0(
          "[UNUSUAL] 'mann_whitney_pval' = %s gives |z| = %s, above %s, the largest z a ",
          "Mann-Whitney test of two groups of %s reaches without tied scores: probably an exact ",
          "p-value near complete separation, which overstates the effect size. Enter U or z if the ",
          "study reports them%s"), fmt69(x[[pc69]][i]), fz(az69$z[i]), fz(thr), sz69(i),
          advice69[i])
      }))
    }
    for (i in which(ex69$status %in% "below_min")) {
      p_min <- 2 / choose(round(ne69[i]) + round(nn69[i]), round(ne69[i]))
      row_issues[[i]] <- c(row_issues[[i]], ren69(sprintf(paste0(
        "[INVALID] 'mann_whitney_pval' = %s is below %s, the smallest exact p-value a Mann-Whitney ",
        "test of two groups of %s gives, so this exact p-value ('mann_whitney_pval_exact' = TRUE) ",
        "gives no effect size. Check the p-value and the group sizes, or leave ",
        "'mann_whitney_pval_exact' blank if the p-value is not exact"),
        fmt69(x[[pc69]][i]), format(signif(p_min, 3), trim = TRUE, scientific = FALSE),
        sz69(i))))
    }
  }

  # V71: a U further from n_exp x n_nexp / 2 than the z or the p-value of the same test allows (lot 4 of
  # 2.0.2, yG-02, the maintainer's answer (c) of 2026-12-04). A Wilcoxon W of SPSS (the sum of the ranks of
  # the smaller group, of the group named last at equal sizes) entered as U passes V69 when that group has
  # the lower ranks, and gives a wrong |z|. On a row that also gives the z or the p-value of the test, the
  # U is named when its distance from n_exp n_nexp / 2, less the rounding of its printing, exceeds the
  # distance the other statistic allows (|z| at the end of its rounding farther from 0, times the SD of U
  # without the tie correction) by more than 0.5 SD of U. Ties and the continuity correction can only make
  # the printed |z| larger or move U by 0.5, so a correct pair never crosses it: 0 of 2000 correct pairs
  # named in each of 72 cells (SPSS's U with its Z or p, R's W with its p, normal, 5-point and
  # zero-inflated binary scores, 5 to 100 per group, d 0 to 1; audit/2026-11-30-v202/lot4/20_w_grid.txt,
  # the one setting tried). It sees a W that overstates |z|, not one that understates it, and not a W of a
  # group much smaller than the other (5 against 50). A p-value printed as a bound gives no distance. Data
  # kept: the U or the other statistic is wrong, and which one is not known.
  for (st71 in list(c(u = "mann_whitney_u", z = "mann_whitney_z", p = "mann_whitney_pval"),
                    c(u = "mann_whitney_u_change", z = "mann_whitney_z_change",
                      p = "mann_whitney_pval_change"))) {
    if (!st71[["u"]] %in% colnames(x)) next
    u71 <- num69(st71[["u"]]); z71 <- num69(st71[["z"]]); p71 <- num69(st71[["p"]])
    s71 <- sqrt(ne69 * nn69 * (ne69 + nn69 + 1) / 12)
    ok71 <- is.finite(u71) & is.finite(ne69) & is.finite(nn69) & ne69 > 0 & nn69 > 0 &
      u71 >= 0 & u71 <= ne69 * nn69 & is.finite(s71) & s71 > 0
    a_u71 <- abs(u71 - ne69 * nn69 / 2) - .print_pad_vec(u71)
    z_from_z71 <- ifelse(is.finite(z71), abs(z71) + .print_pad_vec(z71), NA_real_)
    p_read71 <- is.finite(p71) & p71 > 0 & p71 < 1 & !.pval_is_bound(p71)
    pp71 <- ifelse(p_read71, pmax(p71 - .mann_whitney_p_pad(p71), 1e-300), NA_real_)
    z_from_p71 <- ifelse(p_read71, stats::qnorm(pp71 / 2, lower.tail = FALSE), NA_real_)
    z_other71 <- pmax(z_from_z71, z_from_p71, na.rm = TRUE)
    hit71 <- which(ok71 & is.finite(z_other71) & (a_u71 - z_other71 * s71) / s71 > 0.5)
    for (i in hit71) {
      src <- if (is.finite(z_from_z71[i]) && (!is.finite(z_from_p71[i]) || z_from_z71[i] >= z_from_p71[i])) {
        sprintf("'%s' = %s", st71[["z"]], fmt69(z71[i]))
      } else sprintf("'%s' = %s", st71[["p"]], fmt69(p71[i]))
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] '%s' = %s is further from n_exp x n_nexp / 2 = %s than %s allows: |z| = %.2f from ",
        "the U, %.2f from the other statistic. A Wilcoxon W of SPSS (the sum of the ranks of one group) ",
        "entered as U gives such a gap: U = W - n (n + 1) / 2, n the size of the group whose ranks are summed"),
        st71[["u"]], fmt69(u71[i]), fmt69(ne69[i] * nn69[i] / 2), src,
        abs(u71[i] - ne69[i] * nn69[i] / 2) / s71[i],
        if (grepl("_pval", src, fixed = TRUE)) stats::qnorm(p71[i] / 2, lower.tail = FALSE) else abs(z71[i])))
    }
  }

  # The standard error of md_change, read by V70 and by M2 below (2.0.2, the music-therapy audit of
  # 2026-12-03; gate decided by the maintainer on 2026-12-03): its SE, else its interval (t with
  # N - 2 df, else 1.96), else its p-value (a bound such as 0.001 gives none). A difference of the
  # mean changes estimated by a model (adjusted for the baseline, or on the completers beside the
  # baseline means of all participants) differs from the changes of the printed means. Measured on a
  # grid (audit/2026-12-03-m1m2/out/08_m2_gates.txt): the 5% rule of V70 named 57% of correct
  # baseline-adjusted differences (up to 97% in a cell); a gap of 3 standard errors named 2.8% of the
  # correct rows of a completers' model at n = 10, r = 0.9; a gap of 4 (`m2_z`) 0.8% at most in a
  # cell, and sees 46% of the differences of the wrong sign. So wherever md_change has a standard
  # error the gap is read in standard errors, beyond `m2_z` and beyond the rounding.
  m2_z <- 4
  m2_num <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
  ne2 <- m2_num("n_exp"); nn2 <- m2_num("n_nexp")
  df2 <- ifelse(is.finite(ne2) & is.finite(nn2) & ne2 >= 2 & nn2 >= 2, ne2 + nn2 - 2, NA_real_)
  md2 <- m2_num("md_change"); se2 <- m2_num("md_change_se")
  w2 <- abs(m2_num("md_change_ci_up") - m2_num("md_change_ci_lo"))
  se2 <- ifelse(is.finite(se2) & se2 > 0, se2,
                ifelse(is.finite(w2) & w2 > 0, w2 / (2 * ifelse(is.finite(df2), suppressWarnings(stats::qt(0.975, df2)), stats::qnorm(0.975))),
                       NA_real_))
  p2 <- m2_num("md_change_pval")
  t_p2 <- ifelse(is.finite(p2) & p2 > 0 & p2 < 1 & !.pval_is_bound(p2),
                 suppressWarnings(stats::qt(p2 / 2, ifelse(is.finite(df2), df2, Inf), lower.tail = FALSE)), NA_real_)
  se2 <- ifelse(is.finite(se2), se2, ifelse(is.finite(t_p2) & t_p2 > 0, abs(md2) / t_p2, NA_real_))
  fmt2 <- function(v) format(signif(v, 7), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)

  # V70: a difference of the mean changes (md_change) that is not the difference of the two mean
  # changes entered beside it (decision 12 of the maintainer, 2026-12-01). Where md_change has a
  # standard error, an interval or a p-value, the gap is read in its standard errors, beyond `m2_z`
  # and the rounding (the maintainer, 2026-12-03: on the music-therapy sheet the 5% rule named 5 of 18
  # rows, all within one standard error, the gap a model's estimate gives); otherwise the rule of
  # cD-02 (.change_off_means()): beyond 5% and beyond the rounding of the printed values. The route
  # reads md_change, so the data are kept. Two values of opposite signs are the sign contradiction
  # the route refuses and convert_df() names, not repeated here. Under the measures the route gives;
  # the leading quoted 'md_change' routes the message to the crude scope.
  if (cd_measure_ok && all(c("md_change", "mean_change_exp", "mean_change_nexp") %in% colnames(x))) {
    md70 <- md2
    me70 <- suppressWarnings(as.numeric(x$mean_change_exp))
    mn70 <- suppressWarnings(as.numeric(x$mean_change_nexp))
    d70 <- me70 - mn70
    ok70 <- is.finite(md70) & is.finite(d70) & !(md70 != 0 & d70 != 0 & sign(md70) != sign(d70))
    gate70 <- is.finite(se2) & se2 > 0
    pad70 <- .print_pad(md70) + .print_pad(me70) + .print_pad(mn70)
    off70 <- ok70 & ifelse(gate70, abs(md70 - d70) > pmax(m2_z * se2, pad70),
                           .change_off_means(md70, d70, .print_pad(md70), .print_pad(me70) + .print_pad(mn70)))
    for (i in which(off70 %in% TRUE)) {
      row_issues[[i]] <- c(row_issues[[i]], if (gate70[i]) {
        sprintf(paste0(
          "[UNUSUAL] 'md_change' = %s differs from 'mean_change_exp' - 'mean_change_nexp' = %s ",
          "by %s standard errors of 'md_change'. The effect size is computed from 'md_change': ",
          "check which of the two the study prints"), fmt2(md70[i]), fmt2(d70[i]),
          format(round(abs(md70[i] - d70[i]) / se2[i], 1), nsmall = 1))
      } else {
        sprintf(paste0(
          "[UNUSUAL] 'md_change' = %s differs from 'mean_change_exp' - 'mean_change_nexp' = %s ",
          "beyond the rounding of the printed values. The effect size is computed from 'md_change': ",
          "check which of the two the study prints"), fmt2(md70[i]), fmt2(d70[i]))
      })
    }
  }

  # M2 (2.0.2, the music-therapy audit of 2026-12-03): where the two mean changes are not entered,
  # V70 and the sign check of the routes of the changes read the difference of the changes of the
  # pre/post means of the two groups, (mean_exp - mean_pre_exp) - (mean_nexp - mean_pre_nexp),
  # beyond `m2_z` standard errors of md_change (above) and beyond the rounding. Data kept, under the
  # measures the routes of the changes give; the leading quoted column routes the message to the
  # crude scope.
  if (cd_measure_ok) {
    me2 <- m2_num("mean_change_exp"); mn2 <- m2_num("mean_change_nexp")
    m0e2 <- m2_num("mean_pre_exp"); m1e2 <- m2_num("mean_exp"); m0n2 <- m2_num("mean_pre_nexp"); m1n2 <- m2_num("mean_nexp")
    pp2 <- ifelse(is.finite(me2) & is.finite(mn2), NA_real_, (m1e2 - m0e2) - (m1n2 - m0n2))
    pp2_pad <- .print_pad(m0e2) + .print_pad(m1e2) + .print_pad(m0n2) + .print_pad(m1n2)
    pp_txt <- "the difference of the changes of the pre/post means, ('mean_exp' - 'mean_pre_exp') - ('mean_nexp' - 'mean_pre_nexp')"
    # (a) a difference of the mean changes, read in its standard errors
    gap2 <- abs(md2 - pp2)
    on2 <- which(is.finite(md2) & is.finite(pp2) & is.finite(se2) & se2 > 0 &
                   gap2 > pmax(m2_z * se2, .print_pad(md2) + pp2_pad))
    for (i in on2) {
      opp <- md2[i] != 0 && abs(pp2[i]) > pp2_pad[i] && sign(md2[i]) != sign(pp2[i])
      row_issues[[i]] <- c(row_issues[[i]], if (opp) {
        sprintf("[UNUSUAL] Sign of 'md_change' (%s) disagrees with %s = %s: one of them is wrong",
                fmt2(md2[i]), pp_txt, fmt2(pp2[i]))
      } else {
        sprintf(paste0("[UNUSUAL] 'md_change' = %s differs from %s = %s, by %s standard errors of ",
                       "'md_change'. The effect size is computed from 'md_change': check which of the two ",
                       "the study prints"), fmt2(md2[i]), pp_txt, fmt2(pp2[i]),
                format(round(gap2[i] / se2[i], 1), nsmall = 1))
      })
    }
    # (b) a t, a d or a g of the changes, signed: of the sign opposite to the difference of the changes
    # of the means, beyond the rounding, and so far that the two differences are more than m2_z
    # standard errors apart (2 |t| > m2_z, the t of the statistic read on that difference)
    sqm2 <- sqrt(1 / ne2 + 1 / nn2)
    jj2 <- suppressWarnings(.d_j(df2))
    for (cc in c("student_t_change", "cohen_d_change", "hedges_g_change")) {
      v2 <- m2_num(cc)
      # a d or g of the raw-score type is the change-score d times sqrt(2 (1 - r)), below it for r
      # above 0.5: read as a change-score d, its t is the smaller and the rule the more cautious
      t2 <- switch(cc, student_t_change = v2, cohen_d_change = v2 / sqm2, hedges_g_change = v2 / jj2 / sqm2)
      on2 <- which(is.finite(v2) & v2 != 0 & is.finite(pp2) & abs(pp2) > pp2_pad &
                     sign(v2) != sign(pp2) & is.finite(t2) & 2 * abs(t2) > m2_z)
      for (i in on2) {
        row_issues[[i]] <- c(row_issues[[i]], sprintf(
          "[UNUSUAL] Sign of '%s' (%s) disagrees with %s = %s: one of them is wrong",
          cc, fmt2(v2[i]), pp_txt, fmt2(pp2[i])))
      }
    }
  }

  # The sign of a change statistic of one group against the change of its pre/post means (2.0.3,
  # lot 3, uC-01): .paired_sign_vs_means(), [UNUSUAL], data kept, under the measures its routes give
  ps_msgs <- .paired_sign_vs_means(x, measure)
  for (i in which(lengths(ps_msgs) > 0)) row_issues[[i]] <- c(row_issues[[i]], ps_msgs[[i]])

  # V26: within-subject measure but reported CI matches the independent-groups SE
  # implied critical value compared to z and t. warn only
  #
  # The check is stated as needing no assumed pre-post correlation, and that is true
  # only above a band. For a CORRECTLY computed paired interval the implied critical
  # value is qt(.975, n-1) * sqrt(1 - r), which re-enters the z/t band whenever r is
  # low: measured, it false-fires for r below about 0.135 as n grows and up to r = 0.33
  # at n = 11, i.e. on exactly the outcomes (biomarkers, single-item VAS, symptom
  # counts) where a paired analysis is least redundant. Those are thresholds on the
  # population correlation: the sample correlation of a correct row varies around it,
  # and measured on correct rows printed to two decimals V26 fired on 21 to 98% of them
  # at a true r of 0 and on about 30% at 0.3 or 0.5 for n of 5 to 10 (uE-06, 2.0.3),
  # hence the reading on the pool below.
  #
  # Remedy taken: where the row supplies its own r_pre_post, reconstruct the paired SE
  # too and stand down when the reported half-width is ALSO consistent with it -- fire
  # only when the interval matches the independent-groups SE and does not match the
  # paired one. Rows that supply no r_pre_post keep the r-free behaviour, since there
  # is nothing to reconstruct with (defaulting r here would reintroduce the assumption
  # the check is advertised as not making).
  within_meas <- !is.null(measure) && tolower(measure) %in% c("mdw", "dw", "gw")
  if (within_meas) {
    z_crit <- stats::qnorm(0.975)
    r_pp_exp  <- if ("r_pre_post_exp" %in% colnames(x)) {
      suppressWarnings(as.numeric(x[["r_pre_post_exp"]]))
    } else rep(NA_real_, n)
    r_pp_nexp <- if ("r_pre_post_nexp" %in% colnames(x)) {
      suppressWarnings(as.numeric(x[["r_pre_post_nexp"]]))
    } else rep(NA_real_, n)
    # Read on the pool (uE-06, 2.0.3): a correct paired interval at a low sample correlation is the same number as
    # an independent-groups one, so a lone row says little. [UNUSUAL] where three rows at least and three quarters
    # of the rows V26 can read in the pool (flag_group) match, or every row of a pool of fewer than three (E11's
    # rule for two independent groups, B1 of 2026-10-11), [INFO] elsewhere.
    m26 <- list(crude = rep(FALSE, n), adj = rep(FALSE, n))
    ev26 <- list(crude = rep(FALSE, n), adj = rep(FALSE, n))
    msg26 <- list(crude = rep(NA_character_, n), adj = rep(NA_character_, n))
    for (sfx in c("crude", "adj")) {
      lo_col <- paste0("user_ci_lo_", sfx)
      up_col <- paste0("user_ci_up_", sfx)
      need26 <- c(lo_col, up_col, "mean_sd_exp", "mean_sd_nexp", "n_exp", "n_nexp")
      if (!all(need26 %in% colnames(x))) next
      for (i in seq_len(n)) {
        lo  <- suppressWarnings(as.numeric(x[[lo_col]][i]))
        up  <- suppressWarnings(as.numeric(x[[up_col]][i]))
        sde <- suppressWarnings(as.numeric(x[["mean_sd_exp"]][i]))
        sdn <- suppressWarnings(as.numeric(x[["mean_sd_nexp"]][i]))
        ne  <- suppressWarnings(as.numeric(x[["n_exp"]][i]))
        nn  <- suppressWarnings(as.numeric(x[["n_nexp"]][i]))
        if (any(is.na(c(lo, up, sde, sdn, ne, nn)))) next
        # within-subject signature: equal arm n; need usable SDs and a real CI
        if (ne != nn || ne < 2 || sde <= 0 || sdn <= 0 || up <= lo) next
        indep_se <- sqrt(sde^2 / ne + sdn^2 / nn)
        if (!is.finite(indep_se) || indep_se <= 0) next
        implied_crit <- ((up - lo) / 2) / indep_se
        ev26[[sfx]][i] <- TRUE
        t_crit <- stats::qt(0.975, ne + nn - 2)
        matches <- (abs(implied_crit - z_crit) / z_crit <= paired_as_indep_tol) ||
                   (abs(implied_crit - t_crit) / t_crit <= paired_as_indep_tol)
        # Suppress a match that the row's OWN reported correlation explains: with
        # sd_diff = sqrt(sd1^2 + sd2^2 - 2 r sd1 sd2) the paired SE is sd_diff/sqrt(n)
        # and a correct paired interval implies qt(.975, n-1) on it.
        if (isTRUE(matches)) {
          r_i <- if (!is.na(r_pp_exp[i])) r_pp_exp[i] else r_pp_nexp[i]
          if (!is.na(r_i) && is.finite(r_i) && abs(r_i) < 1) {
            var_d <- sde^2 + sdn^2 - 2 * r_i * sde * sdn
            if (is.finite(var_d) && var_d > 0) {
              paired_se <- sqrt(var_d) / sqrt(ne)
              crit_paired <- ((up - lo) / 2) / paired_se
              t_paired <- stats::qt(0.975, ne - 1)
              if ((abs(crit_paired - z_crit) / z_crit <= paired_as_indep_tol) ||
                  (abs(crit_paired - t_paired) / t_paired <= paired_as_indep_tol)) {
                matches <- FALSE
              }
            }
          }
        }
        if (isTRUE(matches)) {
          m26[[sfx]][i] <- TRUE
          # The leading quoted column is load-bearing: .v_flag_matches_scope() routes
          # a Tier-1 message on the FIRST quoted token and returns TRUE for BOTH
          # scopes when it finds none, so without it a flag raised from the adjusted
          # user CI was copied verbatim into flags_crude, where no user CI exists.
          msg26[[sfx]][i] <- sprintf("[UNUSUAL] Within-subject design (%s) but the reported CI in '%s' matches an independent-groups SE (n_exp = n_nexp = %g, implied critical value %.2f). Paired pre/post data analysed as two independent groups overestimates the variance - verify the SE formula (a paired/within-subject SE should be used). A pre-post correlation near 0 gives the same interval, with no error",
                    tolower(measure), lo_col, ne, implied_crit)
        }
      }
      gk26 <- if (isTRUE(enable_cross_row)) v_group_key else as.character(seq_len(n))
      for (g in unique(gk26[ev26[[sfx]]])) {
        ev <- which(ev26[[sfx]] & gk26 == g)
        ind <- ev[m26[[sfx]][ev]]
        if (!length(ind)) next
        whole <- if (length(ev) >= 3L) length(ind) >= 3L && length(ind) >= 0.75 * length(ev) else
          length(ind) == length(ev)
        for (i in ind) {
          mm <- msg26[[sfx]][i]
          if (!whole) mm <- sub("[UNUSUAL] Within-subject design", "[INFO] Within-subject design", mm, fixed = TRUE)
          row_issues[[i]] <- c(row_issues[[i]], mm)
        }
      }
    }
  }

  # V9: possible change score entered as endpoint (small SD/|mean|)
  if (isTRUE(enable_informational)) {
    m_exp_col <- "mean_exp"; sd_exp_col <- "mean_sd_exp"
    m_nexp_col <- "mean_nexp"; sd_nexp_col <- "mean_sd_nexp"
    has_exp <- m_exp_col %in% colnames(x) && sd_exp_col %in% colnames(x)
    has_nexp <- m_nexp_col %in% colnames(x) && sd_nexp_col %in% colnames(x)

    for (i in seq_len(n)) {
      m_e <- if (has_exp) x[[m_exp_col]][i] else NA_real_
      s_e <- if (has_exp) x[[sd_exp_col]][i] else NA_real_
      m_n <- if (has_nexp) x[[m_nexp_col]][i] else NA_real_
      s_n <- if (has_nexp) x[[sd_nexp_col]][i] else NA_real_

      cv_e <- if (!is.na(m_e) && !is.na(s_e) && s_e > 0 && abs(m_e) > 0) s_e / abs(m_e) else NA_real_
      cv_n <- if (!is.na(m_n) && !is.na(s_n) && s_n > 0 && abs(m_n) > 0) s_n / abs(m_n) else NA_real_

      # negative mean, small cv
      if (!is.na(cv_e) && !is.na(m_e) && m_e < 0 && cv_e < 0.3) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INFO] Possible change score as endpoint: '%s' = %g with small SD = %g (SD/|mean| = %s)",
                  m_exp_col, m_e, s_e, round(cv_e, 2)))
      }
      if (!is.na(cv_n) && !is.na(m_n) && m_n < 0 && cv_n < 0.3) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INFO] Possible change score as endpoint: '%s' = %g with small SD = %g (SD/|mean| = %s)",
                  m_nexp_col, m_n, s_n, round(cv_n, 2)))
      }

      # positive means: both cvs must be very small
      if (!is.na(cv_e) && !is.na(cv_n) &&
          !is.na(m_e) && m_e > 0 && !is.na(m_n) && m_n > 0 &&
          cv_e < 0.1 && cv_n < 0.1) {
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[INFO] Possible change scores as endpoint: both group means positive with very small SD/|mean| (exp: %s, nexp: %s)",
                  round(cv_e, 2), round(cv_n, 2)))
      }
    }
  }

  # V12: extreme sd ratio between arms (Kanukula 2024 #5)
  sd_pairs <- list(
    c("mean_sd_exp", "mean_sd_nexp"),
    c("mean_pre_sd_exp", "mean_pre_sd_nexp"),
    c("mean_change_sd_exp", "mean_change_sd_nexp"),
    c("ancova_mean_sd_exp", "ancova_mean_sd_nexp")
  )
  for (pair in sd_pairs) {
    if (!all(pair %in% colnames(x))) next
    sd1 <- x[[pair[1]]]; sd2 <- x[[pair[2]]]
    checkable <- which(!is.na(sd1) & !is.na(sd2) & sd1 > 0 & sd2 > 0)
    if (length(checkable) == 0) next
    ratio <- pmax(sd1[checkable], sd2[checkable]) / pmin(sd1[checkable], sd2[checkable])
    flagged <- checkable[ratio > sd_ratio_max]
    if (length(flagged) > 0) {
      for (i in flagged) {
        r <- max(sd1[i], sd2[i]) / min(sd1[i], sd2[i])
        # Quoted: .v_flag_matches_scope() routes on the first quoted token, and with
        # the names bare it finds none and copies the flag into BOTH scopes -- so the
        # ancova_mean_sd_* pair landed in flags_crude, where no ANCOVA estimate exists,
        # and the mean_sd_* pair in flags_adjusted.
        # the ratio beside its threshold at a precision that keeps it above (audit
        # 2026-11-07, mD-05: a ratio of 10.04 printed "10.0, threshold: 10")
        p12 <- .fmt_thr_pair(r, sd_ratio_max, below = FALSE)
        row_issues[[i]] <- c(row_issues[[i]],
          sprintf("[UNUSUAL] Extreme SD ratio between arms: '%s' = %g, '%s' = %g (ratio: %s, threshold: %s). Possible variance/SD confusion or extraction error",
                  pair[1], sd1[i], pair[2], sd2[i], p12[1], p12[2]))
      }
    }
  }

  # V14: identical sds across arms (Kanukula 2024 #22)
  if (isTRUE(enable_informational)) {
    for (pair in sd_pairs) {
      if (!all(pair %in% colnames(x))) next
      sd1 <- x[[pair[1]]]; sd2 <- x[[pair[2]]]
      identical_rows <- which(!is.na(sd1) & !is.na(sd2) & sd1 > 0 & sd2 > 0 &
                              sd1 == sd2)
      if (length(identical_rows) > 0) {
        for (i in identical_rows) {
          row_issues[[i]] <- c(row_issues[[i]],
            # quoted for the scope-routing reason given at V12 above
            sprintf("[INFO] Identical SDs across arms: '%s' = '%s' = %g. Verify this is not the pooled or between-group SD",
                    pair[1], pair[2], sd1[i]))
        }
      }
    }
  }

  # V17: identical means across arms
  if (isTRUE(enable_informational)) {
    mean_pairs <- list(
      c("mean_exp", "mean_nexp"),
      c("mean_pre_exp", "mean_pre_nexp"),
      c("mean_change_exp", "mean_change_nexp"),
      c("ancova_mean_exp", "ancova_mean_nexp")
    )
    for (pair in mean_pairs) {
      if (!all(pair %in% colnames(x))) next
      m1 <- x[[pair[1]]]; m2 <- x[[pair[2]]]
      identical_rows <- which(!is.na(m1) & !is.na(m2) & m1 == m2)
      if (length(identical_rows) > 0) {
        for (i in identical_rows) {
          row_issues[[i]] <- c(row_issues[[i]],
            # quoted for the scope-routing reason given at V12 above
            sprintf("[INFO] Identical means across arms: '%s' = '%s' = %g. Verify this is not a copy-paste error",
                    pair[1], pair[2], m1[i]))
        }
      }
    }
  }

  # V18: sd_baseline / sd_endpoint below threshold (df-weighted pooled sds)
  if (all(c("mean_pre_sd_exp", "mean_pre_sd_nexp",
            "mean_sd_exp",     "mean_sd_nexp",
            "n_exp", "n_nexp") %in% colnames(x))) {
    n_e <- x$n_exp; n_n <- x$n_nexp
    spre_e <- x$mean_pre_sd_exp; spre_n <- x$mean_pre_sd_nexp
    spost_e <- x$mean_sd_exp;    spost_n <- x$mean_sd_nexp
    checkable <- which(!is.na(spre_e) & !is.na(spre_n) &
                        !is.na(spost_e) & !is.na(spost_n) &
                        !is.na(n_e) & !is.na(n_n) &
                        spre_e > 0 & spre_n > 0 &
                        spost_e > 0 & spost_n > 0 &
                        n_e + n_n > 2)
    for (i in checkable) {
      sp_pre  <- sqrt(((n_e[i] - 1) * spre_e[i]^2 +
                       (n_n[i] - 1) * spre_n[i]^2) / (n_e[i] + n_n[i] - 2))
      sp_post <- sqrt(((n_e[i] - 1) * spost_e[i]^2 +
                       (n_n[i] - 1) * spost_n[i]^2) / (n_e[i] + n_n[i] - 2))
      q <- sp_pre / sp_post
      if (is.finite(q) && q < sd_ratio_bl_ep_min) {
        row_issues[[i]] <- c(row_issues[[i]],
          # The leading quoted 'mean_pre_sd_exp' is what routes this: it is a
          # crude-scope pre/post property and has nothing to say about the ANCOVA
          # estimate, but with no column named at all it was copied into both scopes.
          # the value and the threshold each at a precision that keeps them apart (a ratio
          # of 0.698 read "0.70 (below 0.70)": E-18's case, audit 2026-11-06 with nD-07)
          sprintf("[INFO] 'mean_pre_sd_exp'/'mean_pre_sd_nexp' over 'mean_sd_exp'/'mean_sd_nexp': SD_baseline / SD_endpoint = %s (below %s). Pre-post SMD formulas (Bonett, d_rm, d_av) target a baseline-SD-standardised estimand structurally different from the ANCOVA-on-endpoint-SD target at this variance regime - choice of estimand non-trivial",
                  .fmt_thr_pair(q, sd_ratio_bl_ep_min)[1], .fmt_thr_pair(q, sd_ratio_bl_ep_min)[2]))
      }
    }
  }

  # V72 (eS; 2.0.3, the false alarms of pre/post rows, decided by the maintainer on 2026-12-07, the
  # compensation of E14 read on the mean difference): on a row of two groups with three or four of
  # the pre/post SDs, an SD s that is about the median of the others (ref) divided by the square root
  # of its group size n: possibly a standard error entered as a standard deviation (Tendal et al.
  # 2009 list it among the extraction errors). Two gates, ln(ref / s) > ln 2 + w (well below the
  # others: ln 2 for SDs that legitimately differ) and |ln(s sqrt(n) / ref)| < ln 1.5 + w (about
  # ref / sqrt(n)), w = qnorm(0.999) sqrt(1 / (n - 1)) sampling SDs of a log SD ratio (the variance
  # of ln SD is 1 / (2 (n - 1)), the SD of a difference of two at most sqrt(1 / (n - 1)), cautious as
  # the pre and post SDs are correlated). The first gate reads s at the high end of its rounding (an
  # SD printed 2 can be 2.5: condition a of the maintainer's answer 2). Data kept, warn only, under
  # every measure (a property of the data, like V18 and V30). E14 read on the d used to see such
  # rows through the gap of the standardizers, which it no longer reads; on correct rows the rule
  # was measured before it was coded (audit/2026-12-07-fausses-alertes-prepost/MESURES.md). For a
  # baseline SD the message names the other cause: an inclusion criterion on this score narrows
  # the baseline SD (condition b of answer 2)
  v72_cols <- c("mean_pre_sd_exp", "mean_sd_exp", "mean_pre_sd_nexp", "mean_sd_nexp")
  if (n > 0L && all(c(v72_cols, "n_exp", "n_nexp") %in% colnames(x))) {
    v72_sd <- vapply(v72_cols, function(cl) suppressWarnings(as.numeric(x[[cl]])), numeric(n))
    if (!is.matrix(v72_sd)) v72_sd <- matrix(v72_sd, nrow = n, dimnames = list(NULL, v72_cols))
    v72_ne <- suppressWarnings(as.numeric(x$n_exp)); v72_nn <- suppressWarnings(as.numeric(x$n_nexp))
    for (i in seq_len(n)) {
      s <- v72_sd[i, ]
      ni <- c(v72_ne[i], v72_ne[i], v72_nn[i], v72_nn[i])
      if (sum(is.finite(s) & s > 0) < 3) next
      for (j in 1:4) {
        if (!is.finite(s[j]) || s[j] <= 0 || !is.finite(ni[j]) || ni[j] < 2) next
        oth <- s[-j]
        oth <- oth[is.finite(oth) & oth > 0]
        if (length(oth) < 2) next
        ref <- stats::median(oth)
        w <- stats::qnorm(0.999) * sqrt(1 / (ni[j] - 1))
        s_hi <- s[j] + .print_pad(s[j])
        if (log(ref / s_hi) > log(2) + w && abs(log(s[j] * sqrt(ni[j]) / ref)) < log(1.5) + w) {
          row_issues[[i]] <- c(row_issues[[i]], sprintf(
            "[UNUSUAL] '%s' = %s is about the other SDs of this row (median %s) divided by the square root of its group size (%s): possibly a standard error entered as a standard deviation%s",
            v72_cols[j], format(s[j]), format(signif(ref, 3)), format(ni[j]),
            if (startsWith(v72_cols[j], "mean_pre_sd")) ", or a baseline SD narrowed by an inclusion criterion on this score" else ""))
          break
        }
      }
    }
  }

  # V30: baseline statistic copied into the endpoint slot (Kanukula 2024 #9/#10).
  # Two timepoints from the same patients essentially never reproduce an
  # identical SD (or mean); an exact baseline<->endpoint tie signals a copy.
  # Complementary to V18, which tests the sd_baseline/sd_endpoint ratio and by
  # design ignores the ratio = 1.00 a copy produces. Warn only, data preserved,
  # always active (a high-specificity exact-equality check, like V24/V28).
  .v30_equal <- function(pre_col, post_col, positive_only) {
    if (!all(c(pre_col, post_col) %in% colnames(x))) return(rep(NA_real_, n))
    pre  <- suppressWarnings(as.numeric(x[[pre_col]]))
    post <- suppressWarnings(as.numeric(x[[post_col]]))
    ok <- !is.na(pre) & !is.na(post) & pre == post
    if (positive_only) ok <- ok & pre > 0
    ifelse(ok, post, NA_real_)
  }
  v30_sd_e <- .v30_equal("mean_pre_sd_exp",  "mean_sd_exp",  TRUE)
  v30_sd_n <- .v30_equal("mean_pre_sd_nexp", "mean_sd_nexp", TRUE)
  v30_mn_e <- .v30_equal("mean_pre_exp",     "mean_exp",     FALSE)
  v30_mn_n <- .v30_equal("mean_pre_nexp",    "mean_nexp",    FALSE)
  # The precision the row is printed at (jB-07 of the audit of the diff 0e78fae..0222fd2): a
  # stored value loses its trailing zeros (an SD printed 5.10 arrives as 5.1), so the decimals
  # of one value do not say how it was printed. The largest number of decimals of the row's
  # means and SDs, before and after, in both arms, is read instead (the rule of
  # .triplet_precision()), and a tied SD is read at it: 5.1 beside means of two decimals is
  # 5.10, three significant digits, where it counted two and a copy of it on one arm was not
  # named at all.
  v30_cols <- intersect(c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp",
                          "mean_pre_nexp", "mean_nexp", "mean_pre_sd_nexp", "mean_sd_nexp"),
                        colnames(x))
  v30_dec <- function(v) if (abs(v - round(v)) < 1e-9) 0L else .count_decimals(v)
  for (i in seq_len(n)) {
    sd_e <- v30_sd_e[i]; sd_n <- v30_sd_n[i]
    has_e <- !is.na(sd_e); has_n <- !is.na(sd_n)
    both_sd <- has_e && has_n
    if (!has_e && !has_n) next
    vals_i <-vapply(v30_cols, function(cc) suppressWarnings(as.numeric(x[[cc]][i])), numeric(1))
    dp_i <- max(c(0L, vapply(vals_i[is.finite(vals_i)], v30_dec, integer(1))))
    sig_at <- function(v) nchar(sub("^0+", "", gsub("[^0-9]", "", formatC(abs(v), format = "f",
                                                                         digits = dp_i))))
    # a lone-arm SD tie needs >= 2 decimals to be distinctive (integer SDs
    # collide by chance too often to flag on a single arm), read at the row's precision
    lone_val <- if (has_e && !has_n) sd_e else if (has_n && !has_e) sd_n else NA_real_
    fire <- both_sd || (!is.na(lone_val) && dp_i >= 2)
    if (!isTRUE(fire)) next
    # A tie on one arm of an SD printed with fewer than 3 significant digits is [INFO]
    # (decided by the maintainer, Q9, audit 2026-11-02b, E-08): two correlated timepoints
    # repeat such an SD by chance (5 to 16% of correct rows at an SD near 1 printed to two
    # decimals). The strong signatures stay [UNUSUAL]: both arms, or the same arm's mean
    # repeated too (a mean moves between two timepoints).
    # The same rule for a tie on both arms (decided by the maintainer, 2026-11-07, QI = A,
    # kM-11): [INFO] when every tied SD has fewer than 3 significant digits and no tied arm
    # repeats its mean. Correct SDs printed as integers tie on both arms by chance (25% of the
    # rows of a draw where the SD moves little, all [UNUSUAL] before).
    tied_sd <- c(if (has_e) sd_e, if (has_n) sd_n)
    # A repeated mean strengthens the tie only when it is printed finely against the SD of its
    # arm, SD / printing unit of the mean >= 100 (decided by the maintainer, 2026-11-16, QJ12,
    # jB-06; it replaced the 3 significant digits of the mean itself, 2026-11-13, question 2 of
    # F3). Whether a mean repeats by chance depends on its printing unit against the SD, not on
    # its own digits: a temperature of 36.8 (SD 0.4) printed to one decimal repeats as often as
    # an integer score of 6 (SD 4), and 33 to 71% of correct rows of such a variable carried the
    # [UNUSUAL]. Read at the row's precision, an SD of at least 100 units of the mean has three
    # significant digits itself, so such a tie is [UNUSUAL] by the rule of the SDs below, and a
    # repeated mean never turns a tie of SDs of fewer digits into one: 36.8 (SD 0.4) stays a note,
    # 82.43 (SD 14.2) an alarm.
    # A tie on one arm needs 4 significant digits for the [UNUSUAL] (decided by the maintainer,
    # 2026-11-22, QH3 of the broad audit of 59f8bb0, hC-06): an SD of 1.23 repeats by chance between
    # two timepoints correlated at 0.8 on 10% of correct rows at n = 100 per arm (the chance of a
    # tie per arm is about u sqrt(n - 1) / (sqrt(2 pi) SD sqrt(1 - r^2)), u the printing unit), and
    # 4 digits keep it at 1.2% at most over the same grid. A tie on both arms keeps 3 digits.
    sig_min30 <- if (both_sd) 3L else 4L
    weak30 <- all(vapply(tied_sd, sig_at, integer(1)) < sig_min30)
    # A tie of one arm's SD whose mean does not repeat is a note where it happens by chance on more than 0.5% of
    # correct rows of that arm at a pre-post correlation of 0.95 (the SD of the difference of two SDs of n is about
    # SD sqrt((1 - r^2) / (n - 1)), and a tie at the printing unit u has the probability u / (sqrt(2 pi) of it)):
    # large trials at a high correlation repeat their SD by chance (uE-03, 2.0.3).
    chance30 <- FALSE
    if (!weak30 && !both_sd) {
      arm30 <- if (has_e) "exp" else "nexp"
      mn_rep30 <- !is.na(if (has_e) v30_mn_e[i] else v30_mn_n[i])
      n30 <- if (paste0("n_", arm30) %in% colnames(x)) suppressWarnings(as.numeric(x[[paste0("n_", arm30)]][i])) else NA_real_
      if (!mn_rep30 && is.finite(n30) && n30 >= 2) {
        sdd30 <- lone_val * sqrt((1 - 0.95^2) / (n30 - 1))
        if (10^(-dp_i) / (sqrt(2 * pi) * sdd30) > 0.005) {
          weak30 <- TRUE
          chance30 <- TRUE
        }
      }
    }
    if (chance30) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INFO] Baseline SD repeated in the endpoint slot ('mean_sd_%s' = 'mean_pre_sd_%s' = %s). In a group ",
        "of %s, an SD printed to %d decimals can repeat by chance between two highly correlated timepoints, ",
        "but verify the endpoint (post-treatment) SD was not overwritten with the baseline SD"),
        arm30, arm30, format(lone_val, scientific = FALSE), format(n30, scientific = FALSE), dp_i))
      next
    }
    if (weak30) {
      parts_w <- c(if (has_e) sprintf("'mean_sd_exp' = 'mean_pre_sd_exp' = %s", format(sd_e, scientific = FALSE)),
                   if (has_n) sprintf("'mean_sd_nexp' = 'mean_pre_sd_nexp' = %s", format(sd_n, scientific = FALSE)))
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INFO] Baseline SD repeated in the endpoint slot (%s). %s with fewer ",
        "than %d significant digits can repeat by chance between two correlated timepoints, ",
        "but verify the endpoint (post-treatment) %s not overwritten with the baseline %s"),
        paste(parts_w, collapse = " and "), if (both_sd) "SDs printed" else "An SD printed",
        sig_min30, if (both_sd) "SDs were" else "SD was", if (both_sd) "SDs" else "SD"))
      next
    }
    # NB: no "; " anywhere in this message - the flag merge in .flag_es_quality
    # splits on "; ", so an internal one would shatter and mis-route the flag
    parts <- character(0)
    if (has_e) parts <- c(parts, sprintf("'mean_sd_exp' = 'mean_pre_sd_exp' = %s",
                                          format(sd_e, scientific = FALSE)))
    if (has_n) parts <- c(parts, sprintf("'mean_sd_nexp' = 'mean_pre_sd_nexp' = %s",
                                          format(sd_n, scientific = FALSE)))
    mean_note <- if (!is.na(v30_mn_e[i]) && !is.na(v30_mn_n[i])) {
      " (both group means are identical across timepoints too - almost certainly a copied baseline block)"
    } else {
      ""
    }
    row_issues[[i]] <- c(row_issues[[i]], sprintf(
      "[UNUSUAL] Baseline SD copied into endpoint slot (%s). Two timepoints from the same patients virtually never reproduce an identical SD - verify the endpoint (post-treatment) SD was not overwritten with the baseline SD%s",
      paste(parts, collapse = " and "), mean_note))
  }

  # V44: floor or ceiling effect in the response distribution, which is the property that
  # governs how wrong the (n, k) closed-form reliability variance is.
  #
  # It is not the category count. The obvious gate would be "dichotomous items are
  # bad", but over 20 response distributions (simulations study 11e) the number of
  # categories has Spearman rho = -0.16 with the variance error c, because what
  # matters is where the item mass sits rather than how many bins it is cut into.
  # Three five-point formats alone span c = 0.92 to 1.69. Item skew is never
  # reported, but a floor effect is visible in the reported total-score mean, and its
  # standardised position
  #
  #     floor_position = (scale_mean / n_items - item_min) / (item_max - item_min)
  #                    = (scale_mean - score_min_possible) / (score_max_possible - score_min_possible)
  # Use min(floor_position, 1 - floor_position): reversing every item's score leaves
  # the covariance matrix, reliability and its sampling variance unchanged.
  #
  # has rho = -0.96 and bands identically across C = 2, 3, 5 and 7 (aggregate 11e, both
  # n, read by audit script 64; the message quotes the analysed coefficient's own range):
  #               alpha                          omega
  #   < 0.20      c = 1.48-3.79, cov .665-.886   c = 1.56-4.28, cov .653-.876
  #   0.20-0.28   c = 1.06-1.42, cov .896-.937   c = 1.08-1.44, cov .895-.941
  #   >= 0.28     c = 0.86-1.04, cov .936-.965   c = 0.84-1.03, cov .939-.966
  #
  # The mean may be on another metric than the sum of the items (lot 3, D-16):
  # scale_metric = "item_mean" reads it as an item mean, "0-100" as a percentage of the
  # scale's range (the WHODAS: read as a sum score, its means gave five false [INVALID]
  # and one false [UNUSUAL] on the COLIVE sheet). "unspecified" (a cell saying it was not
  # reported, or unreadable: V61) skips the row rather than guess.
  #
  # item_min (scale_min until 2026-11-03), or the possible range of the score, is
  # required rather than defaulted. A 0-based instrument (PHQ-9, 0-3)
  # and a 1-based one (Likert, 1-5) differ by 1/(C-1), about 0.25, which spans two
  # bands, and the origin cannot be inferred from the mean: a moderate PHQ-9 sample
  # with an item mean of 1.67 reads as floor_position 0.22 under a 1-based assumption
  # when the truth is 0.56. Defaulting would false-alarm on one of the most common
  # instruments in the literature, so the check stays silent without item_min rather
  # than guessing.
  #
  # Warn only, data preserved: a floor effect is a property of the construct in that
  # population, not an extraction error. What it changes is which outputs to trust,
  # and the pooled coefficient is not among the casualties. Study 11c found that
  # pooling with the closed-form variance lands within 0.0095 of oracle-variance
  # pooling, while I2 is inflated by roughly 1 - 1/c even at zero true heterogeneity.
  # In general (lot 3, B3; audit script 61), with a true within-study variance c v the
  # REPORTED I2 overstates the one the true variances give by (c - 1)(1 - I2) -- that is,
  # 1 - I2_true = c (1 - I2_reported), exact at equal v and within about a point of REML
  # fits on unequal study sizes -- which is 1 - 1/c at zero heterogeneity. It is NOT
  # negligible above 90% in the severe band, as volet A proposed: alpha c = 1.48-3.79
  # gives 5 to 28 points at a reported 90% and 2 to 14 at 95%.
  if ("scale_mean" %in% colnames(x)) {
    rel_present <- rep(FALSE, n)
    uses_closed_form <- rep(FALSE, n)
    cf_row <- rep(NA_character_, n)                  # which coefficient the row carries
    # Scope the coefficient first: an unused alpha column must not describe the
    # precision of the omega being analysed (and vice versa). Read provenance from
    # the same calculator that sets the weight, so an incomplete/unusable CI, a
    # transformed endpoint, or an insufficient n cannot disagree with the flag.
    col_or_na <- function(nm) if (nm %in% colnames(x)) x[[nm]] else rep(NA_real_, n)
    for (cf in list(list(col = "cronbach_alpha", measure = "alpha", src = alpha_se_source,
                        scale = alpha_to_es, fun = es_from_cronbach_alpha),
                    list(col = "omega", measure = "omega", src = omega_se_source,
                        scale = omega_to_es, fun = es_from_omega))) {
      if (!is.null(measure) && !identical(measure, cf$measure)) next
      if (!cf$col %in% colnames(x)) next
      rel_present <- rel_present | !is.na(x[[cf$col]])
      cf_row[is.na(cf_row) & !is.na(x[[cf$col]])] <- cf$measure
      if (!identical(as.character(cf$src), "closed_form")) next
      arg_names <- c(cf$col, paste0(cf$col, c("_se", "_ci_lo", "_ci_up")),
                     "n_sample", "n_items")
      route_args <- setNames(lapply(arg_names, col_or_na), arg_names)
      route_args[[paste0(cf$measure, "_to_es")]] <- cf$scale
      route_args[[paste0(cf$measure, "_se_source")]] <- cf$src
      source <- do.call(cf$fun, route_args)[[paste0(cf$measure, "_se_source")]]
      uses_closed_form <- uses_closed_form | (!is.na(source) & source == "closed_form")
    }
    # measure = "sem" (audit 2026-09-27, C-6). Where the SEM that will be pooled is
    # SD x sqrt(1 - alpha or omega) and its standard error comes from the degrees of
    # freedom, the same floor governs how far that SE can be trusted. Measured on the 94
    # PHQ-9 samples of Wang et al. (BMJ 2026), whose bootstrap SEs are published: under
    # sem_df = "nk" the bootstrap SE ran 1.4 to 2.4 times the df-based one (10th-90th
    # percentile), the more so at a floor; under the default df = n - 1 it ran 0.79 times
    # it at the median of the < 0.20 band, but 3 of the 4 samples where it was too small
    # (up to 1.2 times) sat below 0.10. The route is read from the SEM routes themselves,
    # in the default hierarchy, so a row whose SEM is reported is left alone.
    sem_ic_df <- rep(FALSE, n)
    if (is.null(measure) || identical(measure, "sem")) {
      sel_sem <- .sem_selected_route(x, sem_to_es = sem_to_es, sem_df = sem_df)
      sem_ic <- sel_sem$route %in% c("sd_alpha", "sd_omega")
      rel_present <- rel_present | sem_ic
      sem_ic_df <- sem_ic & sel_sem$se_source %in% "df"
    }
    col_num <- function(nm) {
      if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
    }
    sm  <- col_num("scale_mean")
    ki  <- col_num("n_items")
    ncg <- col_num("n_response_categories")
    # The range of one item (metaDETECT bench, 2026-11-03: the column scale_min, read as
    # "the minimum of which score?", became item_min, and item_max joined it): item_min
    # and item_max, or item_min and n_response_categories (max = min + C - 1).
    smin <- col_num("item_min")
    imax <- col_num("item_max")
    imax[is.na(imax)] <- (smin + ncg - 1)[is.na(imax)]
    # The possible range of the score itself, on the metric of scale_mean: with both
    # bounds the position is (scale_mean - lo) / (hi - lo), the same number as the item
    # route for a sum of k items ((mean / k - min) / (max - min)), and it needs neither
    # the item range nor n_items, but it is read only where no metric is stated (Q2 = B,
    # below). Inverted bounds were set to missing by V67.
    s_lo <- col_num("score_min_possible"); s_hi <- col_num("score_max_possible")
    # the metric of the mean (normalised by convert_df(); a direct caller may pass raw
    # cells, hence the normaliser again, which is idempotent)
    metric <- if ("scale_metric" %in% colnames(x)) {
      .normalise_scale_metric(x[["scale_metric"]], warn = FALSE)
    } else rep("sum", n)
    # A metric the user states (item_mean, 0-100) decides the position, and the possible
    # range of the score is read only where none is stated (decided by the maintainer,
    # 2026-11-06, Q2 = B, nD-08): the same two columns bound mean_exp, mean_pre_exp...
    # (V67), which can be totals beside an item-mean scale_mean, and the range then called
    # a correct item mean [INVALID] with advice in the wrong direction. V67 (d) names a
    # range of the sum of the items beside scale_metric = 'item_mean'.
    has_rng <- !is.na(s_lo) & !is.na(s_hi) & s_hi > s_lo & !metric %in% c("item_mean", "0-100")
    # Under item_mean without the range of one item, the possible range of the score is
    # read as that of an item when scale_mean lies inside it, the metric data_extraction_sheet()
    # gives the range (decided by the maintainer, 2026-11-07, Q3 = B, mD-10): the floor
    # check fell silent on such rows. A mean outside it says nothing (the range can be that
    # of the sum of the items, which V67 (d) names), and V44 stays silent there.
    rng_as_item <- metric == "item_mean" & !(!is.na(smin) & !is.na(imax) & imax > smin) &
      !is.na(s_lo) & !is.na(s_hi) & s_hi > s_lo & !is.na(sm) &
      sm >= s_lo - 1e-12 & sm <= s_hi + 1e-12
    # Except where the mean lies inside the range divided by n_items too (decided by the
    # maintainer, 2026-11-07, QG, kB-05): for items starting at 0 every item mean on [0, c]
    # also lies in the range [0, k c] of their sum, so the range can be either, and V44 stays
    # silent (a PHQ-9 item mean of 1.0 beside the sum range 0-27 was placed at 0.04, a severe
    # floor, where its position on 0-3 is 0.33). The item reading stays where the mean falls
    # outside the divided range, or n_items is not known. One item: both readings coincide.
    rng_both <- rng_as_item & !is.na(ki) & ki > 1 &
      sm >= s_lo / ki - 1e-12 & sm <= s_hi / ki + 1e-12
    rng_as_item <- rng_as_item & !rng_both
    smin[rng_as_item] <- s_lo[rng_as_item]
    imax[rng_as_item] <- s_hi[rng_as_item]
    # What each metric needs to place the mean on the item scale: the sum score its item
    # count and the item range; an item mean the item range; a 0-100 score nothing (it
    # already is a percentage of the scale's range).
    need_items <- metric == "sum"
    need_scale <- metric %in% c("sum", "item_mean")
    # The out-of-range check below is arithmetic and holds
    # whatever the SE comes from (a reported SE is exactly the row that IS pooled with
    # a weight); only the band is conditional, and uses_closed_form gates it there.
    checkable <- which(rel_present & !is.na(sm) &
                         (has_rng | (metric %in% c("sum", "item_mean", "0-100") &
                                       (!need_items | (!is.na(ki) & ki > 0)) &
                                       (!need_scale | (!is.na(imax) & !is.na(smin) & imax > smin)))))
    for (i in checkable) {
      if (has_rng[i]) {
        if (sm[i] < s_lo[i] - 1e-12 || sm[i] > s_hi[i] + 1e-12) {
          row_issues[[i]] <- c(row_issues[[i]], sprintf(
            "[INVALID] Scale mean outside its own range: 'scale_mean' = %s is not within [%s, %s] given by 'score_min_possible' and 'score_max_possible' - check that the range is that of the score whose mean is entered (a total, not one item)",
            format(sm[i], scientific = FALSE), format(s_lo[i], scientific = FALSE),
            format(s_hi[i], scientific = FALSE)))
          next
        }
        position <- (sm[i] - s_lo[i]) / (s_hi[i] - s_lo[i])
      } else if (metric[i] == "0-100") {
        # a percentage of the scale's range: the standardised position is the mean / 100
        if (sm[i] < 0 || sm[i] > 100) {
          row_issues[[i]] <- c(row_issues[[i]], sprintf(
            "[INVALID] Scale mean outside its own range: 'scale_mean' = %s is not within [0, 100] implied by scale_metric = '0-100' - check the metric of the mean",
            format(sm[i], scientific = FALSE)))
          next
        }
        position <- sm[i] / 100
      } else {
        item_mean <- if (metric[i] == "sum") sm[i] / ki[i] else sm[i]
        smax <- imax[i]
        # An item mean outside the scale's own range is an unambiguous transcription
        # error, either an item mean entered where a total was asked for or the wrong
        # item_min. Report that rather than banding a meaningless position.
        if (item_mean < smin[i] || item_mean > smax) {
          row_issues[[i]] <- c(row_issues[[i]], if (metric[i] == "sum") sprintf(
            "[INVALID] Scale mean outside its own range: 'scale_mean'/'n_items' = %.3f is not within [%s, %s] implied by 'item_min' and 'item_max' (or 'n_response_categories') - check that 'scale_mean' is the total score mean (or record its metric in 'scale_metric') and that 'item_min' is the lowest score of one item",
            item_mean, format(smin[i], scientific = FALSE), format(smax, scientific = FALSE)) else sprintf(
            "[INVALID] Scale mean outside its own range: 'scale_mean' = %.3f, an item mean under scale_metric = 'item_mean', is not within [%s, %s] implied by 'item_min' and 'item_max' (or 'n_response_categories')",
            item_mean, format(smin[i], scientific = FALSE), format(smax, scientific = FALSE)))
          next
        }
        position <- (item_mean - smin[i]) / (smax - smin[i])
      }
      fp <- min(position, 1 - position)
      # The comparisons carry the 1e-12 slack of V2 / V3 / V28 (audit 2026-11-02b, E-18): a
      # position of exactly 0.2 is 0.19999999999999998 down one path (6 points over 10 items
      # on 0-3) and 0.20000000000000001 down another (20 on 0-100), and was banded by that
      # bit, printed "0.20, below 0.20". A position on a threshold is not below it.
      if (!is.finite(fp) || fp >= floor_position_mild - 1e-12) next
      # The out-of-range check above is arithmetic and applies whatever the SE comes
      # from; the band below is a statement about the closed-form variance only.
      if (!uses_closed_form[i] && !sem_ic_df[i]) next
      severe <- fp < floor_position_severe - 1e-12
      if (sem_ic_df[i]) {
        sem_nk <- identical(as.character(sem_df), "nk")
        # df = n - 1 is conservative except at a severe floor: it is reported only below
        # half the severe threshold (0.10 by default), where the BMJ samples in which it
        # was too small sat. On the COLIVE RCADS sheet a 0.20 gate put the note on 111 of
        # 303 SEM rows, most of them rows whose SE is conservative.
        sem_cut <- if (sem_nk) floor_position_mild else floor_position_severe / 2
        if (fp < sem_cut - 1e-12) {
          thr44 <- if (!sem_nk) sem_cut else if (severe) floor_position_severe else floor_position_mild
          # the threshold with its own decimals (nD-07): severe / 2 has three from 0.15
          p44 <- .fmt_thr_pair(fp, thr44)
          row_issues[[i]] <- c(row_issues[[i]], sprintf(
            "%s %s effect in the response distribution ('scale_mean' implies a standardised distance to the nearer endpoint of %s, below %s). %s",
            if (sem_nk && severe) "[UNUSUAL]" else "[INFO]",
            if (position <= .5) "Floor" else "Ceiling",
            p44[1], p44[2],
            if (sem_nk) paste0(
              "The SEM's standard error with sem_df = 'nk' ((n - 1)(k - 1) degrees of ",
              "freedom) assumes parallel, normally distributed items and is ",
              "too small on Likert items, the more so at a floor. Prefer sem_df = 'n'") else paste0(
              "The SEM's standard error with df = n - 1 is conservative at most floors, but ",
              "not at a severe one. Read this row's weight and interval with that in mind")))
        }
      }
      if (!uses_closed_form[i]) next
      # The message must contain no "; ", because .flag_es_quality splits the merged
      # flag string on "; " and an internal one would break the flag apart and
      # mis-route the pieces. The leading quoted 'scale_mean' is required too: the
      # scope router (.v_flag_matches_scope) reads the first quoted column name to
      # decide whether a flag belongs to the crude or the adjusted column under
      # split_adjusted, and a message quoting nothing matches every scope and is
      # duplicated into both. V23 documents the same rule.
      # The measured c and coverage by band (aggregate 11e, audit script 64) and the
      # I-squared overstatement (c - 1)(1 - I2) (audit script 61) left the message on
      # 2026-11-02: the maintainer ruled that user-visible text quotes no simulation
      # figures (a separate paper will). They are recorded in CLAUDE.md.
      is_omega <- identical(cf_row[i], "omega")
      thr44 <- if (severe) floor_position_severe else floor_position_mild
      p44 <- .fmt_thr_pair(fp, thr44)
      row_issues[[i]] <- c(row_issues[[i]], sprintf(
        "%s %s effect in the response distribution ('scale_mean' implies a standardised distance to the nearer endpoint of %s, below %s). The closed-form (n, k) %s standard error is too small here, which overstates I-squared, tau-squared and the prediction interval of the pool",
        if (severe) "[UNUSUAL]" else "[INFO]",
        if (position <= .5) "Floor" else "Ceiling",
        p44[1], p44[2],
        if (is_omega) "omega" else "alpha"))
    }
  }

  # V21: standardised baseline imbalance above threshold
  if (all(c("mean_pre_exp", "mean_pre_nexp",
            "mean_pre_sd_exp", "mean_pre_sd_nexp",
            "n_exp", "n_nexp") %in% colnames(x))) {
    checkable <- which(!is.na(x$mean_pre_exp) & !is.na(x$mean_pre_nexp) &
                        !is.na(x$mean_pre_sd_exp) & !is.na(x$mean_pre_sd_nexp) &
                        !is.na(x$n_exp) & !is.na(x$n_nexp) &
                        x$mean_pre_sd_exp > 0 & x$mean_pre_sd_nexp > 0 &
                        x$n_exp + x$n_nexp > 2)
    for (i in checkable) {
      sp_pre <- sqrt(((x$n_exp[i] - 1) * x$mean_pre_sd_exp[i]^2 +
                      (x$n_nexp[i] - 1) * x$mean_pre_sd_nexp[i]^2) /
                     (x$n_exp[i] + x$n_nexp[i] - 2))
      if (is.finite(sp_pre) && sp_pre > 0) {
        imb <- abs(x$mean_pre_exp[i] - x$mean_pre_nexp[i]) / sp_pre
        # 1e-12 slack as in V44 (E-18): 10.3 against 10.0 with an SD of 1 is
        # 0.30000000000000071 and 10.6 against 10.3 is 0.29999999999999893, the same
        # imbalance on either side of the threshold by one bit
        if (is.finite(imb) && imb > baseline_imbalance_max + 1e-12) {
          row_issues[[i]] <- c(row_issues[[i]],
            # Leading quoted column for the reason given at V18: this is computed
            # from the baseline arm means, a crude-scope property, and its own advice
            # is to prefer the ANCOVA statistics -- so duplicating it into
            # flags_adjusted told the reader to switch to the estimate in front of them.
            sprintf("[INFO] 'mean_pre_exp' vs 'mean_pre_nexp': |standardised baseline imbalance| = %s (above %s). Endpoint-only SMD formulas inherit ANCOVA omitted-variable bias of magnitude r * imb_std - ANCOVA-adjusted statistics recommended at this imbalance level",
                    .fmt_thr_pair(imb, baseline_imbalance_max, below = FALSE)[1],
                    .fmt_thr_pair(imb, baseline_imbalance_max, below = FALSE)[2]))
        }
      }
    }
  }

  # V22: ancova residual sd without cov_outcome_r; marginal back-transformation
  # 1/sqrt(1 - R^2) impossible
  ancova_resid_cols <- c("ancova_mean_sd_pooled",
                          "ancova_mean_sd_exp", "ancova_mean_sd_nexp",
                          "ancova_md_sd")
  any_ancova_sd <- rep(FALSE, n)
  for (col_name in ancova_resid_cols) {
    if (col_name %in% colnames(x)) {
      vals <- x[[col_name]]
      any_ancova_sd <- any_ancova_sd | (!is.na(vals) & vals > 0)
    }
  }
  cov_r_present <- if ("cov_outcome_r" %in% colnames(x)) {
    # back-transformation uses R^2, so negative r is fine; only |r| >= 1 invalid
    !is.na(x$cov_outcome_r) & abs(x$cov_outcome_r) < 1
  } else {
    rep(FALSE, n)
  }
  # present-but-unusable is a different user error from never-supplied, and the two
  # need different advice: one is "add the column", the other is "the value you gave
  # cannot be a correlation"
  # from the SNAPSHOT taken before V11/V34, which set an out-of-range or degenerate
  # value to NA under correct_inputs = TRUE and made this branch unreachable there
  cov_r_supplied <- if (!is.null(.cov_r_raw)) !is.na(.cov_r_raw) else rep(FALSE, n)
  flagged_v22 <- which(any_ancova_sd & !cov_r_present)
  # Not under a raw mean difference (audit 2026-11-02b, E-14): its standard error is the
  # residual SD x sqrt(1/n_exp + 1/n_nexp), in which R cancels, so the three residual-SD
  # routes pool such a row without cov_outcome_r. The back-transformation concerns the
  # standardized measures only.
  if (!is.null(measure) && length(measure) && isTRUE(measure[1] %in% c("md", "mdw"))) {
    flagged_v22 <- integer(0)
  }
  for (i in flagged_v22) {
    why <- if (isTRUE(cov_r_supplied[i])) {
      "cov_outcome_r is outside (-1, 1) and cannot be used"
    } else {
      "cov_outcome_r is missing"
    }
    # Which residual-SD column actually fired, quoted and leading: this is an
    # ANCOVA-scope property, and with no quoted column .v_flag_matches_scope() copied
    # it into flags_crude, where no back-transformation is being performed.
    which_sd <- "ancova residual SD"
    for (col_name in ancova_resid_cols) {
      if (col_name %in% colnames(x) && !is.na(x[[col_name]][i]) && x[[col_name]][i] > 0) {
        which_sd <- col_name
        break
      }
    }
    row_issues[[i]] <- c(row_issues[[i]], paste0(
      "[UNUSUAL] '", which_sd, "': ANCOVA residual SD provided but ", why,
      ". Residual SD is conditional on the covariate(s) - without a usable cov_outcome_r the",
      " marginal-scale back-transformation 1/sqrt(1 - R^2) cannot be applied and the",
      " standardized effect size is returned as NA. Supply the pooled within-group",
      " correlation between the outcome and the covariate(s)"))
    # The message ended "(Cochrane Handbook section 6.5.2.5 does not flag this step)":
    # 6.5.2.5 is about interquartile ranges and no section of 6.5.2 discusses ANCOVA, so
    # the reference informed nothing (audit 2026-11-02b, H-03).
  }

  # V23: identical stat block across different study_id (templated data);
  # same study_id skipped, full block required
  if (isTRUE(enable_cross_row) && n >= 2) {
    stat_blocks <- list(
      baseline = c("mean_pre_exp", "mean_pre_sd_exp", "mean_pre_nexp", "mean_pre_sd_nexp"),
      endpoint = c("mean_exp", "mean_sd_exp", "mean_nexp", "mean_sd_nexp"),
      change   = c("mean_change_exp", "mean_change_sd_exp", "mean_change_nexp", "mean_change_sd_nexp")
    )
    sid <- if ("study_id" %in% colnames(x)) as.character(x[["study_id"]]) else rep(NA_character_, n)
    for (bl_name in names(stat_blocks)) {
      cols <- stat_blocks[[bl_name]]
      cols <- cols[cols %in% colnames(x)]
      if (length(cols) < 3) next
      mat <- suppressWarnings(matrix(as.numeric(as.matrix(x[, cols, drop = FALSE])),
                                     nrow = n, dimnames = list(NULL, cols)))
      complete <- which(rowSums(!is.finite(mat)) == 0)
      if (length(complete) < 2) next
      fp <- vapply(complete, function(i)
        paste(format(mat[i, ], digits = 15, scientific = FALSE), collapse = "|"),
        character(1))
      for (key in unique(fp[duplicated(fp)])) {
        grp  <- complete[fp == key]
        vals <- mat[grp[1], ]
        # require >= templated_min_match non-integer values
        if (sum(vals != round(vals)) < templated_min_match) next
        for (i in grp) {
          others <- setdiff(grp, i)
          others <- others[is.na(sid[i]) | is.na(sid[others]) | sid[others] != sid[i]]
          if (length(others) == 0) next
          vals_txt <- paste(sprintf("'%s'=%s", cols, format(vals, scientific = FALSE)),
                            collapse = ", ")
          # [UNUSUAL] within one pool (flag_group, the whole dataset without it), [INFO]
          # between two pools (metaDETECT bench, 2026-11-03, point 2, chosen by the
          # maintainer): inside one forest a cloned block is a copy or one trial entered
          # twice (Gao 2025, Maneeton 2018b, Rodrigues 2020), while one trial entered in two
          # forests of an umbrella sheet under two labels repeats its block legitimately.
          # The search itself stays dataset-wide.
          same_pool <- others[v_group_key[others] == v_group_key[i]]
          other_pool <- setdiff(others, same_pool)
          if (length(same_pool)) {
            row_issues[[i]] <- c(row_issues[[i]], sprintf(
              paste0("[UNUSUAL] Identical %s summary statistics shared with %s (%s). ",
                     "Independent studies of one pool are unlikely to report the same ",
                     "multi-decimal means and SDs - verify this row was not copied from another ",
                     "study, or that both rows do not describe the same trial"),
              bl_name, paste(.row_ref(same_pool, sid), collapse = ", "), vals_txt))
          }
          if (length(other_pool)) {
            row_issues[[i]] <- c(row_issues[[i]], sprintf(
              paste0("[INFO] Identical %s summary statistics shared with %s, in another ",
                     "flag_group pool (%s). One trial entered in two pools under two labels ",
                     "repeats its statistics - otherwise verify these rows are not templated, ",
                     "cloned, or extracted from the same source"),
              bl_name, paste(.row_ref(other_pool, sid), collapse = ", "), vals_txt))
          }
        }
      }
    }
  }

  # V65: identical results reported by two different studies (audit of 47 meta-analyses,
  # 2026-10-09: a row copied from another study, a table reused under a second label).
  # V23 compares the arms' summary statistics; nothing compared the effect size and
  # interval a study reports, or its 2x2 table. Same fingerprints, same study_id
  # exclusion and same dataset-wide scope as V23. Two levels:
  #  - [UNUSUAL] (a) the four cells of a 2x2 table are identical (total >= 30, at least
  #    two distinct non-zero counts: a symmetric or near-empty table repeats by chance);
  #    (b) the entered effect size and both CI bounds are identical while the known
  #    sample sizes differ by at least identical_es_n_ratio: an interval reflects the
  #    precision of its study, so one interval cannot belong to two precisions;
  #  - [INFO] the effect size and interval are identical with close or unknown sample
  #    sizes, which can be a coincidence at the reported precision (effects near 0, small
  #    proportions k/n); and (a) when the shared table has a cell of 0 or 1 (Q10, audit
  #    2026-11-02b: rare-event trials of equal sizes repeat such tables by chance).
  # The messages lead with a quoted token that routes them (.v_flag_matches_scope()):
  # the user column for (b) and [INFO], the other study for (a), whose cells are shared
  # columns but crude inputs ('study_id' when no row has one).
  if (isTRUE(enable_cross_row) && n >= 2) {
    sid65 <- if ("study_id" %in% colnames(x)) as.character(x[["study_id"]]) else rep(NA_character_, n)
    num65 <- function(nm) if (nm %in% colnames(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
    fmt65 <- function(v) format(v, digits = 15, scientific = FALSE, trim = TRUE)
    ref65 <- function(idx) paste(vapply(idx, function(j) {
      if (!is.na(sid65[j]) && nzchar(sid65[j])) sprintf("'%s' (row %d)", .group_label(sid65[j]), j)
      else sprintf("row %d", j)
    }, character(1)), collapse = ", ")
    other65 <- function(i, grp) {
      o <- setdiff(grp, i)
      o[is.na(sid65[i]) | is.na(sid65[o]) | sid65[o] != sid65[i]]
    }
    # the sample size of a row: n_sample, else both arms
    n65 <- num65("n_sample")
    arms65 <- num65("n_exp") + num65("n_nexp")
    n65[is.na(n65)] <- arms65[is.na(n65)]

    # (a) the 2x2 table, its controls derived from the arm sizes when not entered
    ce <- num65("n_cases_exp"); cn <- num65("n_cases_nexp")
    ke <- num65("n_controls_exp"); kn <- num65("n_controls_nexp")
    ke[is.na(ke)] <- (num65("n_exp") - ce)[is.na(ke)]
    kn[is.na(kn)] <- (num65("n_nexp") - cn)[is.na(kn)]
    tab <- cbind(ce, ke, cn, kn)
    ok_t <- which(rowSums(!is.finite(tab)) == 0)
    ok_t <- ok_t[vapply(ok_t, function(i)
      sum(tab[i, ]) >= 30 && length(unique(tab[i, tab[i, ] != 0])) >= 2, logical(1))]
    if (length(ok_t) >= 2) {
      fp <- vapply(ok_t, function(i) paste(fmt65(tab[i, ]), collapse = "|"), character(1))
      # The quoted token that routes (a) to the crude scope is the other study's id; with
      # no study_id the message quoted nothing and was copied into flags_adjusted too
      # (audit 2026-11-02b, E-03), so it names the missing column instead.
      ref65a <- function(idx) {
        s <- ref65(idx)
        if (any(!is.na(sid65[idx]) & nzchar(sid65[idx]))) s else paste0(s, " (no 'study_id')")
      }
      for (key in unique(fp[duplicated(fp)])) {
        grp <- ok_t[fp == key]
        for (i in grp) {
          others <- other65(i, grp)
          if (!length(others)) next
          # A table with a cell of 0 or 1 repeats by chance in pools of rare events and
          # equal arm sizes: [INFO] there, [UNUSUAL] otherwise (decided by the maintainer,
          # Q10, audit 2026-11-02b, E-13), and "unlikely" rather than "cannot".
          sparse <- any(tab[i, ] %in% c(0, 1))
          row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
            "%s Identical 2x2 table shared with %s: n_cases_exp = %s, n_controls_exp = %s, ",
            "n_cases_nexp = %s, n_controls_nexp = %s. %s - verify this row was not copied from ",
            "another study, or that both reports do not describe the same sample"),
            if (sparse) "[INFO]" else "[UNUSUAL]",
            ref65a(others), fmt65(tab[i, 1]), fmt65(tab[i, 2]), fmt65(tab[i, 3]), fmt65(tab[i, 4]),
            if (sparse) "A table with a cell of 0 or 1 can repeat by chance (rare events, equal arm sizes)"
            else "Independent studies are unlikely to report the same four counts by chance"))
        }
      }
    }

    # (b) and [INFO]: the entered effect size and interval, per scope, same measure
    for (sfx in c("crude", "adj")) {
      ucols <- paste0(c("user_es_", "user_ci_lo_", "user_ci_up_"), sfx)
      if (!all(ucols %in% colnames(x))) next
      ev <- num65(ucols[1]); lv <- num65(ucols[2]); uv <- num65(ucols[3])
      mcol <- paste0("user_es_original_measure_", sfx)
      # the entered measure as the user route reads it ('OR ', 'odds ratio' are 'or'), an
      # unread label kept as typed so that two different ones do not match
      mv <- .utype(mcol)
      if (mcol %in% colnames(x)) {
        mraw <- tolower(trimws(as.character(x[[mcol]])))
        fill <- is.na(mv) & !is.na(mraw) & nzchar(mraw)
        mv[fill] <- mraw[fill]
      }
      ok_u <- which(is.finite(ev) & is.finite(lv) & is.finite(uv))
      if (length(ok_u) < 2) next
      fp <- vapply(ok_u, function(i) paste(c(mv[i], fmt65(c(ev[i], lv[i], uv[i]))), collapse = "|"),
                   character(1))
      for (key in unique(fp[duplicated(fp)])) {
        grp <- ok_u[fp == key]
        for (i in grp) {
          others <- other65(i, grp)
          if (!length(others)) next
          val <- sprintf("%s = %s [%s, %s]",
                         if (is.na(mv[i]) || !nzchar(mv[i])) "estimate" else mv[i],
                         fmt65(ev[i]), fmt65(lv[i]), fmt65(uv[i]))
          n_known <- is.finite(n65[i]) & n65[i] > 0 & is.finite(n65[others]) & n65[others] > 0
          ratio <- ifelse(n_known, pmax(n65[i], n65[others]) / pmin(n65[i], n65[others]), NA_real_)
          diff_n <- others[n_known & ratio >= identical_es_n_ratio]
          if (length(diff_n)) {
            row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
              "[UNUSUAL] Identical effect size and CI in '%s' shared with %s: %s, despite ",
              "different sample sizes (%s vs %s). Independent studies cannot share an interval ",
              "at different precision - verify this row was not copied from another study, or ",
              "that both reports do not describe the same sample"),
              ucols[1], ref65(diff_n), val, fmt65(n65[i]), paste(fmt65(n65[diff_n]), collapse = ", ")))
          } else {
            why65 <- function(o) {
              if (all(n_known[match(o, others)])) {
                sprintf("with similar sample sizes (%s vs %s)", fmt65(n65[i]),
                        paste(fmt65(n65[o]), collapse = ", "))
              } else "with no sample size to compare"
            }
            # [UNUSUAL] within one pool when the shared triplet is printed to 3 decimals or
            # more (metaDETECT bench, 2026-11-03, point 2): at 2 decimals with close sample
            # sizes the interval adds little to the estimate and two studies of a 20-row
            # forest share one by chance (Anchieta 2025: 0.65 [0.06, 1.24] at 47 vs 47, 0.46
            # [0.01, 0.92] at 76 vs 77), at 3 they do not (Mano-Sousa 2021, 0.741 [0.338,
            # 1.145], a copy). The precision is the triplet's common one, its most precise
            # member (a stored 0.740 arrives as 0.74). Not for a proportion or a ratio or
            # difference of risks: their interval follows from the counts, which repeat
            # (14/18 in two diagnostic studies), and (a) reads the tables themselves.
            prec65 <- .triplet_precision(ev[i], lv[i], uv[i])
            # a blank type is read as the measure requested (the passthrough)
            type65 <- if (!is.na(mv[i]) && nzchar(mv[i])) mv[i] else if (length(measure)) measure[1] else NA
            count_based <- isTRUE(type65 %in% c("prop", "or", "logor", "rr", "logrr", "rd", "nnt"))
            hi <- if (prec65 >= 3 && !count_based) others[v_group_key[others] == v_group_key[i]] else integer(0)
            lo <- setdiff(others, hi)
            if (length(hi)) {
              row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
                "[UNUSUAL] Identical effect size and CI in '%s' shared with %s: %s, %s, printed ",
                "to %d decimals. Independent studies of one pool are unlikely to share an ",
                "estimate and both bounds at this precision - verify this row was not copied ",
                "from another study, or that both reports do not describe the same sample"),
                ucols[1], ref65(hi), val, why65(hi), prec65))
            }
            if (length(lo)) {
              row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
                "[INFO] Identical effect size and CI in '%s' shared with %s: %s, %s. At the ",
                "reported precision this can be a coincidence, but verify this row was not ",
                "copied from another study"),
                ucols[1], ref65(lo), val, why65(lo)))
            }
          }
        }
      }
    }
  }

  # V36: reliability induction, meaning the same reliability coefficient reported by
  # two different studies.
  #
  # "Reliability induction" (Vacha-Haase 1998; Vacha-Haase & Thompson 2011) is the
  # central criticism of reliability-generalization work: a primary study reports the
  # alpha printed in the test manual, or in the original validation paper, instead of
  # computing alpha in its own sample. Those rows are not independent estimates of
  # anything and must not be pooled, since the premise of RG is that reliability is a
  # property of the scores in a sample rather than a fixed property of the instrument.
  #
  # This is V23 applied to the reliability columns, and it needs its own entropy gate.
  # V23 requires at least templated_min_match non-integer values in the matched block,
  # which a reliability block can never supply: it has one continuous column (the
  # coefficient) and one integer column (n_items). Alpha is also usually printed to 2
  # decimals, where collisions are common by chance, since there are only about 30
  # plausible two-decimal values in [.70, .99] and a shared ".87" in a 30-study pool is
  # unremarkable. Hussey et al. (2025) make the same point from the other side: alphas
  # pile up at round thresholds.
  #
  # Measured false-positive rate, with alphas drawn independently from
  # runif(0.78, 0.93) so that no induction is present, over 400 pools per cell. The
  # figures are the share of pools containing at least one flag, then the share of rows
  # flagged:
  #
  #     k    2 dp          3 dp          4 dp
  #    10    23.8% / 5.0%  23.0% / 5.0%   4.8% / 1.0%
  #    30    92.0% /15.0%  95.3% /15.8%  26.5% / 1.9%
  #   100   100.0% /41.1% 100.0% /44.1%  95.8% / 6.4%
  #
  # These are reproducible rather than quoted: simulations/studies/10_reliability.R,
  # v36_false_positive_rate(), at a fixed seed. Re-run it before citing them.
  #
  # Two conclusions follow, and they decide the design.
  #
  # (1) Tightening the decimal gate does not work. Requiring 4 decimals still flags a
  #     100-study pool 95.8% of the time. The driver is pool size, not precision: with
  #     about 150 plausible 3-decimal values in [.78, .93], a 30-study pool has
  #     C(30,2)/150, roughly 3, expected collisions, so a match is the norm rather
  #     than the exception. The gate is therefore left as it is and the message is
  #     worded accordingly: V36 is a prompt to check the primary sources, not a
  #     finding, and its count must never be reported as a number of induced values.
  #
  # (2) The n_sample half of the gate earns its place, which was not obvious.
  #     Repeating the sweep with non-round sample sizes (runif over 50:500 rather than
  #     multiples of 50) drops the 2-decimal rate from 23.8 / 92.0 / 100.0% to
  #     1.8 / 5.3 / 49.3% at k = 10 / 30 / 100. Clause (b) is therefore not the driver
  #     of false positives; round sample sizes are, because they collide with each
  #     other as readily as 2-decimal alphas do.
  #
  # Two ways to clear the gate, both keyed on genuine improbability rather than on a
  # count of decimals alone:
  #   (a) the coefficient carries at least 3 decimals, since 0.8734 shared by two
  #       independent samples is a near-certain copy;
  #   (b) the coefficient carries at least 2 decimals and n_sample is identical too,
  #       because two different studies agreeing on both alpha and N is far stronger
  #       evidence than either alone, and is the signature of a manual-quoted value.
  if (isTRUE(enable_cross_row) && n >= 2) {
    rel_blocks <- list(
      alpha = c(coef = "cronbach_alpha", n = "n_sample"),
      omega = c(coef = "omega",          n = "n_sample"),
      icc   = c(coef = "icc",            n = "n_sample")
    )
    # only the coefficient being analysed: a COSMIN sheet holding alpha, omega and
    # ICC side by side must not collect the other properties' induction prompts. Under
    # any other measure no block runs (audit 2026-11-02b, E-16: an alpha column beside
    # correlations collected prompts in a pool of r), except "sem", whose SD x sqrt(1 -
    # rho) routes read all three coefficients.
    if (!is.null(measure) && length(measure) && nzchar(measure[1]) && !identical(measure[1], "sem")) {
      rel_blocks <- rel_blocks[intersect(measure[1], names(rel_blocks))]
    }
    sid_r <- if ("study_id" %in% colnames(x)) as.character(x[["study_id"]]) else rep(NA_character_, n)
    for (bl in names(rel_blocks)) {
      cc <- unname(rel_blocks[[bl]]["coef"])
      nc <- unname(rel_blocks[[bl]]["n"])
      coef_v <- if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
      # a reliability entered as a user value and pooled on the raw scale is read too
      # (hG-09, see .user_rel()), and the message quotes the column it is in
      col36 <- rep(cc, n)
      ur36 <- .user_rel(bl) & is.na(coef_v)
      if (any(ur36)) {
        coef_v[ur36] <- suppressWarnings(as.numeric(x$user_es_crude))[ur36]
        col36[ur36] <- "user_es_crude"
      }
      if (!any(is.finite(coef_v))) next
      n_v <- if (nc %in% colnames(x)) suppressWarnings(as.numeric(x[[nc]])) else rep(NA_real_, n)
      for (gk in seq_along(v_groups)) {           # one pool per flag_group stratum
      ok <- v_groups[[gk]][is.finite(coef_v[v_groups[[gk]]])]
      if (length(ok) < 2) next
      for (key in unique(coef_v[ok][duplicated(coef_v[ok])])) {
        grp <- ok[coef_v[ok] == key]
        dec <- .count_decimals(key)
        for (i in grp) {
          others <- setdiff(grp, i)
          # a repeated value WITHIN one study is legitimate (subscales, timepoints)
          # and is Category H job; only cross-study repetition is induction
          others <- others[is.na(sid_r[i]) | is.na(sid_r[others]) | sid_r[others] != sid_r[i]]
          if (length(others) == 0) next
          same_n <- others[is.finite(n_v[i]) & is.finite(n_v[others]) & n_v[others] == n_v[i]]
          if (dec >= 3) {
            why <- sprintf("to %d decimals", dec)
            hit <- others
          } else if (dec >= 2 && length(same_n) > 0) {
            why <- sprintf("to %d decimals, and n_sample is identical too (%s)", dec,
                           format(n_v[i], scientific = FALSE))
            hit <- same_n
          } else next
          row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
            # Lead with the quoted column name so .v_flag_matches_scope() routes
            # this to the crude scope only, following the rule V23 documents.
            # Unquoted, the router cannot identify the column and copies the flag into
            # flags_adjusted, a scope with no estimates at all for these measures.
            # "in a pool of %d studies coincidental repeats are common" was false in small
            # pools (2 or 3 studies) once the figures that went with it were removed
            # (audit 2026-11-02b, E-21): the sentence now holds at any pool size.
            paste0("[INFO] Same '%s' (%s) reported by %s, %s. This is a prompt to check ",
                   "the primary sources, not evidence of anything: plausible coefficients ",
                   "occupy a narrow band, so values repeat by chance, the more often the ",
                   "larger the pool. What it is worth checking for is ",
                   "reliability induction - a study quoting a test manual or an earlier ",
                   "validation paper instead of computing the coefficient in its own sample. ",
                   "Induced values are not independent estimates and should not be pooled. ",
                   "Never report the number of these flags as a count of induced values"),
            col36[i], format(key, scientific = FALSE),
            paste(.row_ref(hit, sid_r), collapse = ", "), why),
            v_grp_note(gk)))
        }
      }
      }
    }
  }

  # V58: overlapping samples in one pool (COLIVE audit 2026-09-27, P0-5).
  #
  # Category H sees a repeated study_id but cannot tell a partition of one sample from
  # the independent samples of one paper, and it never looks across papers. With an
  # optional 'cohort_id' -- the sample identifier, shared by every row (and every paper)
  # describing the same participants -- two signatures of the same participants counted
  # twice become checkable within each pool (flag_group):
  #   (a) one cohort under two study_ids: the same participants reported by two papers
  #       (a re-analysis, a short form scored inside the long form's administration);
  #   (b) a row whose n_sample equals the sum of two or more other rows of the same
  #       cohort, within max(2, overlap_tol x n): a sample beside its subgroups.
  # A third candidate, "the same cohort and the same n on two rows", was dropped: within
  # one paper H already names the repeated row, across papers (a) does, and on the RCADS
  # sheet it false-alarmed on two disjoint grade groups of one cohort that happened to
  # share n = 149. Measured on the COLIVE RCADS sheet (audit scripts/42): keyed on
  # cohort_id, the sum check gave no false alarm; keyed on study_id instead, five
  # (country samples of one paper whose sizes happen to add up within 2%), which is why
  # the check needs cohort_id and stays silent without it. [UNUSUAL], data
  # preserved: which rows to keep is the analyst's choice (the whole sample or its
  # subgroups, one version per cohort). Distinct samples of one paper are not flagged
  # here; their remedy is a paper level (rma.mv + CR2). Messages lead with 'n_sample', a
  # shared column, so they reach both estimation scopes. No "; " in them.
  if (isTRUE(enable_cross_row) && n >= 2 && all(c("cohort_id", "n_sample") %in% colnames(x))) {
    coh58 <- trimws(as.character(x[["cohort_id"]]))
    coh58[!is.na(coh58) & !nzchar(coh58)] <- NA_character_
    sid58 <- if ("study_id" %in% colnames(x)) as.character(x[["study_id"]]) else rep(NA_character_, n)
    n58 <- suppressWarnings(as.numeric(x[["n_sample"]]))
    tol58 <- if (is.numeric(overlap_tol) && length(overlap_tol) == 1L && is.finite(overlap_tol) &&
                 overlap_tol >= 0) overlap_tol else 0.02
    for (gk in seq_along(v_groups)) {              # one pool per flag_group stratum
      g <- v_groups[[gk]]
      for (co in unique(stats::na.omit(coh58[g]))) {
        r <- g[coh58[g] %in% co]
        if (length(r) < 2) next
        # (a) one cohort, two papers
        papers <- unique(stats::na.omit(sid58[r]))
        if (length(papers) > 1) {
          for (i in r) {
            other_p <- setdiff(papers, sid58[i])
            # no "'n_sample' = NA" when the row has no sample size (audit 2026-11-02b, E-06)
            row_issues[[i]] <- c(row_issues[[i]], paste0(
              "[UNUSUAL] Same sample in two papers: the participants behind ",
              if (is.finite(n58[i])) paste0("'n_sample' = ", format(n58[i], scientific = FALSE))
              else "this row ('n_sample' not reported)",
              " belong to cohort '", .group_label(co),
              "', which this pool also holds from ", paste(.group_label(other_p), collapse = " and "),
              " - they would be counted twice. Keep one estimate per cohort, or cluster on ",
              "the cohort", v_grp_note(gk)))
          }
        }
        rn <- r[is.finite(n58[r]) & n58[r] > 0]
        if (length(rn) < 3) next
        # (b) sizes that add up: a sample beside its subgroups. Subset search over at most
        # 12 smaller rows of the cohort (4095 subsets), which covers a total with two
        # gender and several age rows; larger cohorts are left to H.
        if (length(rn) <= 13) {
          for (i in rn) {
            o <- setdiff(rn, i)
            o <- o[n58[o] < n58[i]]
            if (length(o) < 2) next
            bits <- as.integer(2^(seq_along(o) - 1))
            found <- NULL
            for (mask in seq_len(2^length(o) - 1)) {
              s <- o[bitwAnd(as.integer(mask), bits) > 0]
              if (length(s) < 2) next
              if (abs(sum(n58[s]) - n58[i]) <= max(2, tol58 * n58[i])) { found <- s; break }
            }
            if (is.null(found)) next
            row_issues[[i]] <- c(row_issues[[i]], paste0(
              "[UNUSUAL] Overlapping samples: 'n_sample' = ", format(n58[i], scientific = FALSE),
              " equals the sum of ", paste(.row_ref(found, sid58), collapse = ", "), " (",
              paste(format(n58[found], scientific = FALSE), collapse = " + "),
              ") of the same cohort '", .group_label(co), "' - rows of one cohort whose sizes ",
              "add up are usually a sample and its subgroups, and pooling them counts the same ",
              "participants twice. Keep the whole sample or its subgroups, not both", v_grp_note(gk)))
          }
        }
      }
    }
  }

  # V37: the item count is not constant across a pool that shares one instrument.
  #
  # A reliability-generalization review is by construction about one questionnaire,
  # and a questionnaire has a fixed number of items. A row whose n_items differs from
  # its peers is therefore a short form, a different version, or a transcription slip,
  # and in all three cases it should not be pooled without comment, because k enters
  # the sampling variance of every transform, Bonett and Hakstian-Whalen alike.
  #
  # Nothing else can see this. n_items appears only in .positive_columns(), which
  # checks its sign, and the SE consequence is far too small for the D2 SE-outlier
  # check: across all k the Bonett SE moves by at most sqrt(2), and an 8-versus-18
  # mix-up moves it 1.039x, well under D2's 3x gate.
  #
  # False-positive guard: a review may legitimately span several instruments, in which
  # case k varies by design and this check is meaningless. It therefore fires only when
  # there is a dominant item count, with more than half the rows agreeing, and then
  # only on the rows that disagree with it. A pool with no majority k is treated as
  # multi-instrument and left alone.
  #
  # For measure = "sem" the reason is stronger than a variance: an SEM is in score
  # points, and a different item count is a different score range (a 5-item GAD
  # subscale beside 6-item ones, a 46-item total beside 47-item ones: the Spanish RCADS
  # rows of the COLIVE sheet), so the row is not on the scale of the others at all.
  if ((is.null(measure) || measure %in% c("alpha", "omega", "sem")) &&
      isTRUE(enable_cross_row) && n >= 3 && "n_items" %in% colnames(x)) {
    v37_sem <- identical(measure, "sem")
    k_v <- suppressWarnings(as.numeric(x[["n_items"]]))
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
      ok <- v_groups[[gk]][is.finite(k_v[v_groups[[gk]]]) & k_v[v_groups[[gk]]] > 0]
      if (length(ok) >= 3) {
      tab <- table(k_v[ok])
      modal_k <- as.numeric(names(tab)[which.max(tab)])
      if (max(tab) > length(ok) / 2 && length(tab) > 1) {
        for (i in ok[k_v[ok] != modal_k]) {
          row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
            # quoted for the same scope-routing reason as V36 above. It counts ROWS: the
            # message said "studies", which a pool holding several samples of one paper
            # makes false (audit 2026-09-27, D-15). V42 likewise.
            paste0("[UNUSUAL] Item count differs from the rest of the pool: 'n_items' = %s ",
                   "where %d of %d rows report %s. ",
                   if (v37_sem) paste0(
                     "An SEM is in score points and a different item count is a different ",
                     "score range, so this SEM is not on the scale of the others - a short ",
                     "form, a different version, or an extraction error. Pool it only with ",
                     "SEMs of the same version") else paste0(
                     "In a reliability-generalization review the instrument is fixed, so this ",
                     "is a short form, a different version, or an extraction error - k enters ",
                     "the sampling variance of every transform, so verify it before pooling")),
            format(k_v[i], scientific = FALSE), max(tab), length(ok),
            format(modal_k, scientific = FALSE)), v_grp_note(gk)))
        }
      }
      }
    }
  }

  # V42: the measurement/rater count is not constant across an ICC pool.
  #
  # The ICC analogue of V37, with a weaker justification, which is why the majority
  # guard below is essential here rather than merely convenient. For alpha the
  # instrument fixes n_items, so any disagreement is a short form or a slip. For an ICC
  # the number of raters legitimately varies between studies, and for a single-measures
  # ICC that is not an estimand problem at all: k enters the sampling variance, which
  # is exactly where it belongs, so a varying k is correctly handled by the SE.
  #
  # What this catches is the transcription error, a k that disagrees with a pool which
  # otherwise agrees. In a test-retest review at k = 2 throughout, a stray k = 3 is
  # suspicious; in an inter-rater review with genuinely mixed panels there is no
  # majority and the check stays silent by construction.
  #
  # Nothing else can see it. n_measurements is otherwise only sign-checked, and the SE
  # consequence sits under D2's 3x gate while being far larger than the case V37 was
  # written for: at n = 100 the ICC SE moves 1.26x to 2.36x across k = 2..10 depending
  # on rho (1.394x at rho = 0.80, k = 2..6), against 1.039x for an 8-versus-18
  # item-count mix-up on alpha.
  #
  # Gated on measure for V31's reason: this is ICC advice, and a COSMIN sheet carrying
  # alpha and icc side by side must not collect it on the alpha run.
  if (isTRUE(enable_cross_row) && n >= 3 && icc_measure_ok &&
      "n_measurements" %in% colnames(x) && "icc" %in% colnames(x)) {
    km_v <- suppressWarnings(as.numeric(x[["n_measurements"]]))
    icc_p <- suppressWarnings(as.numeric(x[["icc"]]))
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
      gidx <- v_groups[[gk]]
      ok <- gidx[is.finite(km_v[gidx]) & km_v[gidx] >= 2 & is.finite(icc_p[gidx])]
      if (length(ok) >= 3) {
      tab <- table(km_v[ok])
      modal_k <- as.numeric(names(tab)[which.max(tab)])
      if (max(tab) > length(ok) / 2 && length(tab) > 1) {
        for (i in ok[km_v[ok] != modal_k]) {
          row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
            paste0("[UNUSUAL] Measurement count differs from the rest of the pool: ",
                   "'n_measurements' = %s where %d of %d rows report %s. k enters the ",
                   "ICC sampling variance directly, so verify it before pooling - and if the ",
                   "designs really do differ, check that the reported ICCs are all ",
                   "single-measurement rather than a mix with average-measures values"),
            format(km_v[i], scientific = FALSE), max(tab), length(ok),
            format(modal_k, scientific = FALSE)), v_grp_note(gk)))
        }
      }
      }
    }
  }

  # V43: a pool mixing absolute-agreement and consistency ICCs.
  #
  # The ICC analogue of V38, and the strongest member of that family, because here the
  # arithmetic is byte-identical on the Bonett and raw scales: icc_type has no
  # computational effect on the estimate or the standard error there (asserted to 1e-15 in
  # tests_save/checked/test-icc.R), so no numeric check anywhere in the package can reveal
  # the mix. Without this flag such a pool is completely silent. Under icc_to_es =
  # "fisher_tf" a consistency ICC without its own SE takes the exact variance of ln(F)/2
  # and an agreement ICC Bhat & Beretvas's (D-08), so only the estimate is shared there.
  #
  # ICC(2,1) and ICC(3,1) are different estimands. Absolute agreement charges
  # systematic rater differences against the reliability and consistency does not, so a
  # consistency ICC is at least as large as the agreement ICC on the same data, and
  # averaging them estimates neither.
  #
  # [INFO] and always active, for V38's reasons: nothing is mis-extracted, since each
  # value is correct for what its study reported, so there is nothing to verify and
  # [UNUSUAL] would misdescribe it. What is wrong is pooling them, which is an analyst
  # choice. And two different types in one pool are different estimands by definition,
  # so the check cannot false-fire.
  #
  # Only the model axis is compared. The "_average" suffix is stripped first, because
  # the single-versus-average distinction is resolved by the Spearman-Brown step-down
  # and reported by its own flag, so an ICC(2,1)/ICC(2,k) pool is not a mixed estimand.
  # An absent or NA icc_type resolves to "agreement", the documented default, so a pool
  # of blanks plus explicit "consistency" rows is a genuine mix and correctly fires.
  #
  # Gated on measure for V31's reason (see V42 just above).
  if (n >= 2 && icc_measure_ok && "icc" %in% colnames(x)) {
    icc_p <- suppressWarnings(as.numeric(x[["icc"]]))
    it <- if ("icc_type" %in% colnames(x)) {
      tt <- as.character(x[["icc_type"]])
      tt[is.na(tt)] <- "agreement"
      sub("_average$", "", .normalise_icc_type(tt, warn = FALSE))
    } else {
      rep("agreement", nrow(x))
    }
    it_known_all <- is.finite(icc_p) & !is.na(it)
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
    it_known <- rep(FALSE, n)
    it_known[v_groups[[gk]]] <- it_known_all[v_groups[[gk]]]
    present <- unique(it[it_known])
    if (length(present) > 1) {
      lbl <- c(agreement = "absolute agreement, ICC(2,1)",
               consistency = "consistency, ICC(3,1)")
      for (i in which(it_known)) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
          paste0("[INFO] Pool mixes ICC estimands: this row is '%s' (%s) while the pool ",
                 "also contains '%s'. Consistency ignores systematic rater differences and ",
                 "absolute agreement charges them against the reliability, so a consistency ",
                 "ICC is the larger of the two on the same data and their average estimates ",
                 "neither. Note the estimate is the same for both, and on the Bonett and raw ",
                 "scales so is the standard error, so nothing else in the output reveals ",
                 "this: split the analysis by icc_type, or enter it as a moderator and report ",
                 "the contrast"),
          it[i], unname(lbl[it[i]]),
          paste(setdiff(present, it[i]), collapse = "', '")), v_grp_note(gk)))
      }
    }
    }
  }

  # V46: an omega row that will leave the pool with no word (COLIVE audit M6).
  #
  # es_from_omega() takes its standard error from the study -- omega_se_source =
  # "reported", the default -- because the closed (n, k) forms descend from a result
  # that holds under essential tau-equivalence, the assumption omega exists to drop.
  # With neither an SE nor a CI the route returns se = NA: the row keeps its estimate
  # (visible, countable) and summary() drops it from the pool. That is the documented
  # convention, and it was SILENT: no flag, no warning, only the "Missing ES" count
  # and, with guidance = TRUE, a text asking for omega_se that never mentioned the
  # option that exists for exactly this case. Measured on the COLIVE RCADS sheet: 28
  # omega rows (9.8% of the corpus), none with a CI, all dropped without a word.
  # [INFO], not [UNUSUAL]: nothing is mis-extracted; the study simply did not report
  # an SE, and what to do about it (require the CI at extraction, or accept
  # omega_se_source = "closed_form" as a protocol-level approximation) is the
  # analyst's decision. Silent under "closed_form", where the row is pooled. Scoped to
  # an omega analysis: on a sheet analysed for alpha the omega column is not the pool.
  # The message used to call the closed form "an approximation for omega (it assumes
  # tau-equivalence)": study 11b refutes that reason (the tau-equivalent cell was the
  # least well calibrated of three), and 11a measures what can be said instead, no worse
  # than for alpha at k >= 8 (lot 3, B2).
  #
  # Whether a row carries its own standard error is read from the route on the columns the
  # CI checks have cleaned (.rel_src(), as V50 / V40 do; audit 2026-11-06, nD-03): an
  # interval the analysis scale cannot read (a bound of 1 on the Bonett scale, ln(0)) or a
  # single bound gives the route no SE, and counting it as reported let the row leave the
  # pool with no message and the guidance say "No partial input data found".
  # .own46(m, se, cis): list(own = the route takes the study's SE or interval, unread = an
  # SE or a bound is given that the route does not read, what = the phrase describing it).
  .own46 <- function(m, se, cis, scale) {
    numc <- function(cc) if (cc %in% colnames(x)) suppressWarnings(as.numeric(x[[cc]])) else rep(NA_real_, n)
    se_v <- numc(se); lo_v <- numc(cis[1]); up_v <- numc(cis[2])
    given <- !is.na(se_v) | !is.na(lo_v) | !is.na(up_v)
    rs <- .rel_src(m)
    own <- if (!is.null(rs)) !is.na(rs$src) & rs$src %in% c("reported_se", "reported_ci") else given
    unread <- given & !own
    what <- rep("without a standard error or confidence interval", n)
    # The cause the route refuses an interval for, read off the interval, so that the
    # message does not blame the analysis scale for an interval refused for another reason
    # (audit 2026-11-07, mD-09: under correct_inputs = FALSE a zero-width alpha interval was
    # said to be one 'the raw analysis scale cannot read'). The phrases keep the opening "a
    # confidence interval that", which the guidance reads.
    rho_v <- numc(switch(m, alpha = "cronbach_alpha", m))
    # the lowest bound the coefficient admits: none for alpha, 0 for omega, -1 for a
    # single-measurement ICC (an average-measures one can lie below -1 before its step-down)
    lo_dom <- switch(m, omega = rep(0, n), icc = ifelse(icc_is_avg_col, -Inf, -1), rep(-Inf, n))
    for (i in which(unread)) {
      nb <- sum(!is.na(c(lo_v[i], up_v[i])))
      lo_i <- min(lo_v[i], up_v[i]); up_i <- max(lo_v[i], up_v[i])
      what[i] <- if (is.na(se_v[i]) && nb == 1) {
        "with one confidence bound only, which gives no standard error"
      } else if (is.na(se_v[i]) && nb == 2 && lo_i == up_i) {
        "with a confidence interval that has zero width, which gives no standard error"
      } else if (is.na(se_v[i]) && nb == 2 && is.finite(rho_v[i]) &&
                 (rho_v[i] < lo_i || rho_v[i] > up_i)) {
        "with a confidence interval that does not contain the estimate, which gives no standard error"
      } else if (is.na(se_v[i]) && nb == 2 && (up_i > 1 || lo_i < lo_dom[i])) {
        paste0("with a confidence interval that has a bound outside the range of the ",
               "coefficient, which gives no standard error")
      } else if (is.na(se_v[i]) && nb == 2) {
        # a bound of 1 has no transform on the Bonett scale (ln(0)) and on Fisher's for an
        # ICC; the Hakstian-Whalen transform is defined there (broad audit of 59f8bb0, hG-05)
        paste0("with a confidence interval that the ", scale, " analysis scale cannot read",
               if (any(c(lo_v[i], up_v[i]) == 1) && scale %in% c("bonett", "fisher_tf"))
                 " (a bound of 1 has no transform there)" else "")
      } else "with a standard error or an interval that the route does not read"
    }
    # closed: the row's SE is the closed form in place of what it reported (nD-03 with
    # n_sample, decided by the main session): pooled, its reported interval ignored
    closed <- unread & if (!is.null(rs)) rs$src %in% "closed_form" else rep(FALSE, n)
    list(own = own, unread = unread, what = what, closed = closed)
  }
  # The [INFO] for those rows, in the form of V46's messages.
  .closed46 <- function(coef, what, lab, k) paste0(
    "[INFO] '", coef, "' reported ", what, ": the reported interval is not used, and the ",
    "standard error comes from the closed-form ", lab, " variance (from 'n_sample' and '", k,
    "'), with which the row is pooled")
  if ((is.null(measure) || identical(measure, "omega")) && "omega" %in% colnames(x)) {
    o46 <- .own46("omega", "omega_se", c("omega_ci_lo", "omega_ci_up"), as.character(omega_to_es))
    own_se <- o46$own
    # A coefficient of exactly 1 has its own message (V40): the row gives no estimate on any
    # scale, so a note that it "keeps its estimate" and asks for a standard error the row may
    # already carry, or for an option that gives nothing at 1, is false there (broad audit of
    # 59f8bb0, hG-05). Left out here, and below for alpha and the ICC.
    om_v46 <- suppressWarnings(as.numeric(x$omega))
    om_present <- !is.na(om_v46) & om_v46 != 1
    if (identical(as.character(omega_se_source), "closed_form")) {
      # the closed form needs n_sample > 2 and n_items >= 2; a row lacking either
      # keeps se = NA and left the pool with an empty flag string (AUDIT-2026-09-07)
      nn <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x$n_sample)) else rep(NA_real_, n)
      kk <- if ("n_items" %in% colnames(x)) suppressWarnings(as.numeric(x$n_items)) else rep(NA_real_, n)
      for (i in which(om_present & !own_se & (is.na(nn) | nn <= 2 | is.na(kk) | kk < 2))) {
        miss <- c(if (is.na(nn[i]) || nn[i] <= 2) "'n_sample' (> 2)", if (is.na(kk[i]) || kk[i] < 2) "'n_items' (>= 2)")
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[INFO] 'omega' reported ", o46$what[i], ", and ",
          "omega_se_source = 'closed_form' cannot compute one for this row because ",
          paste(miss, collapse = " and "), " is missing or too small - the row keeps its ",
          "estimate but has no weight and is dropped from the pool by summary()"))
      }
      for (i in which(om_present & o46$closed)) {
        row_issues[[i]] <- c(row_issues[[i]], .closed46("omega", o46$what[i],
                                                        "omega (alpha's formula)", "n_items"))
      }
      bare <- integer(0)
    } else {
      bare <- which(om_present & !own_se)
    }
    for (i in bare) {
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'omega' reported ", o46$what[i], ": ",
        "under omega_se_source = 'reported' (the default) the row keeps its estimate ",
        "but has no weight and is dropped from the pool by summary(). Either add ",
        if (o46$unread[i]) "'omega_se' (natural scale) from the study, " else
          "'omega_se' (natural scale) or 'omega_ci_lo' + 'omega_ci_up' from the study, ",
        "or set omega_se_source = 'closed_form' to borrow alpha's (n_sample, n_items) ",
        "formula for it, as the published omega reliability generalisations do"))
    }
  }

  # V46 for alpha and the ICC (audit 2026-09-27, A-11): the same silent drop, reached
  # by other paths. Their closed forms are on by default, so a row with neither a
  # reported SE nor a CI left the pool without a word whenever the form could not be
  # computed because 'n_sample' or the count k was MISSING: V50 names a count that is
  # present but impossible, and a blank one fell between the two (Loades 2021 on the
  # COLIVE RCADS sheet, whose n is blank). And under alpha_se_source = "reported" every
  # bare alpha leaves the pool, 366 of the 366 alphas of that sheet with no flag. [INFO]
  # for omega's reason: nothing is mis-extracted, and what to do is the analyst's call.
  for (rv in list(
    list(coef = "cronbach_alpha", m = "alpha", lab = "alpha", se = "cronbach_alpha_se",
         cis = c("cronbach_alpha_ci_lo", "cronbach_alpha_ci_up"), k = "n_items",
         src = alpha_se_source),
    list(coef = "icc", m = "icc", lab = "ICC", se = "icc_se",
         cis = c("icc_ci_lo", "icc_ci_up"), k = "n_measurements", src = "closed_form"))) {
    if (!(is.null(measure) || identical(measure, rv$m))) next
    if (!rv$coef %in% colnames(x)) next
    if (identical(rv$m, "icc") && !icc_measure_ok) next
    rho46 <- suppressWarnings(as.numeric(x[[rv$coef]]))
    # a coefficient of exactly 1 is V40's (hG-05, above)
    rho46[!is.na(rho46) & rho46 == 1] <- NA_real_
    # read from the route (nD-03), see .own46() above
    o46 <- .own46(rv$m, rv$se, rv$cis,
                  as.character(if (identical(rv$m, "icc")) icc_to_es else alpha_to_es))
    own46 <- o46$own
    bare46 <- !is.na(rho46) & !own46
    # An average-measures ICC that gives no estimate (no k, or a label and n_measurements
    # that disagree) has its own [INVALID] above: it keeps no estimate to be weighted. Under
    # correct_inputs = FALSE a row whose label and n_measurements disagree keeps its
    # estimate with the k entered, and leaves the pool in silence without a standard error
    # (audit 2026-11-07, mD-07): it is named like any other.
    if (identical(rv$m, "icc")) bare46 <- bare46 & !dropped_avg & !(icc_k_clash & correct_inputs)
    if (identical(as.character(rv$src), "reported")) {
      for (i in which(bare46)) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[INFO] '", rv$coef, "' reported ", o46$what[i], ": under alpha_se_source = ",
          "'reported' the row keeps its estimate but has ",
          "no weight and is dropped from the pool by summary(). Either add '", rv$se,
          if (o46$unread[i]) "' (natural scale) from the study, or " else paste0(
            "' (natural scale) or '", rv$cis[1], "' + '", rv$cis[2], "' from the study, or "),
          "leave alpha_se_source at its default 'closed_form', the (n_sample, n_items) ",
          "formula"))
      }
    } else {
      nn46 <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x$n_sample)) else rep(NA_real_, n)
      kk46 <- if (rv$k %in% colnames(x)) suppressWarnings(as.numeric(x[[rv$k]])) else rep(NA_real_, n)
      # Under icc_to_es = "fisher_tf" a missing k loses the ESTIMATE too, reported SE or
      # not (the transform depends on k): named below, not here.
      fisher46 <- identical(rv$m, "icc") && identical(as.character(icc_to_es), "fisher_tf")
      for (i in which(bare46 & (is.na(nn46) | is.na(kk46)) & !(fisher46 & is.na(kk46)))) {
        miss <- c(if (is.na(nn46[i])) "'n_sample'", if (is.na(kk46[i])) paste0("'", rv$k, "'"))
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[INFO] '", rv$coef, "' reported ", o46$what[i],
          ", and the closed-form ", rv$lab, " variance cannot be computed for this ",
          "row because ", paste(miss, collapse = " and "), if (length(miss) > 1) " are" else " is",
          " missing - the row keeps its estimate but has no weight and is dropped from the ",
          "pool by summary(). Add ", if (length(miss) > 1) "them" else "it", ", or '", rv$se,
          if (o46$unread[i]) "' from the study" else "' or a confidence interval from the study"))
      }
      # an interval the route does not read, replaced by the closed form: the row is pooled,
      # its reported interval ignored, and that is said too (nD-03 with n_sample). Under
      # icc_agreement_se = "drop" an agreement ICC has no closed form, and V31 says that the
      # row is left out of the pool.
      drop46 <- identical(rv$m, "icc") && identical(as.character(icc_agreement_se), "drop")
      for (i in which(!is.na(rho46) & o46$closed)) {
        if (drop46 && .icc_is_agreement(icc_type_eff[i])) next
        row_issues[[i]] <- c(row_issues[[i]], .closed46(rv$coef, o46$what[i], rv$lab, rv$k))
      }
      if (fisher46) {
        for (i in which(!is.na(rho46) & is.na(kk46))) {
          row_issues[[i]] <- c(row_issues[[i]], paste0(
            "[INFO] 'icc' has no effect size under icc_to_es = fisher_tf: Fisher's ",
            "transformation of an ICC depends on the number of measurements, and ",
            "'n_measurements' is missing - add it (2 for a test-retest ICC), or use the ",
            "default Bonett scale, which needs it only for the closed-form standard error"))
        }
      }
    }
  }

  # V47: a reported reliability SE above its raw-scale ceiling (COLIVE audit M8).
  #
  # The reliability routes read cronbach_alpha_se / omega_se / icc_se on the NATURAL
  # scale and delta-map them onto the analysis scale. Nothing checked their size:
  # Tier-1 only sign-checked them, D2 needs a pool, and F2's ceilings cover d/g/r/z
  # and the log ratios only -- so alpha = 0.90 with cronbach_alpha_se = 0.20 at
  # n = 500 (30x the closed form, and larger than 1 - alpha) went through with an
  # empty flag string and a 900x-deflated weight. The same two-tier gate as
  # compute_sem()'s: a raw-scale SE cannot exceed 1 - rho (the coefficient's
  # distance to its ceiling), and when n is known it cannot exceed
  # 3 (1 - rho)/sqrt(n - 2), since the raw closed forms are bounded by
  # 2 (1 - rho)/sqrt(n - 2) for alpha (any k >= 2) and for the k = 2 ICC alike,
  # whereas a Bonett-scale SE, sqrt(2k/((k-1)(n-2))) >= sqrt(2)/sqrt(n - 2), trips
  # it for any rho > 0.53. Fires on the three signatures this catches -- a
  # Bonett-scale SE, a CI half-width, or a variance entered as the SE -- and on a
  # genuine raw SE from a much smaller sample than n_sample, which is why it is
  # [UNUSUAL] (verify), data preserved, and scoped to the measure being analysed.
  # No "; " in the message: .flag_es_quality splits on it.
  #
  # Two refinements (AUDIT-2026-09-07 minors). (i) An AGREEMENT ICC keeps only the
  # assumption-free bound 1 - rho: the (n, k) ceiling is built on the one-way closed
  # form that V31 itself documents as anti-conservative for ICC(2,1) -- the true
  # sampling SD of an ICC(2,1) runs 1.1x to 2.4x that closed form as rater variance
  # grows, so a CORRECT study-reported SE (or an exact F-interval) tripped a "scale
  # error" verdict on precisely the rows whose reported SE is the better number.
  # Consistency ICCs, alpha and omega keep both tiers. (ii) A reported interval is
  # read through the same gate as a reported SE (half-width / 1.96, the SE the route
  # takes from it), so the verdict does not depend on which column the extractor
  # filled; the interval is consulted only where no SE column is given, as the route
  # itself does.
  #
  # Both checks read the standard error or the interval the route reads, and nothing else
  # (broad audit of 59f8bb0, hG-06): on a row whose interval the route does not use (a bound
  # of 1 under Bonett, an interval that does not contain the estimate) the standard error is
  # the closed form, V46 says "the reported interval is not used", and these messages said
  # the interval was "kept and delta-mapped" or "sets the row's weight". Read from the route,
  # as V40, V46 and V50 are (.rel_src(): "reported_se" or "reported_ci"); on the columns
  # when the route cannot be called.
  #
  # A reliability entered as a user value and pooled on the raw scale (typed 'alpha',
  # 'omega' or 'icc', or blank, under that measure and *_to_es = "raw", where the user
  # route passes it through with its standard error or interval) is read like the native
  # column (hG-09: the same numbers in 'cronbach_alpha' were named, the user row was pooled
  # with an empty flag string), with the user columns quoted.
  rc_list <- list(list(coef = "cronbach_alpha", se = "cronbach_alpha_se",
                       lo = "cronbach_alpha_ci_lo", up = "cronbach_alpha_ci_up",
                       k = "n_items", lab = "alpha", m = "alpha"),
                  list(coef = "omega", se = "omega_se", lo = "omega_ci_lo", up = "omega_ci_up",
                       k = "n_items", lab = "omega", m = "omega"),
                  list(coef = "icc", se = "icc_se", lo = "icc_ci_lo", up = "icc_ci_up",
                       k = "n_measurements", lab = "ICC", m = "icc"))
  for (m_u in c("alpha", "omega", "icc")) {
    if (any(.user_rel(m_u))) {
      rc_list[[length(rc_list) + 1L]] <- list(
        coef = "user_es_crude", se = "user_se_crude", lo = "user_ci_lo_crude",
        up = "user_ci_up_crude", k = if (m_u == "icc") "n_measurements" else "n_items",
        lab = switch(m_u, alpha = "alpha", omega = "omega", icc = "ICC"), m = m_u, user = TRUE)
    }
  }
  for (rc in rc_list) {
    if (!(is.null(measure) || identical(measure, rc$m))) next
    if (!rc$coef %in% colnames(x)) next
    rho <- suppressWarnings(as.numeric(x[[rc$coef]]))
    if (isTRUE(rc$user)) rho[!.user_rel(rc$m)] <- NA_real_
    se_r <- if (rc$se %in% colnames(x)) suppressWarnings(as.numeric(x[[rc$se]])) else rep(NA_real_, n)
    # An exact interval (F-based ICC, Feldt alpha) is asymmetric: an agreement ICC with
    # k = 2 has a lower bound resting on a 1-df mean square, so its half-width / 1.96
    # exceeded 1 - ICC on correct rows. The narrower side is the one a symmetric SE
    # would describe, and a mis-scaled symmetric interval still trips the gate on both
    # sides. Half a unit in the last printed decimal of the coefficient and of the bound
    # is allowed (proposal P3), at the common precision of the printed values and at least
    # 2 decimals: a stored value loses its trailing zeros (0.90 arrives as 0.9), and a
    # 1-decimal pad, ten times the rounding of a 2-decimal print, hid an alpha interval of
    # [0.5, 1.0] at n = 500.
    pad47 <- function(v) ifelse(is.na(v), 0, vapply(v, function(u)
      if (is.na(u)) 0 else 0.5 * 10^(-max(2L, .count_decimals(u))), numeric(1)))
    rho_raw <- suppressWarnings(as.numeric(x[[rc$coef]]))
    se_ci <- if (all(c(rc$lo, rc$up) %in% colnames(x))) {
      lo <- suppressWarnings(as.numeric(x[[rc$lo]])); up <- suppressWarnings(as.numeric(x[[rc$up]]))
      inside <- !is.na(rho_raw) & !is.na(lo) & !is.na(up) & lo <= rho_raw & rho_raw <= up
      ifelse(!is.na(lo) & !is.na(up),
             ifelse(inside, pmin(rho_raw - lo, up - rho_raw), abs(up - lo) / 2) / stats::qnorm(.975),
             NA_real_)
    } else rep(NA_real_, n)
    pad_ci <- if (all(c(rc$lo, rc$up) %in% colnames(x))) {
      (pad47(rho_raw) + pmax(pad47(suppressWarnings(as.numeric(x[[rc$lo]]))),
                             pad47(suppressWarnings(as.numeric(x[[rc$up]]))))) / stats::qnorm(.975)
    } else rep(0, n)
    pad_se <- if (rc$se %in% colnames(x)) pad47(suppressWarnings(as.numeric(x[[rc$se]]))) else rep(0, n)
    # the standard error and the interval the route reads (hG-06, above)
    ci_used <- rep(TRUE, n)
    if (!isTRUE(rc$user)) {
      rs47 <- .rel_src(rc$m)
      if (!is.null(rs47)) {
        se_r[!(rs47$src %in% "reported_se")] <- NA_real_
        ci_used <- rs47$src %in% "reported_ci"
        se_ci[!ci_used] <- NA_real_
      }
    }
    if (all(is.na(se_r)) && all(is.na(se_ci))) next
    nn <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x$n_sample)) else rep(NA_real_, n)
    n_known <- !is.na(nn) & nn > 3
    agreement <- if (rc$m == "icc") {
      it <- if ("icc_type" %in% colnames(x))
        sub("_average$", "", .normalise_icc_type(x[["icc_type"]], warn = FALSE))
      else rep(NA_character_, n)
      is.na(it) | it == "agreement"          # blank resolves to the agreement default
    } else rep(FALSE, n)
    use_form <- n_known & !agreement
    gate <- ifelse(use_form, pmin(1 - rho, 3 * (1 - rho) / sqrt(nn - 2)), 1 - rho)
    for (src in list(list(v = se_r, what = paste0("'", rc$se, "'"), only_if_no_se = FALSE,
                          pad = pad_se),
                     list(v = se_ci, what = paste0("'", rc$lo, "' / '", rc$up,
                                                   "' (narrower half-width / 1.96)"),
                          only_if_no_se = TRUE, pad = pad_ci))) {
      v <- src$v
      hit <- which(!is.na(rho) & rho < 1 & !is.na(v) & v > 0 & v > gate + src$pad &
                     (!src$only_if_no_se | is.na(se_r)))
      for (i in hit) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[UNUSUAL] ", src$what, " = ", signif(v[i], 3), " is above the ceiling of a ",
          "raw-scale standard error for ", rc$lab, " = ", signif(rho[i], 3), " (",
          if (use_form[i]) paste0("3 (1 - ", rc$lab, ")/sqrt(n - 2) = ", signif(gate[i], 3),
                                  " at n = ", nn[i])
          else paste0("1 - ", rc$lab, " = ", signif(gate[i], 3),
                      if (agreement[i]) paste0(", the assumption-free bound: the (n, k) ",
                                               "closed form is not a ceiling for an ",
                                               "agreement ICC, whose true SE can exceed it")
                      else ""),
          ") - looks like a Bonett-scale (ln(1 - ", rc$lab, ")) standard error, a CI ",
          "half-width or a variance entered in the natural-scale column. Kept and ",
          "delta-mapped as supplied, so verify the source (a raw SE from a much smaller ",
          "reliability sample than n_sample is the one legitimate way to be here)"))
      }
    }

    # V60: the mirror of V47 from below -- a reported SE, or the SE a reported interval
    # implies, far smaller than the (n, k) closed form (COLIVE audit 2026-09-27: one
    # study's printed ICC intervals implied n = 324-559 for n = 55, and the route
    # preferred them to the closed form, giving those rows about 7 times the weight their
    # n justifies, with no flag). Compared on the Bonett scale, where the routes read a
    # reported interval at its bounds: |ln(1 - lo) - ln(1 - up)| / 3.92, or a natural-scale
    # SE divided by 1 - rho. A valid interval cannot sit far below this benchmark: it is
    # exact at leading order for alpha and a consistency ICC under normality, too SMALL
    # for an agreement ICC (V31) and for alpha on floor-heavy Likert items (V44), and
    # within 3% of the omega sampling SD at k >= 8 (study 11). The interval is consulted
    # only where no SE column is given, as the route does. Average-measures ICC rows are
    # skipped (their interval is on the average-measures scale). [UNUSUAL], data preserved.
    if (is.numeric(reliability_se_min_ratio) && length(reliability_se_min_ratio) == 1L &&
        is.finite(reliability_se_min_ratio) && reliability_se_min_ratio > 0) {
      kk60 <- if (rc$k %in% colnames(x)) suppressWarnings(as.numeric(x[[rc$k]])) else rep(NA_real_, n)
      avg60 <- if (rc$m == "icc" && "icc_type" %in% colnames(x))
        .icc_is_average(.normalise_icc_type(x[["icc_type"]], warn = FALSE)) else rep(FALSE, n)
      okk <- is.finite(kk60) & kk60 >= 2 & is.finite(nn) & nn > 3 & is.finite(rho) & rho < 1
      cf60 <- rep(NA_real_, n)
      if (rc$m == "icc") {
        cf60[okk] <- sqrt(2 * (1 + (kk60[okk] - 1) * rho[okk])^2 /
                            (kk60[okk] * (kk60[okk] - 1) * (nn[okk] - 1)))
      } else {
        cf60[okk] <- sqrt(2 * kk60[okk] / ((kk60[okk] - 1) * (nn[okk] - 2)))
      }
      lo60 <- if (rc$lo %in% colnames(x)) suppressWarnings(as.numeric(x[[rc$lo]])) else rep(NA_real_, n)
      up60 <- if (rc$up %in% colnames(x)) suppressWarnings(as.numeric(x[[rc$up]])) else rep(NA_real_, n)
      rep60 <- rep(NA_real_, n)
      what60 <- rep(NA_character_, n)
      by_se <- okk & is.finite(se_r) & se_r > 0
      rep60[by_se] <- se_r[by_se] / (1 - rho[by_se])
      what60[by_se] <- paste0("'", rc$se, "' gives")
      by_ci <- okk & !by_se & ci_used & is.finite(lo60) & is.finite(up60) & lo60 < 1 & up60 < 1 & lo60 != up60
      rep60[by_ci] <- abs(log(1 - lo60[by_ci]) - log(1 - up60[by_ci])) / (2 * stats::qnorm(.975))
      what60[by_ci] <- paste0("'", rc$lo, "' / '", rc$up, "' give")
      ratio60 <- rep60 / cf60
      for (i in which(is.finite(ratio60) & ratio60 > 0 & ratio60 < reliability_se_min_ratio & !avg60)) {
        n_imp <- if (rc$m == "icc") (nn[i] - 1) / ratio60[i]^2 + 1 else (nn[i] - 2) / ratio60[i]^2 + 2
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[UNUSUAL] ", what60[i], " a standard error ", signif(ratio60[i], 2), " times the ",
          "(n, k) closed form for ", rc$lab, " = ", signif(rho[i], 3), " at n_sample = ",
          format(nn[i], scientific = FALSE), ", the precision of about n = ",
          format(round(n_imp), scientific = FALSE), ". The interval is narrower than the ",
          "sample size allows, and it sets the row's weight in summary() (about ",
          round(1 / ratio60[i]^2), " times what n justifies). Check the source: an ",
          "interval of another quantity, a transcription error or a mislabelled n"))
      }
    }
  }

  # V38: a pool mixing different omegas.
  #
  # omega_type is an estimand, not a label. omega_total is the proportion of total
  # score variance due to all common factors; omega_hierarchical is the proportion due
  # to the general factor alone and is systematically smaller; omega_asymptotic and
  # subscale omegas are different quantities again. Averaging them produces a number
  # that estimates none of them.
  #
  # Severity is [INFO], matching E6 and E8: nothing here is mis-extracted, so there is
  # nothing for the reviewer to verify and [UNUSUAL] would misdescribe it. Both values
  # are correct; what is wrong is pooling them. That is an analyst choice, which is
  # what [INFO] marks in this package (compare E6, E8, V18 and V21).
  #
  # This is the omega analogue of E6 (mixed SMD standardizers) and E8 (mixed z
  # transforms), and it belongs at Tier 1 because it is a property of the input: the
  # estimand is fixed by what the primary study reported, not by any conversion the
  # package performs. It is always active, with no enable_cross_row gate, because
  # unlike the induction and item-count checks it cannot false-fire: two different
  # omega_type values in one pool are different estimands by definition.
  if ((is.null(measure) || identical(measure, "omega")) &&
      n >= 2 && "omega_type" %in% colnames(x) && "omega" %in% colnames(x)) {
    # Compare the estimand rather than its spelling: 'total', 'Total' and 'omega_t'
    # are one estimand, and flagging them as mixed would be a false positive on
    # capitalisation alone. Normalise without warning, since es_from_omega() already
    # warns about unrecognised values and this check must not warn twice.
    ot <- .normalise_omega_type(x[["omega_type"]], warn = FALSE)
    om <- suppressWarnings(as.numeric(x[["omega"]]))
    ot[is.na(ot) & is.finite(om)] <- "total"
    # "unspecified" is now the fallback for an unrecognised omega_type, so it must be
    # excluded here for the same reason V39 excludes it: a value we could not read is
    # not evidence of a mixed estimand, and counting it would fire on any typo.
    ot_known_all <- is.finite(om) & !is.na(ot) & ot != "unspecified"
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
    ot_known <- rep(FALSE, n)
    ot_known[v_groups[[gk]]] <- ot_known_all[v_groups[[gk]]]
    present <- unique(ot[ot_known])
    if (length(present) > 1) {
      for (i in which(ot_known)) {
        others <- setdiff(present, ot[i])
        mix <- c(ot[i], others)
        # Name what actually differs for the types in THIS pool: the old text described
        # total vs hierarchical whatever the pool held, which is wrong for a subscale
        # mix and silent about omega_HS, the one that is not a reliability at all.
        why <- character(0)
        if (all(c("total", "hierarchical") %in% mix))
          why <- c(why, paste0("omega_total (all common factors) and omega_hierarchical ",
                               "(general factor only) answer different questions and ",
                               "omega_h is systematically smaller"))
        if ("hierarchical_subscale" %in% mix)
          why <- c(why, paste0("omega_hierarchical_subscale is the specific factor's share ",
                               "of a subscale score (typically .05-.30), a dimensionality ",
                               "index rather than the reliability of any score, and does ",
                               "not belong in a reliability pool"))
        if (!length(why))
          why <- "these omega types are different estimands"
        row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
          paste0("[INFO] Pool mixes omega estimands: this row reports omega_type = ",
                 "'%s' while the pool also contains '%s'. %s, so their average ",
                 "estimates none of them - split the analysis by omega_type, or enter it ",
                 "as a moderator and report the contrast"),
          ot[i], paste(others, collapse = "', '"), paste(why, collapse = ". Also, ")),
          v_grp_note(gk)))
      }
    }
    }
  }

  # V55: an omega labelled 'total' or 'subscale' whose value is in omega_HS territory.
  #
  # V38 compares labels, so it cannot see an omega_hierarchical_subscale that was
  # transcribed under the label 'subscale' -- the two share the word in most papers,
  # and psych::omega() prints omega_HS as "omega group" beside the subscale totals.
  # That is exactly what the COLIVE RCADS sheet holds: ten 'subscale' omegas from one
  # bifactor paper, all between .04 and .25, which would enter a subscale-reliability
  # pool at face value beside omega_S values near .80.
  #
  # The value is the only evidence available, so this is a verify-the-source flag,
  # [UNUSUAL], data preserved. A genuinely low omega_total (a very short scale with weak
  # loadings) is possible, which is why it is not [INVALID]. A blank omega_type resolves
  # to 'total' here, the documented default, for the same reason V38 does so.
  # 'hierarchical' is not checked: a weak general factor legitimately gives a low
  # omega_h. Scoped to the omega measure like the rest of this family.
  if ((is.null(measure) || identical(measure, "omega")) &&
      "omega" %in% colnames(x) && !is.na(omega_hs_suspect_max)) {
    om55 <- suppressWarnings(as.numeric(x[["omega"]]))
    ot55 <- if ("omega_type" %in% colnames(x))
      .normalise_omega_type(x[["omega_type"]], warn = FALSE) else rep(NA_character_, n)
    ot55[is.na(ot55)] <- "total"
    # strictly positive: a negative omega is already V11's [INVALID] (omega is bounded
    # in [0, 1]), and exactly 0 is a degenerate value that no mislabelling explains
    hit55 <- which(is.finite(om55) & om55 > 0 & om55 <= omega_hs_suspect_max &
                     ot55 %in% c("total", "subscale"))
    for (i in hit55) {
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[UNUSUAL] Low omega for its label: 'omega' = %s is recorded as omega_type = '%s', ",
        "but values at or below %s are typical of omega_hierarchical_subscale (the ",
        "specific factor's share of a subscale score, 'omega group' in psych::omega()), ",
        "not of a subscale or total reliability. Check which coefficient the source ",
        "reports, and record it as 'hierarchical_subscale' if that is what it is"),
        signif(om55[i], 3), ot55[i], signif(omega_hs_suspect_max, 3)))
    }
  }

  # V56: an SEM above the score SD it belongs to (measure = "sem").
  #
  # SEM = SD x sqrt(1 - reliability), so an SEM above the SD of the same scores implies
  # a negative reliability. On real data that is almost always one of three extraction
  # errors: the smallest detectable change entered as the SEM (SDC95 = 2.77 x SEM, so
  # any reliability above 0.87 pushes it past the SD), an SEM on the total score beside
  # an SD on the item-mean score, or raw scores beside T-scores. Checked for every route
  # that carries its own SEM (a reported SEM, a reported SDC converted at its level, the
  # SD of the differences or the limits of agreement), against 'scale_sd' on the same
  # row, beyond the rounding of the two values. [UNUSUAL], data preserved: a negative
  # ICC is possible in principle, and which of the two numbers is wrong cannot be told.
  if ((is.null(measure) || identical(measure, "sem")) && "scale_sd" %in% colnames(x)) {
    sd56 <- suppressWarnings(as.numeric(x[["scale_sd"]]))
    num56 <- function(col) if (col %in% colnames(x)) suppressWarnings(as.numeric(x[[col]])) else rep(NA_real_, n)
    lvl56 <- if ("sdc_level" %in% colnames(x)) x[["sdc_level"]] else rep(NA_real_, n)
    sdd56 <- num56("sd_diff")
    # the limits of agreement stand in for a missing SD of the differences, as in
    # es_from_sd_diff(); the row's message then names the limits
    loa56 <- .ci_width(num56("loa_lo"), num56("loa_up")) / (2 * stats::qnorm(0.975))
    from_loa56 <- is.na(sdd56) & !is.na(loa56)
    sdd56[from_loa56] <- loa56[from_loa56]
    # The rounding of each reported value, carried to the SEM it gives (audit 2026-11-07b,
    # kM-10): half a unit of its printed precision, 0.5 for a value stored as an integer
    # (.print_pad(), the rule of nD-01: an SD of 2.3 printed 2 and an SDC of 5.70 printed 6 at
    # an ICC of 0.2 read as 2 +/- 0.05 and 6 +/- 0.05, an SEM of 2.165 "above" an SD of 2),
    # divided by what turns the value into an SEM (z sqrt(2) for an SDC, sqrt(2) for the SD of
    # the differences, 2 x 1.96 x sqrt(2) for each limit of agreement, whose own rounding is
    # the one printed, not that of the SD derived from them).
    sdc_z56 <- .sdc_z(lvl56)
    pad_loa56 <- (.print_pad(num56("loa_lo")) + .print_pad(num56("loa_up"))) / (2 * stats::qnorm(0.975))
    pad_sdd56 <- ifelse(from_loa56, pad_loa56, .print_pad(sdd56))
    cand56 <- list(
      list(col = rep("sem", n),     sem = num56("sem"),                       pad = .print_pad(num56("sem"))),
      list(col = rep("sdc", n),     sem = num56("sdc") / (sdc_z56 * sqrt(2)),
           pad = .print_pad(num56("sdc")) / (sdc_z56 * sqrt(2))),
      list(col = ifelse(from_loa56, "loa_lo' and 'loa_up", "sd_diff"),
           sem = sdd56 / sqrt(2), pad = pad_sdd56 / sqrt(2)))
    for (cd in cand56) {
      hit <- which(is.finite(cd$sem) & cd$sem > 0 & is.finite(sd56) & sd56 > 0 & cd$sem > sd56)
      for (i in hit) {
        # an SEM that only rounds past the SD is not flagged
        pad <- cd$pad[i] + .print_pad(sd56[i])
        if (cd$sem[i] <= sd56[i] + pad + 1e-12) next
        row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
          "[UNUSUAL] SEM above the score SD: '%s' %s an SEM of %s, above ",
          "'scale_sd' = %s, which would mean a negative reliability. Check that both ",
          "are on the same scoring (total or item-mean score, raw or T-scores) and that ",
          "the value is not a smallest detectable change (SDC95 = 2.77 x SEM) entered as ",
          "an SEM"), cd$col[i], if (from_loa56[i] && !identical(cd$col[i], "sem") &&
                                    !identical(cd$col[i], "sdc")) "give" else "gives",
          signif(cd$sem[i], 4), signif(sd56[i], 4)))
      }
    }
  }

  # V57: an SDC whose confidence level is missing or unreadable (measure = "sem").
  #
  # es_from_sdc() recovers the SEM as SDC / (z sqrt(2)), and z is the level's. A blank
  # level is read as 95%, the COSMIN and majority convention, but an MDC90 read that way
  # returns an SEM 16% too small and an MDC67 (sqrt(2) x SEM) one 49% too small, with no
  # other signal anywhere: the recovered SEM is a perfectly ordinary number. [INFO] for
  # the blank (the default is usually right), [INVALID] for a level that is not a
  # confidence level at all, which leaves the SDC route with no estimate. The value is
  # not blanked under correct_inputs: a blank level would be read as 95%, which is a
  # different claim from "unreadable".
  if ((is.null(measure) || identical(measure, "sem")) && "sdc" %in% colnames(x)) {
    sdc57 <- suppressWarnings(as.numeric(x[["sdc"]]))
    lvl57 <- if ("sdc_level" %in% colnames(x)) suppressWarnings(as.numeric(x[["sdc_level"]])) else rep(NA_real_, n)
    has57 <- is.finite(sdc57) & sdc57 > 0
    for (i in which(has57 & is.na(lvl57))) {
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'sdc' reported without 'sdc_level': it is read as an SDC95 ",
        "(1.96 x sqrt(2) x SEM). If the study reports an MDC90 or an MDC67, record the ",
        "level, since the SEM recovered from it would otherwise be 16% or 49% too small"))
    }
    for (i in which(has57 & !is.na(lvl57) & is.na(.sdc_z(lvl57)))) {
      # a level below 50% (after reading a number above 1 as a percentage) is the critical
      # value or the multiplier typed in place of the level, as .sdc_z() reads it (QH11 of the
      # broad audit of 59f8bb0, hG-07): the message names that confusion
      lv_i <- if (lvl57[i] > 1) lvl57[i] / 100 else lvl57[i]
      why <- if (lv_i > 0 && lv_i < 0.5) {
        " (below 50%, so probably a critical value or a multiplier typed in place of the level, such as 1.96 for an SDC95)"
      } else ""
      row_issues[[i]] <- c(row_issues[[i]], sprintf(paste0(
        "[INVALID] 'sdc_level' = %s is not a confidence level%s: give 95, 90 or 67 (or ",
        "0.95, 0.90, 0.67). The SDC cannot be converted to an SEM, so this row's SDC ",
        "route returns no estimate"), format(lvl57[i]), why))
    }
  }

  # V59: an SEM route refused because the coefficient is not the observed score's
  # reliability (measure = "sem"; COLIVE audit 2026-09-27, C-1).
  #
  # es_from_sd_reliability() returns no SEM from an ordinal (polychoric) alpha or omega,
  # omega_hierarchical, omega_hierarchical_subscale or the asymptotic omega: SD x
  # sqrt(1 - rho) is the SEM of the score whose SD is scale_sd only when rho is THAT
  # score's reliability. Before, 34 such rows of the COLIVE RCADS sheet produced an SEM
  # that was no score's (too small from a latent-response coefficient, too large from
  # omega_h or omega_HS) with nothing but the generic C11 note. Named here so the row
  # does not leave the pool in silence (the V46 principle). [INFO]: nothing is
  # mis-extracted, the coefficient is simply not an input for an SEM; another route on
  # the same row (sd_icc, a reported SEM) is unaffected.
  if ((is.null(measure) || identical(measure, "sem")) && "scale_sd" %in% colnames(x)) {
    sd59 <- suppressWarnings(as.numeric(x[["scale_sd"]]))
    chr59 <- function(col) if (col %in% colnames(x)) x[[col]] else rep(NA_character_, n)
    num59 <- function(col) {
      if (col %in% colnames(x)) suppressWarnings(as.numeric(x[[col]])) else rep(NA_real_, n)
    }
    a59 <- num59("cronbach_alpha")
    o59 <- num59("omega")
    lat_a59 <- .normalise_alpha_type(chr59("alpha_type"), warn = FALSE) %in% "polychoric"
    lat_o59 <- .normalise_omega_matrix(chr59("omega_matrix"), warn = FALSE) %in% "polychoric"
    ot59 <- .normalise_omega_type(chr59("omega_type"), warn = FALSE)
    has_sd59 <- is.finite(sd59) & sd59 > 0
    for (i in which(has_sd59 & is.finite(a59) & lat_a59)) {
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'cronbach_alpha' is an ordinal (polychoric) alpha, the reliability of latent ",
        "item responses rather than of the observed score whose SD is 'scale_sd': SD x ",
        "sqrt(1 - alpha) is not that score's SEM, so the sd_alpha route gives no SEM for ",
        "this row. An SEM needs the observed-score (Pearson) alpha"))
    }
    bad_o59 <- lat_o59 | ot59 %in% c("hierarchical", "hierarchical_subscale", "asymptotic")
    for (i in which(has_sd59 & is.finite(o59) & bad_o59)) {
      why <- if (lat_o59[i]) {
        "an ordinal (polychoric) omega, the reliability of latent item responses"
      } else {
        switch(ot59[i],
               hierarchical = "omega_hierarchical, which counts the group factors as error",
               hierarchical_subscale = paste0("omega_hierarchical_subscale, the specific ",
                                              "factor's share and not a reliability"),
               asymptotic = "the asymptotic omega of an infinitely long test")
      }
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[INFO] 'omega' is ", why, ", not the reliability of the observed score whose SD ",
        "is 'scale_sd': SD x sqrt(1 - omega) is not that score's SEM, so the sd_omega ",
        "route gives no SEM for this row. An SEM needs omega_total (or omega_S for a ",
        "subscale score)"))
    }
  }

  # V60 for the SEM and the SDC (lot 3, A3): a REPORTED SEM or SDC interval (or SEM
  # standard error) too narrow for its n, the twin of V60 above. Since the 2026-09-28
  # bias-term fix a reported interval moves with its estimate, so a narrow one no longer
  # trips the false [INVALID] that used to be its only sign, and V4 skips these triplets.
  # Read where the weight comes from it (the selected route is sem or sdc with a reported
  # SE or CI), on the log scale as the route reads it: |ln(up) - ln(lo)| / 3.92, or
  # sem_se / sem. The benchmark is the SE at the LARGEST df the design allows,
  # sqrt(1 / (2 (n - 1)(k - 1))): k = n_measurements (2 if blank) for a test-retest SEM,
  # k = n_items for an internal-consistency one. An exact chi-square interval never falls
  # below it (ratio >= 1.000 at every n from 5 to 1000, audit script 65). The
  # specification's n - 1 benchmark was refused: it fired on 11 of the 94 PHQ-9 bootstrap
  # MDC intervals of Wang et al. (BMJ 2026), which are internal-consistency SEMs over 9
  # items and legitimately down to 0.41 of it, and on any exact interval at
  # (n - 1)(k - 1) df with k >= 9. With sem_basis blank the design is unknown, so the
  # benchmark takes the larger of the two counts on the row, max(n_items, n_measurements,
  # 2): the largest df either basis could have, hence a benchmark no valid interval of
  # either kind falls below (an explicit basis can only give a larger one). The price is
  # sensitivity on a test-retest SEM of a long scale (47 items: only an interval about 14
  # times too narrow fires). Without n_items the largest df is unknown (an
  # internal-consistency SEM over an unknown item count can exceed any bound) and the check
  # stays silent, as V44 does without item_min. [UNUSUAL], data preserved, leading quoted
  # column routes it to crude.
  if ((is.null(measure) || identical(measure, "sem")) &&
      is.numeric(reliability_se_min_ratio) && length(reliability_se_min_ratio) == 1L &&
      is.finite(reliability_se_min_ratio) && reliability_se_min_ratio > 0 &&
      any(c("sem", "sdc") %in% colnames(x))) {
    num60 <- function(col) if (col %in% colnames(x)) suppressWarnings(as.numeric(x[[col]])) else rep(NA_real_, n)
    sel60 <- .sem_selected_route(x, sem_to_es = sem_to_es, sem_df = sem_df)
    basis60 <- if ("sem_basis" %in% colnames(x)) .normalise_sem_basis(x[["sem_basis"]], warn = FALSE) else rep("unspecified", n)
    nn60 <- num60("n_sample")
    ki60 <- num60("n_items")
    km60 <- num60("n_measurements")
    k60 <- ifelse(basis60 == "internal_consistency", ki60,
                  ifelse(basis60 == "test_retest", km60, NA_real_))
    k60[basis60 == "test_retest" & is.na(k60)] <- 2
    blank60 <- basis60 == "unspecified" & is.finite(ki60)
    k60[blank60] <- pmax(ki60[blank60], ifelse(is.finite(km60[blank60]), km60[blank60], 2))
    df60 <- (nn60 - 1) * (k60 - 1)
    for (i in which(sel60$route %in% c("sem", "sdc") &
                    sel60$se_source %in% c("reported_se", "reported_ci") &
                    is.finite(df60) & df60 >= 1)) {
      if (identical(sel60$route[i], "sem")) {
        se_i <- if (identical(sel60$se_source[i], "reported_se")) num60("sem_se")[i] / num60("sem")[i] else
          abs(log(num60("sem_ci_up")[i]) - log(num60("sem_ci_lo")[i])) / (2 * stats::qnorm(0.975))
        what <- if (identical(sel60$se_source[i], "reported_se")) "'sem_se' gives" else "'sem_ci_lo' / 'sem_ci_up' give"
      } else {
        se_i <- abs(log(num60("sdc_ci_up")[i]) - log(num60("sdc_ci_lo")[i])) / (2 * stats::qnorm(0.975))
        what <- "'sdc_ci_lo' / 'sdc_ci_up' give"
      }
      ratio <- se_i / sqrt(1 / (2 * df60[i]))
      if (!is.finite(ratio) || ratio <= 0 || ratio >= reliability_se_min_ratio) next
      n_imp <- (df60[i] / ratio^2) / (k60[i] - 1) + 1
      fk60 <- format(k60[i], scientific = FALSE)
      row_issues[[i]] <- c(row_issues[[i]], paste0(
        "[UNUSUAL] ", what, " a log-scale standard error ", signif(ratio, 2), " times the ",
        "smallest this design allows (", if (basis60[i] == "internal_consistency")
          paste0(fk60, " items") else if (basis60[i] == "test_retest")
          paste0(fk60, " occasions") else
          paste0(fk60, " items or occasions, the larger count on the row, as 'sem_basis' ",
                 "is blank,"),
        " at n_sample = ", format(nn60[i], scientific = FALSE), "), the precision of about n = ",
        format(round(n_imp), scientific = FALSE), ". The interval is narrower than the sample ",
        "size allows, and it sets the row's weight in summary() (about ", round(1 / ratio^2),
        " times what n justifies). Check the source: an interval of another quantity, a ",
        "transcription error or a mislabelled n"))
    }
  }

  # V62: the SD behind SD x sqrt(1 - reliability) comes from another sample than the
  # reliability (lot 3, A6; audit 2026-09-27, C-3). With the optional column scale_sd_n
  # -- the number of participants the scale SD was computed on -- a row whose SEM is
  # computed as SD x sqrt(1 - rho) (the selected route is sd_icc, sd_alpha or sd_omega)
  # and whose scale_sd_n differs from n_sample beyond missing data (more than max(2, 2%
  # of n_sample)) mixes the spread of one sample with the reliability of another. COSMIN
  # rates an SEM from the SD of another population inadequate (Box 7, item 4). Motivating
  # case: an ICC on a retest subsample of 1019 beside the SD of the full sample of 3601.
  # [UNUSUAL], data preserved (the route still computes it: the analyst decides).
  if ((is.null(measure) || identical(measure, "sem")) && "scale_sd_n" %in% colnames(x) &&
      "scale_sd" %in% colnames(x)) {
    sdn62 <- suppressWarnings(as.numeric(x[["scale_sd_n"]]))
    nn62 <- if ("n_sample" %in% colnames(x)) suppressWarnings(as.numeric(x[["n_sample"]])) else rep(NA_real_, n)
    if (any(is.finite(sdn62) & is.finite(nn62))) {
      sel62 <- .sem_selected_route(x, sem_to_es = sem_to_es, sem_df = sem_df)
      coef62 <- c(sd_icc = "ICC", sd_alpha = "alpha", sd_omega = "omega")
      for (i in which(sel62$route %in% names(coef62) & is.finite(sdn62) & is.finite(nn62) &
                      nn62 > 0 & abs(sdn62 - nn62) > pmax(2, 0.02 * nn62))) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(
          "[UNUSUAL] 'scale_sd_n' = ", format(sdn62[i], scientific = FALSE), " differs from ",
          "'n_sample' = ", format(nn62[i], scientific = FALSE), ": the SD in SD x sqrt(1 - ",
          coef62[[sel62$route[i]]], ") was computed on another sample than the ",
          coef62[[sel62$route[i]]], ", so this SEM mixes the spread of one sample with the ",
          "reliability of another, and a more heterogeneous sample's SD inflates it. COSMIN ",
          "rates an SEM from the SD of another population inadequate. Use the SD of the ",
          "reliability sample where the source gives it (for a test-retest ICC, pooled over ",
          "both occasions), or keep the row for a sensitivity analysis"))
      }
    }
  }

  # V39: a pool mixing omega estimators.
  #
  # Omega is not one computation, and which one produced the number moves it far more
  # than most moderators do. Zinbarg et al. (2006) ran several estimators over
  # identical data: the first principal component overestimated omega_h by about +0.40
  # on average, against about +0.02 for a hierarchical (bifactor) CFA. Revelle &
  # Zinbarg (2009) record EFA returning omega_h = .04 where CFA returns exactly 0.0 on
  # the same data. A bias of that size is larger than any moderator effect a
  # reliability-generalization review is likely to report, so a pool mixing estimators
  # can manufacture a finding that is purely an artefact of which software each author
  # ran.
  #
  # The treatment of "unspecified" is the whole design. Most primary studies do not
  # name their estimator, so counting "unspecified" as a level would make this fire on
  # nearly every real dataset and be tuned out within a week. It fires only when two
  # different known estimators coexist, which is a fact about the data rather than
  # about what the reviewer failed to code. A pool of known plus unspecified stays
  # silent here; the unspecified rows are a reporting-quality observation for the
  # review to make, not a mixing error.
  #
  # Severity is [INFO], matching V38 and its Tier-2 cousins E6 and E8: nothing is
  # mis-extracted and there is nothing to verify, since every value is correct for the
  # estimator that produced it. What is wrong is pooling them, an analyst choice.
  if ((is.null(measure) || identical(measure, "omega")) &&
      n >= 2 && "omega_estimator" %in% colnames(x) && "omega" %in% colnames(x)) {
    oe <- .normalise_omega_estimator(x[["omega_estimator"]], warn = FALSE)
    om_v <- suppressWarnings(as.numeric(x[["omega"]]))
    known_all <- is.finite(om_v) & !is.na(oe) & oe != "unspecified"
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
    known <- rep(FALSE, n)
    known[v_groups[[gk]]] <- known_all[v_groups[[gk]]]
    present <- unique(oe[known])
    if (length(present) > 1) {
      for (i in which(known)) {
        row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
          paste0("[INFO] Pool mixes omega estimators: this row was estimated by '%s' ",
                 "while the pool also contains '%s'. The estimator moves omega more than ",
                 "most moderators do - a first principal component overestimates omega_h by ",
                 "~0.40 where a bifactor CFA overestimates it by ~0.02 (Zinbarg et al. 2006) ",
                 "- so a mixed pool can produce a moderator effect that is an artefact of ",
                 "which software each author ran. Split by estimator, or enter it as a ",
                 "moderator and report the contrast"),
          oe[i], paste(setdiff(present, oe[i]), collapse = "', '")), v_grp_note(gk)))
      }
    }
    }
  }

  # V54: a pool mixing omegas computed on different correlation matrices / metrics.
  #
  # The omega member of the V45 family, for the axis V38 and V39 do not cover. An omega
  # fitted to polychoric correlations and read off the standardised loadings ("ordinal
  # omega", the usual hand computation after a WLSMV categorical CFA) is the
  # reliability of the continuous latent responses, not of the observed sum score, and
  # runs above a Pearson-based omega on the same data (the ordinal-alpha argument of
  # Chalmers 2018). Green & Yang's (2009) categorical omega uses the same polychoric model
  # but returns to the observed-score metric, so it targets what a Pearson omega targets.
  # The COLIVE RCADS sheet records 34 Pearson and 37 polychoric matrices among its
  # coefficients, with Mplus behind 51 of its 95 omegas, so the mix is the ordinary case
  # rather than an edge one. study 11's own pilot measured a -0.107 gap between a
  # Pearson alpha and a WLSMV/polychoric omega where the same-matrix contrast was -0.010.
  #
  # Same design as V39: "unspecified" is not a level (most papers do not say), only two
  # KNOWN values fire, [INFO] because nothing is mis-extracted, always active, scoped by
  # flag_group. The first quoted token is the column name so the scope router sends it
  # to the crude columns only.
  if ((is.null(measure) || identical(measure, "omega")) &&
      n >= 2 && "omega_matrix" %in% colnames(x) && "omega" %in% colnames(x)) {
    omx <- .normalise_omega_matrix(x[["omega_matrix"]], warn = FALSE)
    om_m <- suppressWarnings(as.numeric(x[["omega"]]))
    known_all <- is.finite(om_m) & !is.na(omx) & omx != "unspecified"
    for (gk in seq_along(v_groups)) {             # one pool per flag_group stratum
      known <- rep(FALSE, n)
      known[v_groups[[gk]]] <- known_all[v_groups[[gk]]]
      present <- unique(omx[known])
      if (length(present) > 1) {
        for (i in which(known)) {
          others <- setdiff(present, omx[i])
          mix <- c(omx[i], others)
          why <- if ("polychoric" %in% mix) {
            paste0("An omega read off polychoric loadings (ordinal omega) is the ",
                   "reliability of hypothetical latent responses, not of the observed sum ",
                   "score, and runs above Pearson-based and categorical (Green & Yang) ",
                   "omegas, which both target the observed score")
          } else {
            paste0("Pearson-based and categorical (Green & Yang) omegas both target the ",
                   "observed sum score, but the linear model behind the first is ",
                   "misspecified for ordinal items, so the two need not agree")
          }
          row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
            paste0("[INFO] Pool mixes omega metrics ('omega_matrix'): this row was ",
                   "computed on the %s basis while the pool also contains '%s'. %s. ",
                   "omega_matrix enters neither the estimate nor the standard error, so ",
                   "nothing else can see the mix. Split by omega_matrix, or enter it as a ",
                   "moderator and report the contrast"),
            omx[i], paste(others, collapse = "', '"), why), v_grp_note(gk)))
        }
      }
    }
  }

  # V45: a pool mixing raw (covariance-matrix) and standardised (correlation-matrix)
  # alpha. The alpha analogue of V38/V43, and the third member of that family.
  #
  # They are different coefficients, not two names for one. Raw alpha is computed from
  # the covariance matrix and standardised alpha from the correlation matrix -- alpha
  # on standardised items -- and they coincide only when the item variances are equal,
  # separating as those variances spread. psych::alpha() prints both (raw_alpha and
  # std.alpha), so an extractor routinely has the pair in front of them with nothing
  # in the sheet recording which one was taken.
  #
  # Nothing numeric can reveal the mix: alpha_type does not enter the point estimate
  # or the (n, k) closed-form SE, so a pool holding both is silent everywhere else,
  # exactly as V43 is the only thing that can see an agreement/consistency ICC mix.
  #
  # "unspecified" is not a level, following V39 and NOT V43. V43 resolves a blank to
  # the package default because icc_type HAS one the user accepted by not overriding
  # it; there is no package default here, the coefficient comes from the study, and
  # most primary reports never say which they computed. Counting blanks as raw would
  # make this fire on nearly every real dataset, on a guess, and it would be tuned out.
  #
  # [INFO] for V38 and V39's reason: nothing is mis-extracted and there is nothing to
  # verify, since each value is correct for the matrix that produced it. What is wrong
  # is pooling them, which is an analyst choice. Always active -- two known types in
  # one pool are different estimands by definition, so it cannot false-fire.
  if ((is.null(measure) || identical(measure, "alpha")) &&
      n >= 2 && "alpha_type" %in% colnames(x) && "cronbach_alpha" %in% colnames(x)) {
    at <- .normalise_alpha_type(x[["alpha_type"]], warn = FALSE)
    al_v <- suppressWarnings(as.numeric(x[["cronbach_alpha"]]))
    known_all <- is.finite(al_v) & !is.na(at) & at != "unspecified"
    # Which pairs of types are different estimands. "observed" (lot 3, a-5: an
    # observed-score alpha, raw or standardised not stated) may be either observed-score
    # form, so it conflicts only with "polychoric" (the latent-response estimand); raw
    # against standardised and polychoric against anything else conflict as before.
    conflict45 <- function(a, b) {
      a != b && ("polychoric" %in% c(a, b) ||
                   setequal(c(a, b), c("covariance", "correlation")))
    }
    for (gk in seq_along(v_groups)) {           # one pool per flag_group stratum
      known <- rep(FALSE, n)
      known[v_groups[[gk]]] <- known_all[v_groups[[gk]]]
      present <- unique(at[known])
      if (length(present) > 1) {
        for (i in which(known)) {
          others <- present[vapply(present, function(b) conflict45(at[i], b), logical(1))]
          if (!length(others)) next
          mix <- c(at[i], others)
          # What differs depends on which types this pool holds. The polychoric
          # (ordinal) case is a change of ESTIMAND -- latent responses rather than the
          # observed score -- not merely of item weighting, so it gets its own sentence.
          why <- character(0)
          if ("polychoric" %in% mix)
            why <- c(why, paste0("Polychoric-matrix (ordinal) alpha is the reliability of ",
                                 "hypothetical continuous latent responses, not of the ",
                                 "observed sum score, and runs above observed-score alpha, ",
                                 "the more so with few categories and skewed items ",
                                 "(Chalmers 2018)"))
          if (all(c("covariance", "correlation") %in% mix))
            why <- c(why, paste0("Raw and standardised alpha are different coefficients, ",
                                 "equal only when the item variances are"))
          lab45 <- function(t) {
            ifelse(t == "observed", "observed-score (raw or standardised)", paste0(t, "-matrix"))
          }
          row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
            paste0("[INFO] Pool mixes alpha types ('alpha_type'): this row reports the %s ",
                   "alpha while the pool also contains %s alpha. %s. alpha_type ",
                   "enters neither the estimate nor the standard error, so nothing else ",
                   "can see the mix. Split by type, or enter it as a moderator and report ",
                   "the contrast"),
            lab45(at[i]), paste(lab45(others), collapse = " and "), paste(why, collapse = ". ")),
            v_grp_note(gk)))
        }
      }
    }
  }

  # V35: 2x2 event rates spanning a wide range in a correlation pool.  #
  # This is a disclosure about the tetrachoric route's precision, not a data error and
  # not a suggestion to use a different estimand; there is no alternative, as
  # ?convert_df explains under table_2x2_to_cor.
  #
  # The tetrachoric is estimated by solving a bivariate-normal probability for rho, and
  # how sharply the data identify rho depends on the margins: dp11/drho at rho = 0.30
  # falls from 0.167 at a 50% event rate to 0.068 at 10% and 0.016 at 2%, a roughly
  # tenfold collapse in identification. Its standard error inflates correspondingly, so
  # a rare-event study contributes far less precision to an inverse-variance pool than
  # its sample size suggests. That is correct behaviour, since the information really
  # is not there, but in a pool mixing common and rare outcomes it quietly concentrates
  # the weight on the common-outcome studies. Worth stating; nothing to fix.
  #
  # This is not a phi gate. phi is not offered as an alternative, and margin
  # heterogeneity is precisely the condition under which phi would be least defensible.
  if (isTRUE(enable_cross_row) && n >= 2 &&
      !is.null(measure) && length(measure) == 1 && measure %in% c("r", "z")) {
    cell_cols <- c("n_cases_exp", "n_controls_exp", "n_cases_nexp", "n_controls_nexp")
    get35 <- function(col) {
      if (col %in% colnames(x)) suppressWarnings(as.numeric(x[[col]])) else rep(NA_real_, n)
    }
    # A table entered as events + arm sizes is the same table (es_from_2x2_sum() gives
    # the same r), so its non-events are derived as that route derives them; the note
    # used to need the four cells (audit 2026-10-07).
    c35 <- lapply(setNames(cell_cols, cell_cols), get35)
    c35$n_controls_exp <- ifelse(is.na(c35$n_controls_exp),
                                 get35("n_exp") - c35$n_cases_exp, c35$n_controls_exp)
    c35$n_controls_nexp <- ifelse(is.na(c35$n_controls_nexp),
                                  get35("n_nexp") - c35$n_cases_nexp, c35$n_controls_nexp)
    if (any(!is.na(c35$n_cases_exp))) {
      cm <- do.call(cbind, c35)
      ok2x2_all <- rowSums(!is.finite(cm)) == 0 & rowSums(cm) > 0 & rowSums(cm < 0) == 0
      ev <- rep(NA_real_, n)
      ev[ok2x2_all] <- (cm[ok2x2_all, "n_cases_exp"] + cm[ok2x2_all, "n_cases_nexp"]) /
                       rowSums(cm[ok2x2_all, , drop = FALSE])
      for (gk in seq_along(v_groups)) {           # one pool per flag_group stratum
      ok2x2 <- rep(FALSE, n)
      ok2x2[v_groups[[gk]]] <- ok2x2_all[v_groups[[gk]]]
      if (sum(ok2x2) >= 2) {
        rng <- range(ev[ok2x2])
        # Fire only when the pool BOTH spans a wide range and reaches into the region
        # where identification is materially weaker; a pool sitting entirely at 0.3-0.6
        # has nothing to disclose.
        if ((rng[2] - rng[1]) >= margin_range_min && (rng[1] < 0.10 || rng[2] > 0.90)) {
          for (i in which(ok2x2)) {
            row_issues[[i]] <- c(row_issues[[i]], paste0(sprintf(
              # the quoted 'r' routes the note to the crude scope (a sample-size column is
              # shared by both scopes); without it the note was copied into flags_adjusted
              # of rows with no adjusted estimate (audit 2026-10-07)
              paste0("[INFO] Event rates across the 2x2 rows span %.2f to %.2f. The ",
                     "tetrachoric correlation ('r') is weakly identified at extreme margins ",
                     "(identification falls ~10x from a 50%% to a 2%% event rate), so ",
                     "its standard error inflates there and rare-outcome rows carry ",
                     "less weight than their sample size implies. This row's event ",
                     "rate is %.2f. Correct behaviour, not an extraction error"),
              rng[1], rng[2], ev[i]), v_grp_note(gk)))
          }
        }
      }
      }
    }
  }

  # V24's quantiles out of order, set to missing once every check has read them
  for (b in .v24_blank) for (cc in b$cols) x[[cc]][b$i] <- NA_real_

  issues <- vapply(row_issues, function(v) {
    if (length(v) == 0) return("")
    paste(v, collapse = "; ")
  }, character(1))

  if (verbose) {
    any_bad <- which(nchar(issues) > 0)
    if (length(any_bad) > 0) {
      msgs <- paste0("  Row ", any_bad, ": ", issues[any_bad])
      message("Input data validation:\n", paste(msgs, collapse = "\n"))
    }
  }

  list(data = x, issues = issues)
}


#########

#' Format a method suffix like " (from means_sd)"
#' @param method character scalar or NA/NULL
#' @return character scalar (empty string if method is unavailable)
#' @noRd
.method_suffix <- function(method) {
  if (is.null(method) || is.na(method) || !nzchar(method)) return("")
  paste0(" (from ", method, ")")
}

#' Which transform each route put in the `z` column
#'
#' `measure = "z"` is meant to hold one quantity, Fisher's z, so that the column can
#' be pooled. Until the second audit of 2026-11-02 it did not: the SMD family under
#' \code{smd_to_cor = "viechtbauer"} (the default) reported the variance-stabilising
#' transform of Jacobs & Viechtbauer (2017), which depends on the split of the groups.
#' Since C-10 every route writes \eqn{z = atanh(r)} of its own r (metafor ZBIS for the
#' biserial), so on the routes of the package every entry is "fisher" and E8 has
#' nothing to report; this classification is kept as the guard that would name a route
#' writing anything else (C-15: a per-row classification has no object while every
#' route is Fisher's z).
#'
#' This is not the estimand difference between \code{viechtbauer} (the biserial) and
#' \code{lipsey_cooper} (the point-biserial), which is a documented choice. It is the
#' separate fact of whether the z column is \code{atanh()} of the r column.
#'
#' The classification is derived from the output rather than from a list of route
#' names. Every method frame carries both \code{r} and \code{z}, so each route is
#' classified by asking whether its own z equals \code{atanh()} of its own r. A
#' hardcoded map of route names would misclassify any new route without saying so,
#' and would drift out of date as route names change.
#'
#' @param res the list of per-method data frames built by \code{convert_df()}
#' @return named character vector, names are \code{info_used} values, entries
#'   "fisher", "vst" or NA when a route offered no row to classify
#' @noRd
.z_transform_by_route <- function(res) {
  out <- character(0)
  for (k in seq_along(res)) {
    f <- res[[k]]
    if (!is.data.frame(f) || !all(c("r", "z", "info_used") %in% names(f))) next
    ok <- which(is.finite(f$r) & is.finite(f$z) & abs(f$r) < 1 & abs(f$r) > 1e-8)
    if (!length(ok)) next
    # Classify on ALL usable rows, not the first: a route that agreed with atanh()
    # on one row and not another would be a third thing, and must not be recorded
    # as either.
    is_fisher <- abs(f$z[ok] - atanh(f$r[ok])) < 1e-8
    lab <- if (all(is_fisher)) "fisher" else if (!any(is_fisher)) "vst" else "mixed"
    for (nm in unique(as.character(f$info_used[ok]))) {
      if (is.na(nm) || !nzchar(nm)) next
      # A route seen twice must not flip label; disagreement is recorded as "mixed"
      # rather than resolved silently.
      out[nm] <- if (!is.null(out[nm]) && !is.na(out[nm]) && out[nm] != lab) "mixed" else lab
    }
  }
  out
}

#' Format a min/max method suffix for cross-method flags
#' @param min_info character scalar or NA/NULL
#' @param max_info character scalar or NA/NULL
#' @return character scalar like " - min: means_sd, max: student_t"
#' @noRd
.minmax_suffix <- function(min_info, max_info) {
  parts <- character(0)
  if (!is.null(min_info) && !is.na(min_info) && nzchar(min_info))
    parts <- c(parts, paste0("min: ", min_info))
  if (!is.null(max_info) && !is.na(max_info) && nzchar(max_info))
    parts <- c(parts, paste0("max: ", max_info))
  if (length(parts) == 0) return("")
  paste0(" - ", paste(parts, collapse = ", "))
}

#' Format a cross-row reference as "study_id (row N)" or "row N"
#'
#' Used by cross-row flags (V23, Category H) so a referenced study can be
#' identified by its study_id without counting rows. Falls back to the bare
#' row number when no study_id is available for that row.
#'
#' @param idx integer vector of row indices to reference
#' @param study_id character vector of per-row study IDs (or NULL), indexed by idx
#' @param row_num NULL, or the number printed for each index (indexed by idx): the
#'   row_id of the input row, where idx is a position in a frame that is not one row
#'   per input row (Category H in the long layout, audit 2026-11-02b F-06)
#' @return character vector of formatted references, same length as idx
#' @noRd
.row_ref <- function(idx, study_id = NULL, row_num = NULL) {
  vapply(idx, function(i) {
    sid_i <- if (!is.null(study_id) && !is.na(i) &&
                 i >= 1 && i <= length(study_id)) {
      as.character(study_id[i])
    } else {
      NA_character_
    }
    k <- if (!is.null(row_num) && !is.na(i) && i >= 1 && i <= length(row_num)) {
      as.integer(row_num[i])
    } else as.integer(i)
    if (!is.na(sid_i) && nzchar(sid_i)) {
      # Use .group_label() here rather than the raw study_id: a study_id containing
      # "; ", such as "Huang; 2017", is split by the flag merge, which truncates the
      # message and mis-routes the leading fragment. That fragment carries no quoted
      # column name, so it matches every scope and lands in both crude and adjusted.
      # This covers V23 (:1379), V36 (:1455) and Category H (:2767) in one place.
      sprintf("%s (row %d)", .group_label(sid_i), k)
    } else {
      sprintf("row %d", k)
    }
  }, character(1))
}

#' .by_group() with the label of each pool read from another key
#'
#' Under format_adjusted = "long" the cross-row checks are scoped by estimation scope,
#' which .flag_es_quality() folds into the pool key; the folded key is not a group the
#' user defined, and printing it gave "(within group 'crude')" on data without any
#' flag_group (audit 2026-11-02b, F-15). Pools are formed on `group_key`, the label and
#' whether to print one at all are read on `label_key` (the user's flag_group key). With
#' `label_key = group_key` this is .by_group().
#' @noRd
.by_group_lab <- function(group_key, label_key, n, fn) {
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  groups <- split(seq_len(n), group_key)
  multi <- length(unique(label_key)) > 1L
  for (k in seq_along(groups)) {
    idx <- groups[[k]]
    sub <- fn(idx)
    for (j in seq_along(idx)) {
      msgs <- sub[[j]]
      if (length(msgs) && multi) {
        msgs <- paste0(msgs, " (within group '", .group_label(label_key[idx[1]]), "')")
      }
      flags[[idx[j]]] <- msgs
    }
  }
  flags
}

#' Whether the route of each row reversed the direction of its estimate
#'
#' The binary routes compute their estimate (and an NNT, from the baseline risk the user
#' gave for the non-exposed group as entered) in the labelling of the input, then change
#' its sign when the route's reverse_* column is TRUE. A check that reads the output
#' estimate against inputs entered in that labelling (B5's side of the NNT bound, D2's
#' reconstruction of the 2x2 table from the OR / RR and the margins) has to undo the
#' reversal first (audit 2026-11-02b, B-02 / B-06). The chi-square routes are not
#' listed: their sign is given to the statistic before the table is rebuilt, so the
#' table and its estimate are already in the labelling of the input.
#' @param info_used character vector, the route of each row
#' @param raw_data the input data (reverse_* columns logical after .check_data())
#' @param idx the row of raw_data for each element of info_used
#' @param ratio_read NULL, or the ratio es_from_logreg_t() read on each row of raw_data ("or",
#'   "rr", NA: attr(<metaConvert>, "logreg_ratio_read"))
#' @return logical vector, TRUE where the route's reverse_* column is TRUE
#' @noRd
.route_reversed <- function(info_used, raw_data, idx, ratio_read = NULL) {
  n <- length(info_used)
  out <- rep(FALSE, n)
  if (!n || is.null(raw_data)) return(out)
  # One flag per estimate column, read by every route that reads it: the p-value and Wald routes
  # read 'reverse_or', 'reverse_rr', 'reverse_rd' (QH9 of the broad audit of 59f8bb0, hF-04);
  # logreg_t reads the flag of the ratio it carried on the row, as the route recorded it
  # (`ratio_read`, fF-01 of the verification of 2026-11-22: rebuilding the route's rule on the
  # raw columns read 'reverse_or' beside an odds ratio of 0 or an infinite one, which the
  # route does not read). Without the record (an object of an earlier version) the rule is read
  # on the columns: the risk ratio's flag on a row that gives no odds ratio
  rev_col <- c("2x2" = "reverse_2x2", "2x2_sum" = "reverse_2x2", "2x2_prop" = "reverse_prop",
               "or" = "reverse_or", "or_se" = "reverse_or", "or_ci" = "reverse_or",
               "or_pval" = "reverse_or", "logreg_t" = "reverse_or",
               "rr_se" = "reverse_rr", "rr_ci" = "reverse_rr", "rr_pval" = "reverse_rr",
               "rd_se" = "reverse_rd", "rd_ci" = "reverse_rd", "rd_pval" = "reverse_rd",
               "phi" = "reverse_phi", "cases_time" = "reverse_irr")
  # A value entered by the user with reverse_user_es_crude / _adj is not in this table: a binary
  # value is reversed before its conversion and the others have odd conversions, so the route
  # returns the value in the package's direction and B5, B6c and D2 read the output as it stands
  # (wB-02 of the verification of 2026-12-04: read before the reversal, an RD beyond its
  # baseline risk entered the other way passed B6c and B5 without a word).
  iu <- as.character(info_used)
  num_col <- function(nm, rows) {
    if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(raw_data[[nm]][rows])) else rep(NA_real_, length(rows))
  }
  for (rt in intersect(unique(iu[!is.na(iu)]), names(rev_col))) {
    on <- which(iu %in% rt & !is.na(idx))
    col <- rep(rev_col[[rt]], length(on))
    if (identical(rt, "logreg_t")) {
      rr_only <- if (!is.null(ratio_read) && length(ratio_read) == nrow(raw_data)) {
        ratio_read[idx[on]] %in% "rr"
      } else {
        is.na(num_col("or", idx[on])) & is.na(num_col("logor", idx[on])) &
          (!is.na(num_col("rr", idx[on])) | !is.na(num_col("logrr", idx[on])))
      }
      col[rr_only] <- "reverse_rr"
    }
    for (cc in intersect(unique(col), colnames(raw_data))) {
      k <- on[col == cc]
      out[k] <- as.logical(raw_data[[cc]][idx[k]]) %in% TRUE
    }
  }
  out
}

#' TRUE when every multi-method row has min ~ -max (sign-reversal convention,
#' min ~ 1/max on the natural ratio scale)
#'
#' @param n_estimations numeric vector, number of estimation methods per row
#' @param min_es,max_es numeric vectors of min/max cross-method ES
#' @param on_exp_scale logical, TRUE when min/max are natural-scale ratios
#' @return logical scalar: TRUE if all multi-method rows are reversals
#' @noRd
.rows_all_reversed <- function(n_estimations, min_es, max_es, on_exp_scale = FALSE) {
  if (is.null(min_es) || is.null(max_es)) return(FALSE)
  multi <- which(!is.na(n_estimations) & n_estimations >= 2 &
                 !is.na(min_es) & !is.na(max_es) &
                 is.finite(min_es) & is.finite(max_es))
  if (length(multi) == 0) return(FALSE)
  rev <- vapply(multi, function(i) {
    lo <- min_es[i]; hi <- max_es[i]
    if (on_exp_scale) {
      if (lo <= 0 || hi <= 0) return(FALSE)
      lo <- log(lo); hi <- log(hi)
    }
    mag <- max(abs(lo), abs(hi))
    mag > 0 && abs(lo + hi) < 0.01 * mag
  }, logical(1))
  all(rev)
}


#########

#' Routes whose nnt / rd output is on a RATE scale rather than a risk scale
#'
#' \code{es_from_cases_time()} (Mayne et al. 2006) writes an incidence rate difference
#' into the \code{rd} columns and a person-time NNT -- a DURATION -- into the
#' \code{nnt} ones. Neither is a probability: an IRD is events per person-time and is
#' unbounded, and |NNT| < 1 is ordinary rather than impossible once the denominator is
#' time. Every risk-scale bound in \code{.flag_bounds_violations()} (B3, B6, B6b) has
#' to stand down on these rows, and E4 exists to warn that the two scales are in one
#' pool. One definition, so the three checks and the warning cannot drift apart.
#'
#' @return character vector of info_used values
#' @noRd
.rate_scale_methods <- function() "cases_time"


#' Check for numeric integrity issues (Inf, NaN, negative SE, CI problems)
#' @param es numeric vector of effect sizes
#' @param se numeric vector of standard errors
#' @param ci_lo numeric vector of CI lower bounds
#' @param ci_up numeric vector of CI upper bounds
#' @param info_used character vector of method names (optional, for traceability)
#' @param route_ci logical vector (optional), TRUE on a user row whose interval the route
#'   built (a value without a usable SE or interval read as the native column, Q6): A6
#'   expects that route's width there (kM-13)
#' @param ci_crit numeric vector (optional), the quantile by which the route built each
#'   row's interval (interface I-A6: attr(<route output>, "ci_crit") for a native route, the
#'   ci_crit column of attr(<object>, "user_no_se") for a user value). Where finite, A6
#'   expects 2 x ci_crit x SE and none of the rules below that guess the quantile (the
#'   Glass df, the residual df of an adjusted route, the Welch band of an md, the z or t
#'   reading of a user value). NA: those rules, as for an object of an earlier version or an
#'   interval a study prints.
#' @return list of character vectors (one per row)
#' @noRd
.flag_numeric_integrity <- function(es, se, ci_lo, ci_up, info_used = NULL,
                                     measure = NULL, exp = FALSE,
                                     n_total = NULL, n_exp = NULL, n_nexp = NULL,
                                     enable_informational = FALSE,
                                     r_defaulted = NULL,
                                     prop_to_es = "raw",
                                     smd_denom = NULL,
                                     n_cov_ancova = NULL,
                                     n_covariates = NULL,
                                     r_note = NULL,
                                     route_ci = NULL,
                                     ci_crit = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)

  for (i in seq_len(n)) {
    msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
    # r-sensitivity note for the SE-driven A6 CI-width check (see .r_sensitive_note)
    rsuf <- if (!is.null(r_defaulted) && length(r_defaulted) >= i) {
      .r_sensitive_note(r_defaulted[i], r_note)
    } else {
      ""
    }
    # A1: es non-finite
    if (is.nan(es[i]) || (!is.na(es[i]) && is.infinite(es[i]))) {
      flags[[i]] <- c(flags[[i]], paste0("[INVALID] ES is non-finite or undefined", msuf))
    }
    # A2: SE is Inf or NaN
    if (is.nan(se[i]) || (!is.na(se[i]) && is.infinite(se[i]))) {
      flags[[i]] <- c(flags[[i]], paste0("[INVALID] SE is non-finite or undefined", msuf))
    }
    # A3: SE is negative
    if (!is.na(se[i]) && is.finite(se[i]) && se[i] < 0) {
      flags[[i]] <- c(flags[[i]], paste0("[INVALID] Negative SE: ", round(se[i], 3), msuf))
    }
    # A4: CI lower > CI upper
    if (!is.na(ci_lo[i]) && !is.na(ci_up[i]) &&
        is.finite(ci_lo[i]) && is.finite(ci_up[i]) &&
        ci_lo[i] > ci_up[i]) {
      flags[[i]] <- c(flags[[i]], paste0("[INVALID] Inverted CI: lower > upper", msuf))
    }
    # A5: ES not within CI bounds
    if (!is.na(es[i]) && !is.na(ci_lo[i]) && !is.na(ci_up[i]) &&
        is.finite(es[i]) && is.finite(ci_lo[i]) && is.finite(ci_up[i]) &&
        ci_lo[i] <= ci_up[i]) {
      if (es[i] < ci_lo[i] || es[i] > ci_up[i]) {
        flags[[i]] <- c(flags[[i]], paste0("[INVALID] ES outside its CI bounds", msuf))
      }
    }

    # A6: ci width vs se
    #
    # Skipped for nnt, whose CI is genuinely discontinuous (Altman 1998). NOT skipped
    # for the exp-displayed ratios: that the SE is on the log scale while the CI is on
    # the natural one is not a reason to abandon the check, it is the transform to
    # apply -- log(ci_up) - log(ci_lo) against 2 z se, exactly the back-transform C5,
    # D1, E3 and E5 already perform in this file. Skipping it left the single most
    # likely user-input error for OR/RR/IRR/HR, a standard error given on the natural
    # scale instead of the log scale, with no Tier-2 detector at all, while the
    # identical mistake on the additive scale was caught.
    log_scale_a6 <- isTRUE(exp) && !is.null(measure) &&
      measure %in% c("logor", "logrr", "logirr", "loghr")
    skip_a6 <- identical(measure, "nnt") || (isTRUE(exp) && !log_scale_a6)
    if (log_scale_a6 &&
        (is.na(ci_lo[i]) || is.na(ci_up[i]) ||
         !is.finite(ci_lo[i]) || !is.finite(ci_up[i]) ||
         ci_lo[i] <= 0 || ci_up[i] <= 0)) {
      skip_a6 <- TRUE          # no log-scale width to compare
    }
    if (!skip_a6 &&
        !is.na(es[i]) && !is.na(se[i]) && !is.na(ci_lo[i]) && !is.na(ci_up[i]) &&
        is.finite(es[i]) && is.finite(se[i]) && is.finite(ci_lo[i]) && is.finite(ci_up[i]) &&
        se[i] > 0 && ci_lo[i] <= ci_up[i]) {
      ci_width <- if (log_scale_a6) {
        log(ci_up[i]) - log(ci_lo[i])
      } else {
        ci_up[i] - ci_lo[i]
      }
      # package CIs: qt for d/g/md/r and dw/gw/mdw, qnorm otherwise
      # user CIs: checked against z width, t width also accepted
      # Retain "rp" here for a source's t-based interval. Package-computed partial
      # correlations use the Fisher back-transform expectation below; their raw SE
      # and Fisher-z variance both depend on the regression residual df. "zp" uses
      # qnorm directly and has no t-based alternative.
      qt_measures <- c("d", "g", "dw", "gw", "md", "mdw", "r", "rp")
      n_i <- if (!is.null(n_total)) n_total[i] else NA_real_
      # paired measures: df = n_pairs - 1 (n_total double counts the subjects)
      within_measures <- c("dw", "gw", "mdw")
      n_exp_i <- if (!is.null(n_exp)) n_exp[i] else NA_real_
      n_nexp_i <- if (!is.null(n_nexp)) n_nexp[i] else NA_real_
      n_cov_i <- if (!is.null(n_covariates) && length(n_covariates) >= i) {
        n_covariates[i]
      } else {
        NA_real_
      }
      # The gates are one step above the routes' own: df = n_exp - 1 exists from
      # n_exp = 2 and df = N - 2 from N = 3, and the routes build their intervals
      # there (n_exp = 2 gives qt(.975, 1) = 12.7), so a stricter gate here fell
      # through to qnorm and flagged the package's own interval (AUDIT-2026-09-07).
      if (!is.null(measure) && measure %in% within_measures &&
          !is.na(n_exp_i) && is.finite(n_exp_i) && n_exp_i >= 2) {
        t_df <- n_exp_i - 1
        n_eff <- n_exp_i
      } else if (!is.null(measure) && identical(measure, "rp") &&
                 !is.na(n_i) && !is.na(n_cov_i) && is.finite(n_cov_i) &&
                 n_i - n_cov_i - 2 > 0) {
        t_df <- n_i - n_cov_i - 2
        n_eff <- n_i
      } else if (!is.null(measure) && measure %in% c("d", "g", "md") &&
                 !is.na(n_exp_i) && !is.na(n_nexp_i) &&
                 is.finite(n_exp_i) && is.finite(n_nexp_i) &&
                 n_exp_i + n_nexp_i > 2) {
        # A6 must expect the df the route USED. .es_from_d() builds a two-group d/g
        # interval on n_exp + n_nexp - 2 whatever n_sample says, and V15 documents
        # n_exp + n_nexp != n_sample as routinely legitimate (a two-arm comparison
        # out of a multi-arm total, an ITT n_sample beside per-protocol arms). Taking
        # the df from n_sample fired [DISCORDANT] on the package's own interval on
        # exactly those rows, beside the legitimate V15 note, so it read as
        # corroboration (AUDIT-2026-09-07). The arm sizes come first; n_sample is the
        # fallback for rows that carry no arms.
        t_df <- n_exp_i + n_nexp_i - 2
        n_eff <- n_exp_i + n_nexp_i
      } else if (!is.na(n_i) && n_i > 2) {
        t_df <- n_i - 2
        n_eff <- n_i
      } else {
        t_df <- NA_real_
        n_eff <- n_i
      }
      # A user value without a usable SE or interval that the route read as the native
      # column (decision Q6 of the audit of 2026-11-07) carries the interval of that route,
      # not one the study printed: A6 expects the native route's width, as for the column
      # itself (audit 2026-11-07b, kM-13: an adjusted d at a residual df of 6 was
      # [DISCORDANT] where cohen_d_adj with the same inputs was not).
      is_user_es <- !is.null(info_used) && !is.na(info_used[i]) &&
                    grepl("^user_(es|input)", info_used[i]) &&
                    !(!is.null(route_ci) && length(route_ci) >= i && isTRUE(route_ci[i]))
      # The quantile the route recorded for this interval (interface I-A6): where it is known,
      # the width expected is 2 x that quantile x SE, and the rules below that guess it are not
      # read (second round of the broad audit of 59f8bb0, gB-02, gB-03, gF-01, gF-02). An
      # interval the route built is not a printed one, so a user row with a recorded quantile
      # is read like a native row (no rounding pad, no t alternative).
      crit_i <- if (!is.null(ci_crit) && length(ci_crit) >= i) ci_crit[i] else NA_real_
      use_crit <- !log_scale_a6 && is.finite(crit_i) && crit_i > 0
      if (use_crit) is_user_es <- FALSE
      # P7: Glass rows (smd_denom = control/control_robust) build their d/g CIs on
      # the control-arm df, following the SMD1 convention, rather than on the pooled
      # N - 2. The Glass df applies only when the selected estimate actually came from
      # the endpoint-means family, the only methods that honour smd_denom. When the
      # hierarchy picked a non-means method (cohen_d, etasq, t/F, ANCOVA, medians and
      # so on), the CI is built on the pooled N - 2 regardless of the smd_denom input
      # column, so keying the Glass df off the raw input alone would false-fire the A6
      # CI-width flag on valid rows.
      glass_row <- !use_crit && !is_user_es && !is.null(smd_denom) &&
        length(smd_denom) >= i && !is.na(smd_denom[i]) &&
        smd_denom[i] %in% c("control", "control_robust") &&
        !is.null(measure) && measure %in% c("d", "g") &&
        !is.null(info_used) && !is.na(info_used[i]) &&
        info_used[i] %in% c("means_sd", "means_se", "means_ci") &&
        !is.na(n_nexp_i) && is.finite(n_nexp_i) && n_nexp_i > 2
      if (glass_row) t_df <- n_nexp_i - 1
      # P9: an adjusted row's d/g interval is built by .es_from_d() on
      # qt(.975, n_exp + n_nexp - 2 - n_cov_ancova), so A6 must expect that df too.
      # Otherwise it compares the row's own CI against a wider-df expectation and fires
      # [DISCORDANT] on a perfectly consistent interval. The gap clears the tolerance
      # only at small n (17% against a 10% tolerance at N = 9, q = 3), but it is a pure
      # false positive when it does. The adjusted routes are exactly those whose
      # info_used starts with "ancova" or ends in "_adj" (see the es_from_ancova_*,
      # es_from_cohen_d_adj and es_from_etasq_adj entry points). User-entered rows are
      # excluded, because the source's own CI construction is unknown and is checked
      # against the Wald-z width instead.
      if (!use_crit && !is_user_es && !is.null(info_used) && !is.na(info_used[i]) &&
          grepl("^ancova|_adj$", info_used[i]) &&
          !is.null(n_cov_ancova) && length(n_cov_ancova) >= i &&
          !is.na(n_cov_ancova[i]) && is.finite(n_cov_ancova[i]) &&
          n_cov_ancova[i] > 0 && !is.na(t_df) && t_df - n_cov_ancova[i] > 0) {
        t_df <- t_df - n_cov_ancova[i]
      }
      if (use_crit) {
        z_crit <- crit_i
      } else if (is_user_es || log_scale_a6) {
        # log_scale_a6: the package and every source build a ratio CI as
        # exp(log(es) +/- z se), so the expectation is the Wald-z width on the log
        # scale and none of the qt_measures df logic applies.
        z_crit <- stats::qnorm(0.975)
      } else if (!is.null(measure) && measure %in% qt_measures &&
                 !is.na(t_df)) {
        z_crit <- stats::qt(0.975, t_df)
      } else {
        z_crit <- stats::qnorm(0.975)
      }
      expected_width <- 2 * z_crit * se[i]
      # Partial-r keeps SE(rp) = (1-rp^2)/sqrt(df), whereas its Fisher interval
      # uses SE(zp) = 1/sqrt(df-1), df = N-q-2. Undo the raw-scale derivative and
      # apply the df correction before back-transforming. Expressing the expected
      # width through the row's SE also keeps A6 sensitive to a misreported SE.
      if (!is_user_es && identical(measure, "rp") && abs(es[i]) < 1 &&
          !is.na(n_i) && is.finite(n_i) &&
          !is.na(n_cov_i) && is.finite(n_cov_i) && n_cov_i >= 0 &&
          n_i - n_cov_i - 2 >= 1) {
        # df = 1 is accepted by the route (zp_se = sqrt(1/(df - 1)) = Inf, interval
        # [-1, 1]); gating on df > 1 fell through to the t expectation and flagged the
        # package's own row (audit 2026-09-13, P2-12). With df = 1 the expression below
        # gives tanh(+/-Inf), i.e. the same width of 2 the route returned.
        rp_df <- n_i - n_cov_i - 2
        zp_se <- se[i] / (1 - es[i]^2) * sqrt(rp_df / (rp_df - 1))
        zp_half_width <- stats::qnorm(.975) * zp_se
        expected_width <- tanh(atanh(es[i]) + zp_half_width) -
          tanh(atanh(es[i]) - zp_half_width)
      }
      # ~10% at N=9, ~5% at N=36
      tol <- if (!is.na(n_eff) && n_eff > 0) max(0.05, 0.30 / sqrt(n_eff)) else 0.10
      # P8: raw-scale proportion CIs are deliberately clamped to [0, 1] by
      # es_from_prop_single_group(); when a bound sits at the clamp, compare
      # against the [0, 1]-clipped expected width instead of 2 * z * se.
      prop_clamped <- !is_user_es && identical(measure, "prop") &&
        identical(prop_to_es, "raw") &&
        (isTRUE(all.equal(ci_lo[i], 0)) || isTRUE(all.equal(ci_up[i], 1)))
      if (prop_clamped) {
        expected_width <- min(es[i] + z_crit * se[i], 1) -
          max(es[i] - z_crit * se[i], 0)
      }
      # A user-entered SE and interval are printed values: half a unit in the last
      # decimal of the SE and of each bound moves the comparison by up to
      # pad_se / se + (pad_lo + pad_up) / expected width (on the log scale for an
      # exp-displayed ratio). Without it, 41% of clean user g rows printed to 2 dp at
      # n 200-800 per arm were [DISCORDANT] (proposal P5). The precision is the common one
      # of the printed values and at least 2 decimals, because stored values lose their
      # trailing zeros (0.20 arrives as 0.2): a 1-decimal pad hid a CI half the expected
      # width.
      # A triplet whose three members are stored as integers (5 [2, 9]) is printed in
      # integers: each bound is known to 0.5, the pad .print_pad() gives an integer, as in
      # V4 since Q2 = B (decision QK of the audit of 2026-11-07b, kM-08: the two-decimal
      # floor flagged 26 to 34% of correct integer intervals). The SE keeps the pad of its
      # own decimals, and a triplet with one decimal keeps the floor of P5.
      if (is_user_es && is.finite(se[i]) && se[i] > 0 && is.finite(ci_width) && ci_width > 0 &&
          expected_width > 0) {
        int3 <- all(.print_pad(c(es[i], ci_lo[i], ci_up[i])) == 0.5)
        dp_t <- max(2L, .triplet_precision(es[i], ci_lo[i], ci_up[i]))
        bound_pad <- if (int3) 0.5 else 0.5 * 10^(-dp_t)
        dp_s <- if (log_scale_a6 || int3) max(2L, .count_decimals(se[i])) else
          max(dp_t, .count_decimals(se[i]))
        if (log_scale_a6) {
          # the bounds are on the natural scale here, the width on the log scale
          ci_pad <- bound_pad / ci_lo[i] + bound_pad / ci_up[i]
        } else {
          ci_pad <- 2 * bound_pad
        }
        tol <- tol + 0.5 * 10^(-dp_s) / se[i] + ci_pad / expected_width
      }
      fires_a6 <- expected_width > 0 &&
        abs(ci_width - expected_width) / expected_width > tol
      # P6: package-computed md CIs legitimately use any df between the Welch
      # minimum (min(n1, n2) - 1; es_from_means_sd) and the pooled N - 2
      # (es_from_md_*, ANCOVA md) -- accept the whole band before flagging.
      if (fires_a6 && !use_crit && !is_user_es && identical(measure, "md") &&
          !is.na(n_exp_i) && !is.na(n_nexp_i) &&
          is.finite(n_exp_i) && is.finite(n_nexp_i) &&
          min(n_exp_i, n_nexp_i) >= 2 && !is.na(t_df)) {
        w_pooled <- 2 * stats::qt(0.975, n_exp_i + n_nexp_i - 2) * se[i]
        w_welch_min <- 2 * stats::qt(0.975, min(n_exp_i, n_nexp_i) - 1) * se[i]
        fires_a6 <- ci_width < (1 - tol) * w_pooled ||
          ci_width > (1 + tol) * w_welch_min
        # report the closest band edge in the message
        expected_width <- if (ci_width < w_pooled) w_pooled else w_welch_min
      }
      # P10: EVERY package-computed `r` CI is a back-transformed z-scale interval,
      # asymmetric about r and narrower than 2 z se_r, never r +/- qt se:
      #   es_from_pearson_r() / es_from_fisher_z() / es_from_spearman_rho() and the
      #     user r/z branches -- Fisher's z, back-transformed as tanh(); pearson/fisher
      #     build z_se as 1/sqrt(n - 3) (metafor ZCOR), spearman by the delta map;
      #   .contingency_to_cor() / .tet_r(), .or_to_cor() -- Fisher's z, tanh();
      #   .smd_to_cor(), viechtbauer branch (the default) -- the variance-stabilising
      #     z with a = sqrt(dnorm(qnorm(p))) / (p(1-p))^(1/4), r = tanh(z/a)/a. NB:
      #     back-transformed, but bounded by 1/a (1.1195 at p = 0.5), not by 1 -- the
      #     one package construction whose r bound can still exceed 1 (see B1b);
      #   .smd_to_cor(), lipsey_cooper branch -- Fisher's z, tanh() (it was the one
      #     route still returning r +/- qt se on the r scale, and escaped [-1, 1] at
      #     small n like the former pearson_r interval; both were switched).
      # The primary qt expectation formed above is therefore never the construction of
      # a package r row. The gap exceeds A6's own tolerance at small-to-moderate n, so
      # A6 was reporting a [DISCORDANT] extraction error on 19 of the 170 rows of the
      # package's own df.haza at measure = "r", all of them correct. Accept any of the
      # back-transformed widths as an alternative expectation: the Fisher width on the
      # delta-mapped z SE (exact for the tetrachoric, OR, spearman and lipsey_cooper
      # routes), the Fisher width on 1/sqrt(n - 3) (pearson_r / fisher_z: at n = 5 the
      # delta map gives 1/sqrt(n - 1) = 0.50 against 0.71, which fired falsely), and
      # the variance-stabilising width (0.1% from its delta reconstruction at n = 26).
      # This block does not receive smd_to_cor or the route, so all alternatives are
      # accepted on every package-computed r row. qnorm(.975) rather than the block's
      # own z_crit, because every back-transformed interval is built on the normal
      # quantile whatever df A6 would otherwise have chosen. "rp" is handled
      # separately above, using its own residual-df Fisher variance.
      # Cost of the third accepted width, measured on a pearson_r row at r = 0.5: it
      # does not involve the row's own SE at all, so A6 tolerates a band of x0.80 to
      # x1.30 around the true width at n = 10 (x0.90 to x1.10 at n >= 40) -- a CI must
      # be ~25% wrong at small n to be caught. Root cause: es_from_pearson_r() reports
      # r_se = (1 - r^2)/sqrt(n - 1) (metafor COR) beside a CI built on
      # z_se = 1/sqrt(n - 3) (metafor ZCOR); each matches metafor, together they are
      # incoherent (the CI is 13% wider than the SE implies at n = 10, 3.6% at n = 30),
      # which is why a third width had to be accepted. Kept as is: r_se agreeing with
      # metafor COR is pinned by test-metafor-agreement.R and is the invariant users
      # rely on; the dead band is the price of matching both metafor measures.
      if (fires_a6 && !is_user_es && identical(measure, "r") &&
          is.finite(es[i]) && abs(es[i]) < 1 && se[i] > 0) {
        zc_bt <- stats::qnorm(0.975)
        alt_widths <- numeric(0)
        # Fisher / tetrachoric / spearman / lipsey_cooper: z = atanh(r), z_se = r_se / (1 - r^2)
        zs_f <- se[i] / (1 - es[i]^2)
        if (is.finite(zs_f)) {
          alt_widths <- c(alt_widths,
                          tanh(atanh(es[i]) + zc_bt * zs_f) -
                          tanh(atanh(es[i]) - zc_bt * zs_f))
        }
        # pearson_r / fisher_z: z_se = 1/sqrt(n - 3)
        if (!is.na(n_i) && is.finite(n_i) && n_i > 3) {
          zs_n <- 1 / sqrt(n_i - 3)
          alt_widths <- c(alt_widths,
                          tanh(atanh(es[i]) + zc_bt * zs_n) -
                          tanh(atanh(es[i]) - zc_bt * zs_n))
        }
        # Variance-stabilising (viechtbauer): z = a atanh(a r), r = tanh(z/a)/a
        p_bt <- if (!is.na(n_exp_i) && !is.na(n_nexp_i) &&
                    is.finite(n_exp_i) && is.finite(n_nexp_i) &&
                    n_exp_i + n_nexp_i > 0) {
          n_exp_i / (n_exp_i + n_nexp_i)
        } else {
          0.5
        }
        if (p_bt > 0 && p_bt < 1) {
          a_bt <- sqrt(stats::dnorm(stats::qnorm(p_bt))) / (p_bt * (1 - p_bt))^(1 / 4)
          ar <- a_bt * es[i]
          if (is.finite(a_bt) && a_bt > 0 && abs(ar) < 1) {
            z_bt  <- a_bt * atanh(ar)
            zs_bt <- (a_bt^2 / (1 - ar^2)) * se[i]
            if (is.finite(zs_bt)) {
              alt_widths <- c(alt_widths,
                              (tanh((z_bt + zc_bt * zs_bt) / a_bt) -
                               tanh((z_bt - zc_bt * zs_bt) / a_bt)) / a_bt)
            }
          }
        }
        alt_widths <- alt_widths[is.finite(alt_widths) & alt_widths > 0]
        if (length(alt_widths) &&
            any(abs(ci_width - alt_widths) / alt_widths <= tol)) {
          fires_a6 <- FALSE
        }
      }
      if (fires_a6) {
        matches_t <- FALSE
        if (is_user_es && !is.null(measure) && measure %in% qt_measures &&
            !is.na(t_df)) {
          t_width <- 2 * stats::qt(0.975, t_df) * se[i]
          matches_t <- t_width > 0 &&
            abs(ci_width - t_width) / t_width <= tol
        }
        if (matches_t) {
          if (enable_informational) {
            flags[[i]] <- c(flags[[i]],
              sprintf("[INFO] CI width matches a t-based CI rather than Wald-z: z-expected %.3f, actual %.3f. Benign if the source built t CIs. If the source used Wald CIs, check the SE formula (e.g. paired vs independent)%s",
                      expected_width, ci_width, msuf))
          }
        } else {
          flags[[i]] <- c(flags[[i]],
            sprintf("[DISCORDANT] CI width inconsistent with SE: expected %.3f, actual %.3f%s%s",
                    expected_width, ci_width, msuf, rsuf))
        }
      }
    }
  }
  return(flags)
}


#########

#' The verdict of the bound a baseline risk puts on a risk difference (B5 under nnt, B6c
#' under rd): one rule for the two readers (second round of the broad audit of 59f8bb0,
#' gD-09, gD-10 decided A by the maintainer on 2026-11-17, gD-01). With the risk of the
#' non-exposed group BR, a risk difference lies in [BR - 1, BR]. The bound is read with the
#' rounding of the printed baseline risk (half a unit of its last decimal, two at least) and
#' with the largest gap the correction of 0.5 added to the cells of a table with an empty cell
#' can open, 0.5 / (n_nexp + 1): a risk difference computed on corrected counts (by the 2x2
#' route of the package, or by metafor::escalc("RD") as a review prints it) can exceed the
#' raw control risk by that much with nothing wrong (0/121 against 7/52 beside
#' baseline_risk 0.13: an NNT of 7.28 below 1/0.13; 0/33 against 1/12 beside 0.08: rd 0.10).
#' @param mag the magnitude of the risk difference closest to zero that the value allows (a
#'   printed value less its rounding, 1 / (|NNT| + its rounding) for an NNT, 1 / |NNT| for a
#'   computed one)
#' @param br the baseline risk, in (0, 1)
#' @param benefit TRUE when the risk difference, before reverse_*, is positive (the bound is
#'   BR), FALSE on the harm side (the bound is 1 - BR)
#' @param cc the correction gap 0.5 / (n_nexp + 1) to allow, 0 for a value that no
#'   correction touches, NA for an entered value whose group sizes are not given
#' @return "none", "unusual" (beyond the rounding but within what a correction of a table
#'   whose sizes are not given might open) or "invalid"
#' @noRd
.rd_bound_verdict <- function(mag, br, benefit, cc) {
  lim <- (if (benefit) br else 1 - br) + 0.5 * 10^(-max(2L, .count_decimals(br)))
  if (!is.finite(mag) || mag <= lim * (1 + 1e-8) + 1e-12) return("none")
  # without the size of the group, the gap is unknown but at most 0.25 (0.5 / 2, a group of
  # one): a value within it is possible, one beyond it is not
  if (is.na(cc)) return(if (mag <= (lim + 0.25) * (1 + 1e-8) + 1e-12) "unusual" else "invalid")
  if (mag <= (lim + cc) * (1 + 1e-8) + 1e-12) "none" else "invalid"
}

# The correction gap .rd_bound_verdict() allows, from the size of the non-exposed group
# (n_nexp, else its two cells), NA when that size is not known
.rd_cc_margin <- function(n_nexp) {
  n_nexp <- suppressWarnings(as.numeric(n_nexp))
  ifelse(is.finite(n_nexp) & n_nexp >= 1, 0.5 / (n_nexp + 1), NA_real_)
}

#' Check for theoretically impossible values based on the effect size measure
#' @param es numeric vector of effect sizes
#' @param se numeric vector of standard errors
#' @param ci_lo numeric vector of CI lower bounds
#' @param ci_up numeric vector of CI upper bounds
#' @param measure character, the effect size measure
#' @param exp logical, whether OR/RR/IRR are on the exp (natural) scale
#' @param info_used character vector of method names (optional, for traceability)
#' @param reversed logical vector (optional), TRUE where the row's route reversed the
#'   direction of its estimate (.route_reversed()): B5 reads the side of its bound on the
#'   NNT before that reversal, the one the baseline risk was entered for
#' @return list of character vectors (one per row)
#' @noRd
.flag_bounds_violations <- function(es, se, ci_lo, ci_up, measure, exp,
                                     info_used = NULL,
                                     baseline_risk = NULL,
                                     baseline_rate = NULL,
                                     alpha_to_es = "bonett",
                                     icc_to_es = "bonett",
                                     prop_to_es = "raw",
                                     omega_to_es = "bonett",
                                     reversed = NULL,
                                     user_type = NULL,
                                     user_value = NULL,
                                     rd_cc_margin = NULL,
                                     empty_cell = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  # B5 and B6c read the bound of a baseline risk through .rd_bound_verdict(): the correction
  # gap of each row (.rd_cc_margin()) and whether its table has an empty cell
  cc_i <- function(i) if (!is.null(rd_cc_margin) && length(rd_cc_margin) >= i) rd_cc_margin[i] else NA_real_
  empty_i <- function(i) !is.null(empty_cell) && length(empty_cell) >= i && isTRUE(empty_cell[i])

  # Rows whose estimate is on the rate scale, not the risk scale (see
  # .rate_scale_methods): every [-1, 1] / |NNT| >= 1 bound below is a statement about
  # probabilities and does not apply to them. With info_used absent (direct callers,
  # tests_save/checked/test-flags.R) nothing is treated as rate-scale, so the risk
  # bounds keep their pre-existing reach.
  rate_row <- rep(FALSE, n)
  if (!is.null(info_used) && length(info_used) > 0) {
    iu <- rep(as.character(info_used), length.out = n)
    rate_row <- !is.na(iu) & iu %in% .rate_scale_methods()
  }

  for (i in seq_len(n)) {
    if (is.na(es[i])) next
    msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""

    # B1: Correlation outside [-1, 1]
    #
    # "rp" is included alongside "r": a partial correlation is bounded identically
    # and its interval is built identically (es +/- t*se on the r scale), so every
    # correlation check below applies to it unchanged. The gates used to read
    # `measure == "r"`, which left every rp pool silently unchecked -- e.g.
    # linreg_t = 2.5, n_sample = 8, n_covariates = 1 gives rp = 0.745 with
    # CI [0.234, 1.256] and no bound flag at all.
    cor_scale <- measure %in% c("r", "rp")
    cor_lab   <- if (identical(measure, "rp")) "partial r" else "r"
    if (cor_scale && is.finite(es[i]) && abs(es[i]) > 1) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INVALID] ", cor_lab, " outside [-1, 1]: ", cor_lab, " = ",
               round(es[i], 3), msuf))
    }

    # B1b: raw-scale Wald CI escaping [-1, 1] while the point estimate is valid.
    # Same geometry as B7b/B8b for alpha and ICC: r is bounded identically and its
    # interval is built identically (es +/- z*se), so a symmetric Wald interval can
    # leave the parameter space near |r| = 1 even when r itself is fine. B1 above tests
    # only the point estimate, so without this the bound would pass through unnoticed.
    #
    # [INFO] rather than [UNUSUAL], on purpose. The data and the point estimate are
    # sound, so there is nothing to verify and nothing extracted wrongly. This is a
    # property of the interval metaConvert constructs, which makes the flag a
    # disclosure rather than a request to check the extraction.
    #
    # The tetrachoric route does not reach here: its r-scale interval is the tanh
    # back-transform of the Fisher-z interval (.tet_r in internal_multiple_formulas.R),
    # which cannot leave (-1, 1). That construction took the escape rate from 45.8% of
    # tables to 0.0% with coverage unchanged (96.1% -> 96.2%). The Fisher routes are
    # all built that way now (pearson_r, fisher_z, spearman, the OR conversions and
    # the lipsey_cooper smd_to_cor branch). B1b is reachable through TWO constructions:
    #   (1) a USER-supplied r interval, handed back verbatim (the Wald case);
    #   (2) the DEFAULT smd_to_cor = "viechtbauer" branch, whose inverse is
    #       r = tanh(z/a)/a with range (-1/a, 1/a), 1/a = 1.1195 at a 50/50 split.
    #       That interval IS back-transformed, but of a transform not bounded by 1:
    #       measured, it escapes above d = 1.75 at n = 10, 2.00 at n = 20, 2.25 at
    #       n = 50, 2.50 at n = 100, and on 4 of the 170 rows of df.haza at
    #       measure = "r" (means_sd, md_se, med_min_max). An earlier version of this
    #       comment claimed B1b was reachable only through (1); it was not, and the
    #       package-route pin in test-r-ci-out-of-bounds.R was restored for it.
    if (cor_scale && is.finite(es[i]) && abs(es[i]) <= 1) {
      lo_out <- !is.na(ci_lo[i]) && is.finite(ci_lo[i]) && ci_lo[i] < -1
      up_out <- !is.na(ci_up[i]) && is.finite(ci_up[i]) && ci_up[i] > 1
      if (lo_out || up_out) {
        # Report BOTH bounds when both escape. This used to print only the upper
        # one, which understates a doubly-invalid interval.
        side <- if (lo_out && up_out) {
          paste0("lower bound is below -1 (", round(ci_lo[i], 3),
                 ") and upper bound exceeds 1 (", round(ci_up[i], 3), ")")
        } else if (up_out) {
          paste0("upper bound exceeds 1 (", round(ci_up[i], 3), ")")
        } else {
          paste0("lower bound is below -1 (", round(ci_lo[i], 3), ")")
        }
        flags[[i]] <- c(flags[[i]],
          paste0("[INFO] Correlation CI ", side,
                 " while ", cor_lab, " is valid - the interval escapes the parameter space (a Wald interval on r, or the viechtbauer biserial back-transform, which is bounded by 1/a > 1 rather than by 1), so interpret the interval with caution, or use smd_to_cor = 'lipsey_cooper' for a bounded interval", msuf))
      }
    }

    # B2: OR/RR/IRR non-positive on natural scale
    if (exp && measure %in% c("logor", "logrr", "logirr", "loghr") &&
        is.finite(es[i]) && es[i] <= 0) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INVALID] ", toupper(sub("log", "", measure)),
               " is non-positive: ", round(es[i], 3), msuf))
    }

    # B2b: CI bound non-positive on natural scale (Riley 2023)
    if (exp && measure %in% c("logor", "logrr", "logirr", "loghr")) {
      bound_problems <- character(0)
      if (!is.na(ci_lo[i]) && is.finite(ci_lo[i]) && ci_lo[i] <= 0) {
        bound_problems <- c(bound_problems,
                            paste0("CI lower = ", round(ci_lo[i], 3)))
      }
      if (!is.na(ci_up[i]) && is.finite(ci_up[i]) && ci_up[i] <= 0) {
        bound_problems <- c(bound_problems,
                            paste0("CI upper = ", round(ci_up[i], 3)))
      }
      if (length(bound_problems) > 0) {
        flags[[i]] <- c(flags[[i]],
          paste0("[INVALID] ", toupper(sub("log", "", measure)),
                 " CI bound non-positive: ",
                 paste(bound_problems, collapse = ", "), msuf))
      }
    }

    # B3: NNT magnitude < 1 (mathematically impossible: cannot treat fewer
    # than one person to prevent one event)
    #
    # True of a RISK-based NNT, where |RD| <= 1 forces |NNT| >= 1, and false of the
    # person-time NNT es_from_cases_time() computes: there the NNT is a duration, and
    # any incidence rate difference above one event per unit of time gives |NNT| < 1.
    if (measure == "nnt" && !rate_row[i] && is.finite(es[i]) &&
        abs(es[i]) < 1 && es[i] != 0) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INVALID] NNT magnitude < 1: NNT = ", round(es[i], 3), msuf))
    }

    # B4: Proportion outside [0, 1] (raw scale only - transformed scales are unbounded)
    if (measure == "prop" && prop_to_es == "raw" && is.finite(es[i]) &&
        (es[i] < 0 || es[i] > 1)) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INVALID] Proportion outside [0, 1]: prop = ", round(es[i], 3), msuf))
    }

    # B5: NNT below minimum possible given baseline risk
    if (measure == "nnt" && is.finite(es[i]) && abs(es[i]) > 0) {
      br <- if (!is.null(baseline_risk) && length(baseline_risk) >= i) baseline_risk[i] else NA
      brate <- if (!is.null(baseline_rate) && length(baseline_rate) >= i) baseline_rate[i] else NA

      # The bound is SIDED. With the baseline risk BR fixed and the treated risk in
      # [0, 1], RD = BR - p_t ranges over [BR - 1, BR]: the benefit side is capped at
      # BR, giving |NNT| >= 1/BR, but the harm side is capped at 1 - BR, giving
      # |NNH| >= 1/(1 - BR), a completely different number at small BR. Applying the
      # benefit-side floor to both signs stamped [INVALID] on every NNH between
      # 1/(1-BR) and 1/BR -- at BR = 0.05 a false window from 1.05 to 20, i.e. on
      # essentially every appreciable harm signal, including tables the package itself
      # had just produced.
      # ...and it is SCALE-SPECIFIC. The risk floor is a statement about probabilities
      # (RD = BR - p_t, both in [0, 1]); a person-time NNT is 1/IRD, a DURATION in
      # person-time units with no probability interpretation and its own floor below.
      # Neither bounds the other, so each branch is gated on rate_row -- the same gate
      # B3, B6 and B6b already carry. Without it a legitimate person-time NNT of 1.0
      # person-year was stamped [INVALID] against a risk floor of 3.3, and (because
      # baseline_rate is now derived from n_cases_nexp / time_nexp for EVERY row) a
      # risk-based 2x2 NNT was stamped against the person-time floor, in a message that
      # contradicted itself by printing "person-time NNT ... (from 2x2)".
      # The floor is ATTAINABLE (a zero-event arm is 100% elimination, NNT = 1/BR
      # exactly), and summary() carries the estimate a couple of ulp below the route's
      # own value, so a bare `<` fired on the boundary itself on any non-dyadic rate
      # ("Minimum possible person-time NNT = 7.1 - reported |NNT| = 7.143"). A relative
      # tolerance keeps [INVALID] for values that are genuinely below.
      b5_tol <- 1 - 1e-8
      # The side is that of the NNT BEFORE the route's reverse_* column changed its sign:
      # the baseline risk (or rate) is the one of the non-exposed group as entered, and
      # RD = BR - p_t is computed in that labelling. Read on the output sign, a valid
      # reversed NNH was declared [INVALID] against the benefit floor, and an impossible
      # reversed NNT was read against the looser harm floor (audit 2026-11-02b, B-02).
      rev_i <- !is.null(reversed) && length(reversed) >= i && isTRUE(reversed[i])
      benefit <- if (rev_i) es[i] < 0 else es[i] > 0
      if (!rate_row[i] && !is.na(br) && br > 0 && br < 1) {
        min_nnt <- if (benefit) 1 / br else 1 / (1 - br)
        side_txt <- if (benefit) "baseline_risk" else "1 - baseline_risk"
        # A printed NNT and a printed baseline risk are known to half a unit of their last
        # decimal: an NNT of 4.30 printed 4 beside a risk of 0.24 (floor 4.17) is not
        # impossible (audit 2026-11-07b, kM-09). An NNT stored as an integer has the pad of
        # an integer (.print_pad(), 0.5); otherwise, and for the risk, the precision is that
        # of the stored value with two decimals at least (a stored 0.1 may be a printed 0.10,
        # P5's rule). The NNT pad is that of an NNT the user entered: a computed one is not
        # printed. An NNT the package computed from an entered risk difference is read at the
        # rounding of that risk difference, the largest NNT it allows being 1 / (|rd| - pad);
        # one computed from an odds ratio or a risk ratio, or by a route, has no pad. Every
        # user route read as an entered NNT gave an NNT that falls on an integer (rd 0.25 ->
        # 4) the pad of an integer, 0.5, and an rd impossible beside its risk went unnamed
        # (audit 2026-11-15, jB-03). `user_type` is the type of the entered value (the
        # measure requested for an empty label); without it (a direct call) a user route is
        # read as an entered NNT. The floor is compared at the end of the risk's rounding
        # interval that lowers it.
        dec_pad <- function(v) 0.5 * 10^(-max(2L, .count_decimals(v)))
        # The value entered: a user value (its type) or a risk difference of the rd routes,
        # read at its rounding (user_type and user_value carry both, see .flag_es_quality())
        user_i <- !is.null(info_used) && !is.na(info_used[i]) && grepl("^user_", info_used[i])
        utype_i <- if (!is.null(user_type) && length(user_type) >= i && !is.na(user_type[i])) {
          as.character(user_type[i])
        } else if (user_i && is.null(user_type)) "nnt" else NA_character_
        uval_i <- if (!is.null(user_value) && length(user_value) >= i) {
          suppressWarnings(as.numeric(user_value[i]))
        } else NA_real_
        entered_i <- utype_i %in% c("nnt", "rd")
        # the risk difference closest to zero that the NNT allows (gD-09, gD-10, gD-01)
        mag_i <- if (utype_i %in% "nnt") {
          1 / (abs(es[i]) + (if (.print_pad(es[i]) == 0.5) 0.5 else dec_pad(es[i])))
        } else if (utype_i %in% "rd" && is.finite(uval_i) && uval_i != 0) {
          max(0, abs(uval_i) - dec_pad(uval_i))
        } else 1 / abs(es[i])
        # an entered value allows the correction gap of its table (NA: sizes not given), a
        # computed one only when its table has an empty cell
        cc5 <- if (entered_i) cc_i(i) else if (empty_i(i)) {
          if (is.na(cc_i(i))) 0 else cc_i(i)
        } else 0
        v5 <- .rd_bound_verdict(mag_i, br, benefit, cc5)
        if (v5 != "none") {
          flags[[i]] <- c(flags[[i]],
            paste0(if (v5 == "invalid") "[INVALID] " else "[UNUSUAL] ",
                   "Minimum possible NNT = ", round(min_nnt, 1),
                   " (", side_txt, " = ",
                   round(if (benefit) br * 100 else (1 - br) * 100, 1), "%)",
                   " - reported |NNT| = ", round(abs(es[i]), 3),
                   if (v5 == "unusual") paste0(
                     ", possible only for a value computed with 0.5 added to the cells of a ",
                     "table with an empty cell, which 'n_nexp' (not given) would bound"),
                   msuf))
        }
      }
      # Benefit side only. On the harm side the incidence rate ratio is unbounded
      # above, so |IRD| is unbounded and a rate-based NNH has no positive lower bound
      # at all.
      if (rate_row[i] && !is.na(brate) && brate > 0 && benefit) {
        min_nnt_pt <- 1 / brate
        if (abs(es[i]) < min_nnt_pt * b5_tol) {
          flags[[i]] <- c(flags[[i]],
            paste0("[INVALID] Minimum possible person-time NNT = ", round(min_nnt_pt, 1),
                   " (baseline_rate = ", round(brate, 4), ")",
                   " - reported |NNT| = ", round(abs(es[i]), 3), msuf))
        }
      }
    }

    # B6: RD outside [-1, 1]
    # Not applied to a rate-scale row: es_from_cases_time() writes an incidence rate
    # DIFFERENCE into the rd columns, and 3 events per person-year is arithmetically
    # valid rather than impossible.
    if (measure == "rd" && !rate_row[i] && is.finite(es[i]) && abs(es[i]) > 1) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INVALID] RD outside [-1, 1]: rd = ", round(es[i], 3), msuf))
    }

    # B6c: a risk difference that its baseline risk cannot give (broad audit of 59f8bb0,
    # hF-03). With the risk of the non-exposed group BR, the risk difference BR - p_t lies in
    # [BR - 1, BR]: the bound B5 reads as |NNT| >= 1/BR (or 1/(1 - BR)), read here on the risk
    # difference itself, with B5's reading of the sign (before reverse_*) and of the rounding
    # (an entered risk difference and the baseline risk to half a unit of their printed
    # decimals, two at least; a computed one has no pad). rd = 0.4 beside baseline_risk = 0.3
    # was [INVALID] under nnt and pooled without a flag under rd.
    if (measure == "rd" && !rate_row[i] && is.finite(es[i]) && abs(es[i]) <= 1) {
      br6 <- if (!is.null(baseline_risk) && length(baseline_risk) >= i) baseline_risk[i] else NA
      if (!is.na(br6) && br6 > 0 && br6 < 1) {
        rev6 <- !is.null(reversed) && length(reversed) >= i && isTRUE(reversed[i])
        rd6 <- if (rev6) -es[i] else es[i]
        pad6 <- function(v) 0.5 * 10^(-max(2L, .count_decimals(v)))
        user6 <- !is.null(info_used) && !is.na(info_used[i]) && grepl("^user_", info_used[i])
        utype6 <- if (!is.null(user_type) && length(user_type) >= i && !is.na(user_type[i])) {
          as.character(user_type[i])
        } else if (user6 && is.null(user_type)) "rd" else NA_character_
        uval6 <- if (!is.null(user_value) && length(user_value) >= i) {
          suppressWarnings(as.numeric(user_value[i]))
        } else NA_real_
        # an entered risk difference only, or an NNT entered as a user value (gD-01): one
        # computed from a table lies within its own control risk, and one computed from a
        # ratio and baseline_risk lies within it. The value is read at its rounding, an NNT on
        # the scale of the risk difference (1 / (|NNT| + its rounding), B5's pad)
        entered6 <- (!is.null(info_used) && !is.na(info_used[i]) &&
                       info_used[i] %in% c("rd_se", "rd_ci", "rd_pval")) ||
          utype6 %in% c("rd", "nnt")
        mag6 <- if (utype6 %in% "nnt" && is.finite(uval6) && uval6 != 0) {
          1 / (abs(uval6) + (if (.print_pad(uval6) == 0.5) 0.5 else pad6(uval6)))
        } else abs(rd6) - pad6(rd6)
        # the correction gap of an empty cell is allowed (gD-10 = A): NA without n_nexp
        v6 <- if (entered6) .rd_bound_verdict(mag6, br6, rd6 > 0, cc_i(i)) else "none"
        if (v6 != "none") {
          flags[[i]] <- c(flags[[i]], paste0(
            if (v6 == "invalid") "[INVALID] " else "[UNUSUAL] ",
            "Risk difference beyond what the baseline risk allows: rd = ",
            round(rd6, 3), " with baseline_risk = ", round(br6, 4),
            " gives a risk of the event in the exposed group (baseline_risk - rd) of ",
            round(br6 - rd6, 3), ", outside 0 to 1",
            if (v6 == "unusual") paste0(
              ", possible only for a risk difference computed with 0.5 added to the cells of a ",
              "table with an empty cell, which 'n_nexp' (not given) would bound"),
            msuf))
        }
      }
    }

    # B6b: RD CI bound outside [-1, 1]
    if (measure == "rd" && !rate_row[i]) {
      bound_problems <- character(0)
      if (!is.na(ci_lo[i]) && is.finite(ci_lo[i]) && abs(ci_lo[i]) > 1) {
        bound_problems <- c(bound_problems,
                            paste0("CI lower = ", round(ci_lo[i], 3)))
      }
      if (!is.na(ci_up[i]) && is.finite(ci_up[i]) && abs(ci_up[i]) > 1) {
        bound_problems <- c(bound_problems,
                            paste0("CI upper = ", round(ci_up[i], 3)))
      }
      if (length(bound_problems) > 0) {
        flags[[i]] <- c(flags[[i]],
          # [UNUSUAL], like B7b/B8b: the point estimate is valid and the data are a
          # valid table; a symmetric Wald bound escaping a bounded parameter space is
          # a property of the construction, not an impossible datum
          paste0("[UNUSUAL] RD CI bound outside [-1, 1]: ",
                 paste(bound_problems, collapse = ", "),
                 " - the symmetric Wald interval escapes the parameter space (point estimate is valid)", msuf))
      }
    }

    # B7: alpha bounds
    # bonett scale: es > 0 means negative alpha, possible but suspect
    if (measure == "alpha" && is.finite(es[i])) {
      if (identical(alpha_to_es, "bonett")) {
        if (es[i] > 0) {
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] Bonett alpha ln(1-alpha) = ", round(es[i], 3),
                   " > 0 implies a negative Cronbach's alpha - possible but indicates serious measurement problems, verify extraction", msuf))
        }
      } else if (es[i] > 1) {
        flags[[i]] <- c(flags[[i]],
          paste0("[INVALID] Alpha exceeds 1: alpha = ", round(es[i], 3), msuf))
      }
      # B7b: raw-scale Wald CI escaping the upper bound (the point estimate is
      # valid, the symmetric interval is not; the bonett scale cannot overshoot)
      if (!identical(alpha_to_es, "bonett") &&
          !is.na(ci_up[i]) && is.finite(ci_up[i]) && ci_up[i] > 1 &&
          es[i] <= 1) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Raw-scale alpha CI upper bound exceeds 1 (",
                 round(ci_up[i], 3),
                 ") - the symmetric Wald interval escapes the parameter space, consider alpha_to_es = 'bonett'", msuf))
      }
    }

    # B9b: the omega sibling of B7b/B8b -- a raw-scale Wald bound escaping [0, 1]
    if (measure == "omega" && is.finite(es[i]) && !identical(omega_to_es, "bonett") &&
        es[i] <= 1 && es[i] >= 0 &&
        !is.na(ci_up[i]) && is.finite(ci_up[i]) && ci_up[i] > 1) {
      flags[[i]] <- c(flags[[i]],
        paste0("[UNUSUAL] Raw-scale omega CI upper bound exceeds 1 (", round(ci_up[i], 3),
               ") - the symmetric Wald interval escapes the parameter space, consider omega_to_es = 'bonett'", msuf))
    }

    # B8: ICC bounds
    if (measure == "icc" && is.finite(es[i])) {
      if (identical(icc_to_es, "bonett")) {
        if (es[i] > 0) {
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] Bonett ICC ln(1-ICC) = ", round(es[i], 3),
                   " > 0 implies a negative ICC - possible but indicates serious measurement problems, verify extraction", msuf))
        }
      } else if (identical(icc_to_es, "fisher_tf")) {
        # Fisher's z of an ICC is negative exactly when the ICC is; the route refuses an
        # ICC at or above 1 and at or below -1/(k - 1), so there is no bound to escape
        if (es[i] < 0) {
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] Fisher z of the ICC = ", round(es[i], 3),
                   " < 0 implies a negative ICC - possible but indicates serious measurement problems, verify extraction", msuf))
        }
      } else if (es[i] > 1) {
        flags[[i]] <- c(flags[[i]],
          paste0("[INVALID] ICC exceeds 1: icc = ", round(es[i], 3), msuf))
      }
      # B8b: raw-scale Wald CI escaping the parameter space [-1, 1] (the Bonett and Fisher
      # scales cannot overshoot)
      if (identical(icc_to_es, "raw") &&
          !is.na(es[i]) && es[i] <= 1 && es[i] >= -1) {
        icc_bound_problems <- character(0)
        if (!is.na(ci_up[i]) && is.finite(ci_up[i]) && ci_up[i] > 1) {
          icc_bound_problems <- c(icc_bound_problems,
                                  paste0("CI upper = ", round(ci_up[i], 3)))
        }
        if (!is.na(ci_lo[i]) && is.finite(ci_lo[i]) && ci_lo[i] < -1) {
          icc_bound_problems <- c(icc_bound_problems,
                                  paste0("CI lower = ", round(ci_lo[i], 3)))
        }
        if (length(icc_bound_problems) > 0) {
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] Raw-scale ICC CI bound outside [-1, 1]: ",
                   paste(icc_bound_problems, collapse = ", "),
                   " - the symmetric Wald interval escapes the parameter space, consider icc_to_es = 'bonett'", msuf))
        }
      }
    }
  }
  return(flags)
}


#########

#' The standard deviation a mean difference's standard error implies (QH13 of the broad audit of
#' 59f8bb0): se / sqrt(1/n_exp + 1/n_nexp) for two groups (se x sqrt(n) / 2 with the total
#' alone, two equal groups), se x sqrt(n) for one group (`within`, n = n_exp, else the total);
#' NA without a size. Read by the magnitude check of md / mdw (C1) and the near-null guard of
#' the direction check (E5), so that both are read in standard deviations, as under d.
#' @noRd
.md_sd_from_se <- function(se, n_e, n_n, n_tot, within = FALSE) {
  ok <- function(v) is.finite(v) & v > 0
  se <- ifelse(ok(se), se, NA_real_)
  if (isTRUE(within)) {
    n1 <- ifelse(ok(n_e), n_e, ifelse(ok(n_tot), n_tot, NA_real_))
    return(se * sqrt(n1))
  }
  tot <- ifelse(ok(n_tot), n_tot, ifelse(ok(n_e) & ok(n_n), n_e + n_n, NA_real_))
  ifelse(ok(n_e) & ok(n_n), se / sqrt(1 / n_e + 1 / n_n), se * sqrt(tot) / 2)
}

#' Check for statistically unusual but not impossible values
#' @param es numeric vector of effect sizes
#' @param se numeric vector of standard errors
#' @param measure character, the effect size measure
#' @param opts list of flag options (thresholds)
#' @param n_sample numeric vector of sample sizes (can contain NA)
#' @param info_used character vector of method names (optional, for traceability)
#' @param n_exp numeric vector of experimental group sizes (optional, for C10)
#' @param n_nexp numeric vector of control group sizes (optional, for C10)
#' @param sel_d NULL, or (md) the d of the route each row ended with, under the default
#'   standardizers and an SD pooled over the two groups (eF-03, eF-04): the magnitude of a mean
#'   difference is read in the SD of the scores that d is standardized by
#' @return list of character vectors (one per row)
#' @noRd
.flag_plausibility <- function(es, se, measure, opts, n_sample,
                                info_used = NULL,
                                n_exp = NULL, n_nexp = NULL,
                                exp = FALSE,
                                prop_to_es = "raw",
                                alpha_to_es = "bonett",
                                icc_to_es = "bonett",
                                omega_to_es = "bonett",
                                icc_k = NULL,
                                sel_d = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)

  for (i in seq_len(n)) {
    msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""

    # C1: SMD magnitude too large. The within-group SMDs have their own ceiling
    # (smd_within_max, Inf by default): the change of one group over time is routinely
    # several SDs where a difference between two groups is not.
    smd_ceiling <- if (measure %in% c("dw", "gw")) opts$smd_within_max else opts$smd_max
    if (measure %in% c("d", "g", "dw", "gw") &&
        !is.na(es[i]) && is.finite(es[i]) &&
        abs(es[i]) > smd_ceiling) {
      flags[[i]] <- c(flags[[i]],
        paste0("[UNUSUAL] Large SMD: |", measure, "| = ",
               round(abs(es[i]), 3), " (threshold: ", smd_ceiling, ")", msuf))
    }

    # C1 for a mean difference: read in standard deviations, as for a d (maintainer, QH13 of the
    # broad audit of 59f8bb0, his addition to hH-02): a mean difference far too large for its
    # standard error was flagged as a d (6.2 for md 10, SE 0.5, 20 / 20) and silent as an md. The
    # SD is the one its standard error implies with the group sizes, .md_sd_from_se(); under mdw
    # the ceiling is that of the within-group effects (smd_within_max, Inf by default).
    # Under md the SD is the one the route's own d is standardized by, |md / d| (fD-03 of the
    # verification of 2026-11-22): the SE of an ANCOVA md carries sqrt(1 - R^2) and that of a
    # difference of changes the SD of the change, so the SD it implies is not the SD of the
    # outcome (a correct row of d = 1.5 at R = 0.9 was 3.44 SDs under md, unflagged under d). A
    # Welch SE weights each arm's SD by the size of the other. The SD the SE implies stays for a
    # route that gives no d (a mean difference entered with its SE and no group size). The d is the
    # route's under the default standardizers with an SD pooled over the groups (sel_d, built by
    # .flag_es_quality(); eF-03, eF-04 of the verification of 2026-11-23): the d of two groups
    # standardized each by its own SD is divided by no SD of the data.
    if (measure %in% c("md", "mdw") && !is.na(es[i]) && is.finite(es[i])) {
      d_i <- if (identical(measure, "md") && !is.null(sel_d) && length(sel_d) >= i) sel_d[i] else NA_real_
      from_d <- is.finite(d_i) && d_i != 0
      # a route whose d is the difference over the SD its SE gives (an md entered with its SE, its
      # interval or its p-value, or by the user) says so: that SD is the SD of the change when the
      # difference is one of changes, not the SD of the scores (integration of the fourth round,
      # Findling 2000 on the bench). The number is the same either way. Not an adjusted difference
      # the user entered: with cov_outcome_r its d divides by the marginal SD, as for ancova_md_se
      # (hB-10), which the SE and the group sizes alone do not give (dF-01 of the verification of
      # 2026-11-25: "SD = 9.24 from its standard error" where they give 8); without it the route
      # gives no d and the branch below says "from its standard error"
      from_se_route <- !is.null(info_used) && length(info_used) >= i &&
        grepl("^(md_se|md_ci|md_pval|user_input_crude)$", as.character(info_used[i]))
      sd_i <- if (from_d) abs(es[i] / d_i) else
        .md_sd_from_se(se[i], if (is.null(n_exp)) NA_real_ else n_exp[i],
                       if (is.null(n_nexp)) NA_real_ else n_nexp[i],
                       if (is.null(n_sample)) NA_real_ else n_sample[i],
                       within = identical(measure, "mdw"))
      md_ceiling <- if (identical(measure, "mdw")) opts$smd_within_max else opts$smd_max
      if (is.finite(sd_i) && sd_i > 0 && abs(es[i]) / sd_i > md_ceiling) {
        flags[[i]] <- c(flags[[i]], paste0(
          "[UNUSUAL] Large mean difference: |", measure, "| = ", signif(abs(es[i]), 4), " is ",
          round(abs(es[i]) / sd_i, 2), " standard deviations (SD = ", signif(sd_i, 3),
          if (from_d && !from_se_route) ", the SD of the scores pooled over the two groups, from the same route" else paste0(
            " from its standard error and the group ", if (identical(measure, "mdw")) "size" else "sizes"),
          ") (threshold: ", md_ceiling, ")", msuf))
      }
    }

    # C2: SE equals zero
    if (!is.na(se[i]) && is.finite(se[i]) && se[i] == 0) {
      flags[[i]] <- c(flags[[i]], paste0("[INVALID] SE is zero", msuf))
    }

    # C4: Correlation magnitude very high
    # "rp" included for the same reason as B1/B1b: a partial correlation is on the
    # same bounded scale, so r_max means the same thing for it.
    if (measure %in% c("r", "rp") &&
        !is.na(es[i]) && is.finite(es[i]) &&
        abs(es[i]) > opts$r_max && abs(es[i]) <= 1) {
      flags[[i]] <- c(flags[[i]],
        paste0("[UNUSUAL] High correlation: |",
               if (identical(measure, "rp")) "partial r" else "r", "| = ",
               round(abs(es[i]), 3), " (threshold: ", opts$r_max, ")", msuf))
    }

    # C5: Log OR/RR/IRR/HR magnitude very large
    # threshold is on the log scale, transform back when exp = TRUE
    if (measure %in% c("logor", "logrr", "logirr", "loghr") &&
        !is.na(es[i]) && is.finite(es[i])) {
      log_val <- if (exp) {
        if (es[i] > 0) log(es[i]) else NA_real_  # es <= 0 is handled by B2
      } else {
        es[i]
      }
      if (!is.na(log_val) && abs(log_val) > opts$log_or_max) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Large log ", toupper(sub("log", "", measure)),
                 ": |value| = ", round(abs(log_val), 3),
                 " (threshold: ", opts$log_or_max, ")", msuf))
      }
    }

    # C6: Very small sample size (informational - gated by enable_informational)
    if (isTRUE(opts$enable_informational) &&
        !is.na(n_sample[i]) && is.finite(n_sample[i]) &&
        n_sample[i] < opts$n_min) {
      flags[[i]] <- c(flags[[i]],
        paste0("[INFO] Small sample size: n = ", n_sample[i],
               " (threshold: ", opts$n_min, ")"))
    }

    # C7: near-perfect Cronbach's alpha, compared on the coefficient scale rather
    # than the analysis scale. An `es > 0 && es <= 1` guard is unreachable under the
    # Bonett default, since ln(1 - alpha) is negative for every valid alpha, so the
    # check would be dead exactly where it is needed. Worse, the Bonett values that do
    # satisfy it, (0.99, 1], are strongly negative alphas, which it would then announce
    # as "near-perfect".
    # A coefficient on the threshold is not above it: the round trip through the analysis
    # scale (Hakstian-Whalen, Fisher at k = 2) gave 0.99 back as 0.99 plus one ulp, flagged
    # "Near-perfect alpha: 0.99 (threshold: 0.99)" (broad audit of 59f8bb0, hG-03; the 1e-12
    # slack of V44 and V21, E-18). C8 and C9 alike.
    if (measure == "alpha" && !is.na(es[i]) && is.finite(es[i])) {
      a_raw <- .to_reliability_scale(es[i], alpha_to_es)
      if (is.finite(a_raw) && a_raw > 0 && a_raw <= 1 && a_raw > opts$alpha_max + 1e-12) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Near-perfect alpha: ", round(a_raw, 3),
                 " (threshold: ", opts$alpha_max, ")", msuf))
      }
    }

    # C8: Near-perfect ICC. Same coefficient-scale comparison as C7.
    if (measure == "icc" && !is.na(es[i]) && is.finite(es[i])) {
      # the Fisher scale depends on the row's k (n_measurements); the other scales ignore it
      k_i <- if (!is.null(icc_k) && length(icc_k) >= i && is.finite(icc_k[i])) icc_k[i] else 2
      i_raw <- .to_reliability_scale(es[i], icc_to_es, k = k_i)
      if (is.finite(i_raw) && i_raw > 0 && i_raw <= 1 && i_raw > opts$icc_max + 1e-12) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Near-perfect ICC: ", round(i_raw, 3),
                 " (threshold: ", opts$icc_max, ")", msuf))
      }
    }

    # C9: Near-perfect omega. The third reliability measure had no magnitude check at
    # all (COLIVE audit M9): alpha = 0.995 was flagged, omega = 0.995 was not. Same
    # coefficient-scale comparison as C7/C8, through omega_to_es.
    if (measure == "omega" && !is.na(es[i]) && is.finite(es[i])) {
      w_raw <- .to_reliability_scale(es[i], omega_to_es)
      if (is.finite(w_raw) && w_raw > 0 && w_raw <= 1 && w_raw > opts$omega_max + 1e-12) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Near-perfect omega: ", round(w_raw, 3),
                 " (threshold: ", opts$omega_max, ")", msuf))
      }
    }

    # C13: Extreme transformed proportion (logit or Freeman-Tukey scale). Numbered C9 until
    # lot 3 (2026-09-28), a code already taken by the near-perfect omega check just above.
    # On raw scale, B4 catches out-of-bounds. This flag targets transformed scales only.
    if (measure == "prop" && prop_to_es != "raw" &&
        !is.na(es[i]) && is.finite(es[i])) {
      is_extreme <- FALSE
      # Logit scale: |logit| > 6 corresponds to p < 0.0025 or p > 0.9975
      if (prop_to_es == "logit" && abs(es[i]) > 6) is_extreme <- TRUE
      # Freeman-Tukey scale: bounded to [0, pi/2 ~ 1.5708].
      # Values near 0 or near pi/2 indicate extreme proportions.
      # es < 0.05 ~ p < 0.002, es > 1.52 ~ p > 0.998
      if (prop_to_es == "freeman_tukey" &&
          (es[i] < 0.05 || es[i] > 1.52)) is_extreme <- TRUE
      if (is_extreme) {
        flags[[i]] <- c(flags[[i]],
          paste0("[UNUSUAL] Extreme transformed proportion: value = ",
                 round(es[i], 3), msuf))
      }
    }

    # C10: Extreme group size imbalance (two-group measures only). Not dw / gw: a
    # within-group SMD is the change of ONE group, read from n_exp alone (P7), so the
    # ratio of the two arms of the row says nothing of it; mdw was already left out
    # (audit 2026-11-02b, F-11).
    if (measure %in% c("d", "g", "logor", "logrr", "nnt", "rd") &&
        !is.null(n_exp) && !is.null(n_nexp) &&
        length(n_exp) >= i && length(n_nexp) >= i &&
        !is.na(n_exp[i]) && !is.na(n_nexp[i]) &&
        is.finite(n_exp[i]) && is.finite(n_nexp[i]) &&
        n_exp[i] > 0 && n_nexp[i] > 0) {
      grp_ratio <- max(n_exp[i], n_nexp[i]) / min(n_exp[i], n_nexp[i])
      if (grp_ratio > opts$group_ratio_max) {
        flags[[i]] <- c(flags[[i]],
          sprintf("[UNUSUAL] Extreme group size imbalance: %d vs %d (ratio: %.1f, threshold: %g)",
                  as.integer(n_exp[i]), as.integer(n_nexp[i]),
                  grp_ratio, opts$group_ratio_max))
      }
    }
  }
  return(flags)
}


#########

#' Detect cross-row outliers using IQR method
#' @param es numeric vector of effect sizes
#' @param se numeric vector of standard errors
#' @param opts list of flag options (thresholds)
#' @param info_used character vector of method names (optional, for traceability)
#' @param measure character, the effect size measure (optional, for value labels)
#' @param rel_scale the analysis scale of a reliability coefficient, an SEM or (measure
#'   "prop") a proportion ("raw", "logit", "freeman_tukey")
#' @param reversed logical vector (optional), TRUE where the row's route reversed the
#'   direction of its estimate (.route_reversed()): D2 rebuilds the 2x2 table of a log OR
#'   or log RR from the estimate as entered, the labelling of its margins
#' @param mean_exp,mean_nexp numeric vectors (optional, d / g in the crude scope), the
#'   endpoint means the SDs belong to: D3's SD-and-CV rule reads them
#' @param instrument character vector (optional), the instrument of each row: D3 compares
#'   the SDs of rows of one instrument
#' @return list of character vectors (one per row)
#' @noRd
.flag_cross_row_outliers <- function(es, se, opts, info_used = NULL,
                                      measure = NULL, n_total = NULL,
                                      n_exp = NULL, n_nexp = NULL,
                                      sd_exp = NULL, sd_nexp = NULL,
                                      n_cases = NULL, n_controls = NULL,
                                      baseline_risk = NULL,
                                      suffix = "", exp = FALSE,
                                      rel_scale = "bonett",
                                      reversed = NULL,
                                      mean_exp = NULL, mean_nexp = NULL,
                                      instrument = NULL,
                                      adjusted_row = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)

  if (!isTRUE(opts$enable_cross_row)) return(flags)
  # The adjusted scope: the wide layout's "_adjusted" suffix, or (format_adjusted =
  # "long", suffix "") the rows of a pool that are all adjusted_input. The long layout
  # splits its pools by scope, so a pool is one or the other; reading the suffix alone
  # put the crude-only rules on the adjusted rows there (audit 2026-11-06, nE-02).
  crude_row3 <- if (is.null(adjusted_row) || length(adjusted_row) != n) rep(TRUE, n) else
    !(adjusted_row %in% TRUE)
  adj_scope <- identical(suffix, "_adjusted") || (n > 0 && !any(crude_row3))
  # NNT = 1/RD spans orders of magnitude between ordinary studies (RD 0.35 -> NNT 2.9,
  # RD 0.02 -> NNT 50), so outlier rules flagged 15% of clean 2x2 rows under nnt and
  # none of the same tables under rd; E1/E3 already skip nnt (proposal P2).
  if (identical(measure, "nnt")) return(flags)

  # outlier decision on the log scale when exp = TRUE, messages keep the natural value
  log_measures <- c("logor", "logrr", "logirr", "loghr")
  on_exp_scale <- isTRUE(exp) && !is.null(measure) && measure %in% log_measures
  es_work <- es
  if (on_exp_scale) {
    es_work <- ifelse(!is.na(es) & is.finite(es) & es > 0, log(es), NA_real_)
  }

  # Label for the ES value (e.g. "d" or "ES"; natural-scale name when exp=TRUE)
  es_label <- if (!is.null(measure) && nzchar(measure)) measure else "ES"
  if (on_exp_scale) es_label <- sub("^log", "", es_label)

  # minimum deviation from median, avoids flagging homogeneous pools
  if (!is.null(opts$outlier_min_deviation)) {
    min_dev <- opts$outlier_min_deviation
  } else if (is.null(measure) || !nzchar(measure)) {
    min_dev <- 0
  } else {
    min_dev <- switch(measure,
      # dw/gw are standardised SMDs in the same SD units as d/g, and rp/zp are on the
      # same bounded and Fisher scales as r/z, so they inherit the same floors. Falling
      # through to the 0 default (which the comment below reserves for md/nnt/prop,
      # whose units are arbitrary) made D1 flag homogeneous dw/gw/rp/zp pools at
      # deviations the identical code calls non-diagnostic for d/g/r/z. Every sibling
      # gate -- C1, F1/F2, E1/E3's thresholds, Category G's signed_measures -- already
      # groups them this way.
      "d" = , "g" = , "dw" = , "gw" = 1.0, # 1 SD
      "logor" = , "logrr" = , "logirr" = , "loghr" = 1.0, # log scale
      "r" = , "rp" = 0.3,
      "z" = , "zp" = 0.5,
      "rd" = 0.3,
      # Reliability coefficients live on a universal bounded scale, so a floor is
      # meaningful here in a way it is not for md or nnt, whose units are arbitrary.
      # Without one, a 20-study pool whose reported alphas span .91-.93, which is
      # textbook homogeneity, raises 6 "ES outlier" flags. Values are in analysis-scale
      # units: on the Bonett ln(1-x) scale 0.5 is about a .05 swing in the coefficient
      # near .9, and the Hakstian-Whalen scale is roughly 6x tighter, so it gets its
      # own floor. Override per analysis with flag_options$outlier_min_deviation. An ICC on
      # the Fisher scale (icc_to_es = "fisher_tf") takes 0.5 too, the floor of "z", whose
      # scale it is at k = 2.
      "alpha" = , "icc" = , "omega" = if (identical(rel_scale, "hakstian_whalen")) 0.08 else if (identical(rel_scale, "raw")) 0.05 else 0.5,
      # A log SEM is the log of a ratio to any reference, so a floor is unit-free: 0.5
      # is a study 1.65x off the pool median. Honest spread between samples of one
      # instrument (range restriction, different reliabilities) stays inside it; an
      # SDC95 entered as an SEM (2.77x) or a total-score SEM beside item-mean ones (k x)
      # does not. On sem_to_es = "raw" the SEM is in score points, like md: no floor.
      "sem" = if (identical(rel_scale, "raw")) 0 else 0.5,
      0 # no floor for md, nnt, prop
    )
  }

  # D1: ES outlier (decision on es_work - log scale for exp-displayed ratios)
  es_valid <- es_work[!is.na(es_work) & is.finite(es_work)]
  if (length(es_valid) >= 4) {
    es_med <- stats::median(es_valid)
    es_iqr <- stats::IQR(es_valid)
    if (es_iqr > 0) {
      for (i in seq_len(n)) {
        if (!is.na(es_work[i]) && is.finite(es_work[i]) &&
            abs(es_work[i] - es_med) > opts$iqr_mult * es_iqr &&
            abs(es_work[i] - es_med) > min_dev) {
          msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] ES outlier, IQR method: ", es_label, " = ",
                   round(es[i], 3), msuf))
        }
      }
    }
  }

  # D2: SE outlier. normalise SE before the IQR: d/g by expected SE,
  # logOR/logRR by 2x2 reconstruction, else sqrt(N)
  se_for_iqr <- se
  if (measure %in% c("d", "g") && !is.null(n_exp) && !is.null(n_nexp)) {
    has_both <- !is.na(n_exp) & !is.na(n_nexp) & is.finite(n_exp) & is.finite(n_nexp) &
                n_exp > 0 & n_nexp > 0 & !is.na(es) & is.finite(es) & !is.na(se) & is.finite(se)
    if (any(has_both)) {
      expected_se <- sqrt(1/n_exp[has_both] + 1/n_nexp[has_both] +
                          es[has_both]^2 / (2 * (n_exp[has_both] + n_nexp[has_both])))
      expected_se[expected_se == 0] <- NA_real_
      se_for_iqr[has_both] <- se[has_both] / expected_se
    }
    # Balanced-arms 2/sqrt(N) fallback for rows without both arm sizes. This must run
    # whether or not any row had arm sizes: a pure pearson_r/fisher_z/spearman_r d or g
    # pool carries only n_sample, leaving n_exp and n_nexp NA in raw_data, so nesting
    # this inside if(any(has_both)) would leave every row with its raw, N-dependent SE
    # and falsely flag a legitimately small-N study as an SE outlier. This mirrors the
    # branch-level no_data fallback in the logOR/logRR branch below.
    not_norm <- !has_both & !is.na(se) & is.finite(se)
    if (any(not_norm)) {
      if (!is.null(n_total)) {
        approx <- not_norm & !is.na(n_total) & is.finite(n_total) & n_total > 0
        se_for_iqr[approx] <- se[approx] / (2 / sqrt(n_total[approx]))
        # only null out un-normalisable rows once SOME row has been normalised, to avoid
        # collapsing the whole pool to NA (matches the logOR branch's any()-guard)
        if (any(has_both) || any(approx)) se_for_iqr[not_norm & !approx] <- NA_real_
      } else if (any(has_both)) {
        se_for_iqr[not_norm] <- NA_real_
      }
    }
  } else if (measure %in% c("logor", "logrr") &&
             !is.null(n_exp) && !is.null(n_nexp) &&
             (!adj_scope || identical(measure, "logor"))) {
    # 2x2 reconstruction accounts for event-rate variation across studies
    # An adjusted odds ratio whose table is entered (its cells or its margins) is
    # normalised by that solved table too, in both layouts, and only one without a table
    # by sqrt(N) (decision Q4 = A of the audit of 2026-11-07, mE-11). The adjusted scope
    # used to skip the reconstruction, multivariable SEs being larger than 2x2-implied
    # ones; but the ratio of the two stays near 1 within a pool, which is all a check
    # relative to the pool median needs, whereas sqrt(N) is blind to the event rate: on
    # correct adjusted ORs with their tables (rare events on two rows of eight) it flagged
    # 24% of the rare-event rows and caught 2.5% of SEs three times too small, against 0%
    # and 47.5% with the table. Adjusted risk ratios keep the sqrt(N) normalisation.
    #
    # The balanced-event constant is the SE this measure has at a 50% event rate with
    # equal arms, which is what puts the fallback rows on the reconstruction's ~1
    # scale: 4/sqrt(N) for logOR (sqrt(4 x 4/N)) and 2/sqrt(N) for logRR
    # (sqrt(4/N - 2/N + 4/N - 2/N)). Reusing 4 for RR would leave a whole RR pool at
    # half scale.
    balanced_se_const <- if (identical(measure, "logrr")) 2 else 4
    # The reconstruction is OR-only. .estimate_n_from_or_and_n_exp() solves for a table
    # whose ODDS ratio is or_j and whose Var(logOR) is var_j; handing it a risk ratio
    # and a Var(logRR) returns cells that are not the study's, and the logRR SE
    # evaluated on them is not the study's expected SE -- measured normalised SEs of
    # 0.68 to 14.7 instead of ~1, which both false-flags ordinary low-event-rate trials
    # and inflates the IQR enough to mask real errors. A 2x2 with arm sizes n1, n2 and
    # a given RR has OR = RR (n2 - b)/(n1 - a), which is not identified from
    # (RR, Var(logRR), n1, n2) alone, so there is no correcting the input either; logRR
    # goes to the balanced-event sqrt(N) fallback, which at least keeps one scale.
    use_recon <- !identical(measure, "logrr")
    has_data <- !is.na(n_exp) & !is.na(n_nexp) & is.finite(n_exp) & is.finite(n_nexp) &
                n_exp > 1 & n_nexp > 1 & !is.na(es) & is.finite(es) &
                !is.na(se) & is.finite(se) & se > 0
    # Which rows were normalised by a solved / closed-form table. The two
    # normalisations are on different scales -- se / expected_SE sits at ~1.0 by
    # construction, se * sqrt(N) / const equals sqrt((1 - p)/p) and sits at 0.1 in a
    # high-event-rate pool -- so mixing them in one IQR pool flagged the fallback rows
    # of the SAFE validation pool 40866729 as SE outliers on arithmetically exact data
    # (AUDIT-2026-09-07). When any row solved, the unsolved ones are EXCLUDED from the
    # pool, as the d/g branch excludes rows it cannot normalise like their peers; the
    # sqrt(N) fallback is used only when no row in the pool solved.
    solved_row <- rep(FALSE, n)
    if (!use_recon && any(has_data)) {
      # A risk-ratio table is pinned by (RR, n_exp, n_nexp, n_cases) in closed form and
      # WITHOUT the reported variance, so the expected SE below is independent of the
      # SE being tested -- the same property that makes the odds-ratio solve usable:
      #   a/n1 = RR * c/n2 and a + c = n_cases  =>  a = RR*n1*n_cases / (n2 + RR*n1)
      # Expected SE is then Katz: sqrt(1/a - 1/n1 + 1/c - 1/n2).
      #
      # Without a case margin the only option left is the balanced-event sqrt(N)
      # constant, which is blind to the event rate: se*sqrt(N)/2 equals sqrt((1-p)/p)
      # at balanced arms, i.e. 1 at p = 0.5 but 4.36 at p = 0.05, so a pool spanning
      # ordinary event rates spreads over 5x with every table arithmetically exact.
      # Measured on 20 exact tables at RR = 0.8, rates .03 to .50, that false-flagged
      # the 3% row while the identical data at measure = "or" stayed clean.
      for (j in which(has_data)) {
        rr_j <- if (on_exp_scale) es[j] else exp(es[j])
        # the margins are those of the input, so the RR is the one entered: undo the
        # route's reversal (an unequal-arm table rebuilt from 1/RR is neither the study's
        # nor its mirror, audit 2026-11-02b B-06)
        if (!is.null(reversed) && length(reversed) >= j && isTRUE(reversed[j])) rr_j <- 1 / rr_j
        nm_j <- if (!is.null(n_cases) && length(n_cases) >= j) n_cases[j] else NA_real_
        exp_se <- NA_real_
        if (!is.na(nm_j) && is.finite(nm_j) && nm_j > 0 &&
            is.finite(rr_j) && rr_j > 0) {
          a_j <- rr_j * n_exp[j] * nm_j / (n_nexp[j] + rr_j * n_exp[j])
          c_j <- nm_j - a_j
          # <= : a 100%-event arm contributes 1/c - 1/n2 = 0, finite and correct
          if (is.finite(a_j) && is.finite(c_j) && a_j > 0 && c_j > 0 &&
              a_j <= n_exp[j] && c_j <= n_nexp[j]) {
            v <- 1 / a_j - 1 / n_exp[j] + 1 / c_j - 1 / n_nexp[j]
            if (is.finite(v) && v > 0) exp_se <- sqrt(v)
          }
        }
        se_for_iqr[j] <- if (!is.na(exp_se) && exp_se > 0) {
          solved_row[j] <- TRUE
          se[j] / exp_se
        } else {
          se[j] * sqrt(n_exp[j] + n_nexp[j]) / balanced_se_const
        }
      }
    }
    if (use_recon && any(has_data)) {
      for (j in which(has_data)) {
        # es is already the natural-scale OR when exp=TRUE
        or_j <- if (on_exp_scale) es[j] else exp(es[j])
        # the OR as entered, the labelling of the margins (see the RR branch above)
        if (!is.null(reversed) && length(reversed) >= j && isTRUE(reversed[j])) or_j <- 1 / or_j
        var_j <- se[j]^2
        n_exp_j <- as.integer(round(n_exp[j]))
        n_nexp_j <- as.integer(round(n_nexp[j]))
        # Skip if group sizes are too large (simulation is O(n_exp))
        if (n_exp_j > 5000 || n_nexp_j > 5000) {
          # Fallback: sqrt(N) normalization, scaled to the reconstruction (~1) pool
          se_for_iqr[j] <- se[j] * sqrt(n_exp_j + n_nexp_j) / balanced_se_const
          next
        }
        # The case margin is what makes this check possible at all. Given only
        # (OR, n_exp, n_nexp) the table is NOT identified, so .estimate_n_from_or_and_n_exp()
        # falls back to searching for the table whose Var(logOR) best matches var_j --
        # and the expected SE read off that table is then, by construction, the reported
        # SE. Measured: every normalised value in a pure-2x2 logOR pool came out 1.0 to
        # ~16 significant digits, so IQR(se_for_iqr) was exactly 0 and the IQR gate below
        # never opened; multiplying one row's SE by 8 moved its normalised value from
        # 1.000 to 1.021, and 0 of 300 corrupted SEs were caught at x2, x3, x5 or x8.
        # You cannot test a number against a quantity derived from that same number.
        #
        # Supplying a second margin lets .solve_2x2_from_or() pin the table from the OR
        # alone -- the function documents that solving "ignores var entirely" -- so the
        # expected SE becomes independent of the reported one and the comparison means
        # something. Only a SOLVED table is used; a searched one is refused in favour of
        # the balanced-event sqrt(N) fallback, which is blind to the event rate but at
        # least is not circular.
        n_cases_j <- if (!is.null(n_cases) && length(n_cases) >= j) n_cases[j] else NA_real_
        n_controls_j <- if (!is.null(n_controls) && length(n_controls) >= j) n_controls[j] else NA_real_
        br_j <- if (!is.null(baseline_risk) && length(baseline_risk) >= j) baseline_risk[j] else NA_real_
        recon <- tryCatch(
          .estimate_n_from_or_and_n_exp(or_j, var_j, n_exp_j, n_nexp_j,
                                        n_cases = n_cases_j, n_controls = n_controls_j,
                                        baseline_risk = br_j),
          error = function(e) NULL
        )
        if (!is.null(recon) && nrow(recon) > 0 && isTRUE(attr(recon, "solved")) &&
            all(is.finite(c(recon$n_cases_exp[1], recon$n_cases_nexp[1],
                            recon$n_controls_exp[1], recon$n_controls_nexp[1])))) {
          a <- recon$n_cases_exp[1]; b <- recon$n_cases_nexp[1]
          c_val <- recon$n_controls_exp[1]; d <- recon$n_controls_nexp[1]
          # logOR SE = sqrt(1/a + 1/b + 1/c + 1/d). Only logOR reaches here: the
          # solver matches an ODDS ratio and a Var(logOR), so its cells mean nothing
          # for a risk-ratio pool (see use_recon above).
          cells <- c(a, b, c_val, d)
          if (any(cells == 0)) cells <- cells + 0.5  # continuity correction
          exp_se <- sqrt(sum(1 / cells))
          if (!is.na(exp_se) && exp_se > 0) {
            solved_row[j] <- TRUE
            se_for_iqr[j] <- se[j] / exp_se
          } else {
            # Fallback (scaled to the reconstruction ~1 pool)
            se_for_iqr[j] <- se[j] * sqrt(n_exp_j + n_nexp_j) / balanced_se_const
          }
        } else {
          # Fallback (scaled to the reconstruction ~1 pool)
          se_for_iqr[j] <- se[j] * sqrt(n_exp_j + n_nexp_j) / balanced_se_const
        }
      }
    }
    # rows without arm counts: sqrt(N) fallback; no N at all -> excluded
    no_data <- !has_data & !is.na(se) & is.finite(se)
    if (any(no_data)) {
      if (!is.null(n_total)) {
        has_n <- no_data & !is.na(n_total) & is.finite(n_total) & n_total > 0
        se_for_iqr[has_n] <- se[has_n] * sqrt(n_total[has_n]) / balanced_se_const
        if (any(has_data) || any(has_n)) se_for_iqr[no_data & !has_n] <- NA_real_
      } else if (any(has_data)) {
        se_for_iqr[no_data] <- NA_real_
      }
    }
    # one scale per pool (see solved_row above). Ratios with a table beside others without
    # one: when fewer rows than the four D2 needs have their table, excluding the others left
    # no pool and no SE was checked, where sqrt(N) checked them all. Every row is then
    # normalised by sqrt(N), one scale and no exclusion; from four solved rows the tables are
    # used and the unsolved rows excluded. Decided for adjusted odds ratios (QH = A of the
    # audit of 2026-11-07b, kD-02), then for every scope and layout, crude and unsplit, odds
    # ratios and risk ratios alike (QJ13 = A of the audit of 2026-11-15, jB-08).
    if (any(solved_row) && sum(solved_row) < 4L) {
      n_sum <- round(n_exp[solved_row]) + round(n_nexp[solved_row])
      se_for_iqr[solved_row] <- se[solved_row] * sqrt(n_sum) / balanced_se_const
    } else if (any(solved_row)) {
      se_for_iqr[!solved_row] <- NA_real_
    }
  } else if (measure %in% c("r", "rp") && !is.null(n_total)) {
    # The true SE of a correlation is (1 - r^2)/sqrt(n - 1) (metafor COR), the form
    # F1 already uses. Normalising by sqrt(N) alone left the whole (1 - r^2) factor in
    # the pool (1.00 at r = 0, 0.15 at r = 0.92), so a correct high-|r| study in an
    # ordinary pool was flagged as an SE outlier (AUDIT-2026-09-07). z keeps the
    # sqrt(N) form below: its SE is 1/sqrt(n - 3).
    ok <- !is.na(n_total) & is.finite(n_total) & n_total > 3 &
          !is.na(es) & is.finite(es) & abs(es) < 1 & !is.na(se) & is.finite(se)
    se_for_iqr[ok] <- se[ok] / ((1 - es[ok]^2) / sqrt(n_total[ok] - 1))
    se_for_iqr[!ok] <- NA_real_
  } else if (identical(measure, "prop") && !is.null(n_total) &&
             rel_scale %in% c("raw", "logit", "freeman_tukey")) {
    # The SE of a proportion is a function of the estimate: sqrt(p (1 - p) / n) on the
    # raw scale, 1 / sqrt(n p (1 - p)) on the logit one (metafor PR / PLO). Normalising
    # by sqrt(N) alone left that factor in the pool, as it did for r: on exact data a
    # prevalence of 1% sits 4 times above one of 20% on the logit scale, and the lowest
    # (or highest) prevalences of an ordinary pool were SE outliers. Each SE is divided
    # by the one its own estimate implies (p read from the estimate itself, as the
    # correlation branch reads r); the Freeman-Tukey SE, 1 / sqrt(4n + 2), depends on n
    # alone (audit 2026-11-02b, F-10).
    p_hat <- switch(rel_scale, raw = es, logit = stats::plogis(es), rep(NA_real_, n))
    exp_se <- suppressWarnings(switch(rel_scale,
      raw = sqrt(p_hat * (1 - p_hat) / n_total),
      logit = 1 / sqrt(n_total * p_hat * (1 - p_hat)),
      freeman_tukey = 1 / sqrt(4 * n_total + 2)))
    ok <- !is.na(n_total) & is.finite(n_total) & n_total > 0 &
          !is.na(es) & is.finite(es) & !is.na(se) & is.finite(se) &
          is.finite(exp_se) & exp_se > 0
    if (any(ok)) {
      se_for_iqr[ok] <- se[ok] / exp_se[ok]
      se_for_iqr[!ok] <- NA_real_
    }
  } else if (!is.null(n_total)) {
    has_n <- !is.na(n_total) & is.finite(n_total) & n_total > 0
    if (any(has_n)) {
      se_for_iqr[has_n] <- se[has_n] * sqrt(n_total[has_n])
      se_for_iqr[!has_n] <- NA_real_
    }
  }
  # SE <= 0 is invalid (C2/A3 flag it) and must not anchor the outlier pool:
  # a zero would sit in the median/IQR as a spurious extreme-low observation
  se_for_iqr[!is.na(se) & is.finite(se) & se <= 0] <- NA_real_
  se_iqr_valid <- se_for_iqr[!is.na(se_for_iqr) & is.finite(se_for_iqr)]
  se_ratio_min <- opts$se_outlier_min_ratio
  if (length(se_iqr_valid) >= 4) {
    se_med <- stats::median(se_iqr_valid)
    se_iqr <- stats::IQR(se_iqr_valid)
    if (se_iqr > 0 && se_med > 0) {
      for (i in seq_len(n)) {
        if (!is.na(se_for_iqr[i]) && is.finite(se_for_iqr[i]) &&
            abs(se_for_iqr[i] - se_med) > opts$iqr_mult * se_iqr) {
          # require at least se_outlier_min_ratio x from the median
          ratio <- se_for_iqr[i] / se_med
          if (ratio > 1 / se_ratio_min && ratio < se_ratio_min) next
          msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] SE outlier, IQR method: SE = ",
                   round(se[i], 3), msuf))
        }
      }
    }
  }

  # D2b: ratio-to-median fallback, catches scale mixing the IQR misses
  if (length(se_iqr_valid) >= 4 && se_med > 0) {
    se_ratio_extreme <- opts$se_ratio_extreme
    # decision on the normalised SE, fold-difference displayed on the raw SE scale
    se_raw_med <- stats::median(se[!is.na(se) & is.finite(se) & se > 0])
    for (i in seq_len(n)) {
      if (any(grepl("SE outlier", flags[[i]]))) next
      if (!is.na(se_for_iqr[i]) && is.finite(se_for_iqr[i])) {
        ratio <- se_for_iqr[i] / se_med
        if (ratio < 1 / se_ratio_extreme || ratio > se_ratio_extreme) {
          msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
          # Worded from the SAME quantity the decision used (the sample-size-normalised
          # ratio); the raw SEs disagree with it whenever the row's N differs from the
          # pool's, and a row flagged for being 15x too WIDE was described as "1.3x
          # tighter" (AUDIT-2026-09-07).
          fold <- if (ratio < 1) 1 / ratio else ratio
          cmp <- paste0(if (is.finite(fold)) paste0(round(fold, 1), "x ") else "far ",
                        if (ratio < 1) "tighter" else "wider",
                        " than the cohort median once normalised for sample size",
                        if (!is.na(se_raw_med) && se_raw_med > 0)
                          paste0(" (raw SE median ", round(se_raw_med, 3), ")") else "")
          flags[[i]] <- c(flags[[i]],
            paste0("[UNUSUAL] SE outlier, ratio method: SE = ",
                   round(se[i], 3), " (", cmp, ")", msuf))
        }
      }
    }
  }

  # D2c: the row D2 and D2b never saw. OPT-IN (se_outlier_missing_n), default FALSE.
  #
  # WHY IT EXISTS. D2/D2b compare an SE only after normalising it by sample size, so a
  # row carrying no usable N is set to NA in se_for_iqr above and leaves the pool
  # SILENTLY -- no flag, no note, nothing separating "checked and fine" from "never
  # checked". MEASURED on the one real odds-ratio pool in the tree
  # (papers/errors_framework/validation_set/42125682-ERROR-OR, Shan et al. 2026,
  # PNI and pCR, 6 studies): its forest row 5 (Wang 2025) is a per-1-unit CONTINUOUS
  # logistic coefficient copied into a pool of high-vs-low binary contrasts, it takes
  # the LARGEST weight in the meta-analysis (22.8%) by virtue of an SE 9x tighter than
  # any sibling, and dropping it moves the pooled OR from 1.90 to 2.21. Every default
  # check is silent on it, and NO THRESHOLD REACHES IT: at se_ratio_extreme = 2 -- a
  # gate loose enough to flag half of any pool -- the row is still silent, because it
  # is not in the pool at all. Supply its N and it becomes an ordinary 1.8% near-miss
  # (normalised ratio 0.1018 against the 0.1000 D2b requires).
  #
  # THE MISSING N IS PART OF THE ERROR SIGNATURE, which is what makes this worth a
  # check rather than an accepted blind spot: that row has no sample size precisely
  # because it is a per-unit coefficient with no group counts -- the same fact that
  # makes it the wrong estimand. The check that should catch it is disabled by the
  # thing that makes it wrong.
  #
  # WHY IT IS SCOPED TO UNNORMALISABLE ROWS rather than being a general raw-SE
  # comparison. Raw SEs are comparable only at a common N; a pool mixing n = 50 with
  # n = 5000 carries a 10x raw spread with nothing wrong in it, which is the whole
  # reason D2 normalises. Confining this to rows D2 already dropped bounds the exposure
  # to rows that are unchecked by construction, so it can ADD a flag but can never
  # change one D2/D2b already raised.
  #
  # DEFAULT OFF, because the trade is a judgement call -- though the obvious
  # alternative lever is measurably worse: lowering se_ratio_extreme from 10 to 9 over
  # the 22 validation-set pool-passes adds two flags, one of them in a SAFE pool
  # (41977094 forest row 8), and still does not reach this row.
  if (isTRUE(opts$se_outlier_missing_n) && length(se_iqr_valid) >= 4) {
    se_raw_pool <- se[!is.na(se_for_iqr) & is.finite(se_for_iqr) &
                      !is.na(se) & is.finite(se) & se > 0]
    if (length(se_raw_pool) >= 4) {
      raw_med <- stats::median(se_raw_pool)
      # D2c carries its OWN fold threshold rather than reusing se_ratio_extreme.
      # se_ratio_extreme governs a NORMALISED ratio; this compares RAW SEs, so the
      # two are not the same quantity and a shared number would be a coincidence.
      # Measured: the motivating row's raw fold is 9.4x, so reusing 10 misses it by
      # 6% -- the same near-miss as D2b, one scale along. Calibration below.
      X <- if (!is.null(opts$se_missing_n_ratio)) opts$se_missing_n_ratio else 5
      if (!is.na(raw_med) && raw_med > 0) {
        for (i in seq_len(n)) {
          # only rows the normalised checks could not see, and only with a usable SE
          if (!is.na(se_for_iqr[i])) next
          if (is.na(se[i]) || !is.finite(se[i]) || se[i] <= 0) next
          if (any(grepl("SE outlier", flags[[i]]))) next
          fold <- raw_med / se[i]
          if (is.finite(fold) && fold > X) {
            msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
            flags[[i]] <- c(flags[[i]], paste0(
              "[UNUSUAL] SE outlier, no sample size: SE = ", round(se[i], 3), " is ",
              round(fold, 1), "x tighter than the cohort median (", round(raw_med, 3),
              "), and with no N the normalised SE checks skipped this row", msuf))
          }
        }
      }
    }
  }

  # D3 (V27): spread = pooled arm SD, or the SD implied by the SE; flags SE-as-SD.
  # md/mdw by default, d/g/dw/gw only via sd_outlier_smd (mixed instrument scales)
  #
  # sd_outlier_ratio (K), measured on the validation-set extractions with the branch
  # selection below. EVERY pool has two extractions and they do NOT agree, so the pass
  # has to be named: "forest" is the statistics the meta-analysis published, "team" is
  # the re-extraction from the primary sources. A check meant to catch a REVIEWER's
  # transcription error is calibrated on the forest pass, because that is the artefact
  # the error is in.
  #
  #   pool                 measure  k   forest      team
  #   41065428-ERROR-MD    mdw      12  row 12      (silent)
  #   41946661-ERROR-MDw   mdw      11  (silent)    (silent)
  #   41571219-ERROR-MD    md        5  (silent)    (silent)
  #   41977094-SAFE-MD     md       11  row 8       (silent)
  #   41313891-ERROR-SMD   g        10  rows 4, 6   (silent)   (opt-in)
  #
  # 41065428 forest is the motivating case and it fires: spread 2.4 against a pool
  # median of 14.198, a ratio of 5.9. An earlier version of this comment reported that
  # case as 1.57 against 7.80 (ratio 4.98, under the gate) and concluded that "the
  # default-on branch currently fires on nothing in that pool" -- those are the TEAM
  # numbers, and the conclusion is false for the pass the flag is aimed at. The
  # published calibration of 2.4 / 14.2 was right all along.
  #
  # 41313891 forest still fires under the opt-in after the standardised-scope fix
  # below, because both of its rows transcribe arm SDs; only rows WITHOUT arm SDs are
  # excluded there. 41977094 is a SAFE pool and its forest pass flags one row: that
  # verdict is unchanged by any of this (a crude md row with both arm sizes takes the
  # same branch it always did) and is the specificity cost of K = 5 on a 5.9-ratio
  # gate, not a regression.
  #
  # Reproduce with papers/errors_framework/validation_set/<pool>/extraction_*_{forest,
  # team}.xlsx through convert_df(measure = <ma_measure>, flags = TRUE).
  sd_default <- c("md", "mdw")
  sd_optin   <- c("d", "g", "dw", "gw")
  sd_apply <- !is.null(measure) &&
    (measure %in% sd_default ||
     (isTRUE(opts$sd_outlier_smd) && measure %in% sd_optin))
  if (sd_apply) {
    K_sd <- if (!is.null(opts$sd_outlier_ratio)) opts$sd_outlier_ratio else 5
    is_within <- measure %in% c("mdw", "dw", "gw")
    is_std    <- measure %in% sd_optin
    pooled_sd <- if (!is.null(sd_exp) && !is.null(sd_nexp)) {
      sqrt((sd_exp^2 + sd_nexp^2) / 2)
    } else rep(NA_real_, n)
    # The SE-implied SD has to come out on the SAME scale as the pooled arm SD, or a
    # pool where some rows transcribed their arm SDs and some did not is comparing two
    # quantities. Which inversion is right depends on the DESIGN, so it is selected by
    # the measure rather than by which columns a row happens to carry:
    #
    #   standardised (d/g/dw/gw)  -> there is NO SE-implied SD. SE_g =
    #     sqrt(1/n1 + 1/n2 + g^2/(2N)), so se / sqrt(1/n1+1/n2) reduces to
    #     sqrt(1 + g^2/4): a dimensionless 1.00-1.46 carrying no outcome-scale
    #     information at all. Comparing that against branch (i)'s raw instrument SD
    #     flagged EVERY SE-only row in any pool whose instrument SD exceeded ~5.
    #     Such rows are therefore excluded from the pool, exactly as D2 excludes rows
    #     it cannot normalise the same way as their peers.
    #   within-subject (mdw)      -> se * sqrt(n)          (SE = SD_change/sqrt(n))
    #   two independent groups    -> se / sqrt(1/n1 + 1/n2)
    #   n_total only, two groups  -> se * sqrt(n_total)/2  (balanced arms)
    #
    # Branch (i)'s source is chosen to match, at the call site: the change-score SD
    # for a within-subject measure, the ANCOVA residual SD in the adjusted scope.
    implied_sd <- rep(NA_real_, n)
    if (!is_std) {
      if (is_within) {
        # Paired design: SE = SD_change / sqrt(n), so the inverse is se * sqrt(n).
        # n_nexp is often populated on a within-subject row from a two-arm trial, so
        # the branch is chosen by the MEASURE, not by which columns happen to be
        # filled in -- selecting on availability applied the independent-groups
        # inversion and came out sqrt(2) too small on exactly those rows.
        if (!is.null(n_exp)) {
          ok_one <- !is.na(se) & is.finite(se) &
            !is.na(n_exp) & is.finite(n_exp) & n_exp > 0
          implied_sd[ok_one] <- se[ok_one] * sqrt(n_exp[ok_one])
        }
        if (!is.null(n_total)) {
          ok_tot <- is.na(implied_sd) & !is.na(se) & is.finite(se) &
            !is.na(n_total) & is.finite(n_total) & n_total > 0
          implied_sd[ok_tot] <- se[ok_tot] * sqrt(n_total[ok_tot])
        }
      } else {
        # Two independent groups: SE_MD = SD sqrt(1/n1 + 1/n2).
        if (!is.null(n_exp) && !is.null(n_nexp)) {
          ok_two <- !is.na(se) & is.finite(se) &
            !is.na(n_exp) & is.finite(n_exp) & n_exp > 0 &
            !is.na(n_nexp) & is.finite(n_nexp) & n_nexp > 0
          implied_sd[ok_two] <- se[ok_two] / sqrt(1 / n_exp[ok_two] + 1 / n_nexp[ok_two])
        }
        if (!is.null(n_total)) {
          # balanced-arms fallback, mirroring D2's own 2/sqrt(N) constant
          ok_tot <- is.na(implied_sd) & !is.na(se) & is.finite(se) &
            !is.na(n_total) & is.finite(n_total) & n_total > 0
          implied_sd[ok_tot] <- se[ok_tot] * sqrt(n_total[ok_tot]) / 2
        }
      }
    }
    spread <- ifelse(!is.na(pooled_sd) & is.finite(pooled_sd) & pooled_sd > 0,
                     pooled_sd, implied_sd)
    sp_ok <- !is.na(spread) & is.finite(spread) & spread > 0
    if (sum(sp_ok) >= 4) {
      sp_med <- stats::median(spread[sp_ok])
      if (sp_med > 0) {
        for (i in seq_len(n)) {
          if (any(grepl("SE outlier", flags[[i]]))) next  # D2 already named this row
          if (sp_ok[i] && spread[i] < sp_med / K_sd) {
            msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
            flags[[i]] <- c(flags[[i]],
              paste0("[UNUSUAL] SD outlier: spread = ", round(spread[i], 3),
                     " is ", round(sp_med / spread[i], 1),
                     "x below the pool median (", round(sp_med, 3),
                     ") - an SD this small for the scale can mean a standard error was entered as a standard deviation",
                     msuf))
          }
        }
      }
    }
  }

  # D3 for the SMDs (metaDETECT bench, 2026-11-03, point 3, chosen by the maintainer).
  # An SMD pool mixes instruments, so a raw SD far below the others says little (the
  # opt-in rule above: 14 erroneous rows for 25 correct ones on the bench at K = 5). Two
  # rules that do not depend on the instruments, run on the crude pooled arm SD only:
  #  (E) rows naming one instrument (`instrument`, case and spaces folded), three at
  #      least in the pool, compare their raw SDs as an md pool does (sd_outlier_ratio);
  #  (C) the other rows of a d / g pool: the SD and its ratio to the mean (the CV, from
  #      the endpoint means) both sd_cv_outlier_ratio (3) times below the pool medians,
  #      four rows at least. A standard error entered as an SD is about sqrt(n) too small
  #      on both, another instrument moves the raw SD only, a scale whose scores sit far
  #      from 0 the CV only (Olsson 2017: 78.7 (4.25)). Bench: 14 erroneous rows for 7
  #      correct ones, 3 reviews gained, against 14 / 26 for the raw SD at K = 5. The CV
  #      of mean changes (means near 0) is not read: those rows are left out.
  # Not in the adjusted scope (ANCOVA residual SDs shrink with the covariate). A row the
  # SE-outlier check or the opt-in rule already named is not named again.
  if (!is.null(measure) && measure %in% sd_optin && !adj_scope &&
      !is.null(sd_exp) && !is.null(sd_nexp)) {
    psd <- sqrt((sd_exp^2 + sd_nexp^2) / 2)
    ok3 <- !is.na(psd) & is.finite(psd) & psd > 0 & crude_row3
    named3 <- function(i) any(grepl("SE outlier|SD outlier", flags[[i]]))
    msuf3 <- function(i) if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
    done3 <- rep(FALSE, n)
    K_sd3 <- if (!is.null(opts$sd_outlier_ratio)) opts$sd_outlier_ratio else 5
    if (!is.null(instrument)) {
      ins_raw <- trimws(as.character(instrument))
      ins_key <- tolower(gsub("[[:space:]]+", " ", ins_raw))
      ins_key[is.na(ins_key) | !nzchar(ins_key)] <- NA_character_
      for (k in unique(ins_key[!is.na(ins_key) & ok3])) {
        g <- which(ins_key %in% k & ok3)
        if (length(g) < 3) next
        done3[g] <- TRUE
        med3 <- stats::median(psd[g])
        if (!(med3 > 0)) next
        for (i in g) {
          if (named3(i) || !(psd[i] < med3 / K_sd3)) next
          flags[[i]] <- c(flags[[i]], paste0(
            "[UNUSUAL] SD outlier among the rows of instrument '", ins_raw[i], "': spread = ",
            round(psd[i], 3), " is ", round(med3 / psd[i], 1), "x below their median (",
            round(med3, 3), ") - an SD this small for the scale can mean a standard error ",
            "was entered as a standard deviation", msuf3(i)))
        }
      }
    }
    if (isTRUE(opts$sd_cv_outlier) && measure %in% c("d", "g") &&
        !is.null(mean_exp) && !is.null(mean_nexp)) {
      mm3 <- (abs(mean_exp) + abs(mean_nexp)) / 2
      cv3 <- psd / mm3
      okc <- ok3 & !is.na(cv3) & is.finite(cv3) & mm3 > 0
      if (sum(okc) >= 4) {
        med_sd <- stats::median(psd[okc]); med_cv <- stats::median(cv3[okc])
        K3 <- opts$sd_cv_outlier_ratio
        if (med_sd > 0 && med_cv > 0) {
          for (i in which(okc & !done3)) {
            if (named3(i) || !(psd[i] < med_sd / K3 && cv3[i] < med_cv / K3)) next
            flags[[i]] <- c(flags[[i]], paste0(
              "[UNUSUAL] SD outlier: spread = ", round(psd[i], 3), " is ",
              round(med_sd / psd[i], 1), "x below the pool median (", round(med_sd, 3),
              "), and its ratio to the mean (", signif(cv3[i], 2), ") ",
              round(med_cv / cv3[i], 1), "x below the pool's (", signif(med_cv, 2),
              ") - an SD this small for its own mean can mean a standard error was entered ",
              "as a standard deviation", msuf3(i)))
          }
        }
      }
    }
  }

  return(flags)
}


#########

#' Flag rows when studies in the pool have conflicting significant directions
#'
#' Often a group labeling error rather than genuine heterogeneity; all rows on
#' both sides are flagged. A side qualifies by the count floor
#' (>= direction_conflict_min rows and >= direction_conflict_pct % of the pool)
#' or by a lone significant row that is >= direction_conflict_lone_pct % of the
#' pool.
#'
#' @param es numeric vector of effect sizes (length n)
#' @param ci_lo numeric vector of CI lower bounds (length n)
#' @param ci_up numeric vector of CI upper bounds (length n)
#' @param opts flag options list (uses enable_cross_row, direction_conflict_min,
#'   direction_conflict_pct, and direction_conflict_lone_pct)
#' @param info_used character vector of method names for traceability (optional)
#' @param measure character, effect size measure type (optional)
#' @param exp logical, whether values are on exponentiated scale
#' @return list of character vectors (one per row)
#' @noRd
.flag_cross_row_direction_conflict <- function(es, ci_lo, ci_up, opts,
                                                info_used = NULL,
                                                measure = NULL,
                                                exp = FALSE) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)

  if (!isTRUE(opts$enable_cross_row)) return(flags)

  # signed measures only (md/mdw included)
  signed_measures <- c("d", "g", "dw", "gw", "md", "mdw", "r", "z", "rp", "zp",
                       "logor", "logrr", "logirr", "loghr")
  if (is.null(measure) || !measure %in% signed_measures) return(flags)

  # Null reference: 1 on exponentiated scale for log-scale measures, 0 otherwise
  log_measures <- c("logor", "logrr", "logirr", "loghr")
  null_val <- if (isTRUE(exp) && measure %in% log_measures) 1 else 0

  es_label <- if (!is.null(measure) && nzchar(measure)) measure else "ES"
  if (isTRUE(exp) && measure %in% log_measures) es_label <- sub("^log", "", es_label)

  sig_pos <- which(!is.na(ci_lo) & is.finite(ci_lo) & ci_lo > null_val)
  sig_neg <- which(!is.na(ci_up) & is.finite(ci_up) & ci_up < null_val)

  n_pos <- length(sig_pos)
  n_neg <- length(sig_neg)

  min_threshold <- if (!is.null(opts$direction_conflict_min)) {
    opts$direction_conflict_min
  } else {
    2
  }

  pct_threshold <- if (!is.null(opts$direction_conflict_pct)) {
    opts$direction_conflict_pct
  } else {
    10
  }

  lone_pct_threshold <- if (!is.null(opts$direction_conflict_lone_pct)) {
    opts$direction_conflict_lone_pct
  } else {
    20
  }

  n_valid <- sum(!is.na(es) & is.finite(es))
  if (n_valid == 0) return(flags)

  pct_pos <- 100 * n_pos / n_valid
  pct_neg <- 100 * n_neg / n_valid

  side_qualifies <- function(n_side, pct_side) {
    (n_side >= min_threshold && pct_side >= pct_threshold) ||
      (n_side >= 1 && pct_side >= lone_pct_threshold)
  }
  if (!side_qualifies(n_pos, pct_pos) || !side_qualifies(n_neg, pct_neg)) {
    return(flags)
  }

  # minority side flagged [UNUSUAL], majority side [INFO]; tie: all [UNUSUAL]
  emit_info <- !isFALSE(opts$direction_conflict_info)
  majority <- if (n_pos > n_neg) "pos" else if (n_neg > n_pos) "neg" else "tie"

  build_msg <- function(i, dir) {
    msuf     <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""
    dir_word <- if (dir == "pos") "positive" else "negative"
    n_opp    <- if (dir == "pos") n_neg else n_pos
    core <- paste0("this row is significantly ", dir_word, " (",
                   es_label, " = ", round(es[i], 3),
                   ", CI [", round(ci_lo[i], 3), ", ", round(ci_up[i], 3), "]", msuf, ")")
    if (majority == "tie") {
      # No majority exists, so neither side can be described as opposing one.
      # Calling both rows of a 1-vs-1 split the outlier would put two contradictory
      # flags on the same pool. Both rows still warrant [UNUSUAL], since an evenly
      # split pool is just as suspicious and there is no basis for preferring
      # either side.
      paste0("[UNUSUAL] Direction conflict: ", core,
             ", and the pool is evenly split (", n_opp,
             " significant row(s) point each way, with no majority direction) - verify the arm/group labels and the extracted value against the primary (likely extraction error or a genuine outlier)")
    } else if (majority != dir) {
      paste0("[UNUSUAL] Direction outlier: ", core,
             ", opposite to the pool majority (", n_opp,
             " significant row(s) favour the other direction) - verify the arm/group labels and the extracted value against the primary (likely extraction error or a genuine outlier)")
    } else {
      paste0("[INFO] Direction conflict in pool: ", core,
             ", agreeing with the majority direction while ", n_opp,
             " significant row(s) point the opposite way (see the UNUSUAL outlier flag)")
    }
  }

  for (dir in c("pos", "neg")) {
    rows <- if (dir == "pos") sig_pos else sig_neg
    is_minority_side <- (majority == "tie") || (majority != dir)
    if (!is_minority_side && !emit_info) next  # majority side suppressed
    for (i in rows) flags[[i]] <- c(flags[[i]], build_msg(i, dir))
  }

  return(flags)
}


#########

#' Flag rows that share a non-NA study_id with another row
#'
#' A repeated study_id may be one trial entered twice (full publication + subanalysis,
#' abstract + full paper), a sample beside its subgroups, the same participants at
#' another occasion or in another version, or distinct samples of one paper.
#' Informational: data untouched, the reviewer decides.
#'
#' The advice is given per ROW and in the conditional, because a study_id is not a
#' sample id and sizes can add up by chance in a paper with many samples (audit
#' 2026-09-27, D-2: on the COLIVE RCADS sheet 51 of the 250 alpha rows H named were
#' distinct samples of one paper, for which aggregating or dropping is the wrong
#' advice; a first version that labelled whole groups called eleven country samples a
#' sample beside its subgroups from one chance sum). A row in a sum relation within its
#' study -- its n equals the sum of two or more smaller rows' within max(2, 2% of n), or
#' it is in such a sum -- reads as possibly a sample beside its subgroups, the
#' chance-sum alternative stated; a row sharing its n with another as possibly the same
#' participants; any other row as possibly a distinct sample, which keeps its row and
#' needs a study level in the model. Every message names both remedies. Without a
#' complete set of n the generic advice is given, with the study-level alternative. A
#' cohort identifier is what settles it (V58).
#'
#' @param study_id character vector (or NULL) of per-row study IDs
#' @param opts flag options list (uses enable_cross_row)
#' @param info_used character vector of method names for traceability (optional)
#' @param n_sample per-row sample sizes (optional), read to tell the cases apart
#' @param group_label NULL, or the key the pool's label is read from (the user's
#'   flag_group key where `group_key` also folds the estimation scope, format_adjusted =
#'   "long"); NULL = `group_key`
#' @param row_num NULL, or the row number cited for each row (its row_id): in the long
#'   layout a row is a scope of a comparison, and its position is not the input row the
#'   other messages cite (audit 2026-11-02b, F-06); NULL = the position
#' @return list of character vectors (one per row)
#' @noRd
.flag_cross_row_duplicates <- function(study_id, opts, info_used = NULL,
                                       group_key = NULL, n_sample = NULL,
                                       group_label = NULL, row_num = NULL) {
  n <- length(study_id)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)

  if (!isTRUE(opts$enable_cross_row)) return(flags)
  if (is.null(study_id) || n == 0)    return(flags)

  sid   <- as.character(study_id)
  valid <- !is.na(sid) & nzchar(sid)
  if (sum(valid) < 2) return(flags)

  # Scope duplication WITHIN group: a repeated study_id counts as a duplicate only
  # when the rows also share the same group. Multivariate / multi-outcome data
  # legitimately repeats a study_id across outcome groups, so keying on study_id
  # alone would flag it wholesale; keying on (group, study_id) does not. A NULL
  # group_key collapses to a single group -> the previous whole-dataset behaviour.
  grp <- if (is.null(group_key)) rep("__all__", n) else as.character(group_key)
  # the label is the user's group, not the estimation scope folded into the pool key
  # under format_adjusted = "long" ("within group 'crude'", audit 2026-11-02b F-15)
  grp_lab <- if (is.null(group_label) || length(group_label) != n) grp else as.character(group_label)
  multi_grp <- length(unique(grp_lab[valid])) > 1L
  dup_key <- paste(grp, sid, sep = "\r")

  tab      <- table(dup_key[valid])
  dup_keys <- names(tab[tab >= 2])
  if (length(dup_keys) == 0) return(flags)

  nn <- if (is.null(n_sample) || length(n_sample) != n) rep(NA_real_, n) else
    suppressWarnings(as.numeric(n_sample))
  fmt_n <- function(v) format(v, scientific = FALSE, trim = TRUE)
  # no method suffix, the duplicate is a row-level fact
  for (dk in dup_keys) {
    rows   <- which(dup_key == dk & valid)
    dup_id <- .group_label(sid[rows[1]])   # see .row_ref(): "; " in a study_id
    grp_txt <- if (multi_grp) paste0(" within group '", .group_label(grp_lab[rows[1]]), "'") else ""
    rn <- nn[rows]
    known_n <- all(is.finite(rn) & rn > 0)
    # The advice is per ROW, and conditional, because a study_id is not a sample id: in
    # a paper with many country samples some sizes add up by chance (on the COLIVE sheet
    # 548 ~ 289 + 263 within 2%, which is why V58 keys on cohort_id instead). A row
    # equal to the sum of >= 2 smaller rows of the group, within max(2, 2% of n) as in
    # V58, and the rows in that sum, read as a sample beside its subgroups; a row
    # sharing its n with another as possibly the same participants; any other row as
    # possibly a distinct sample. Groups of 3 to 13 rows are searched for sums.
    in_sum <- rep(NA_character_, length(rows))
    if (known_n && length(rows) >= 3 && length(rows) <= 13) {
      for (j in order(-rn)) {
        o <- which(rn < rn[j])
        if (length(o) < 2) next
        bits <- as.integer(2^(seq_along(o) - 1))
        for (mask in seq_len(2^length(o) - 1)) {
          s <- o[bitwAnd(as.integer(mask), bits) > 0]
          if (length(s) >= 2 && abs(sum(rn[s]) - rn[j]) <= max(2, 0.02 * rn[j])) {
            txt <- paste0(fmt_n(rn[j]), " = ", paste(fmt_n(rn[s]), collapse = " + "))
            for (p in c(j, s)) if (is.na(in_sum[p])) in_sum[p] <- txt
            break
          }
        }
      }
    }
    for (pos in seq_along(rows)) {
      i <- rows[pos]
      others <- setdiff(rows, i)
      advice <- if (!known_n) {
        paste0("verify these are independent observations. ",
               "Use aggregate_df() if rows should be pooled, ",
               "or drop one row if they describe the same trial. Distinct samples of one ",
               "paper instead keep their rows, with a study level in the model.")
      } else if (!is.na(in_sum[pos])) {
        paste0("its sample size is part of a sum within this study (", in_sum[pos], "), as ",
               "for a sample and its subgroups: if that is what these rows are, keep the ",
               "whole sample or its subgroups, not both, since pooling both counts the same ",
               "participants twice. If they are distinct samples whose sizes add up by ",
               "chance, keep them and model a study level.")
      } else if (sum(rn == rn[pos]) > 1L) {
        paste0("its sample size (", fmt_n(rn[pos]), ") is that of another row of this ",
               "study: if they are the same participants (another occasion, version, ",
               "informant or outcome, or a shared control arm), keep one, combine them with ",
               "aggregate_df(), or split a shared arm with pool_arms(). If they are distinct ",
               "samples, keep them and model a study level.")
      } else {
        paste0("its sample size (", fmt_n(rn[pos]), ") is neither shared with nor the sum ",
               "of the other rows' (", paste(fmt_n(rn[-pos]), collapse = ", "), "): if ",
               "these are distinct samples of one paper, keep them and model a study level ",
               "(for example metafor::rma.mv with a study random effect and cluster-robust ",
               "CR2 inference) rather than aggregating or dropping them. If they share ",
               "participants, use aggregate_df() or pool_arms(), or keep one.")
      }
      flags[[i]] <- c(flags[[i]],
        paste0("[INFO] Duplicate study_id '", dup_id, "'", grp_txt,
               ": row shares study_id with ",
               paste(.row_ref(others, sid, row_num), collapse = ", "),
               " - ", advice))
    }
  }
  flags
}


#########

#' Check if SE is plausible given the total sample size
#'
#' For standardized metrics the SE has a known relationship with sample size,
#' which catches variance or SD entered as SE and model-mismatch errors
#' (per-unit-slope HR pooled with binary HRs). F1: SE below m / sqrt(N), with m
#' measure-specific. F2: SE above a measure-aware ceiling. F3 (loghr only): SE
#' below sqrt(1/n_exp + 1/n_nexp), the minimum of sqrt(1/d_exp + 1/d_nexp) at
#' d = n events. F4 (logor and loghr): SE below a margin times the smallest SE a
#' two-group comparison allows given its events (see below). Neither F3 nor F4
#' applies to logrr or logirr: Var(logRR) = 1/a - 1/n1 + 1/c - 1/n2 approaches 0
#' as the events approach the arm sizes, and a recurrent-event IRR has more events
#' than participants. The log OR has no such limit: Var(logOR) =
#' 1/a + 1/b + 1/c + 1/d, so its SE is at least 2 sqrt(1/n_exp + 1/n_nexp)
#' (reached at a = b = n_exp/2, c = d = n_nexp/2), 4/sqrt(N) with the total alone,
#' 2/sqrt(E) with E events in all (1/a + 1/c >= 4/E) and 2/sqrt(N - E) with the
#' non-events. The log HR has SE ~ sqrt(1/E1 + 1/E2) >= 2/sqrt(E) >= 2/sqrt(N).
#' F5 (d and g entered by the user, crude scope): SE below a margin times
#' J(N - 2) sqrt(1/n_exp + 1/n_nexp), the smallest SE of a d or g of two independent
#' groups under every variance convention (the J^2 one of Borenstein is the smallest:
#' J sqrt(1/n1 + 1/n2 + d^2/2N)), or 2 J(N - 2)/sqrt(N) with N alone (balanced arms
#' minimise it). Only rows entered by the user are read: the package's own routes
#' build an SE that never falls below it, except the ANCOVA (x sqrt(1 - R^2)) and
#' pre/post ones (x sqrt(2 (1 - r)) at equal SDs), where that is legitimate.
#' Skipped for unstandardized measures (md, nnt, rd, alpha, icc, prop).
#'
#' @param es numeric vector of effect sizes
#' @param se numeric vector of standard errors
#' @param measure character, the effect size measure
#' @param n_total numeric vector of total sample sizes
#' @param info_used character vector of method names (optional, for traceability)
#' @param n_exp numeric vector of exposed-arm sample sizes (optional; required for F3)
#' @param n_nexp numeric vector of non-exposed-arm sample sizes (optional; required for F3)
#' @param n_events numeric vector of the total number of events, n_cases or
#'   n_cases_exp + n_cases_nexp (optional; F4)
#' @param zero_cell logical vector, TRUE where the row's 2x2 table has an empty cell
#'   (optional; F4 skips such rows, whose SE is on continuity-corrected counts)
#' @param binary_origin logical vector, TRUE where the log OR / log HR comes from binary
#'   data or a binary user entry (optional; F4 reads only those rows, NULL = all)
#' @param opts list of flag options (F4's switch, margin and minima)
#' @param within_lead numeric vector (dw / gw), the leading term of the variance of the
#'   standardizer the row's pre/post means route used, as a multiple of 1/n (1 for the
#'   change SD; NA where the route is another one); F2's ceiling never falls below it
#' @param two_lead numeric vector (d / g), the same for the two-group pre/post means
#'   routes: the leading term of their variance as a multiple of 1/n_exp + 1/n_nexp
#'   (NA on other routes); F2's ceiling never falls below it
#' @param r_floor numeric vector (d / g), the pre-post correlation of a row whose route
#'   builds its SE with it (two-group pre/post, mean-change and paired routes; NA
#'   elsewhere): F1's floor is scaled by sqrt(2 (1 - r)) there, as for dw / gw
#' @param two_group_user logical vector (d / g), TRUE where the row is a d or g the user
#'   entered in the crude scope (F5 reads only those rows; NULL = none)
#' @return list of character vectors (one per row)
#' @noRd
.flag_se_sample_size <- function(es, se, measure, n_total, info_used = NULL,
                                  n_exp = NULL, n_nexp = NULL, cov_outcome_r = NULL,
                                  r_pre_post = NULL, n_events = NULL, zero_cell = NULL,
                                  binary_origin = NULL, opts = NULL, within_lead = NULL,
                                  two_lead = NULL, r_floor = NULL, two_group_user = NULL) {
  n <- length(es)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  if (is.null(opts)) opts <- .default_flag_options()

  # Only apply to standardized metrics where SE scales predictably with N.
  #
  # "rp" and "zp" belong here for the same reason "r" and "z" do: SE(rp) is
  # (1 - rp^2)/sqrt(n - q - 3) and SE(zp) is 1/sqrt(n - q - 3), both as predictable
  # in N as their zero-covariate counterparts. Omitting them makes the whole F family
  # return early on a partial correlation, so F1 and F2 never run on those rows at
  # all. At the fall-through defaults the switches below would otherwise give them
  # (floor 0.1/sqrt(N), ceiling max(2, 8/sqrt(N))):
  #   * F2 misses an SD-entered-as-SE error outright, since an SE of 0.85-0.97 is
  #     caught for "r" (ceiling 0.6) and passes for "rp" (ceiling 2.0);
  #   * F1's flat floor does not shrink with (1 - rp^2), so at N = 200, q = 2 and
  #     rp = 0.95 the floor (0.00707) sits above the true SE (0.00696), and would
  #     false-fire on a valid row if the family ran.
  # Giving rp and zp the r/z treatment rather than the ratio default avoids both.
  standardized <- c("d", "g", "dw", "gw", "r", "z", "rp", "zp",
                    "logor", "logrr", "loghr", "logirr")
  if (!measure %in% standardized) return(flags)

  # loghr only. The floor sqrt(1/n_exp + 1/n_nexp) is a bound on EVENT counts, valid
  # where each participant contributes at most one event; in a recurrent-event IRR
  # design the events exceed the participants and a correct SE sits below it
  # (AUDIT-2026-09-07). The log RR is kept out because its SE does approach 0 as the
  # events approach the arm sizes. The log OR is not: its floor is twice this one and
  # F4 applies it (an earlier comment here gave the log RR's argument for both).
  ratio_event_measures <- c("loghr")

  for (i in seq_len(n)) {
    if (is.na(se[i]) || !is.finite(se[i]) || se[i] <= 0) next
    msuf <- if (!is.null(info_used)) .method_suffix(info_used[i]) else ""

    # F5 (metaDETECT bench, 2026-11-03): the SE of a d or g the user entered against the
    # smallest SE two independent groups allow (derivation in the header). [UNUSUAL]
    # below se_two_group_floor_margin times the floor, [INFO] below
    # se_two_group_floor_info times it. Each message gives the correlation an ANCOVA
    # needs to reach that SE, sqrt(1 - ratio^2), and the pre-post correlation change
    # scores need at equal SDs, 1 - ratio^2 / 2: both are lower bounds, the d^2 term
    # of the variance only raises them. The ratio is read on the SE as summary() holds
    # it; rounding the printed bounds to 2 decimals cannot move a correct row below
    # 0.8 of the floor until N passes about 24000. F1, whose floor is a quarter of this
    # one, is not repeated on a row F5 read.
    f5_hit <- FALSE
    if (isTRUE(opts$se_two_group_floor) && measure %in% c("d", "g") &&
        length(two_group_user) >= i && isTRUE(two_group_user[i])) {
      val5 <- function(v) if (length(v) >= i && is.finite(v[i]) && v[i] > 0) v[i] else NA_real_
      n15 <- val5(n_exp); n25 <- val5(n_nexp); nt5 <- val5(n_total)
      arms5 <- !is.na(n15) && !is.na(n25) && n15 >= 2 && n25 >= 2
      N5 <- if (arms5) n15 + n25 else nt5
      if (!is.na(N5) && N5 >= 4) {
        J5 <- exp(lgamma((N5 - 2) / 2) - log(sqrt((N5 - 2) / 2)) - lgamma((N5 - 3) / 2))
        floor5 <- J5 * (if (arms5) sqrt(1 / n15 + 1 / n25) else 2 / sqrt(N5))
        ratio5 <- se[i] / floor5
        fmt5 <- function(v) formatC(v, digits = 3, format = "fg", flag = "#")
        fmtn5 <- function(v) format(v, scientific = FALSE, trim = TRUE)
        cor5 <- function(v) if (v > 0.99) "above 0.99" else sprintf("%.2f or more", v)
        basis5 <- if (arms5) sprintf("n_exp = %s, n_nexp = %s", fmtn5(n15), fmtn5(n25)) else
          sprintf("N = %s", fmtn5(N5))
        head5 <- sprintf("SE = %s, floor = %s for %s (ratio %.2f)",
                         fmt5(se[i]), fmt5(floor5), basis5, ratio5)
        R5 <- cor5(sqrt(max(0, 1 - ratio5^2))); r5 <- cor5(1 - ratio5^2 / 2)
        if (ratio5 < opts$se_two_group_floor_margin) {
          flags[[i]] <- c(flags[[i]], sprintf(paste0(
            "[UNUSUAL] SE below the minimum for two independent groups: %s. Only an ",
            "adjusted analysis (a covariate correlated %s with the outcome), change scores ",
            "(a pre-post correlation of about %s) or a crossover analysis gives an SE this ",
            "small: check the interval and the group sizes%s"), head5, R5, r5, msuf))
          f5_hit <- TRUE
        } else if (ratio5 < opts$se_two_group_floor_info) {
          flags[[i]] <- c(flags[[i]], sprintf(paste0(
            "[INFO] SE close to the minimum for two independent groups: %s. Possible after ",
            "adjustment for a covariate correlated %s with the outcome, on change scores ",
            "with a pre-post correlation of about %s, or in a crossover trial, otherwise ",
            "check the interval and the group sizes%s"), head5, R5, r5, msuf))
          f5_hit <- TRUE
        }
      }
    }

    # F1 / F2 require a usable n_total
    if (!is.na(n_total[i]) && is.finite(n_total[i]) && n_total[i] >= 4) {
      sqrt_n <- sqrt(n_total[i])

      # F1: implausibly small SE (floors: 0.5/sqrt(N) d/g, 0.3/sqrt(N) r/z, 0.1 ratios)
      se_floor_mult <- switch(measure,
        "d" = , "g" = , "dw" = , "gw" = 0.5,
        "r" = , "z" = , "rp" = , "zp" = 0.3,
        0.1  # logOR, logRR, logHR, logIRR: conservative (event-rate dependent)
      )
      se_floor <- se_floor_mult / sqrt_n
      # r/rp: true SE ~ (1 - r^2)/sqrt(n - 1), scale the floor by (1 - r^2). The
      # partial correlation is on the same bounded scale and its true SE is
      # (1 - rp^2)/sqrt(n - q - 3), i.e. slightly LARGER than r's for the same
      # value, so this floor is conservative for it. z/zp are on the unbounded
      # Fisher scale and get no such scaling.
      if (measure %in% c("r", "rp") && !is.na(es[i]) && is.finite(es[i]) && abs(es[i]) <= 1) {
        se_floor <- se_floor * (1 - es[i]^2)
      }
      # ANCOVA-adjusted rows: Cooper eq. 12.26 multiplies the sampling variance by
      # (1 - R^2), so every adjusted SE sits sqrt(1 - R^2) below its crude twin and the
      # floor has to shrink with it -- a flat floor fired on CORRECT adjusted d/g rows
      # from cov_outcome_r = 0.97 and on z from 0.955 (AUDIT-2026-09-07 minor).
      if (!is.null(cov_outcome_r) && length(cov_outcome_r) >= i &&
          !is.na(cov_outcome_r[i]) && is.finite(cov_outcome_r[i]) &&
          abs(cov_outcome_r[i]) < 1 &&
          !is.null(info_used) && !is.na(info_used[i]) && grepl("ancova|_adj", info_used[i])) {
        se_floor <- se_floor * sqrt(1 - cov_outcome_r[i]^2)
      }
      # dw / gw: the SE of a within-group SMD carries sqrt(2 (1 - r)) (Morris & DeShon
      # 2002), so with a high pre-post correlation a correct SE falls below the two-group
      # floor: 21-72% of correct rows were flagged at r >= 0.85 (proposal P6).
      if (measure %in% c("dw", "gw") && !is.null(r_pre_post) && length(r_pre_post) >= i &&
          !is.na(r_pre_post[i]) && is.finite(r_pre_post[i]) && abs(r_pre_post[i]) < 1) {
        se_floor <- se_floor * min(1, sqrt(2 * (1 - r_pre_post[i])))
      }
      # d / g from two groups' pre/post means, mean changes or paired statistics: the
      # variance of that SMD has the same sqrt(2 (1 - r)) factor at equal SDs
      # (2 (1 - r) (1/n1 + 1/n2) + d^2 / 2N), and a correct SE fell below the fixed
      # floor once r passed about 0.97 (audit 2026-11-02b, F-03; P6 had scaled the floor
      # for dw / gw only). r_floor is the correlation of the row on those routes only.
      if (measure %in% c("d", "g") && !is.null(r_floor) && length(r_floor) >= i &&
          !is.na(r_floor[i]) && is.finite(r_floor[i]) && abs(r_floor[i]) < 1) {
        se_floor <- se_floor * min(1, sqrt(2 * (1 - r_floor[i])))
      }
      if (!f5_hit && se[i] < se_floor) {
        flags[[i]] <- c(flags[[i]],
          sprintf("[UNUSUAL] Implausibly small SE for N=%d: SE=%.4f (floor ~%.4f)",
                  as.integer(n_total[i]), se[i], se_floor))
      }

      # F2: implausibly large SE
      # ceiling: tight for d/g and r/z, permissive for event-rate dependent ratios
      se_ceiling <- switch(measure,
        # floored at 0.6, not 1.0: SE = 1 is the SD-entered-as-SE signature this
        # ceiling was rewritten to catch, and max(1, .) could never fire on it. With
        # both arm sizes the achievable SE sqrt(1/n1 + 1/n2 + es^2/(2N)) is known, and
        # 2.5x it is the ceiling: at 20/20 and d = 0.5 that is 0.80, so the SE of 1.0
        # an SD-as-SE gives there (9.9x too little weight) is caught where the flat
        # 8/sqrt(40) = 1.26 could not be (AUDIT-2026-09-07)
        "d" = , "g" = , "dw" = , "gw" = {
          n1 <- if (!is.null(n_exp) && length(n_exp) >= i) n_exp[i] else NA_real_
          n2 <- if (!is.null(n_nexp) && length(n_nexp) >= i) n_nexp[i] else NA_real_
          # continuous-family and user rows only: a d derived from a 2x2 (Cox transform
          # of the log OR) has its own variance, which exceeds the LS2 form under
          # unbalanced margins, and would be flagged on correct data
          bin_route <- !is.null(info_used) && !is.na(info_used[i]) &&
            grepl("^(2x2|phi|chisq|or|rr|rd|logreg|cases_time)", info_used[i])
          if (measure %in% c("dw", "gw") && !is.na(es[i]) && is.finite(es[i])) {
            # a within-group SMD: the one-sample form of the same bound, with the d^2
            # term. The flat max(0.6, 8/sqrt(N)) it had instead ignores that term, which
            # dominates once the change is several SDs: gw = 12.27 at n = 100 has
            # sqrt(1/n + d^2/(2n)) = 0.873, and its correct SE of 0.875 was reported as
            # implausibly large (ceiling 0.80). n_total is the size of the group here.
            # 1/n is the leading term of the change-SD standardizer (d_z). The default one,
            # the baseline SD (bonett), has (s0^2 + s1^2 - 2 r s0 s1) / s0^2 in its place,
            # above 6.25 once the follow-up SD is about three times the baseline one (a
            # baseline restricted by an inclusion threshold): its correct SE was reported
            # (2026-11-02). On a pre/post means route the leading term of the standardizer
            # the route used replaces 1 when larger; a user entry keeps 1, so an SD
            # entered as its SE is still read against the d_z bound.
            lead <- if (!is.null(within_lead) && length(within_lead) >= i &&
                        is.finite(within_lead[i])) max(1, within_lead[i]) else 1
            2.5 * sqrt(lead / n_total[i] + es[i]^2 / (2 * n_total[i]))
          } else if (!bin_route &&
              !is.na(n1) && !is.na(n2) && is.finite(n1) && is.finite(n2) && n1 > 1 && n2 > 1 &&
              !is.na(es[i]) && is.finite(es[i]) && !measure %in% c("dw", "gw")) {
            # The two-group pre/post means routes standardize by a baseline (bonett) or
            # an average (morris_dav) SD, whose variance has the leading term
            # (sd_chg_exp^2 / n_exp + sd_chg_nexp^2 / n_nexp) / S^2 in place of
            # 1/n1 + 1/n2: it replaces it when larger, as within_lead does for dw / gw
            # (audit 2026-11-02b, F-02: a correct SE was reported once the SD of the
            # change passed 2.5 times the baseline SD).
            lead2 <- if (!is.null(two_lead) && length(two_lead) >= i &&
                         is.finite(two_lead[i])) max(1, two_lead[i]) else 1
            2.5 * sqrt(lead2 * (1 / n1 + 1 / n2) + es[i]^2 / (2 * (n1 + n2)))
          } else if (bin_route) {
            # a d derived from a 2x2 keeps the former flat ceiling: its variance is the
            # tetrachoric / Cox one, legitimately large under unbalanced margins
            max(1.0, 8.0 / sqrt_n)
          } else {
            max(0.6, 8.0 / sqrt_n)
          }
        },
        "r" = , "z" = , "rp" = , "zp" = max(0.6, 4.0 / sqrt_n),
        max(2.0, 8.0 / sqrt_n)  # logor/logrr/loghr/logirr: event-rate dependent
      )
      if (se[i] >= se_ceiling) {
        flags[[i]] <- c(flags[[i]],
          sprintf("[UNUSUAL] Implausibly large SE for N=%d: SE=%.3f (ceiling ~%.2f)%s",
                  as.integer(n_total[i]), se[i], se_ceiling, msuf))
      }
    }

    # F3: theoretical Cox/Wald floor from per-arm sizes (ratio-of-event-rate
    # measures only; requires both n_exp and n_nexp). Skip if F1 already fired
    # on this row to avoid duplicate "small SE" messages.
    if (measure %in% ratio_event_measures &&
        !is.null(n_exp) && !is.null(n_nexp) &&
        !is.na(n_exp[i]) && !is.na(n_nexp[i]) &&
        is.finite(n_exp[i]) && is.finite(n_nexp[i]) &&
        n_exp[i] > 0 && n_nexp[i] > 0 &&
        !any(grepl("Implausibly small SE", flags[[i]]))) {
      se_floor_f3 <- sqrt(1 / n_exp[i] + 1 / n_nexp[i])
      if (se[i] < se_floor_f3) {
        flags[[i]] <- c(flags[[i]],
          sprintf("[UNUSUAL] SE below theoretical minimum given group sizes: SE=%.4f, floor=%.4f (n_exp=%d, n_nexp=%d) - likely per-unit-slope model, wrong N, or wrong SE%s",
                  se[i], se_floor_f3,
                  as.integer(n_exp[i]), as.integer(n_nexp[i]), msuf))
      }
    }

    # F4 (audit of 47 meta-analyses, 2026-10-09): the smallest SE a two-group comparison
    # allows for a log OR or a log HR (derivation in the header). F1's ratio floor,
    # 0.1/sqrt(N), is far below it, and F3 needs both arms and covers loghr only, so a
    # per-unit estimate of a continuous exposure pooled with group contrasts, or an
    # interval that belongs to another estimate, passed both. Only the candidate floors
    # whose inputs are known count, each above a minimum of events or participants (the
    # asymptotic variance means little below), and the largest one binds. A loghr row
    # with both arms and no usable event count is F3's. Not applied after F1 or F3 (one
    # small-SE message per row), nor to a 2x2 table with an empty cell, whose SE is that
    # of +0.5-corrected counts. The margin covers rounded CI bounds, profile-likelihood
    # intervals and adjusted models. The bound is that of two groups compared on a BINARY
    # outcome: a log OR converted from an SMD or a correlation has pi/sqrt(3) times the
    # SMD's SE, below it, and lower still after an ANCOVA adjustment (Shum 2019 in the
    # supplement's example 6 at measure = "or"), so only binary rows are read.
    if (isTRUE(opts$se_event_floor) && measure %in% c("logor", "loghr") &&
        (is.null(binary_origin) || isTRUE(binary_origin[i])) &&
        !any(grepl("Implausibly small SE|SE below theoretical minimum", flags[[i]])) &&
        !(length(zero_cell) >= i && isTRUE(zero_cell[i]))) {
      val4 <- function(v) if (length(v) >= i && is.finite(v[i]) && v[i] > 0) v[i] else NA_real_
      e4 <- val4(n_events); nt4 <- val4(n_total); n14 <- val4(n_exp); n24 <- val4(n_nexp)
      min_e <- opts$se_event_floor_min_events; min_n <- opts$se_event_floor_min_n
      fmt4 <- function(v) format(v, scientific = FALSE, trim = TRUE)
      e_ok <- !is.na(e4) && e4 >= min_e
      arms_ok <- !is.na(n14) && !is.na(n24)
      n_ok <- !is.na(nt4) && nt4 >= min_n
      # candidate floors and the basis each one is printed with
      floor4 <- c(
        events     = if (e_ok) 2 / sqrt(e4) else NA_real_,
        non_events = if (measure == "logor" && !is.na(e4) && !is.na(nt4) && nt4 - e4 >= min_e)
                       2 / sqrt(nt4 - e4) else NA_real_,
        arms       = if (measure == "logor" && arms_ok && n_ok)
                       2 * sqrt(1 / n14 + 1 / n24) else NA_real_,
        n_total    = if (n_ok && (measure == "logor" || (!e_ok && !arms_ok)))
                       (if (measure == "logor") 4 else 2) / sqrt(nt4) else NA_real_)
      basis4 <- c(
        events     = sprintf("%s events", fmt4(e4)),
        non_events = sprintf("%s non-events", fmt4(nt4 - e4)),
        arms       = sprintf("n_exp = %s, n_nexp = %s", fmt4(n14), fmt4(n24)),
        n_total    = sprintf("N = %s", fmt4(nt4)))
      floor4 <- floor4[!is.na(floor4)]
      if (length(floor4) > 0) {
        k4 <- names(floor4)[which.max(floor4)]
        if (se[i] < opts$se_event_floor_margin * floor4[[k4]]) {
          flags[[i]] <- c(flags[[i]], sprintf(paste0(
            "[UNUSUAL] SE below the minimum possible for a two-group comparison: SE = %.3f, ",
            "floor = %.3f (%s). Likely a per-unit (continuous-exposure) estimate pooled with ",
            "group contrasts, a wrong number of events or participants, or an interval that ",
            "does not belong to this estimate%s"),
            se[i], floor4[[k4]], basis4[[k4]], msuf))
        }
      }
    }
  }

  return(flags)
}


#########

#' Rows whose minimum or maximum estimate depends on the pre-post correlation
#'
#' Broad audit of 59f8bb0, hH-03: the mean-change and paired routes standardize by the SD
#' of the change and bring the d back with r, unless the change-SD standardizer
#' (morris_dz) is requested; a within-group d or g reported by the study is converted with
#' r when its type and the standardizer requested differ (a change-score value under
#' another standardizer, a raw-score value under morris_dz). The point-estimate checks
#' (E1, E3, E5) then depend on the correlation assumed, as E2 / E2b do.
#' @param mi,ma the routes of the minimum and maximum estimates
#' @param measure the measure (a raw mean difference does not use r)
#' @param eff_method the standardizer of each row
#' @param pd_type the paired_d_type of each row
#' @param cd_type the cohen_d_change_type of each row (NULL: a d or g of the changes is read on the
#'   route alone)
#' @return logical vector
#' @noRd
.r_est_dependent <- function(mi, ma, measure, eff_method, pd_type, dep_min = NULL,
                             dep_max = NULL, cd_type = NULL) {
  n <- max(length(mi), length(ma))
  if (!n || measure %in% c("md", "mdw")) return(rep(FALSE, n))
  mi <- if (is.null(mi)) rep(NA_character_, n) else as.character(mi)
  ma <- if (is.null(ma)) rep(NA_character_, n) else as.character(ma)
  change <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
              "paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
              "mean_change_sd_single_group", "mean_change_se_single_group",
              "mean_change_ci_single_group", "mean_change_pval_single_group",
              "paired_t_single_group",
              # the t or F that compares the changes of the two groups (.change_t_routes()), and
              # the difference of their mean changes (.md_change_routes())
              .change_t_routes(), .md_change_routes(),
              # the z, U and p-value of a Mann-Whitney test of the changes, read as the t of the
              # changes they give
              .mann_whitney_change_routes())
  pd <- c("paired_d", "paired_g", "paired_d_single_group", "paired_g_single_group")
  dz <- rep_len(eff_method, n) %in% "morris_dz"
  ty <- rep_len(as.character(pd_type), n)
  # a d or g of the changes of two groups follows the rule of a within-group d or g, with its own
  # type column
  cty <- if (is.null(cd_type)) rep(NA_character_, n) else rep_len(as.character(cd_type), n)
  side <- function(r) (r %in% change & !dz) |
    (r %in% pd & !is.na(ty) & ((ty %in% "change_score") != dz)) |
    (r %in% .change_d_routes() & !is.na(cty) & ((cty %in% "change_score") != dz))
  # The dependence read on the route itself where it could be recomputed on the row
  # (dep_min / dep_max, from .r_route_dependent(): TRUE or FALSE, NA where the route gave no
  # estimate from the row's columns, a row of mixed dispersions say), the rule above
  # elsewhere. The route view covers the pre/post means routes too, whose estimate reads r
  # under morris_dz, morris_drm with unequal SDs and morris_dav under g and gw (the df of J),
  # and which the rule above did not list (second round of the broad audit of 59f8bb0, gD-04).
  pick <- function(dep, r) if (is.null(dep)) side(r) else ifelse(is.na(dep), side(r), dep)
  pick(dep_min, mi) | pick(dep_max, ma)
}

#' The function of a route, by the name convert_df() gives the route (its info_used)
#'
#' es_from_<name>, except for the names a table below maps to another function: the p-value of an
#' ANOVA's F is read by es_from_anova_pval() (eF-01 of the verification of 2026-11-23: the p-value
#' note looked for es_from_anova_f_pval and skipped the route). Read by every check that calls a
#' route again (.flag_pval_bound(), .r_route_dependent(), .route_reread()).
#' @return the function, NULL when the name has none
#' @noRd
.route_function <- function(route) {
  alias <- c(anova_f_pval = "es_from_anova_pval")
  route <- as.character(route)
  get0(if (route %in% names(alias)) alias[[route]] else paste0("es_from_", route), mode = "function")
}

#' The routes that read an adjusted analysis (ANCOVA, the adjusted SMD routes, the adjusted user
#' value), and those that read binary data (a 2x2 table or its statistics, an odds, risk or rate
#' ratio, a risk difference, a logistic regression). Read by E10 and E14 (one rule for both).
#' @noRd
.route_adjusted <- function(routes) grepl("adj|ancova", as.character(routes))
.route_binary <- function(routes) grepl("^(2x2|phi|chisq|or|rr|rd|logreg|cases_time)", as.character(routes))
# a value the user entered as one of these measures is of binary origin
.user_type_binary <- function(type) {
  as.character(type) %in% c("or", "logor", "rr", "logrr", "rd", "nnt", "hr", "loghr", "irr", "logirr")
}
# a route whose input is a correlation the study reports (Pearson, Fisher's z, Spearman, a
# point-biserial r, a standardized coefficient with the group as only predictor), and a value the
# user entered as a correlation: read by the minimum difference of E2 / E2b under r and z (Q-R1-1
# of lot 2 of 2.0.2, decided by the maintainer on 2026-12-01)
.route_cor_input <- function(routes) {
  as.character(routes) %in% c("pearson_r", "fisher_z", "spearman_r", "pt_bis_r", "beta_std")
}
.user_type_cor <- function(type) as.character(type) %in% c("r", "z", "rp", "zp")

# A route called again by the checks after the computation (.route_reread(), .r_route_dependent(),
# .flag_pval_bound(), .flag_pool_sd_divergence()) changes no state of the session: it is called as
# the guidance calls one (.guidance_quietly(): the notes quiet, the switches convert_df() sets for
# `measure`, the four environments of the session put back on exit, warnings muffled, an error read
# as NULL). Called plainly, such a call marked the key of a note shown once per session (the
# out-of-range biserial correlation), so the next convert_df() of the session did not show it (the
# state check of test-sweep-mute-rows.R, eB-01 of the verification of 2026-11-23).
.flags_route_call <- function(f, args, measure = NULL) {
  m <- if (length(measure) == 1L && !is.na(measure)) as.character(measure) else NA_character_
  .guidance_quietly(do.call(f, args), measure = m)
}

#' The route a check calls again on a row of mixed dispersions (interface I-H1)
#'
#' A row of mixed dispersions (an SD in one cell, an SE or a CI in another) sits in the frame of an
#' SE or CI route but was computed by the SD route of its family on the SD convert_df() read in each
#' cell (.mixed_dispersion()). Called again on its raw columns, the frame's route finds no
#' dispersion in a cell and gives nothing (dF-02, dF-04 of the verification of 2026-11-25: the
#' magnitude of a mean difference was read in the SD its SE implies, and E14 left the pair
#' uncompared). Such an element is called on the route that computed it, with those SDs in place of
#' the raw columns (.reread_args()). `mixed` NULL (an object of an earlier version, without the
#' record): the route of the frame on the raw columns, as before.
#' @param routes route names (the info_used of each element)
#' @param idx the row of raw_data of each element
#' @param mixed NULL, or attr(<metaConvert>, "mixed_dispersion") (validated by .flag_es_quality())
#' @return list(route, on): the route to call, and TRUE where the SDs of the record are read
#' @noRd
.reread_target <- function(routes, idx, mixed) {
  routes <- as.character(routes)
  on <- rep(FALSE, length(routes))
  if (is.null(mixed) || !length(routes)) return(list(route = routes, on = on))
  for (u in intersect(unique(routes[!is.na(routes)]), names(mixed$computed_by))) {
    if (!u %in% names(mixed$rows)) next
    w <- which(routes %in% u & !is.na(idx))
    hit <- w[mixed$rows[[u]][idx[w]] %in% TRUE]
    if (!length(hit)) next
    routes[hit] <- as.character(mixed$computed_by[[u]])
    on[hit] <- TRUE
  }
  list(route = routes, on = on)
}

#' The arguments of a route called again on some rows of raw_data
#'
#' The columns of raw_data the route takes, on those rows; with `mixed_sd` (the `sd` element of the
#' record of a row of mixed dispersions, I-H1) the SDs convert_df() passed to the route that computed
#' the row replace the raw SD columns where they are known.
#' @param fm the formal names of the route
#' @param rows the rows of raw_data
#' @param mixed_sd NULL, or a data.frame of SD columns aligned with raw_data
#' @param mixed_n NULL, or the sizes the route the element sits under read (.reread_sizes(),
#'   columns n_exp, n_nexp aligned with raw_data: a group completed from n_sample as the SE route
#'   of the row completes it, interfaces I-I1 and I-J1); NULL reads the raw sizes
#' @return a named list of arguments
#' @noRd
.reread_args <- function(fm, raw_data, rows, mixed_sd = NULL, mixed_n = NULL) {
  # (`mixed_n` is built by .reread_sizes() from the route the element sits under: the record of a
  # mixed row keeps one size per row, the first family that gives one, so it is not read here)
  cols <- intersect(fm, colnames(raw_data))
  args <- lapply(cols, function(cl) raw_data[[cl]][rows])
  names(args) <- cols
  for (src in list(mixed_sd, mixed_n)) {
    if (is.null(src)) next
    for (cl in intersect(names(src), fm)) {
      v <- suppressWarnings(as.numeric(src[[cl]][rows]))
      cur <- if (cl %in% names(args)) suppressWarnings(as.numeric(args[[cl]])) else rep(NA_real_, length(rows))
      args[[cl]] <- ifelse(is.na(v), cur, v)
    }
  }
  args
}

#' The group sizes a route called again on a row of mixed dispersions reads
#'
#' The sizes of the route each element sits under (.route_read_sizes(), interface I-J1: an SE route
#' completes a group from n_sample, a CI or SD route completes none), on the rows of raw_data of
#' the elements, NA elsewhere. The record of mixed dispersions (attr(, "mixed_dispersion")$n) keeps
#' one size per row, the first family that gives one, and two families of one row can read
#' different sizes: endpoint means with an SD and an SE (the SE route completes n_exp from n_sample)
#' beside mean changes with an SD and a CI (the CI route received no n_exp and gave no estimate).
#' Read with the record, the change route called again borrowed the endpoint route's n_exp and gave
#' a d the route had not given (the handoff of R2 of the seventh round of the broad audit).
#' @param routes the route each element sits under (its info_used)
#' @param raw_data,idx the raw data and the row of raw_data of each element
#' @return data.frame(n_exp, n_nexp) with nrow(raw_data) rows
#' @noRd
.reread_sizes <- function(routes, raw_data, idx) {
  col <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(raw_data[[nm]][idx])) else rep(NA_real_, length(idx))
  sz <- .route_read_sizes(routes, col("n_exp"), col("n_nexp"), col("n_sample"))
  out <- data.frame(n_exp = rep(NA_real_, nrow(raw_data)), n_nexp = rep(NA_real_, nrow(raw_data)))
  ok <- !is.na(idx)
  out$n_exp[idx[ok]] <- sz$n_exp[ok]
  out$n_nexp[idx[ok]] <- sz$n_nexp[ok]
  out
}

#' A route called again on the rows' columns with some of its arguments set otherwise
#'
#' The route of each element of `routes` (.route_function()) is called once per route on the rows
#' of raw_data that name it, with the row's columns and the arguments in `override` (one value, or
#' one per element of `routes`), as convert_df() calls it. A mean-change or paired route refuses a
#' baseline standardizer: it is then given "cooper", as convert_df() gives it. Read by E14 (the
#' change route under morris_dz brought to the SD of the scores, eD-01 and eD-02 of the
#' verification of 2026-11-23) and by the magnitude of a mean difference (the SD the route reads
#' under the default standardizer, pooled over the groups, eF-03, eF-04, eG-02). A row of mixed
#' dispersions is called on the route that computed it, with the SDs convert_df() passed to it
#' (`mixed`, interface I-H1, dF-02, dF-04). Nothing is stored.
#' @param routes route names, one per element
#' @param idx the row of raw_data of each element
#' @param override named list of arguments
#' @param measure NULL, or the measure whose value is returned too
#' @param mixed NULL, or attr(<metaConvert>, "mixed_dispersion")
#' @param exp TRUE to return a log ratio on the natural scale, as summary() shows it
#' @return list(d, d_se, value, se, lo, up): numeric vectors, one value per element, NA where the
#'   route gives none (`se`, `lo`, `up` the standard error and interval of `value`)
#' @noRd
.route_reread <- function(routes, raw_data, idx, override, measure = NULL, mixed = NULL, exp = FALSE) {
  n <- length(routes)
  out <- list(d = rep(NA_real_, n), d_se = rep(NA_real_, n), value = rep(NA_real_, n),
              se = rep(NA_real_, n), lo = rep(NA_real_, n), up = rep(NA_real_, n))
  if (!n || is.null(raw_data)) return(out)
  tg <- .reread_target(routes, idx, mixed)
  key <- paste(tg$route, tg$on)
  for (u in unique(key[!is.na(tg$route)])) {
    w <- which(key == u & !is.na(tg$route) & !is.na(idx))
    if (!length(w)) next
    f <- .route_function(tg$route[w[1]])
    if (is.null(f)) next
    fm <- names(formals(f))
    args <- .reread_args(fm, raw_data, idx[w], if (tg$on[w[1]]) mixed$sd else NULL,
                         if (tg$on[w[1]]) .reread_sizes(routes[w], raw_data, idx[w]) else NULL)
    for (nm in intersect(names(override), fm)) {
      v <- override[[nm]]
      args[[nm]] <- if (length(v) == n) v[w] else rep_len(v, length(w))
    }
    call1 <- function(a) .flags_route_call(f, a, measure)
    e <- call1(args)
    if (is.null(e) && "pre_post_to_smd" %in% names(args)) {
      args$pre_post_to_smd[args$pre_post_to_smd %in% c("bonett", "morris_dav")] <- "cooper"
      e <- call1(args)
    }
    if (!is.data.frame(e) || nrow(e) != length(w)) next
    if ("d" %in% names(e)) out$d[w] <- suppressWarnings(as.numeric(as.character(e$d)))
    if ("d_se" %in% names(e)) out$d_se[w] <- suppressWarnings(as.numeric(as.character(e$d_se)))
    if (!is.null(measure)) {
      ex <- .extract_es(e, measure, exp = isTRUE(exp))
      num <- function(v) suppressWarnings(as.numeric(as.character(v)))
      v <- num(ex$value)
      if (length(v) == length(w)) {
        out$value[w] <- v
        out$se[w] <- num(ex$se_value); out$lo[w] <- num(ex$value_ci_lo); out$up[w] <- num(ex$value_ci_up)
      }
    }
  }
  out
}

#' Whether a route's estimate depends on the pre-post correlation, read on the route
#'
#' The route named by each row's `routes` (its `info_used`) is called again on the row's
#' columns with the method the row used, at its correlation and at another one, and its
#' estimate of `measure` compared (second round of the broad audit of 59f8bb0, gD-04: the
#' r-sensitivity note of E1, E3 and E5 read a list of routes and left out the pre/post means
#' routes). A route without an `r_pre_post_exp` argument does not depend on it.
#' @param what "estimate" (the estimate of `measure`), or "any": the estimate or its standard
#'   error (the note of the row's own correlation, fE-01 of the verification of 2026-11-22: a
#'   raw mean difference does not read r for its estimate, its standard error may)
#' @param mixed NULL, or attr(<metaConvert>, "mixed_dispersion"): a row of mixed dispersions is
#'   read on the route that computed it, with the SDs convert_df() passed to it (I-H1)
#' @return logical vector, NA where the route gives no estimate from the row's columns (the
#'   caller then reads its rule)
#' @noRd
.r_route_dependent <- function(routes, raw_data, idx, measure, eff_method, pool_sd,
                               what = "estimate", mixed = NULL) {
  n <- length(routes)
  out <- rep(NA, n)
  any_part <- identical(what, "any")
  if (!n || is.null(raw_data) || (!any_part && measure %in% c("md", "mdw"))) return(out)
  tg <- .reread_target(routes, idx, mixed)
  key <- paste(tg$route, tg$on)
  for (u in unique(key[!is.na(tg$route)])) {
    w <- which(key == u & !is.na(tg$route) & !is.na(idx))
    if (!length(w)) next
    f <- .route_function(tg$route[w[1]])
    fm <- if (is.null(f)) character(0) else names(formals(f))
    if (!"r_pre_post_exp" %in% fm) { out[w] <- FALSE; next }
    args <- .reread_args(fm, raw_data, idx[w], if (tg$on[w[1]]) mixed$sd else NULL,
                         if (tg$on[w[1]]) .reread_sizes(as.character(routes)[w], raw_data, idx[w]) else NULL)
    if ("pre_post_to_smd" %in% fm) args$pre_post_to_smd <- rep_len(eff_method, n)[w]
    if ("pool_sd" %in% fm) args$pool_sd <- isTRUE(pool_sd)
    est <- function(a, part = "value") {
      e <- .flags_route_call(f, a, measure)
      # the mean-change and paired routes take no baseline standardizer: convert_df() gives
      # them "cooper" where the row asks for "bonett" or "morris_dav" (read so here for the
      # note of the row's own correlation only, fE-01)
      if (is.null(e) && any_part && "pre_post_to_smd" %in% names(a)) {
        a$pre_post_to_smd[a$pre_post_to_smd %in% c("bonett", "morris_dav")] <- "cooper"
        e <- .flags_route_call(f, a, measure)
      }
      if (!is.data.frame(e) || nrow(e) != length(w)) return(rep(NA_real_, length(w)))
      v <- suppressWarnings(as.numeric(.extract_es(e, measure, exp = FALSE)[[part]]))
      if (length(v) != length(w)) rep(NA_real_, length(w)) else v
    }
    a1 <- args
    for (rc in intersect(c("r_pre_post_exp", "r_pre_post_nexp"), names(a1))) {
      r0 <- suppressWarnings(as.numeric(a1[[rc]]))
      a1[[rc]] <- ifelse(is.finite(r0) & r0 > 0, r0 - 0.3, ifelse(is.finite(r0), r0 + 0.3, r0))
    }
    moved <- function(part) {
      v0 <- est(args, part); v1 <- est(a1, part)
      ifelse(is.finite(v0) & is.finite(v1), abs(v1 - v0) > 1e-9 * pmax(1, abs(v0)), NA)
    }
    out[w] <- if (any_part) {
      mv <- moved("value"); ms <- moved("se_value")
      ifelse(mv %in% TRUE | ms %in% TRUE, TRUE, ifelse(is.na(mv), NA, ms))
    } else moved("value")
  }
  out
}

#' The p-value columns a route reads
#'
#' The formals of the route's function (.route_function()) that name a p-value, without the
#' direction flags, among `cols`. Read by .flag_pval_bound() and .rows_pval_bound().
#' @param u a route (info_used)
#' @param cols the columns of the data
#' @noRd
.route_pval_cols <- function(u, cols) {
  f <- .route_function(u)
  if (is.null(f)) return(character(0))
  fm <- names(formals(f))
  intersect(fm[grepl("pval", fm, fixed = TRUE) & !startsWith(fm, "reverse_")], cols)
}

#' The routes of each row that read a p-value printed as a bound
#'
#' Read by .e14_rows(), which leaves them out of the pairs (2.0.3): the routes of `rows14` whose
#' p-value columns (.route_pval_cols()) hold a value .pval_is_bound() reads as a bound.
#' @param rows the routes of each row (a list of NULL or list(routes, ...))
#' @param raw_data,idx the input data and the row of raw_data for each element of `rows`
#' @return a list of character vectors, one per row
#' @noRd
.rows_pval_bound <- function(rows, raw_data, idx) {
  cache <- list()
  lapply(seq_along(rows), function(i) {
    rr <- rows[[i]]
    if (is.null(rr) || is.na(idx[i])) return(character(0))
    us <- unique(as.character(rr$routes))
    us <- us[grepl("pval", us, fixed = TRUE)]
    res <- character(0)
    for (u in us) {
      if (is.null(cache[[u]])) cache[[u]] <<- .route_pval_cols(u, colnames(raw_data))
      pc <- cache[[u]]
      if (!length(pc)) next
      p <- vapply(pc, function(cl) suppressWarnings(as.numeric(as.character(raw_data[[cl]][idx[i]]))), numeric(1))
      if (any(.pval_is_bound(p) %in% TRUE)) res <- c(res, u)
    }
    res
  })
}

#' The printed values the mean difference of each route of a row is made of
#'
#' Read by .e14_rows() to take the rounding of the printed values off the gap of an endpoint and a
#' change mean difference (2.0.3, the false alarms of pre/post rows, condition a of the
#' maintainer's answer 1 of 2026-12-07). The mean difference a route returned is matched, among the
#' columns its function reads (.route_function()), with the first combination of printed values it
#' equals in magnitude: the difference column `md`, `md_change`, the two mean changes, the changes of
#' the pre/post means, the two endpoint means, the two plotted means, the ANCOVA columns, a value
#' the user entered. Reading the route's output, not a copy of its arithmetic: a route whose mean
#' difference matches none has no terms, and its pair is read without a rounding pad.
#' @param rows the routes of each row (a list of NULL or list(routes, md, ...))
#' @param raw_data,idx the input data and the row of raw_data for each element of `rows`
#' @return a list by row: NULL, or list(terms = a named list by route of named coefficient vectors
#'   (column -> +1 or -1, the sign the route returned the difference with), pads = the half unit of
#'   the last printed decimal of each column, .print_pad())
#' @noRd
.md_print_terms <- function(rows, raw_data, idx) {
  combos <- list(
    c(md = 1), c(md_change = 1), c(ancova_md = 1),
    c(mean_change_exp = 1, mean_change_nexp = -1),
    c(mean_exp = 1, mean_pre_exp = -1, mean_nexp = -1, mean_pre_nexp = 1),
    c(mean_exp = 1, mean_nexp = -1),
    c(plot_mean_exp = 1, plot_mean_nexp = -1),
    c(ancova_mean_exp = 1, ancova_mean_nexp = -1),
    c(user_es_crude = 1), c(user_es_adj = 1))
  cols_all <- intersect(unique(unlist(lapply(combos, names))), colnames(raw_data))
  fm_cache <- list()
  lapply(seq_along(rows), function(i) {
    rr <- rows[[i]]
    if (is.null(rr) || is.null(rr$md) || is.na(idx[i]) || !any(is.finite(rr$md))) return(NULL)
    vals <- vapply(cols_all, function(cl) suppressWarnings(as.numeric(as.character(raw_data[[cl]][idx[i]]))),
                   numeric(1))
    terms <- list()
    for (k in which(is.finite(rr$md))) {
      u <- as.character(rr$routes[k])
      if (is.null(fm_cache[[u]])) {
        # a value the user entered is read from its own column (the user routes are not named
        # es_from_<route>)
        f <- if (u %in% c("user_input_crude", "user_input_adj")) NULL else .route_function(u)
        fm_cache[[u]] <<- if (identical(u, "user_input_crude")) "user_es_crude" else
          if (identical(u, "user_input_adj")) "user_es_adj" else if (is.null(f)) character(0) else names(formals(f))
      }
      fm <- fm_cache[[u]]
      for (cb in combos) {
        cn <- names(cb)
        if (!all(cn %in% fm) || !all(cn %in% names(vals)) || !all(is.finite(vals[cn]))) next
        val <- sum(cb * vals[cn])
        m <- rr$md[k]
        if (abs(abs(m) - abs(val)) <= 1e-8 * max(1, abs(m))) {
          terms[[u]] <- cb * (if (val != 0 && m != 0 && sign(m) != sign(val)) -1 else 1)
          break
        }
      }
    }
    if (!length(terms)) return(NULL)
    list(terms = terms, pads = stats::setNames(.print_pad(vals), names(vals)))
  })
}

#' A p-value read by the route of a row that is as often a bound as a value
#'
#' fE-06 of the verification of 2026-11-22 (yes, decided by the maintainer): a p-value of 0.001
#' or below, or at a conventional threshold (.pval_is_bound()), is often a bound printed
#' "p < 0.001" and entered as 0.001. The route reads it as exact, so the standard error it sets
#' is too large, or the effect it gives too close to no effect. An [INFO] on the row whose
#' route reads such a value, the column quoted first; no estimate moves. What the value sets is
#' read on the route, called again on the row's columns with the p-value ten times smaller.
#' @param info_used the route of each row
#' @param raw_data,idx the input data and the row of raw_data for each element of info_used
#' @param measure,eff_method,pool_sd the measure, the standardizer of each row, pool_sd
#' @return list of character vectors (one per row)
#' @noRd
.flag_pval_bound <- function(info_used, raw_data, idx, measure, eff_method, pool_sd) {
  n <- length(info_used)
  out <- vector("list", n)
  for (i in seq_len(n)) out[[i]] <- character(0)
  if (!n || is.null(raw_data)) return(out)
  iu <- as.character(info_used)
  fmt_p <- function(v) format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  for (u in unique(iu[!is.na(iu) & grepl("pval", iu, fixed = TRUE)])) {
    f <- .route_function(u)
    if (is.null(f)) next
    fm <- names(formals(f))
    pcols <- .route_pval_cols(u, colnames(raw_data))
    if (!length(pcols)) next
    for (i in which(iu %in% u & !is.na(idx))) {
      p <- vapply(pcols, function(cl) suppressWarnings(as.numeric(as.character(raw_data[[cl]][idx[i]]))),
                  numeric(1))
      bnd <- pcols[.pval_is_bound(p)]
      if (!length(bnd)) next
      cols <- intersect(fm, colnames(raw_data))
      args <- lapply(cols, function(cl) raw_data[[cl]][idx[i]])
      names(args) <- cols
      if ("pre_post_to_smd" %in% fm) args$pre_post_to_smd <- rep_len(eff_method, n)[i]
      if ("pool_sd" %in% fm) args$pool_sd <- isTRUE(pool_sd)
      a1 <- args
      for (cl in bnd) a1[[cl]] <- p[[cl]] / 10
      ev <- function(a) {
        e <- .flags_route_call(f, a, measure)
        # the mean-change and paired routes take "cooper" where the row asks for a baseline
        # standardizer, as convert_df() gives them
        if (is.null(e) && "pre_post_to_smd" %in% names(a)) {
          a$pre_post_to_smd[a$pre_post_to_smd %in% c("bonett", "morris_dav")] <- "cooper"
          e <- .flags_route_call(f, a, measure)
        }
        if (!is.data.frame(e) || nrow(e) != 1L) return(c(NA_real_, NA_real_))
        x <- .extract_es(e, measure, exp = FALSE)
        c(suppressWarnings(as.numeric(x$value)), suppressWarnings(as.numeric(x$se_value)))
      }
      e0 <- ev(args); e1 <- ev(a1)
      # an NNT is further from no effect as it is SMALLER in absolute value (no effect is an
      # infinite NNT): the effect is read on 1 / NNT (eF-02 of the verification of 2026-11-23: the
      # NNT of a chi-square's p-value went from -4.55 to -3.85 at p / 10, and the note named the
      # standard error only)
      eff <- function(v) if (identical(measure, "nnt")) 1 / v else v
      es_mv <- all(is.finite(c(eff(e0[1]), eff(e1[1])))) &&
        abs(eff(e1[1])) > abs(eff(e0[1])) * (1 + 1e-9) + 1e-12
      se_mv <- all(is.finite(c(e0[2], e1[2]))) && e1[2] < e0[2] * (1 - 1e-9)
      cited <- paste(sprintf("'%s' = %s", bnd, vapply(p[bnd], fmt_p, "")), collapse = " and ")
      p_txt <- fmt_p(p[[bnd[1]]])
      out[[i]] <- paste0(
        "[INFO] ", cited, if (length(bnd) > 1L) " set " else " sets ",
        if (es_mv && se_mv) "the effect size and the standard error of this row" else
          if (es_mv) "the effect size of this row" else
            if (se_mv) "the standard error of this row" else "the estimate of this row as an exact p-value",
        ": if the study printed p < ", p_txt, ", the value is a bound",
        if (es_mv && se_mv) ", the effect size is too close to no effect and the standard error too large" else
          if (es_mv) " and the effect size is too close to no effect" else
            if (se_mv) " and the standard error is too large" else "",
        .method_suffix(u))
    }
  }
  out
}

#' Which routes build their estimate or their standard error with the pre-post correlation
#'
#' The pre/post means routes always (their SE), the mean-change and paired routes unless the
#' row standardizes by the change SD (morris_dz) or the measure is a raw mean difference
#' (`r_free`), a within-group d or g reported by the study unless it is of the change-score type
#' under morris_dz (`pd_r_free`). Read by E10 (the SEs of two routes are not compared where one
#' uses an imputed correlation) and by E14 (two routes of one plan that differ only by the
#' correlation one of them imputes are not compared, fD-02 of the verification of 2026-11-22).
#' @param routes route names
#' @param r_free,pd_r_free logical scalars, for the row
#' @param cd_r_free logical scalar, for the row: a d or g of the changes of two groups is free of r
#'   only when it is of the change-score type and morris_dz is requested (the rule of pd_r_free)
#' @return logical vector, one per route
#' @noRd
.route_uses_r <- function(routes, r_free = FALSE, pd_r_free = FALSE, cd_r_free = FALSE) {
  prepost_means <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
                     "means_sd_pre_post_single_group", "means_se_pre_post_single_group",
                     "means_ci_pre_post_single_group")
  change <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
              "paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
              "mean_change_sd_single_group", "mean_change_se_single_group",
              "mean_change_ci_single_group", "mean_change_pval_single_group",
              "paired_t_single_group",
              # the t or F that compares the changes of the two groups: d_z without any
              # correlation, brought to the raw-score metric with r under "cooper" (and so the
              # difference of the mean changes, read as the t it gives)
              .change_t_routes(), .md_change_routes(),
              # and the z, U and p-value of a Mann-Whitney test of the changes, read as that t
              .mann_whitney_change_routes())
  # A within-group d or g reported by the study is read as the paired t that gives it, so its
  # standard error is built with r like a paired t's, with one difference: a value standardized
  # by an SD of the raw scores is CONVERTED with r when the change-SD metric (morris_dz) is
  # requested, where a paired t needs none (pd_r_free: the value is of the change-score type and
  # morris_dz is requested)
  paired_d <- c("paired_d", "paired_g", "paired_d_single_group", "paired_g_single_group")
  routes <- as.character(routes)
  (routes %in% prepost_means) | (routes %in% change & !isTRUE(r_free)) |
    (routes %in% paired_d & !isTRUE(pd_r_free)) |
    # a d or g of the changes of two groups, by the same rule with its own type (2026-12-01)
    (routes %in% .change_d_routes() & !isTRUE(cd_r_free))
}

#' The routes of a pre-post design (two groups)
#'
#' Read by E14 (an endpoint against a change estimate) and by the same-design rule of E2b.
#' @noRd
.e14_change_routes <- function() {
  c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
    "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
    "paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
    "paired_d", "paired_g",
    # the t or F that compares the changes of the two groups, the difference of their mean changes
    # and a d or g of their changes
    .change_pooled_routes())
}

#' The label of a mean-change route called again with one SD of the change pooled over the two
#' groups, and the route behind such a label
#'
#' The checks of one estimand read the t or F of the changes against that version of a route that
#' standardizes each group by its own SD (yA-01 of the verification of 2026-11-29, lot 2 of
#' 2.0.2). The label names the pair in their messages; .pooled_route() gives the route back to the
#' rules that read a route by its name.
#' @noRd
.pooled_label <- function(rt) paste0(as.character(rt), " with one SD pooled over the two groups")
.is_pooled_label <- function(lab) {
  lab <- as.character(lab)
  !is.na(lab) & endsWith(lab, " with one SD pooled over the two groups")
}
.pooled_route <- function(lab) sub(" with one SD pooled over the two groups$", "", as.character(lab))

# E14 (fD-01 of the verification of 2026-11-22, A, decided by the maintainer): the chance SD of
# the gap between the mean a median route rebuilds (Luo et al. 2018, or "wan" under
# med_to_mean = "wan") and the sample mean (`<route>_<method>`), and between the SD it rebuilds
# (Wan et al. 2014) and the sample SD (`sd_<route>`), in units of sigma / sqrt(n), for normal
# samples, by group size n. Monte Carlo of the package's own estimators (.mean_sd_from_quarts(),
# .mean_sd_from_range(), .mean_sd_from_five(), 40000 samples per n up to 300, 12000 to 1000, 6000
# at 2000), the larger of the quartiles of type 7 (R) and type 6 (SPSS) at each n
# (audit/2026-11-16-audit-large/fix3/M1/02_median_chance_table.R). The asymptotic value for the
# Luo mean of the quartiles is 0.402 (normal quantiles: Var(q_p) = p (1 - p) / f_p^2, and
# Cov(mean, q_p) = sigma^2 / n), which the table reaches; the raw median, whose 0.756 =
# sqrt(pi / 2 - 1) E14 read before, is the limit of no estimator of the three.
.e14_median_chance <- list(
  n = c(5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200, 300, 500, 1000, 2000),
  quarts_luo = c(0.358, 0.311, 0.314, 0.339, 0.339, 0.364, 0.362, 0.396, 0.375, 0.380, 0.385, 0.387, 0.393, 0.394, 0.398, 0.397, 0.400, 0.400, 0.402, 0.407),
  quarts_wan = c(0.367, 0.322, 0.324, 0.345, 0.345, 0.363, 0.366, 0.398, 0.377, 0.382, 0.387, 0.389, 0.395, 0.396, 0.399, 0.399, 0.401, 0.401, 0.404, 0.408),
  range_luo = c(0.228, 0.201, 0.275, 0.328, 0.367, 0.455, 0.464, 0.528, 0.530, 0.566, 0.593, 0.612, 0.637, 0.656, 0.683, 0.693, 0.712, 0.729, 0.735, 0.748),
  range_wan = c(0.234, 0.241, 0.331, 0.403, 0.460, 0.552, 0.639, 0.725, 0.789, 0.914, 1.008, 1.112, 1.267, 1.413, 1.682, 1.906, 2.289, 2.863, 3.866, 5.254),
  five_luo = c(0.178, 0.152, 0.129, 0.132, 0.154, 0.218, 0.214, 0.266, 0.257, 0.277, 0.298, 0.308, 0.326, 0.335, 0.355, 0.361, 0.373, 0.382, 0.392, 0.401),
  five_wan = c(0.138, 0.081, 0.086, 0.125, 0.148, 0.223, 0.244, 0.306, 0.328, 0.392, 0.447, 0.500, 0.582, 0.655, 0.800, 0.914, 1.109, 1.400, 1.912, 2.612),
  sd_quarts = c(0.991, 0.746, 0.848, 0.831, 0.879, 0.954, 0.895, 0.936, 0.901, 0.915, 0.917, 0.918, 0.924, 0.924, 0.924, 0.924, 0.923, 0.928, 0.919, 0.942),
  sd_range = c(0.182, 0.216, 0.272, 0.316, 0.356, 0.410, 0.475, 0.534, 0.583, 0.663, 0.726, 0.793, 0.894, 0.981, 1.141, 1.275, 1.495, 1.816, 2.333, 3.018),
  sd_five = c(0.429, 0.288, 0.325, 0.316, 0.325, 0.373, 0.350, 0.391, 0.380, 0.407, 0.431, 0.456, 0.495, 0.531, 0.607, 0.663, 0.770, 0.927, 1.174, 1.523)
)

#' The chance SD of the mean (c) and of the SD (s) a median route rebuilds, per participant
#'
#' Interpolated in log n in .e14_median_chance (flat outside the table; the largest n of the
#' table when n is not known).
#' @param route "med_quarts", "med_min_max" or "med_min_max_quarts"
#' @param method the mean of the median routes, "luo" (the default) or "wan"
#' @param n group sizes
#' @return list(c, s), in sigma / sqrt(n); NA for another route
#' @noRd
.e14_med_chance <- function(route, method, n) {
  tb <- .e14_median_chance
  kind <- switch(as.character(route), med_quarts = "quarts", med_min_max = "range",
                 med_min_max_quarts = "five", NA_character_)
  n <- suppressWarnings(as.numeric(n))
  if (is.na(kind)) return(list(c = rep(NA_real_, length(n)), s = rep(NA_real_, length(n))))
  meth <- if (identical(as.character(method), "wan")) "wan" else "luo"
  x <- log(ifelse(is.finite(n) & n > 0, n, max(tb$n)))
  at <- function(y) stats::approx(log(tb$n), y, xout = x, rule = 2)$y
  list(c = at(tb[[paste0(kind, "_", meth)]]), s = at(tb[[paste0("sd_", kind)]]))
}

#' The pairs of two estimands of a row, and the pairs of one plan (E14)
#'
#' A route is of the change plan when it reads a pre-post design (.e14_change_routes()), of the
#' median plan when it rebuilds a mean from medians ("med_" routes); the others are endpoint
#' differences of means. A value the user entered is of no known plan, unless a route of the
#' row gives it back within the rounding of its printing (half a unit of its last printed
#' decimal, two decimals at least for an SMD, a correlation and an odds ratio): it then takes
#' the plan of that route (fD-06, A, decided by the maintainer).
#'
#' When the minimum and the maximum of a row are of two plans, E14 compares the pair of two
#' plans whose gap is the largest in units of its chance SD, and the checks of one estimand
#' (E1, E2, E2b, E3) read the pairs of one plan only (fD-02): a route that differs from
#' another route of its own plan is still compared with it. A value the user entered that no
#' route gives back is in none of those pairs: it is read against each route of each plan
#' (`un`), and .flag_internal_consistency() reports it only where the four checks fire against
#' every plan of the row, with the message of its nearest pair (Q-M1-7, "U-none", decided by
#' the maintainer on 2026-11-23), on a row of two plans and on a row split by data type (dA-04). A
#' value a route gives back is represented by that route: it is in none of the pairs of one plan
#' either (dA-03), and the exemptions read by route name read it as that route (`twin`, dA-01).
#' The chance SD of a pair: the SE of
#' a baseline difference for an endpoint against a change, sqrt(1/n_exp + 1/n_nexp) in d units
#' (the SE of the endpoint route under md, or without the group sizes); for a mean against a
#' median route, read on the mean difference of the two routes under every measure (Q-M1-4),
#' that of the gap between the mean the route rebuilds and the sample mean (.e14_med_chance(),
#' fD-01) times the SE of the means route; both added in quadrature for a pair of both kinds (an
#' endpoint d from medians against a change d, where the gap of the SDs the route rebuilds counts
#' too). Under r, z and the log odds ratio a pair of designs is read on the d of its two routes
#' (fD-04), and a route with a d but no estimate of the measure (a z whose biserial correlation is
#' above 1) is read with the others, the minimum and the maximum of the row then read on the d
#' (eD-08 of the verification of 2026-11-23, yes, decided by the maintainer). A means / medians
#' pair one of whose routes gives no mean difference (a d, a g or a t reported beside the
#' quartiles) is read on the d of its routes, with the gap of the SDs the median route rebuilds
#' (eA-07). Under the change-SD standardizer (morris_dz) the change route is brought to the SD of
#' the scores by the route itself, called again under d_rm (`dz_scaled`, built by
#' .flag_es_quality()): a pre/post means route with the correlation it was computed with, whatever
#' the row's own (dD-03), a route of the change group by group, each group with its own (eD-01,
#' eD-02, dD-04); a change route with a group of unknown correlation leaves the pair uncompared
#' (dD-02), a group whose own correlation is outside E12's band is left as it stands (fG-03,
#' Q-M1-6), and the pair is an [UNUSUAL] naming that group when its correlation is above the band
#' (`high` of `dz_scaled`, eD-05). The threshold is
#' estimand_gap_z_small below estimand_gap_small_n participants for an endpoint against a change,
#' estimand_gap_z beyond (fD-07) and for every pair with a median route; the group sizes the
#' chance gap of a median route reads are capped at estimand_gap_med_n_max (eD-06, eD-07, both
#' decided by the maintainer on 2026-11-24). Under split_adjusted = FALSE an adjusted route is no
#' means route of a means / medians pair (eA-02).
#'
#' The checks of one estimand do not compare, on such a row, an adjusted route with a crude one
#' (eA-02), a binary route with a continuous one, nor (`std_split`: the baseline or average-SD
#' standardizer) a pre/post means route with a route of the change, two standardizations of one
#' change (eD-09, eG-03, decided by the maintainer on 2026-11-24). E1 reads no dispersion between
#' median routes alone (eA-08).
#'
#' @param measure the measure
#' @param exp TRUE when the values of a log ratio are on the natural scale
#' @param rows list, one element per row: NULL, or list(routes, v, se, lo, up, d, d_se, md,
#'   md_se, g, r, z, logor), the routes of the row's scope that give an estimate and an SE (or,
#'   under r, z and the log odds ratio, a d and its SE), their estimate, SE and interval on the
#'   reported scale, their d and d_se, md and md_se, g, r, z and log odds ratio (optional), and
#'   n_e, n_n, the group sizes each route read (.route_read_sizes(), interface I-J1; optional,
#'   `n_e` and `n_n` of the row without them)
#' @param mi,ma the routes of the minimum and maximum estimates
#' @param n_e,n_n the group sizes; `n_two` n_exp + n_nexp, else n_sample
#' @param opts flag options
#' @param med_to_mean the mean of the median routes ("luo" or "wan")
#' @param dz_row logical, the row is standardized by the SD of the change
#' @param dz_scaled NULL, or a list by row: NULL, or list(v, d, txt, as_is, high) of vectors named
#'   by route, the change route's estimate and d brought to the SD of the scores, the correlation
#'   used, whether the route is compared as it stands, and the text of a group's own correlation
#'   above E12's band (NA elsewhere)
#' @param user_print NULL, or a list by user route of list(type, value, pad, binary): the type
#'   the value was entered as (the measure for a blank label), the value as entered, half a unit
#'   of its last printed decimal (NA where no route column has its type), whether it is binary
#' @param r_imputed,r_free,pd_r_free logical vectors: the row's pre-post correlation is the
#'   default, and which routes are free of it (.route_uses_r()); two routes of one plan of which
#'   one uses the imputed correlation are not compared
#' @param std_split logical vector, the pre/post means routes of the row are standardized by a
#'   baseline or average SD and its change routes by d_rm
#' @param pooled_chg NULL, or a list by row: NULL, or list(routes, v, se, lo, up, d, d_se), the
#'   mean-change routes of the row called again with one SD of the change pooled over the two
#'   groups (yA-01): each is compared with the t or F of the changes in place of the route
#' @param pool_sd the pool_sd of the run (TRUE: the mean-change routes pool the SD already)
#' @param pval_bnd NULL, or a list by row: the routes of the row that read a p-value printed as a
#'   bound (.pval_is_bound()), left out of the pairs as a route of a rank test is
#' @param se_base,df_base NULL, or numeric vectors: the SE of the difference of the two baseline
#'   means, sqrt(s0e^2 / n_exp + s0n^2 / n_nexp), and its Welch degrees of freedom. An endpoint and a
#'   change route that both give a mean difference are compared on it, against that SE, the gap
#'   read as a Welch t brought to its normal equivalent before the thresholds (2.0.3, eB3)
#' @param md_terms NULL, or the result of .md_print_terms(): the printed values each route's mean
#'   difference is made of, whose rounding is taken off the gap of such a pair (condition a of the
#'   maintainer's answer 1 of 2026-12-07)
#' @return list of vectors of length n: `on` (TRUE: the minimum and the maximum are of two
#'   plans, FALSE: of one, NA: the routes do not describe the row), the pair E14 reads (`mi`,
#'   `ma`, `es_mi`, `es_ma` reported, `x_mi`, `x_ma` compared, `gap`, `chance`, `z`, `thr`,
#'   `design`, `summary`, `med_route`, `scaled`, `f_txt`, `high_r`), `on_d`, `sp`, the
#'   statistics of the pairs of one plan (n, min / max info, es and se, overlap, diff, disp,
#'   disp_log, and the plan of the pair and of the dispersion), `un`, a list by row: NULL, or the
#'   pairs of a value of no known plan with each route of the row (user, route, plan, gap, and the
#'   statistics of `sp`), `un_plans`, the plans of the row's routes, `twin`, a list by row: NULL, or
#'   the route that gives back each value the user entered, named by the value's route (dA-01), and
#'   `rep`, the same for the values a route represents (their precision given back too, bA-02)
#' @noRd
.e14_rows <- function(measure, exp, rows, mi, ma, n_e, n_n, n_two, opts,
                      med_to_mean = "luo", dz_row = NULL, dz_scaled = NULL, user_print = NULL,
                      r_imputed = NULL, r_free = NULL, pd_r_free = NULL, std_split = NULL,
                      pooled_chg = NULL, pool_sd = FALSE, cd_r_free = NULL, cd_raw = NULL,
                      pval_bnd = NULL, se_base = NULL, df_base = NULL, md_terms = NULL) {
  n <- length(rows)
  na_c <- rep(NA_character_, n); na_r <- rep(NA_real_, n); na_l <- rep(FALSE, n)
  out <- list(on = rep(NA, n), split = na_l, mi = na_c, ma = na_c, es_mi = na_r, es_ma = na_r,
              x_mi = na_r, x_ma = na_r, gap = na_r, chance = na_r, z = na_r, thr = na_r,
              pad = na_r, ratio = na_r, on_mdc = na_l, un_mm = na_l,
              design = na_l, summary = na_l, med_route = na_c, scaled = na_l, f_txt = na_c,
              high_r = na_c,
              on_md = na_l, on_d = measure %in% c("r", "z", "logor"), un = vector("list", n),
              un_plans = vector("list", n), twin = vector("list", n), rep = vector("list", n),
              hx = vector("list", n), cz = vector("list", n),
              sp = list(n = na_r, min_info = na_c, max_info = na_c, min_es = na_r, max_es = na_r,
                        min_se = na_r, max_se = na_r, overlap = na_r, diff = na_r,
                        disp = na_r, disp_log = na_r, plan = na_c, disp_plan = na_c),
              mm = list(n = na_r, min_info = na_c, max_info = na_c, min_es = na_r, max_es = na_r,
                        min_se = na_r, max_se = na_r, overlap = na_r, diff = na_r,
                        disp = na_r, disp_log = na_r))
  if (!n || is.null(measure) || !measure %in% c("d", "g", "md", "r", "z", "logor")) return(out)
  on_d <- out$on_d
  on_exp <- isTRUE(exp) && identical(measure, "logor")
  is_md <- identical(measure, "md")
  chg_routes <- .e14_change_routes()
  opt <- function(nm, dflt) if (is.null(opts[[nm]])) dflt else opts[[nm]]
  z_big <- opt("estimand_gap_z", 3.29)
  z_small <- opt("estimand_gap_z_small", 2.58)
  n_small <- opt("estimand_gap_small_n", 40)
  # the group sizes the chance gap of a median route reads are capped (eD-06): the gap between the
  # mean rebuilt from the quantiles and the sample mean has a part that does not shrink with n
  # (skewness, scores printed as integers)
  n_cap <- opt("estimand_gap_med_n_max", 100)
  meth <- if (is.null(med_to_mean) || is.na(med_to_mean[1])) "luo" else as.character(med_to_mean[1])
  at <- function(v, i) if (is.null(v) || length(v) < i) NA else v[i]
  plan_of <- function(d, s) ifelse(d, "change", ifelse(s, "median", "endpoint"))
  pp_set <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
  for (i in seq_len(n)) {
    rw <- rows[[i]]
    if (is.null(rw) || length(rw$routes) < 2L) next
    # A mean-change route that standardizes each group by its own SD (pool_sd = FALSE) and the t or
    # F of the changes, which pools one SD over the two groups whatever pool_sd says, differ by
    # construction: the pair is read on the route called again with the pooled SD, appended here as
    # an element of its own (.pooled_label()), compared with the routes of the t or F only (yA-01 of
    # the verification of 2026-11-29, decided by the maintainer on 2026-12-01: 27% of correct rows
    # of 20 per group and a ratio of 2 between the SDs of the change were "Low CI overlap")
    pc <- if (is.null(pooled_chg) || length(pooled_chg) < i) NULL else pooled_chg[[i]]
    if (!is.null(pc) && length(pc$routes)) {
      kp <- which(pc$routes %in% rw$routes & is.finite(if (on_d) pc$d else pc$v) &
                    is.finite(if (on_d) pc$d_se else pc$se))
      if (length(kp)) {
        at_rt <- match(pc$routes[kp], rw$routes)
        for (fld in setdiff(names(rw), "routes")) {
          cur <- rw[[fld]]
          if (is.null(cur)) next
          ext <- if (fld %in% c("v", "se", "lo", "up", "d", "d_se")) pc[[fld]][kp] else
            if (fld %in% c("n_e", "n_n")) unname(cur[at_rt]) else rep(NA_real_, length(kp))
          rw[[fld]] <- c(unname(cur), ext)
        }
        rw$routes <- c(as.character(rw$routes), .pooled_label(pc$routes[kp]))
      }
    }
    rts <- as.character(rw$routes)
    R <- length(rts)
    x <- if (on_d) rw$d else rw$v
    xse <- if (on_d) rw$d_se else rw$se
    if (is.null(x)) x <- rep(NA_real_, R)
    if (is.null(xse)) xse <- rep(NA_real_, R)
    md <- rw$md; mdse <- rw$md_se
    des <- rts %in% chg_routes
    smm <- grepl("^med_", rts)
    usr <- grepl("^user_input", rts)
    adj <- .route_adjusted(rts)
    bin <- .route_binary(rts)
    pp_m <- rts %in% pp_set
    # The routes of a rank test (R/es_from_MANN_WHITNEY.R) are compared with no other route by the
    # checks of one estimand nor by E14 (decision 6 c of the maintainer, 2026-11-25): their d is that
    # of the ranks, which differs from the d of the means of the same sample beyond the threshold of
    # overlap on 13 to 19% of correct rows of 10 to 30 per group with normal scores, and on 25 to 100%
    # with skewed or heavy-tailed ones (audit/2026-11-25-mann-whitney/mesure_02_flags.txt). They are
    # left out as a represented value is (`xr` below), and no value the user entered takes one of
    # them as its twin. E5 reads them apart, where the test is significant.
    rk <- rts %in% .mann_whitney_routes()
    # the pooled versions of the mean-change routes (yA-01), of the change plan
    ps <- .is_pooled_label(rts)
    des[ps] <- TRUE
    # the t or F of the changes, and the routes of the change that standardize each group by its
    # own SD: the mean changes under pool_sd = FALSE, the paired t or F and the within-group d or g
    # of each group, which have no pooled version (E15 and E7 describe that difference)
    # (and the difference of the mean changes and a d or g of the changes, which carry that one SD
    # too: .change_pooled_routes())
    ct <- rts %in% .change_pooled_routes()
    # a d or g of the changes of the raw-score type (cohen_d_change_type): read as d_rm, it differs
    # from the other statistics of the changes of its row by the pre-post correlation alone
    raw_cd <- rts %in% .change_d_routes() & isTRUE(at(cd_raw, i))
    per_arm <- !ps & ((rts %in% c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval") &
                        !isTRUE(pool_sd)) |
                       rts %in% c("paired_t", "paired_t_pval", "paired_f", "paired_f_pval", "paired_d", "paired_g"))
    known <- !usr
    twin <- rep(NA_integer_, R)
    # the values a route gives back with their precision (`rep_v`, cA-03 below)
    rep_v <- rep(FALSE, R)
    # A value the user entered takes the plan of the route that gives it back (fD-06), read on the
    # column of that route of the type the value was entered as (a d typed 'd' against the d of the
    # route, whatever the measure analysed, eA-01 of the verification of 2026-11-23), at half a unit
    # of its last printed decimal. Its d (and md) is that of the route when its own route carries
    # none (a blank label under z, eA-05). A route of the other scope (split_adjusted = FALSE) does
    # not give it back.
    for (k in which(usr)) {
      up <- if (is.null(user_print)) NULL else user_print[[rts[k]]]
      if (is.null(up)) next
      bin[k] <- isTRUE(at(up$binary, i))
      ty <- as.character(at(up$type, i)); pv <- at(up$value, i); pad <- at(up$pad, i)
      col <- if (is.na(ty)) NULL else switch(ty, d = rw$d, g = rw$g, md = rw$md, r = rw$r, z = rw$z,
                                              logor = rw$logor,
                                              or = if (is.null(rw$logor)) NULL else exp(rw$logor), NULL)
      if (is.null(col) || !is.finite(pv) || !is.finite(pad)) next
      # the twin is a route of the value's own data type, as the vote pairs it (user_cands()): a
      # route the checks of one plan do not compare with a continuous one (a 2x2 table) gives the
      # value no plan (bA-01 of the verification of 2026-11-27: the g of a change printed by the
      # review that fell on the g of an endpoint 2x2 table within its rounding took the endpoint
      # plan and was paired with the endpoint means it does not give back)
      cand <- which(!usr & !rk & !ps & is.finite(col) & adj == adj[k] & bin == bin[k])
      if (!length(cand)) next
      gaps <- abs(col[cand] - pv)
      if (min(gaps) <= pad + 1e-9 * max(1, abs(pv))) {
        j <- cand[which.min(gaps)]
        des[k] <- des[j]; smm[k] <- smm[j]; pp_m[k] <- pp_m[j]; known[k] <- TRUE; twin[k] <- j
        if (!is.finite(x[k])) { x[k] <- x[j]; xse[k] <- xse[j] }
        if (!is.null(md) && !is.finite(md[k])) {
          md[k] <- md[j]
          if (!is.null(mdse)) mdse[k] <- mdse[j]
        }
        # The route represents the value only when it gives back its precision too, read on the
        # column of the value's type: its SE (from its interval, or as entered) and the route's
        # within a ratio of 0.8 to 1.25, which an interval of unequal against equal variances or
        # on t against 1.96 keeps (cA-03 of the verification of 2026-11-26: a review interval
        # built with the SDs, or an SE entered as an SD, was taken out of the pairs of one plan
        # because the point alone came back)
        se_col <- if (is.na(ty)) NULL else switch(ty, d = rw$d_se, g = rw$g_se, md = rw$md_se,
                                                  r = rw$r_se, z = rw$z_se, logor = rw$logor_se,
                                                  or = rw$logor_se, NULL)
        if (!is.null(se_col) && is.finite(se_col[k]) && is.finite(se_col[j]) && se_col[k] > 0 &&
            se_col[j] > 0) {
          ratio_se <- se_col[k] / se_col[j]
          # An interval on t with few degrees of freedom is wider than 1.96 allows by
          # qt(.975, df) / qnorm(.975), 1.31 at 5 df: the band keeps it where the two group sizes
          # the twin read are known, the df of Welch's interval being at least min(n_exp, n_nexp) - 1
          # (bA-03 of the verification of 2026-11-27: a correct md printed with the Welch interval of
          # a trial of 3 to 6 per group was no longer represented by means_sd). The upper end is the
          # larger of the two tolerances, not their product (aM-01 of the verification of the seventh
          # round, the maintainer's answer A of 2026-11-28): 1.25 from 7 per group, where the product
          # also took an SE entered as an SD in trials of 21 to 99 per group for a twin of the value
          t_up <- 1
          if (ratio_se > 1.25 * (1 + 1e-9)) {
            ne_j <- if (is.null(rw$n_e)) at(n_e, i) else rw$n_e[[j]]
            nn_j <- if (is.null(rw$n_n)) at(n_n, i) else rw$n_n[[j]]
            if (is.finite(ne_j) && is.finite(nn_j) && min(ne_j, nn_j) >= 2) {
              t_up <- max(1, stats::qt(0.975, min(ne_j, nn_j) - 1) / stats::qnorm(0.975))
            }
          }
          rep_v[k] <- ratio_se >= 0.8 * (1 - 1e-9) && ratio_se <= max(1.25, t_up) * (1 + 1e-9)
        }
      }
    }
    # A value a route gives back with its precision is represented by that route (`tw`): the checks
    # of one plan leave it out of their pairs and of their dispersion, where its twin already is
    # (dA-03 of the verification of 2026-11-25: an md printed with the interval of unequal
    # variances, converted to g by the user route otherwise than by means_sd, was "Low CI overlap"
    # against the route that gives it back), E14 does not pair it (its twin is paired: cA-04), and
    # the minimum and the maximum of the row are read without it (cA-08). A value whose point alone
    # comes back keeps the plan of its route and stays in the pairs of one plan (cA-03). The
    # exemptions read by route name (two median routes, two summaries of one sample, two designs)
    # read a value as the route that gives its point back (`twin` of the result, read by
    # .flag_internal_consistency(); dA-01)
    tw <- usr & rep_v
    # the routes the checks leave out: a represented value, a route of a rank test (`rk`), and a route
    # read on a p-value printed as a bound (`pb`; 2.0.3, the false alarms of pre/post rows): a p-value of
    # 0.001 or a conventional threshold is as often "p < 0.001" as a value, and the estimate it gives is
    # then a bound, closer to no effect than the study's (the difference of the mean changes read on its
    # p-value of 0.001 was "Zero CI overlap" against the same difference read on its interval on every
    # correct row of 50 per group and a large effect). The row's note on such a p-value names it
    # (.flag_pval_bound()), and E10 does not read its SE either
    pb <- rts %in% (if (is.null(pval_bnd) || length(pval_bnd) < i) character(0) else pval_bnd[[i]])
    xr <- tw | rk | pb
    pt <- usr & !is.na(twin)
    if (any(pt)) out$twin[[i]] <- stats::setNames(rts[twin[pt]], rts[pt])
    # the values a route represents, and that route (`rep`: the note on a represented value whose
    # estimate of the measure analysed is far from its twin's, bA-02)
    if (any(tw)) out$rep[[i]] <- stats::setNames(rts[twin[tw]], rts[tw])
    k_mi <- match(at(mi, i), rts); k_ma <- match(at(ma, i), rts)
    # under r, z and the log odds ratio, a route with a d and no estimate of the measure (eD-08):
    # the minimum and the maximum of the row are read on the d, as under r where that route keeps
    # an r (its biserial correlation above 1)
    base_mm <- rw$v
    if (on_d && any(!is.finite(rw$v) & is.finite(x))) {
      base_mm <- x
      fx <- which(is.finite(x) & !ps)
      if (length(fx) >= 2L) { k_mi <- fx[which.min(x[fx])]; k_ma <- fx[which.max(x[fx])] }
    }
    # a represented value at an end of the row: the end passes to the next route (cA-08). So does the
    # t or F of the changes beside a pre/post means route when the correlation is imputed: their pair
    # is not compared (yF-01 below), and with the t at an end the row was read as one plan whose two
    # ends are set aside, so E14 did not read the endpoint against the pre/post means (a baseline SD
    # entered as its SE seen on 22% of correct-looking rows, 67% without the t)
    yf_drop <- ct & isTRUE(at(r_imputed, i)) & any(pp_m)
    end_out <- xr | yf_drop
    mm_moved <- any(end_out) && ((!is.na(k_mi) && end_out[k_mi]) || (!is.na(k_ma) && end_out[k_ma]))
    if (mm_moved) {
      fx <- which(is.finite(base_mm) & is.finite(if (on_d) xse else rw$se) & !end_out & !ps)
      if (length(fx) >= 2L) {
        k_mi <- fx[which.min(base_mm[fx])]; k_ma <- fx[which.max(base_mm[fx])]
      } else {
        k_mi <- k_ma <- NA_integer_
      }
    }
    if (is.na(k_mi) || is.na(k_ma) || k_mi == k_ma) {
      # read as without the value: fewer than two estimates, no check of one estimand
      if (mm_moved) out$mm$n[i] <- 1
      next
    }
    # under r, z and the log odds ratio a pair is read on the d of its routes: without them the
    # row is left to the checks of one estimand, as before
    if (on_d && !(is.finite(x[k_mi]) && is.finite(x[k_ma]))) next
    # the pairs of two plans, as a matrix (read for every pair of the row: a function called per
    # pair cost a third of the time of this function on 2000 rows, I-G5)
    KK <- outer(known, known, `&`)
    CROSS <- KK & (outer(des, des, `!=`) | outer(smm, smm, `!=`))
    # a represented value is not paired by E14: its twin is (cA-04)
    CROSS[xr, ] <- FALSE; CROSS[, xr] <- FALSE
    CROSS[ps, ] <- FALSE; CROSS[, ps] <- FALSE
    # two routes of one plan that differ only by the correlation one of them imputes (the pre/post
    # means at the default r beside the SD of the change) are not compared, as E10 does not
    # compare their SEs: on correct rows of 5 to 20 per group with the change, 57% were "Low CI
    # overlap" on that pair once it was read
    ur <- if (isTRUE(at(r_imputed, i))) {
      .route_uses_r(rts, isTRUE(at(r_free, i)), isTRUE(at(pd_r_free, i)), isTRUE(at(cd_r_free, i)))
    } else rep(FALSE, R)
    ur <- ur %in% TRUE
    # The pairs of one plan the checks of one estimand do not read (lot 2 of 2.0.2, decided by the
    # maintainer on 2026-12-01):
    #   * the t or F of the changes against a route that standardizes each group by its own SD: read
    #     on the pooled element of that route instead, the pooled element against nothing else (yA-01);
    #   * the t or F of the changes brought to the raw-score metric with an imputed correlation against
    #     a pre/post means route, whose gap is that of the imputed correlation (yF-01: correct rows
    #     alerted 7.4% -> 32.8% once the statistic was entered beside the pre/post means). The pair of
    #     yA-01 reads the same imputed correlation on its two routes, so it stays read
    Hx <- matrix(FALSE, R, R)
    # the routes of the change the pooled element is read against: all but a d or g of the changes of the raw-score
    # type under an imputed correlation, which differs from it by that correlation alone (decision 12 of 2026-12-01,
    # below; 2.0.3: that pair was still read, a false alarm on a correct row of the change alone)
    ct_ps <- ct & !xr & !(raw_cd & isTRUE(at(r_imputed, i)))
    if (any(ct)) {
      Hx[ct, per_arm] <- TRUE; Hx[per_arm, ct] <- TRUE
      # under the change-SD standardizer it is the pre/post means route that reads the imputed
      # correlation, the t or F reads none: the pair differs by that correlation either way
      if (isTRUE(at(r_imputed, i))) { Hx[ct, pp_m] <- TRUE; Hx[pp_m, ct] <- TRUE }
      # a d or g of the changes of the raw-score type against the t, the F, the difference of the
      # mean changes or a d of the change-score type of its row: the two differ by the imputed
      # correlation alone (sqrt(2 (1 - r)) on one of the two whatever the standardizer), so the pair
      # is not compared (decision 12 of the maintainer on the batch of 2026-12-01, the rule of yF-01).
      # With the correlation entered it is
      if (isTRUE(at(r_imputed, i)) && any(raw_cd) && any(ct & !raw_cd)) {
        Hx[raw_cd, ct & !raw_cd] <- TRUE; Hx[ct & !raw_cd, raw_cd] <- TRUE
      }
    }
    if (any(ps)) {
      Hx[ps, ] <- TRUE; Hx[, ps] <- TRUE
      Hx[ps, ct_ps] <- FALSE; Hx[ct_ps, ps] <- FALSE
    }
    diag(Hx) <- FALSE
    trig <- any(Hx)
    # a route of such a pair is left out of the dispersion E1 reads, whose pairs E2 and E3 read
    disp_drop <- ps | (ct & (any(per_arm) | (isTRUE(at(r_imputed, i)) & any(pp_m)))) |
      (raw_cd & isTRUE(at(r_imputed, i)) & any(ct & !raw_cd))
    # E5 does not oppose the t or F to a route that standardizes each group by its own SD either: their
    # signs can differ on correct data when the two SDs differ. It still reads the t or F against the
    # pre/post means, whose signs do not depend on the correlation (a t entered with the wrong sign)
    Hy <- outer(ct, per_arm, `&`) | outer(per_arm, ct, `&`)
    # nor a route that standardizes each group by its own SD against an endpoint route (one SD pooled
    # over the groups; 2.0.3, the false alarms of pre/post rows, eF, decided by the maintainer on
    # 2026-12-07): with unequal SDs between the groups and a change over time, the per-arm d takes the
    # other sign than the endpoint d on correct rows (yA-01's reason, which covered the t of the
    # changes only). A sign error of such a route stays seen against the other routes of its
    # standardization and correlation (eR) and, where both ends give one, on the mean difference
    end_pool <- !des & !smm & !usr & !ps
    Hy <- Hy | outer(per_arm, end_pool, `&`) | outer(end_pool, per_arm, `&`)
    if (any(Hy)) {
      hx_w <- which(Hy & upper.tri(Hy), arr.ind = TRUE)
      if (nrow(hx_w)) {
        out$hx[[i]] <- vapply(seq_len(nrow(hx_w)), function(q) paste(sort(rts[hx_w[q, ]]), collapse = "\r"), "")
      }
    }
    # The routes of one plan the checks of one estimand compare: not an adjusted route with a crude
    # one (split_adjusted = FALSE, eA-02), not a binary route with a continuous one (a dichotomised
    # outcome, eD-09), and not, under the baseline or average-SD standardizer, a pre/post means
    # route with a route of the change, two standardizations of one change (eG-03; both decided by
    # the maintainer on 2026-11-24)
    std_i <- isTRUE(at(std_split, i)) & des & !pp_m
    grp <- paste(des, smm, adj, bin, std_i)
    # Under an imputed correlation two routes of one plan are compared when that correlation cancels
    # between them (2.0.3, the false alarms of pre/post rows, eR, decided by the maintainer on
    # 2026-12-07): two routes of the change that multiply their d_z by the same sqrt(2 (1 - r)) (a mean
    # change and the paired t of the same groups), two pre/post means routes, two routes that read
    # none. A pre/post means route against a route of the change still differs by the correlation
    # alone, and is not compared. Before, no pair with a route that read the imputed correlation was
    # compared, which left the sign of a paired t or an SE of the change entered as its SD to the
    # checks between two standardizations of one change, which name a quarter of the correct rows
    rcls <- ifelse(!ur, "none", ifelse(pp_m, "pp", "chg"))
    grp <- paste(grp, rcls)
    # the pairs the checks of one estimand do not compare: two plans, two groups of routes above
    # (the correlation each imputes included), or a route of no known plan
    H <- !KK | CROSS | outer(grp, grp, `!=`) | Hx
    H[xr, ] <- TRUE; H[, xr] <- TRUE
    # the pooled element and the t or F read the same correlation: their pair is read whether it is
    # imputed or not
    if (any(ps)) { H[ps, ct_ps] <- FALSE; H[ct_ps, ps] <- FALSE }
    diag(H) <- FALSE
    plan_lab <- plan_of(des, smm)
    # the value of no known plan against each route of each plan of the row, a pair of two
    # routes read by the same statistics (.within_e_stats()), with the plan of the route and
    # the gap on the working scale (the nearest pair is the one with the smallest). A route
    # that uses the imputed pre-post correlation (`ur`, .route_uses_r()) is not paired with
    # it, as two routes of one plan of which one uses it are not compared and E10 does
    # not compare their SEs: a plan with no other route then cannot be shown to disagree
    # (decided by the maintainer on 2026-11-23; with the correlation entered nothing changes)
    # (nor with a route of the other scope, nor across binary and continuous data, nor with a
    # value its twin represents). The plans of the row are kept: a plan none of whose routes could
    # be read against the value cannot be shown to disagree with it, and counts as agreeing (eA-03
    # of the verification of 2026-11-23: with a third plan of medians, a correct change g printed
    # by the review was reported against the endpoint and median plans while the change plan was
    # not read). Read on rows of two plans and on rows of one plan split by data type (dA-04)
    back <- function(v) if (on_exp) exp(v) else v
    user_cands <- function(vv, ll, uu) {
      cand <- list()
      readable <- known & !rk & !ps & is.finite(vv) & is.finite(rw$se)
      out$un_plans[[i]] <<- unique(plan_lab[readable])
      for (k in which(!known & is.finite(vv) & is.finite(rw$se))) {
        for (j in which(readable & !xr & !ur & adj == adj[k] & bin == bin[k])) {
          st2 <- .within_e_stats(vv[c(k, j)], rw$se[c(k, j)], ll[c(k, j)], uu[c(k, j)], rts[c(k, j)],
                                 matrix(FALSE, 2L, 2L))
          if (is.null(st2)) next
          cand[[length(cand) + 1L]] <- list(
            user = rts[k], route = rts[j], plan = plan_lab[j], gap = abs(vv[k] - vv[j]),
            n = st2$n_est, min_info = st2$min_info, max_info = st2$max_info,
            min_es = back(st2$min_es), max_es = back(st2$max_es), min_se = st2$min_se, max_se = st2$max_se,
            overlap = st2$overlap, diff = if (on_exp) back(st2$max_es) - back(st2$min_es) else st2$diff,
            disp = if (on_exp) NA_real_ else st2$dispersion, disp_log = if (on_exp) st2$dispersion else NA_real_)
        }
      }
      if (length(cand)) out$un[[i]] <<- cand
      invisible(NULL)
    }
    # A row with an endpoint route and a change route is read as two plans whatever the place of its
    # minimum and maximum (2.0.3, the false alarms of pre/post rows, eA2, decided by the maintainer on
    # 2026-12-07; eG-03's "a pre/post row always carries the endpoint route"): when the endpoint g fell
    # between the pre/post means route and a route of the change, the row was read as one plan and
    # E2b compared those two standardizations of one change, on 21% of the correct rows of two groups
    # with their changes. Post-intervention values and change scores "should not in principle be
    # combined" in an SMD, because "the SDs used in the standardization reflect different things"
    # (Cochrane Handbook 6.5.1, section 10.5.2); E14 reads the endpoint against the change (on the
    # mean difference where both give one)
    keep_x <- !xr & !ps
    xplan <- any((CROSS & outer(des, des, `!=`))[keep_x, keep_x, drop = FALSE])
    out$on[i] <- CROSS[k_mi, k_ma] || xplan
    if (!out$on[i]) {
      # A row whose minimum and maximum are of one plan but are a binary route and a continuous one
      # (eD-09, decided by the maintainer on 2026-11-24: the example of the finding is such a row):
      # the four checks read the pairs of routes of one data type, and not that pair. A value the
      # user entered goes with its own data type. Two standardizations of one change stay compared on
      # such a row, as on both trees before (eG-03 is a row of two plans: closing them here lost 35 to
      # 45 points of the detection of an SE entered as a baseline SD or of a change SD entered as its SE)
      if (bin[k_mi] == bin[k_ma]) {
        # A row with a represented value is read as without it (cA-08: its minimum and maximum, as
        # above, and the dispersion of the row): the statistics of the routes the minimum and the
        # maximum are taken from, a represented value left out, as .generate_df() gives them
        # A row with a pair set aside (yA-01, yF-01) is read the same way: the pairs it compares are
        # those of one plan, the pair set aside apart (the pooled element in its place for yA-01)
        # (and, eA2, a row whose routes the checks of one estimand read in several groups: two
        # standardizations of one change, or two classes of the correlation imputed, eR)
        if (any(xr) || trig || any(ur) || any(std_i)) {
          tfm <- function(v) if (on_exp) ifelse(is.finite(v) & v > 0, log(v), NA_real_) else v
          vvm <- tfm(rw$v); llm <- tfm(rw$lo); uum <- tfm(rw$up)
          Hm <- matrix(FALSE, R, R)
          Hm[xr, ] <- TRUE; Hm[, xr] <- TRUE
          if (trig) {
            Hm <- Hm | Hx | (KK & outer(plan_lab, plan_lab, `!=`))
            Hm[xr, ] <- TRUE; Hm[, xr] <- TRUE
          }
          # the pairs of one group of routes only (eA2), as on a row of two plans; the pooled element
          # and the t or F of the changes read the same correlation and stay read (yA-01), as in H
          Hm <- Hm | outer(grp, grp, `!=`)
          if (any(ps)) { Hm[ps, ct_ps] <- FALSE; Hm[ct_ps, ps] <- FALSE }
          Hm[xr, ] <- TRUE; Hm[, xr] <- TRUE
          # and, as on a row of two plans, a value of no known plan is in none of these pairs: it is
          # read against each route of the row and reported only when none agrees with it (Q-M1-7,
          # `un`). Without this the grouping left such a value compared with nothing on a row whose
          # routes it splits (a value typed beside the mean changes under the baseline SD)
          if (any(!known & is.finite(vvm) & is.finite(rw$se))) {
            Hm[!known, ] <- TRUE; Hm[, !known] <- TRUE
            user_cands(vvm, llm, uum)
            out$un_mm[i] <- TRUE
          }
          diag(Hm) <- FALSE
          stm <- .within_e_stats(vvm, rw$se, llm, uum, rts, Hm)
          if (is.null(stm)) { out$mm$n[i] <- 1; next }
          backm <- function(v) if (on_exp) exp(v) else v
          okm <- which(is.finite(vvm) & is.finite(rw$se) & !xr & !(trig & disp_drop))
          # the routes of the pairs read (the dispersion leaves out a route of a pair set aside, and the
          # pooled element)
          out$mm$n[i] <- if (trig) max(length(okm), stm$n_est) else length(okm)
          out$mm$min_info[i] <- stm$min_info; out$mm$max_info[i] <- stm$max_info
          out$mm$min_es[i] <- backm(stm$min_es); out$mm$max_es[i] <- backm(stm$max_es)
          out$mm$min_se[i] <- stm$min_se; out$mm$max_se[i] <- stm$max_se
          out$mm$overlap[i] <- stm$overlap
          out$mm$diff[i] <- if (on_exp) backm(stm$max_es) - backm(stm$min_es) else stm$diff
          # the dispersion within each group of routes the checks compare (eA2), the largest
          fullm <- is.finite(vvm) & is.finite(llm) & is.finite(uum) & is.finite(rw$se)
          dsm <- NA_real_
          for (gm in unique(grp[known])) {
            mem <- which(fullm & known & !xr & grp == gm & !(trig & disp_drop))
            if (length(mem) < 2L || all(smm[mem])) next
            ds <- .dispersion_stat(vvm[mem])
            if (is.finite(ds) && (is.na(dsm) || ds > dsm)) dsm <- ds
          }
          if (on_exp) out$mm$disp_log[i] <- dsm else out$mm$disp[i] <- dsm
        }
        next
      }
      out$split[i] <- TRUE
      grp1 <- as.character(bin)
      # within each data type, the routes of one plan (a route of another plan between the minimum and
      # the maximum is no route of theirs). A value of no known plan is in none of these pairs, as on a
      # row of two plans: it is read against each plan of its data type (`un`, dA-04 of the
      # verification of 2026-11-25: a correct change g printed by the review was paired with the
      # endpoint means and named "two endpoint estimates"); a value a route gives back is represented
      # by that route (dA-03)
      H1 <- outer(bin, bin, `!=`) | (KK & outer(plan_lab, plan_lab, `!=`)) | Hx
      H1[!known | xr, ] <- TRUE; H1[, !known | xr] <- TRUE
      diag(H1) <- FALSE
      tf1 <- function(v) if (on_exp) ifelse(is.finite(v) & v > 0, log(v), NA_real_) else v
      vv1 <- tf1(rw$v); ll1 <- tf1(rw$lo); uu1 <- tf1(rw$up)
      user_cands(vv1, ll1, uu1)
      st1 <- .within_e_stats(vv1, rw$se, ll1, uu1, rts, H1)
      if (is.null(st1)) { out$sp$n[i] <- 1; next }
      back1 <- function(v) if (on_exp) exp(v) else v
      out$sp$n[i] <- st1$n_est
      out$sp$min_info[i] <- st1$min_info; out$sp$max_info[i] <- st1$max_info
      out$sp$min_es[i] <- back1(st1$min_es); out$sp$max_es[i] <- back1(st1$max_es)
      out$sp$min_se[i] <- st1$min_se; out$sp$max_se[i] <- st1$max_se
      out$sp$overlap[i] <- st1$overlap
      out$sp$diff[i] <- if (on_exp) back1(st1$max_es) - back1(st1$min_es) else st1$diff
      k1 <- match(c(st1$min_info, st1$max_info), rts)
      k1 <- k1[known[k1]]
      out$sp$plan[i] <- if (length(k1)) plan_lab[k1[1]] else NA_character_
      full1 <- is.finite(vv1) & is.finite(ll1) & is.finite(uu1) & is.finite(rw$se)
      key1 <- paste(plan_lab, grp1)
      disp1 <- NA_real_
      for (g in unique(key1[known])) {
        mem <- which(full1 & known & !xr & !disp_drop & key1 == g)
        if (length(mem) < 2L || all(smm[mem])) next
        ds <- .dispersion_stat(vv1[mem])
        if (is.finite(ds) && (is.na(disp1) || ds > disp1)) {
          disp1 <- ds
          out$sp$disp_plan[i] <- plan_lab[mem[1]]
        }
      }
      if (on_exp) out$sp$disp_log[i] <- disp1 else out$sp$disp[i] <- disp1
      next
    }
    out$thr[i] <- if (is.finite(at(n_two, i)) && at(n_two, i) < n_small) z_small else z_big
    # The group sizes of a pair: those its two routes read (rw$n_e, rw$n_n, interface I-J1 of the
    # seventh round: a route of .n_sample_fill_routes() completes a group from n_sample, bF-04 of the
    # verification of 2026-11-27: the chance gap of a pair was read on the SE of the endpoint route,
    # its d^2 term included, where the route had both sizes), the row's as given without them. The
    # two routes read the same size of a group whenever both read one (a group entered, or n_sample
    # minus the other), so the size a route read stands for the pair
    ne_row <- at(n_e, i); nn_row <- at(n_n, i)
    rne <- rw$n_e; rnn <- rw$n_n
    # read pair by pair only on a row where a route read another size than the row gives (a group
    # completed from n_sample); elsewhere once for the row, as the cost of the pairs grows with them
    var_sz <- (!is.null(rne) && !all(rne %in% ne_row)) || (!is.null(rnn) && !all(rnn %in% nn_row))
    ne <- ne_row; nn <- nn_row
    sizes <- is.finite(ne) && is.finite(nn) && ne > 0 && nn > 0
    ne_c <- if (sizes) min(ne, n_cap) else NA_real_
    nn_c <- if (sizes) min(nn, n_cap) else NA_real_
    # the change routes brought to the SD of the scores under morris_dz (eD-01, eD-02): read on the
    # route called again under d_rm (.flag_es_quality()); a value the user entered is brought as the
    # route that gives it back
    dsc <- if (is.null(dz_scaled)) NULL else dz_scaled[[i]]
    # A change route left as it stands (`as_is`: its groups out of E12's band) is compared unscaled,
    # with the text of a group's correlation above the band (`high`, eD-05, dD-04)
    sc_of <- function(k) {
      j <- if (usr[k]) twin[k] else k
      if (is.na(j) || is.null(dsc)) return(NULL)
      hi <- if (is.null(dsc$high)) NA_character_ else unname(dsc$high[rts[j]])
      if (!length(hi)) hi <- NA_character_
      if (!is.null(dsc$as_is) && isTRUE(unname(dsc$as_is[rts[j]]))) {
        return(list(as_is = TRUE, high = hi))
      }
      v <- unname(dsc[[if (on_d) "d" else "v"]][rts[j]])
      if (!length(v) || !is.finite(v)) return(NULL)
      if (usr[k] && is.finite(x[j]) && x[j] != 0) v <- x[k] * v / x[j]
      list(x = v, txt = unname(dsc$txt[rts[j]]), as_is = FALSE, high = hi)
    }
    # the chance SDs of each median route of the row, interpolated once per row and not once per
    # pair (eA-06 of the verification of 2026-11-23), at the capped group sizes (eD-06)
    mc_row <- list()
    med_ch <- function(rt) {
      key <- if (var_sz) paste(rt, ne_c, nn_c) else rt
      if (is.null(mc_row[[key]])) {
        mc_row[[key]] <<- list(e = .e14_med_chance(rt, meth, ne_c), n = .e14_med_chance(rt, meth, nn_c))
      }
      mc_row[[key]]
    }
    # An endpoint and a change route that both give a mean difference (not a median route) are compared
    # on it (2.0.3, the false alarms of pre/post rows, eB3, decided by the maintainer on 2026-12-07,
    # uE-02 of the audit of 2026-12-06): the endpoint difference minus the change difference is the
    # difference of the two baseline means, whose chance is the SE of that difference read on the
    # baseline SDs. Read on the d, the gap also held the difference of the two standardizers (the SD
    # after against the SD before, unequal SDs of the groups), which is no chance: E14 named up to 90%
    # of the correct rows of a cell with a true effect and an SD that changes over time. The gap is
    # read as a Welch t of the baseline means, brought to its normal equivalent before the thresholds,
    # so that 2.58 keeps its 1% below 40 participants, and the rounding of the printed values it is
    # made of is taken off it first (condition a of the maintainer's answer: baseline means printed as
    # integers made a correct baseline difference of 0.2 SE read as 5)
    sb_i <- if (is.null(se_base)) NA_real_ else at(se_base, i)
    db_i <- if (is.null(df_base)) NA_real_ else at(df_base, i)
    md_okv <- if (is.null(md)) rep(FALSE, R) else is.finite(md)
    MDC <- CROSS & outer(des, des, `!=`) & !outer(smm, smm, `|`) & outer(md_okv, md_okv, `&`)
    any_mdc <- is.finite(sb_i) && sb_i > 0 && any(MDC)
    mt_i <- if (is.null(md_terms) || length(md_terms) < i) NULL else md_terms[[i]]
    terms_of <- function(k) {
      if (is.null(mt_i)) return(NULL)
      tk <- mt_i$terms[[rts[k]]]
      # a value the user entered whose difference is its twin's (eA-05) is made of the twin's values
      if (is.null(tk) && usr[k] && !is.na(twin[k])) tk <- mt_i$terms[[rts[twin[k]]]]
      tk
    }
    # half a unit of the last printed decimal of each value the gap of the two differences is made of
    # (.print_pad(), as V70 and M2 read it), a value both differences carry with one sign cancelling
    pad_pair <- function(a, b) {
      ta <- terms_of(a); tb <- terms_of(b)
      if (is.null(ta) || is.null(tb)) return(0)
      cl <- union(names(ta), names(tb))
      co <- vapply(cl, function(cc) (if (cc %in% names(ta)) ta[[cc]] else 0) - (if (cc %in% names(tb)) tb[[cc]] else 0),
                   numeric(1))
      pd <- mt_i$pads[cl]
      sum(abs(co) * ifelse(is.finite(pd), pd, 0))
    }
    best <- NULL
    pr <- which(CROSS & upper.tri(CROSS), arr.ind = TRUE)
    pr <- pr[order(pr[, 1], pr[, 2]), , drop = FALSE]
    # the pairs of an endpoint and a change route, with their z and threshold (NA where the pair is
    # not read): E5 reads such a pair as E14 does (yF-03)
    cz_key <- character(0); cz_z <- numeric(0); cz_thr <- numeric(0); cz_thr5 <- numeric(0)
    for (p in seq_len(nrow(pr))) {
      a <- pr[p, 1]; b <- pr[p, 2]
      cq <- 0L
      if (des[a] != des[b]) {
        cz_key <- c(cz_key, paste(sort(rts[c(a, b)]), collapse = "\r"))
        cz_z <- c(cz_z, NA_real_); cz_thr <- c(cz_thr, NA_real_); cz_thr5 <- c(cz_thr5, NA_real_)
        cq <- length(cz_key)
      }
      if (var_sz) {
        ne <- ne_row; nn <- nn_row
        if (!is.null(rne)) {
          if (is.finite(rne[a])) ne <- rne[[a]] else if (is.finite(rne[b])) ne <- rne[[b]]
        }
        if (!is.null(rnn)) {
          if (is.finite(rnn[a])) nn <- rnn[[a]] else if (is.finite(rnn[b])) nn <- rnn[[b]]
        }
        sizes <- is.finite(ne) && is.finite(nn) && ne > 0 && nn > 0
        ne_c <- if (sizes) min(ne, n_cap) else NA_real_
        nn_c <- if (sizes) min(nn, n_cap) else NA_real_
      }
      dsg <- des[a] != des[b]; sm <- smm[a] != smm[b]
      # a means / medians pair whose means route is an adjusted analysis (split_adjusted = FALSE):
      # the gap of the mean rebuilt from the quantiles says nothing of an adjusted difference
      # (eA-02 of the verification of 2026-11-23)
      if (sm && (adj[a] || adj[b])) next
      xa <- x[a]; xb <- x[b]
      if (!is.finite(xa) || !is.finite(xb)) next
      # A means / medians pair of one design is read on its mean difference under every measure
      # (Q-M1-4 of the third round, decided by the maintainer on 2026-11-23): the d or g of the
      # two routes divide by different SDs (the one the quartiles give against the one printed),
      # so on correct rows of skewed scores their gap grew with the skewness while the means were
      # right (10% of rows at sdlog 0.8 under g, 4.7% on the md; a mean taken at another time
      # point 94% -> 99% seen). An SD entered wrong moves the g and not the md: the other checks
      # see most of those rows from 15 per group on. A pair one of whose routes gives no mean
      # difference (a d, a g, a t reported beside the quartiles) is read on the d of its two
      # routes, with the gap of the SDs the median route rebuilds (eA-07: it was skipped, and a
      # g of another outcome beside the quartiles was seen on no row)
      on_md <- sm && !dsg && !is_md && !is.null(md) && is.finite(md[a]) && is.finite(md[b])
      if (on_md) { xa <- md[a]; xb <- md[b] }
      # an endpoint and a change route that both give a mean difference: read on it (eB3 above)
      on_mdc <- any_mdc && dsg && !sm && MDC[a, b]
      if (on_mdc) { xa <- md[a]; xb <- md[b] }
      # under the change-SD standardizer the change route is brought to the SD of the scores
      # (fG-03, eD-01, eD-02); a change route without a known correlation is not compared. A pair
      # read on its mean difference needs no correlation (eB3)
      scaled <- FALSE
      e5_only <- FALSE
      f_txt <- NA_character_
      high_p <- NA_character_
      if (dsg && !is_md && !on_mdc && isTRUE(at(dz_row, i))) {
        kc <- if (des[a]) a else b
        sv <- sc_of(kc)
        # a change route of unknown correlation: E14 does not compare the pair (dD-02 = B), but E5,
        # which reads its sign, reads its gap as it stands (yF-03 below)
        if (is.null(sv)) e5_only <- TRUE
        if (!is.null(sv) && !isTRUE(sv$as_is)) {
          if (kc == a) xa <- sv$x else xb <- sv$x
          scaled <- TRUE
          f_txt <- sv$txt
        }
        if (!is.null(sv)) high_p <- sv$high
      }
      # the reference: the endpoint route of a pair of designs, the means one otherwise
      ref <- if (dsg) (if (des[a]) b else a) else (if (smm[a]) b else a)
      unit <- if (on_mdc) sb_i else if (on_md) mdse[ref] else if (!is_md && sizes) sqrt(1 / ne + 1 / nn) else xse[ref]
      if (!is.finite(unit) || unit <= 0) next
      med2 <- 0
      mr <- NA_integer_
      if (sm) {
        mr <- if (smm[a]) a else b
        # the median route itself, or the one that gives back the value the user entered
        mc <- med_ch(if (usr[mr] && !is.na(twin[mr])) rts[twin[mr]] else rts[mr])
        ce <- mc$e; cn <- mc$n
        if (!sizes) {
          med2 <- unit^2 * max(ce$c, cn$c)^2
        } else if (is_md || on_md) {
          # the SE of the means route reads both arms' SDs: equal SDs are assumed for the share
          # of each arm. Each group at most n_cap (eD-06: 32% of correct rows of a length of stay
          # of 500 to 2000 per group were reported, none at 100)
          med2 <- unit^2 * (ce$c^2 / ne_c + cn$c^2 / nn_c) / (1 / ne + 1 / nn)
        } else {
          # an endpoint d from medians against a change d (a pair of both kinds), or a pair read
          # on its d (eA-07): a standardized difference divides by the SD the route rebuilds too,
          # the gap of the pooled SDs, df-weighted, times the true d, read as the smaller of the
          # two (an error that moves one estimate away from 0 would widen its own margin)
          N <- ne + nn
          we <- (ne - 1) / (N - 2); wn <- (nn - 1) / (N - 2)
          d_ref <- if (dsg) x[mr] else min(abs(x[ref]), abs(x[mr]))
          med2 <- ce$c^2 / ne_c + cn$c^2 / nn_c +
            d_ref^2 * (we^2 * ce$s^2 / ne_c + wn^2 * cn$s^2 / nn_c)
        }
      }
      chance <- sqrt(as.numeric(dsg) * unit^2 + med2)
      z <- abs(xa - xb) / chance
      pad_p <- 0
      ratio_p <- z
      if (on_mdc && is.finite(z)) {
        # the rounding of the printed values the two differences are made of, taken off the gap (a
        # pair whose gap the rounding explains is not read beyond chance), then the Welch t of the
        # baseline means brought to its normal equivalent
        pad_p <- pad_pair(a, b)
        ratio_p <- max(0, abs(xa - xb) - pad_p) / chance
        z <- ratio_p
        if (is.finite(db_i) && db_i > 0) {
          z <- stats::qnorm(stats::pt(z, db_i, lower.tail = FALSE, log.p = TRUE), lower.tail = FALSE, log.p = TRUE)
        }
      }
      if (!is.finite(z)) next
      # the threshold of the pair: estimand_gap_z for a pair with a median route at every size
      # (eD-07, decided by the maintainer on 2026-11-24: 6.9% of correct rows of very skewed small
      # trials were reported at 2.58), estimand_gap_z_small below estimand_gap_small_n for an
      # endpoint against a change (fD-07). The pair kept is the one furthest past its own threshold
      thr_p <- if (sm) z_big else out$thr[i]
      # the direction check reads an endpoint against a change at estimand_gap_z_small at any size (yF-03,
      # decided by the maintainer on 2026-12-01: on endpoint means beside the t of the changes, exchanged
      # endpoint means were seen on 49% of rows of 20 to 100 per group against 33% at 3.29, no correct row
      # more under bonett, 0.5% under morris_dz); a pair with a median route keeps estimand_gap_z (eD-07)
      if (cq > 0L) { cz_z[cq] <- z; cz_thr[cq] <- thr_p; cz_thr5[cq] <- if (sm) z_big else z_small }
      # on a row where an endpoint and a change route both give a mean difference, E14 reads those
      # pairs only: a pair of designs one of whose routes gives no mean difference (a paired t) is not
      # read by E14 on that row (E5 still reads its z on the d, as before)
      if (e5_only || (any_mdc && dsg && !sm && !on_mdc)) next
      # on a tie, a pair of two routes of the package is kept before the pair of a value the user
      # entered with the same route's figures (eA-05: its d and md are the route's)
      has_usr <- usr[a] || usr[b]
      ratio <- z / thr_p
      if (is.null(best) || ratio > best$z / best$thr * (1 + 1e-9) ||
          (ratio >= best$z / best$thr * (1 - 1e-9) && best$has_usr && !has_usr)) {
        lo_first <- if (is.finite(rw$v[a]) && is.finite(rw$v[b])) rw$v[a] <= rw$v[b] else x[a] <= x[b]
        best <- list(z = z, thr = thr_p, a = if (lo_first) a else b, b = if (lo_first) b else a,
                     xa = if (lo_first) xa else xb, xb = if (lo_first) xb else xa,
                     chance = chance, dsg = dsg, sm = sm, mr = mr, scaled = scaled, on_md = on_md || on_mdc,
                     on_mdc = on_mdc, pad = pad_p, ratio = ratio_p,
                     f_txt = f_txt, has_usr = has_usr, high = high_p)
      }
    }
    if (length(cz_key)) out$cz[[i]] <- data.frame(key = cz_key, z = cz_z, thr = cz_thr, thr5 = cz_thr5,
                                                  stringsAsFactors = FALSE)
    if (!is.null(best)) {
      out$on_md[i] <- best$on_md
      out$on_mdc[i] <- isTRUE(best$on_mdc); out$pad[i] <- best$pad; out$ratio[i] <- best$ratio
      out$z[i] <- best$z; out$thr[i] <- best$thr; out$mi[i] <- rts[best$a]; out$ma[i] <- rts[best$b]
      out$es_mi[i] <- rw$v[best$a]; out$es_ma[i] <- rw$v[best$b]
      out$x_mi[i] <- best$xa; out$x_ma[i] <- best$xb
      out$gap[i] <- best$xb - best$xa; out$chance[i] <- best$chance
      out$design[i] <- best$dsg; out$summary[i] <- best$sm
      out$med_route[i] <- if (is.na(best$mr)) NA_character_ else rts[best$mr]
      out$scaled[i] <- best$scaled; out$f_txt[i] <- best$f_txt
      # an endpoint against a change route that leaves a group as it stands because its own
      # correlation is above E12's band: the message names that group's correlation (eD-05, dD-04)
      out$high_r[i] <- if (best$dsg && !is.na(best$high)) best$high else NA_character_
    }
    # the pairs of one plan between the routes of the row, read on the log scale for a ratio
    # shown on the natural one. A value the user entered that no route gives back is in none of
    # them: its estimand is unknown, so it is not presumed to be that of any plan. It is read
    # against each plan apart (`un` below), and reported only where it agrees with none of them
    # (Q-M1-7 of the third round, decided by the maintainer on 2026-11-23: compared with every
    # route, 8 rows annotated correct on the bench of metaDETECT were "Low CI overlap" against
    # the endpoint means while they agreed with the change)
    tf <- function(v) if (on_exp) ifelse(is.finite(v) & v > 0, log(v), NA_real_) else v
    vv <- tf(rw$v); ll <- tf(rw$lo); uu <- tf(rw$up)
    # the value of no known plan against each route of each plan of the row (user_cands() above)
    user_cands(vv, ll, uu)
    st <- .within_e_stats(vv, rw$se, ll, uu, rts, H)
    if (is.null(st)) { out$sp$n[i] <- 1; next }
    out$sp$n[i] <- st$n_est
    out$sp$min_info[i] <- st$min_info; out$sp$max_info[i] <- st$max_info
    out$sp$min_es[i] <- back(st$min_es); out$sp$max_es[i] <- back(st$max_es)
    out$sp$min_se[i] <- st$min_se; out$sp$max_se[i] <- st$max_se
    out$sp$overlap[i] <- st$overlap
    out$sp$diff[i] <- if (on_exp) back(st$max_es) - back(st$min_es) else st$diff
    out$sp$plan[i] <- plan_lab[match(st$min_info, rts)]
    # E1 reads the spread within each group of routes the checks compare (the routes of the row
    # only), not among median routes alone (eA-08, A, decided by the maintainer on 2026-11-25: two
    # means rebuilt from the same quantiles differ by the estimator and the skewness, as E2b
    # already reads them), with the plan of the group that gives it
    full <- is.finite(vv) & is.finite(ll) & is.finite(uu) & is.finite(rw$se)
    disp <- NA_real_
    for (g in unique(grp[known])) {
      mem <- which(full & known & !xr & grp == g & !disp_drop)
      if (length(mem) < 2L || all(smm[mem])) next
      ds <- .dispersion_stat(vv[mem])
      if (is.finite(ds) && (is.na(disp) || ds > disp)) {
        disp <- ds
        out$sp$disp_plan[i] <- plan_lab[mem[1]]
      }
    }
    if (on_exp) out$sp$disp_log[i] <- disp else out$sp$disp[i] <- disp
  }
  out
}

#' Check internal consistency across estimation methods
#' @param n_estimations numeric vector
#' @param dispersion numeric vector (SD of ES across methods)
#' @param overlap numeric vector (CI overlap between min/max)
#' @param diff_mm numeric vector (diff between min and max ES)
#' @param opts list of flag options
#' @param measure character, the effect size measure
#' @param min_info character vector of method names for min ES (optional)
#' @param max_info character vector of method names for max ES (optional)
#' @param prop_to_es the scale of a proportion (the E2/E2b minimum difference is stated
#'   for the raw one)
#' @param change_r_free logical vector, TRUE where the mean-change and paired routes of
#'   the row do not use the pre-post correlation (E10)
#' @param within_handled list of three logical vectors (`disp`, `overlap`, `diff`), TRUE
#'   where the within-group check (E11) has taken over E1, E2/E2b and E3 for the pair
#'   made of the entered effect and the pre/post route
#' @param zero_cell logical vector, TRUE where the row's 2x2 table has an empty cell (E10
#'   says so: the standard error of such a table is that of its continuity correction)
#' @param or_table_known logical vector, TRUE where the margins identify the table of the
#'   odds-ratio-alone route, whose standard error is then exact and not an average (E10)
#' @param prop_edge logical vector, TRUE for a proportion with no event or with events
#'   only, whose standard error is entirely that of the method (E10 does not read it)
#' @param med_note character vector, the annotation of the cross-method messages of a row
#'   where one of the two estimates is converted from a median ("" elsewhere)
#' @param paired_d_r_free logical vector, TRUE where the routes that read a within-group d
#'   or g reported by the study do not use the pre-post correlation: the value is of the
#'   change-score type and the change-SD standardizer is requested (E10)
#' @param prop_edge_same logical vector, TRUE for a proportion with no event or with events
#'   only whose entered value is at that bound too: the two intervals then differ by the
#'   continuity correction alone (E2 / E2b do not read them)
#' @param r_note NULL, or the text of the r-sensitivity note when the pre-post correlation
#'   is the one the user passed to convert_df()
#' @param user_measure NULL, or list(crude, adj) of character vectors: the measure entered
#'   in user_es_original_measure_crude / _adj, read by .user_normalise_type() as the user
#'   route reads it (E10 reads whether a user route
#'   is of binary origin, or a conversion at a fixed baseline risk)
#' @param welch_pooled (md) the ratio of the Welch SE to the pooled-SD SE of the row's
#'   two arms, from the SDs each route reads: a named list of numeric vectors, one per
#'   route that builds a Welch mean difference (NA where an arm's SD or size is unknown),
#'   or one numeric vector for means_sd / means_se / means_ci (E10)
#' @param cov_r numeric vector (optional), the row's cov_outcome_r: E10 divides the SE of
#'   an adjusted route by sqrt(1 - R^2) before comparing it with a crude one, and does not
#'   compare the two without it (split_adjusted = FALSE)
#' @param ratio_conv NULL, or list(or_to_rr, rr_to_or) of character vectors, the row's
#'   conversion between odds and risk ratios (E10 reads whether it is at a fixed baseline
#'   risk, "grant")
#' @param logreg_rr NULL, or a logical vector, TRUE where the row's logistic-regression t
#'   carries a risk ratio (rr or logrr given, neither or nor logor), as es_from_logreg_t()
#'   reads it (E10)
#' @param n_two NULL, or a numeric vector, n_exp + n_nexp: E10 brings an adjusted SMD's
#'   SE back to the crude scale on the leading term of its variance only
#' @param route_d NULL, or a named list (one element per route) of list(d, d_se), the d
#'   of each route aligned with the rows: under r and z, E10 brings the SE of a
#'   correlation converted from an adjusted SMD back with the factor of its d (mE-01)
#' @param e14 NULL, or the result of .e14_rows() on the routes of each row (summary()); NULL
#'   reads E14 on the minimum and the maximum alone
#' @param e14_notes NULL, or list(r_sens_pair, med_pair, r_sens_sp, med_sp): the r note and the
#'   median note of the pair E14 reads and of the pair of one plan the other checks read
#' @param table_empty NULL, or a named list (phi, chisq, chisq_pval) of logical vectors: the 2x2
#'   table the route rebuilt has an empty cell (E10, interface I-G1 of the fourth round, eF-06)
#' @return list of character vectors (one per row)
#' @noRd
.flag_internal_consistency <- function(n_estimations, dispersion, overlap,
                                        diff_mm, opts, measure,
                                        min_info = NULL, max_info = NULL,
                                        min_es = NULL, max_es = NULL,
                                        exp = FALSE, es = NULL,
                                        r_defaulted = NULL, dispersion_log = NULL,
                                        sem_to_es = "log",
                                        min_se = NULL, max_se = NULL,
                                        prop_to_es = "raw",
                                        change_r_free = NULL,
                                        within_handled = NULL,
                                        zero_cell = NULL,
                                        or_table_known = NULL,
                                        prop_edge = NULL,
                                        med_note = NULL,
                                        paired_d_r_free = NULL,
                                        change_d_r_free = NULL,
                                        prop_edge_same = NULL,
                                        r_note = NULL,
                                        user_measure = NULL,
                                        welch_pooled = NULL,
                                        cov_r = NULL,
                                        ratio_conv = NULL,
                                        logreg_rr = NULL,
                                        n_two = NULL,
                                        route_d = NULL,
                                        r_sens_est = NULL,
                                        n_arms = NULL,
                                        e14 = NULL,
                                        e14_notes = NULL,
                                        table_empty = NULL, std_split = NULL) {
  n <- length(n_estimations)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  # E14 without the routes of each row (a direct call): the minimum and the maximum alone
  if (is.null(e14) && n > 0L && !is.null(min_info) && !is.null(max_info)) {
    atv <- function(v, i) if (is.null(v) || length(v) < i) NA_real_ else suppressWarnings(as.numeric(v[i]))
    rd1 <- function(rt, i, what) {
      fr <- if (is.null(route_d) || is.na(rt)) NULL else route_d[[rt]]
      atv(fr[[what]], i)
    }
    rows_mm <- lapply(seq_len(n), function(i) {
      rts <- c(as.character(min_info[i]), as.character(max_info[i]))
      list(routes = rts, v = c(atv(min_es, i), atv(max_es, i)), se = c(atv(min_se, i), atv(max_se, i)),
           lo = c(NA_real_, NA_real_), up = c(NA_real_, NA_real_),
           d = c(rd1(rts[1], i, "d"), rd1(rts[2], i, "d")),
           d_se = c(rd1(rts[1], i, "d_se"), rd1(rts[2], i, "d_se")))
    })
    e14 <- .e14_rows(measure, exp, rows_mm, min_info, max_info,
                     if (is.null(n_arms)) NULL else n_arms$e, if (is.null(n_arms)) NULL else n_arms$n,
                     n_two, opts)
  }
  # what is added to a message when one of its two estimates is converted from a median
  mnote <- function(i) {
    if (!is.null(med_note) && length(med_note) >= i && !is.na(med_note[i])) med_note[i] else ""
  }
  handled <- function(what, i) {
    v <- within_handled[[what]]
    !is.null(v) && length(v) >= i && isTRUE(v[i])
  }
  # three decimals, or two significant digits for an SE that would print as 0.000
  fmt_se <- function(v) {
    if (v >= 0.0005) format(round(v, 3), nsmall = 3, scientific = FALSE, trim = TRUE)
    else format(signif(v, 2), scientific = FALSE, trim = TRUE)
  }
  # routes whose standard error is built with the pre-post correlation (E10): .route_uses_r()

  # md, mdw and nnt are in the study's own units (points on an instrument, patients),
  # so a fixed threshold in SD units is meaningless for them: E1/E3 fired on a 0.35%
  # discrepancy between two md routes on a scale of ~1130 and were unreachable on a
  # 0-1 instrument, and told an NNT that two routes may not differ by one patient.
  # D1 already refuses a floor for exactly these measures. E1 and E3 are skipped for
  # them; E2/E2b, which are scale-free, still run (AUDIT-2026-09-07).
  # An SEM on sem_to_es = "raw" is in score points too. On the default log scale a
  # difference between two routes is the log of their ratio, which is unit-free, and
  # the fallback thresholds read as ratios: E1 at 0.5 is a route 1.65x off the median,
  # E3 at 1.0 two routes 2.7x apart, which is where an SDC95 entered as an SEM lands.
  arbitrary_units <- measure %in% c("md", "mdw", "nnt") ||
    (identical(measure, "sem") && identical(sem_to_es, "raw"))
  diff_max <- if (measure %in% c("d", "g", "dw", "gw")) {
    opts$diff_max_smd
  } else if (measure %in% c("r", "rp")) {
    # rp is on the same bounded [-1, 1] scale as r, so the r threshold is the right
    # one; the SMD fallback it used before is 3.33x looser (1.00 vs 0.30), which made
    # E3 effectively unreachable for a partial-correlation pool. "z"/"zp" deliberately
    # stay on the fallback -- z is already there, and moving one of the Fisher-scale
    # pair without the other would be worse than leaving both.
    opts$diff_max_r
  } else if (measure %in% c("logor", "logrr", "logirr", "loghr")) {
    opts$diff_max_logor
  } else {
    opts$diff_max_smd  # fallback
  }

  dispersion_max <- if (measure %in% c("d", "g", "dw", "gw")) {
    opts$dispersion_max_smd
  } else if (measure %in% c("r", "rp")) {
    opts$dispersion_max_r
  } else if (measure %in% c("logor", "logrr", "logirr", "loghr")) {
    opts$dispersion_max_logor
  } else {
    opts$dispersion_max_smd  # fallback
  }

  # recompute diff and dispersion on the log scale when exp = TRUE
  log_measures <- c("logor", "logrr", "logirr", "loghr")
  on_exp_scale <- isTRUE(exp) && measure %in% log_measures

  # all rows min ~ -max: direction convention, skip E flags
  all_reversed <- isTRUE(opts$ignore_sign_reversal) &&
    .rows_all_reversed(n_estimations, min_es, max_es, on_exp_scale)

  for (i in seq_len(n)) {
    # a row of one estimate is not read, unless E14 reads it: under z a route with a d and no z
    # (its biserial correlation above 1) is no estimate of the row, and is read by E14 (eD-08)
    if ((is.na(n_estimations[i]) || n_estimations[i] < 2) &&
        !(!is.null(e14) && length(e14$on) >= i && isTRUE(e14$on[i]))) next
    mi <- if (!is.null(min_info)) as.character(min_info[i]) else NA_character_
    ma <- if (!is.null(max_info)) as.character(max_info[i]) else NA_character_
    # the routes of the change read no correlation under the change-SD standardizer (morris_dz) or
    # for a raw mean difference (.route_uses_r()): one reading for E10 and for the r note of E2 / E2b
    # below (bA-04 of the verification of 2026-11-27: the note kept to two change routes under
    # morris_dz, read without these two arguments)
    r_free_row <- measure %in% c("md", "mdw") ||
      (!is.null(change_r_free) && length(change_r_free) >= i && isTRUE(change_r_free[i]))
    pd_r_free_row <- !is.null(paired_d_r_free) && length(paired_d_r_free) >= i && isTRUE(paired_d_r_free[i])
    cd_r_free_row <- !is.null(change_d_r_free) && length(change_d_r_free) >= i && isTRUE(change_d_r_free[i])
    # the route that gives back each value the user entered on this row (.e14_rows(), dA-01), read
    # by the exemptions that go by route name (E1, E2, E2b, E3, and E10 below)
    tw_i <- if (!is.null(e14$twin) && length(e14$twin) >= i) e14$twin[[i]] else NULL
    as_rt <- function(rt) {
      if (!is.na(rt) && .is_pooled_label(rt)) return(.pooled_route(rt))
      if (is.null(tw_i) || is.na(rt) || !rt %in% names(tw_i)) rt else unname(tw_i[[rt]])
    }
    # whether one end of a pair is of binary origin: a route by its name, a value the user entered by
    # the type it was entered as, a blank label being the measure analysed (read by the minimum
    # difference of E2 / E2b under the log odds ratio, cA-05)
    end_binary <- function(rt) {
      if (is.na(rt)) return(FALSE)
      sc <- if (identical(rt, "user_input_crude")) "crude" else if (identical(rt, "user_input_adj")) "adj" else NA_character_
      if (is.na(sc)) return(.route_binary(rt))
      v <- if (is.null(user_measure)) NULL else user_measure[[sc]]
      ty <- if (is.null(v) || length(v) < i) NA_character_ else as.character(v[i])
      if (is.na(ty) || !nzchar(ty)) measure %in% log_measures else .user_type_binary(ty)
    }
    # whether one end of a pair is a correlation the study reports, or a value the user entered as a
    # correlation (a blank label being the measure analysed): read by the minimum difference of E2 /
    # E2b under r and z (Q-R1-1 of lot 2 of 2.0.2)
    end_cor <- function(rt) {
      if (is.na(rt)) return(FALSE)
      sc <- if (identical(rt, "user_input_crude")) "crude" else if (identical(rt, "user_input_adj")) "adj" else NA_character_
      if (is.na(sc)) return(.route_cor_input(rt))
      v <- if (is.null(user_measure)) NULL else user_measure[[sc]]
      ty <- if (is.null(v) || length(v) < i) NA_character_ else as.character(v[i])
      if (is.na(ty) || !nzchar(ty)) measure %in% c("r", "z", "rp", "zp") else .user_type_cor(ty)
    }

    # E10: precision disagreement between the two routes. E2/E2b leave a disagreement
    # that is only in the standard errors to D2, F1, F2 and A6 (identical_est, z_small
    # below), and none of those compares the SEs of two routes of ONE row. Yet on a raw
    # mean difference an SE taken for an SD leaves the estimate where it was and moves
    # its precision by sqrt(n): MD -2.8 [-10.93, 5.33] (SE 4.148) entered beside means
    # of 162.98 (SE 10.24) and 165.75 (SE 12.47) at n = 15 per arm, whose MD is -2.77
    # with an SE of 16.136, raised nothing, the published interval being four times too
    # narrow (audit 2026-10). Variance conventions do not all stay under the ratio of 2
    # (an earlier version of this comment said they did), and three pairs are not compared
    # or not compared as they stand (2026-11-02, each measured on correct data):
    #  - a binary route (a 2x2 table, its statistics, an OR / RR / RD, or a user entry of
    #    one) against a continuous one: dichotomising an outcome costs precision, 2.2 times
    #    the SE of the means at a control event rate of 5% (2.8 at 3%), as F2 already
    #    allows for a d derived from a 2x2;
    #  - a conversion at a fixed baseline risk (an RD from an OR or an RR, an OR or RR from
    #    an RD, the user entries of the same) against any other route: the delta method
    #    holds the baseline risk fixed, and against the binomial SE of the same table the
    #    ratio is sqrt(TR(1 - TR) / (BR(1 - BR))), 3.6 at 50/100 against 2/100;
    #  - for md, a Welch SE (means_sd, means_se, means_ci) against another route: the ratio
    #    of the Welch SE to the pooled-SD SE of the row's arms (up to their SD ratio under
    #    unbalanced arms, 2.2 at n 10 / 100 and SD 3 / 1) is divided out, and the pair is
    #    reported only when the ratio is past the threshold under both conventions.
    # Not read where one of the two routes builds its SE with an imputed pre-post
    # correlation (the ratio then measures that assumption), for the SEM (its routes are
    # routinely different estimands, see E2 below) and for the NNT (its SE is
    # RD_SE / RD^2, so two routes whose risk differences differ a little have SEs that
    # differ a lot). Nor for the ICC, whose one computed SE is the closed form that the
    # agreement type (the default) is known to make 1.4 to 6.8 times too small as n grows
    # (the note on agreement ICCs gives the figures): a correct interval entered beside it
    # would be reported. Nor where the LARGER of the two SEs comes from a p-value: a p-value
    # is often printed as a bound (p < 0.001, entered 0.001), and the SE of a route that
    # divides the estimate by its quantile is then an upper bound -- 8.8 times the SE of
    # the pre/post SDs on a row of the validation set (a change of 124 with p < 0.001 at
    # n = 100). With the smaller SE, a p-value route is evidence like any other. The
    # same holds for the odds ratio entered alone with its cases and controls: without
    # the two arm sizes its variance is an average over the tables those margins allow,
    # up to 1.5 times the exact SE at n = 100, 1.9 times at n = 1000 and 2.1 times at
    # n = 8000 on correct tables.
    # Independent of the sign convention, hence above the all_reversed skip.
    # Two legitimate causes remain and are named in the message (simulated, audit
    # 2026-10-11): an interval adjusted for clustering is sqrt(design effect) wider than
    # the summary data give (3% of trials flagged under a design effect of 2, 32% from 2
    # to 4, 97% from 4), and a 2x2 table with an empty cell has the SE of its continuity
    # correction (0.5 in every cell here: 1.4 times that of 1, 0.47 times that of 0.1,
    # 0.15 times that of 0.01, up to 3.2 times away from Peto's). Intervals of a
    # proportion near 0 or 1 stay under the threshold (Wilson 1.40, exact 1.41,
    # Agresti-Coull 1.67, logit 1.77 at most), except the arcsine one with no event.
    # Nor for a proportion with no event or with events only: its standard error is that
    # of the continuity correction or of the interval method and of nothing else (the
    # arcsine interval is 2.9 times the corrected one at 0 or n events, always).
    if (!measure %in% c("sem", "nnt", "icc") &&
        !(!is.null(prop_edge) && length(prop_edge) >= i && isTRUE(prop_edge[i])) &&
        !is.null(min_se) && !is.null(max_se) && length(min_se) >= i && length(max_se) >= i &&
        is.finite(min_se[i]) && is.finite(max_se[i]) && min_se[i] > 0 && max_se[i] > 0 &&
        !is.na(mi) && !is.na(ma) && mi != ma) {
      r_imputed <- !is.null(r_defaulted) && length(r_defaulted) >= i && isTRUE(r_defaulted[i])
      uses_r <- any(.route_uses_r(c(mi, ma), r_free_row, pd_r_free_row, cd_r_free_row))
      se_ratio <- max(min_se[i], max_se[i]) / min(min_se[i], max_se[i])
      wider <- if (min_se[i] >= max_se[i]) mi else ma
      pval_bound <- grepl("pval", wider, fixed = TRUE) ||
        (identical(wider, "or") &&
           !(!is.null(or_table_known) && length(or_table_known) >= i && isTRUE(or_table_known[i])))
      # the table of each route of the pair: the cells of the row for a 2x2 route, the record of
      # the route for a phi or chi-square one (the table it rebuilt, I-G1; eF-06 of the
      # verification of 2026-11-23: the table 0/121 against 7/45 entered by its chi-square kept
      # the threshold of 2)
      empty_rt10 <- function(rt) {
        if (!is.null(table_empty) && rt %in% names(table_empty)) {
          return(length(table_empty[[rt]]) >= i && isTRUE(table_empty[[rt]][i]))
        }
        grepl("^2x2", rt) && !is.null(zero_cell) && length(zero_cell) >= i && isTRUE(zero_cell[i])
      }
      empty_cell <- empty_rt10(mi) || empty_rt10(ma)
      # A table with an empty cell carries the SE of its continuity correction: 0.5 in
      # every cell here, up to 2.8 times that of Sweeting's correction and 3.2 times
      # Peto's on correct tables. Its threshold is its own (3 by default: simulated,
      # Sweeting 6.3% -> 0 and Peto 17.3% -> 1.8% of correct tables, the two errors of the
      # audit set, at 4.8 and 5.1, kept).
      thr10 <- if (empty_cell && !is.null(opts$se_route_ratio_max_empty_cell)) {
        opts$se_route_ratio_max_empty_cell
      } else opts$se_route_ratio_max
      # Under md two median routes of one row (a value the user entered read as the route that gives
      # it back) rebuild their SDs from different summaries of one sample, the quartiles and the
      # range, which skewed scores set apart: 19 to 66% of correct rows of very skewed scores were
      # reported at 2. They take the threshold of a table with an empty cell, until a check of the
      # range against the interquartile range reads the range itself (cA-06 of the verification of
      # 2026-11-26, A, decided by the maintainer on 2026-11-27)
      if (identical(measure, "md") && !is.null(opts$se_route_ratio_max_empty_cell) &&
          grepl("^med_", as_rt(mi)) && grepl("^med_", as_rt(ma))) {
        thr10 <- max(thr10, opts$se_route_ratio_max_empty_cell)
      }
      # the four pairs of the comment above (2026-11-02)
      um10 <- function(rt) {
        sc <- if (identical(rt, "user_input_crude")) "crude" else
          if (identical(rt, "user_input_adj")) "adj" else NA_character_
        v <- if (is.na(sc) || is.null(user_measure)) NULL else user_measure[[sc]]
        if (is.null(v) || length(v) < i) NA_character_ else v[i]
      }
      binary10 <- function(rt) {
        um <- um10(rt)
        if (!is.na(um)) .user_type_binary(um) else .route_binary(rt)
      }
      # the row's conversion between odds and risk ratios (per row column, else argument)
      conv10 <- function(nm) {
        v <- if (is.null(ratio_conv)) NULL else ratio_conv[[nm]]
        if (is.null(v) || length(v) < i) NA_character_ else as.character(v[i])
      }
      fixed_br10 <- function(rt) {
        um <- um10(rt)
        if (identical(measure, "rd")) {
          if (!is.na(um)) um %in% c("or", "logor", "rr", "logrr") else grepl("^(or|logreg|rr)", rt)
        } else if (measure %in% c("logor", "logrr")) {
          # an RD converted at a fixed baseline risk, and (audit 2026-11-02b, B-07) an OR
          # and an RR converted into each other by Zhang & Yu's method (or_to_rr /
          # rr_to_or = "grant"), whose interval holds the baseline risk fixed too: its SE
          # is (1 - p1) times the Woolf SE, against the table's Katz SE (2.4 times apart
          # on a correct 50/50 against 95/5 table). "transpose" is not such a
          # conversion and stays compared.
          # The logistic-regression route carries an RR on a row with rr / logrr and no
          # or / logor (es_from_logreg_t()), an OR otherwise: it is classed by the ratio it
          # carries, not by its name (audit 2026-11-06, nE-01: under or + grant a logreg_t
          # carrying an RR was compared, under rr + grant one carrying a native RR was not).
          lr_rr <- identical(rt, "logreg_t") && !is.null(logreg_rr) &&
            length(logreg_rr) >= i && isTRUE(logreg_rr[i])
          from_other <- if (identical(measure, "logrr")) {
            identical(conv10("or_to_rr"), "grant") &&
              (if (!is.na(um)) um %in% c("or", "logor") else
                (grepl("^or", rt) || (identical(rt, "logreg_t") && !lr_rr)))
          } else {
            identical(conv10("rr_to_or"), "grant") &&
              (if (!is.na(um)) um %in% c("rr", "logrr") else (grepl("^rr_", rt) || lr_rr))
          }
          (if (!is.na(um)) um %in% c("rd", "nnt") else grepl("^rd_", rt)) || from_other
        } else FALSE
      }
      not_same_kind <- (binary10(mi) != binary10(ma)) || (fixed_br10(mi) != fixed_br10(ma))
      # Nor an endpoint route against a route of the change (wF-05 and NF-8 of the audits of 2026-11-02
      # and 2026-12-04; 2.0.3, the false alarms of pre/post rows): the ratio of their SEs depends on the
      # pre-post correlation and on the SDs after and before, without any error (up to 99.6% of
      # correct rows of 200 per group past the threshold once the true correlation was entered). Nor,
      # under the baseline or average-SD standardizer, a pre/post means route against another route of
      # the change, two standardizations of one change (eG-03; 58% of correct rows of 50 per group at
      # r = 0.95). A value the user entered is read as the route that gives it back; one that no route
      # gives back keeps the comparison
      plan10 <- function(rt) {
        r0 <- as_rt(rt)
        if (is.na(r0) || grepl("^user_input", r0)) NA else r0 %in% .e14_change_routes()
      }
      if (measure %in% c("d", "g", "md", "r", "z", "logor")) {
        if (isTRUE(plan10(mi) != plan10(ma))) not_same_kind <- TRUE
        pp10 <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
        if (!is.null(std_split) && length(std_split) >= i && isTRUE(std_split[i]) &&
            isTRUE(plan10(mi)) && isTRUE(plan10(ma)) && xor(as_rt(mi) %in% pp10, as_rt(ma) %in% pp10)) {
          not_same_kind <- TRUE
        }
      }
      se_ratio_eff <- se_ratio
      # md: a route that adds the two arm variances (Welch) beside one built on the pooled
      # SD differs from it by the ratio of the two SEs on the same SDs, which is divided
      # out (the pair is reported only past the threshold under both readings). The
      # ratio is the one of the SDs each Welch route reads (audit 2026-11-02b, F-01: the
      # plot and median routes, and the ANCOVA means routes in the adjusted scope, were
      # left out of the 2026-11-02 correction).
      # A crude and an adjusted route of one row (they meet only under split_adjusted =
      # FALSE): the ANCOVA routes multiply the sampling variance by 1 - R^2 (Cooper eq.
      # 12.26), so the two SEs differ by 1 / sqrt(1 - R^2) on correct data, 2.2 at R = 0.9
      # (audit 2026-11-02b, F-14). The adjusted SE is divided by sqrt(1 - R^2) first, as
      # F1 scales its floor; without the row's cov_outcome_r the two are not compared.
      # For d and g, eq. 12.26 multiplies the leading term of the variance by 1 - R^2 and
      # leaves d^2 / (2N) as it is: dividing the whole SE by sqrt(1 - R^2) inflated that
      # term too, and correct crude / ANCOVA pairs were reported from R = 0.95 with d = 2
      # (audit 2026-11-06, nE-07). The adjusted SE is brought back as
      # sqrt((se^2 - es^2 / (2N)) / (1 - R^2) + es^2 / (2N)), which gives the crude SE on
      # correct data, es being the adjusted route's own estimate and N = n_exp + n_nexp
      # (the whole SE is divided where N is unknown, and for the other measures).
      # The same holds for a log odds ratio converted from an adjusted SMD (an ANCOVA
      # route, an adjusted SMD route, or a user d or g in the adjusted scope): its variance
      # is pi^2 / 3 times that of d, so the d^2 / (2N) term is logor^2 / (2N) on the log OR
      # scale and the formula carries over unchanged. Not for an adjusted odds ratio entered
      # as such (a logistic model), whose variance has no such term (maintainer, 2026-11-06).
      # The same holds for a correlation or a Fisher's z converted from an adjusted SMD
      # (audit 2026-11-07, mE-01): .smd_to_cor() multiplies the variance of r (and of z)
      # by vd / vd_crude, so at one d the variance of the adjusted r is that of the crude r
      # times ((1 - R^2) L + d^2 / (2N)) / (L + d^2 / (2N)), exactly the ratio of the two
      # variances of d. The adjusted SE is therefore brought back by the factor that
      # brings back the SE of its own d (`route_d`, the d and d_se of each route), and
      # correct crude / ANCOVA pairs are no longer reported under r and z (they were from
      # R = 0.9 at d = 2). A user r or z entered in the adjusted scope keeps the division
      # of its whole SE, as an adjusted odds ratio entered as such.
      adj10 <- function(rt) .route_adjusted(rt)
      se_mi_c <- min_se[i]; se_ma_c <- max_se[i]
      to_crude10 <- function(se_a, es_a, R, rt) {
        N <- if (!is.null(n_two) && length(n_two) >= i) suppressWarnings(as.numeric(n_two[i])) else NA_real_
        smd_lead <- measure %in% c("d", "g") ||
          (identical(measure, "logor") &&
             (!identical(rt, "user_input_adj") || isTRUE(um10(rt) %in% c("d", "g"))))
        cor_lead <- measure %in% c("r", "z") && !is.null(route_d) &&
          (!identical(rt, "user_input_adj") || isTRUE(um10(rt) %in% c("d", "g")))
        if (on_exp_scale) es_a <- if (is.finite(es_a) && es_a > 0) log(es_a) else NA_real_
        if (smd_lead && is.finite(N) && N > 0 && is.finite(es_a)) {
          lead <- se_a^2 - es_a^2 / (2 * N)
          if (is.finite(lead) && lead > 0) return(sqrt(lead / (1 - R^2) + es_a^2 / (2 * N)))
        }
        if (cor_lead && is.finite(N) && N > 0) {
          fr <- route_d[[rt]]
          d_a <- if (is.null(fr$d) || length(fr$d) < i) NA_real_ else fr$d[i]
          dse_a <- if (is.null(fr$d_se) || length(fr$d_se) < i) NA_real_ else fr$d_se[i]
          if (is.finite(d_a) && is.finite(dse_a) && dse_a > 0) {
            lead <- dse_a^2 - d_a^2 / (2 * N)
            if (is.finite(lead) && lead > 0) {
              return(se_a * sqrt(lead / (1 - R^2) + d_a^2 / (2 * N)) / dse_a)
            }
          }
        }
        se_a / sqrt(1 - R^2)
      }
      adj_back10 <- FALSE
      if (adj10(mi) != adj10(ma)) {
        R10 <- if (!is.null(cov_r) && length(cov_r) >= i) cov_r[i] else NA_real_
        if (is.finite(R10) && abs(R10) < 1) {
          adj_back10 <- TRUE
          if (adj10(mi)) {
            se_mi_c <- to_crude10(min_se[i], if (!is.null(min_es) && length(min_es) >= i) min_es[i] else NA_real_, R10, mi)
          } else {
            se_ma_c <- to_crude10(max_se[i], if (!is.null(max_es) && length(max_es) >= i) max_es[i] else NA_real_, R10, ma)
          }
        } else {
          not_same_kind <- TRUE
        }
      }
      ratio10 <- function(a, b) max(a, b) / min(a, b)
      se_ratio_eff <- ratio10(se_mi_c, se_ma_c)
      welch_used10 <- FALSE
      welch10 <- if (is.list(welch_pooled)) names(welch_pooled) else c("means_sd", "means_se", "means_ci")
      if (identical(measure, "md") && !is.null(welch_pooled) && xor(mi %in% welch10, ma %in% welch10)) {
        w_rt <- if (mi %in% welch10) mi else ma
        w_v <- if (is.list(welch_pooled)) welch_pooled[[w_rt]] else welch_pooled
        w_i <- if (is.null(w_v) || length(w_v) < i) NA_real_ else w_v[i]
        if (is.finite(w_i) && w_i > 0) {
          se_mi <- se_mi_c / if (mi %in% welch10) w_i else 1
          se_ma <- se_ma_c / if (ma %in% welch10) w_i else 1
          r_w <- ratio10(se_mi, se_ma)
          if (r_w < se_ratio_eff) {
            se_ratio_eff <- r_w
            welch_used10 <- TRUE
          }
        }
      }
      # The ratio printed is the one compared with the threshold (audit 2026-11-07, mE-02):
      # the raw ratio of the two SEs shown read "ratio 1.0 (threshold: 2)" on a flagged
      # row once the adjusted SE had been brought back to the crude scale. When the two
      # differ, the message says what was done to the SEs it shows.
      how10 <- c(
        if (adj_back10 && abs(se_ratio_eff - se_ratio) > 1e-9 * se_ratio)
          "the adjusted SE is brought back to the scale of the crude one with cov_outcome_r",
        if (welch_used10)
          "the difference between a Welch and a pooled-SD standard error is set aside")
      how10 <- if (length(how10)) paste0(" once ", paste(how10, collapse = " and ")) else ""
      if (!(r_imputed && uses_r) && !pval_bound && !not_same_kind && se_ratio_eff >= thr10) {
        flags[[i]] <- c(flags[[i]], paste0(sprintf(paste0(
          "[DISCORDANT] Precision disagreement between estimates: SE = %s (%s) vs %s (%s)%s, ",
          "ratio %.1f%s (threshold: %s) - one interval is far too narrow or too wide for the ",
          "other: an SE entered as an SD, a CI read as a range, a wrong sample size, an ",
          "interval that does not belong to this estimate, or an interval adjusted for a ",
          "design the summary data do not show (clustering)%s"),
          fmt_se(min_se[i]), mi, fmt_se(max_se[i]), ma,
          if (isTRUE(exp) && measure %in% c("logor", "logrr", "logirr", "loghr"))
            " on the log scale" else "",
          se_ratio_eff, how10, format(thr10, trim = TRUE),
          if (empty_cell) paste0(". The 2x2 table has an empty cell: its standard error is ",
                                 "that of the continuity correction, 0.5 in every cell here")
          else ""), mnote(i)))
      }
    }
    if (all_reversed) next

    # r-sensitivity note for the SE/CI-driven checks (E2/E2b). E1/E3 compare point
    # estimates, r-invariant on the pre/post means routes under the default Bonett SMD, but
    # not on the mean-change and paired routes, standardized by the change SD and brought
    # back with r: they get the note where one of the two estimates comes from such a route
    # (r_sens_est, built by the caller; broad audit of 59f8bb0, hH-03)
    rsuf <- if (!is.null(r_defaulted) && length(r_defaulted) >= i) {
      .r_sensitive_note(r_defaulted[i], r_note)
    } else {
      ""
    }
    rsuf0 <- rsuf
    skip_sp <- FALSE
    # the values of the pair the checks of one estimand read: the minimum and the maximum,
    # or, on a row whose minimum and maximum are two estimands, its pairs of one plan (E14)
    lo_es_i <- if (!is.null(min_es) && length(min_es) >= i) min_es[i] else NA_real_
    hi_es_i <- if (!is.null(max_es) && length(max_es) >= i) max_es[i] else NA_real_
    lo_se_i <- if (!is.null(min_se) && length(min_se) >= i) min_se[i] else NA_real_
    hi_se_i <- if (!is.null(max_se) && length(max_se) >= i) max_se[i] else NA_real_
    ov_i <- overlap[i]; disp_i <- dispersion[i]; diff_i <- diff_mm[i]; nest_i <- n_estimations[i]
    dlog_i <- if (!is.null(dispersion_log) && length(dispersion_log) >= i) dispersion_log[i] else NA_real_
    rs_i <- !is.null(r_sens_est) && length(r_sens_est) >= i && isTRUE(r_sens_est[i])
    mn_i <- mnote(i)
    # on a row whose minimum and maximum are two estimands, the pair the four checks read is a pair
    # of one plan, named with its plan and its two routes (eA-04, A, decided by the maintainer on
    # 2026-11-25); NULL elsewhere (the minimum and the maximum of the row)
    lab_i <- NULL

    # E14: the min and the max route estimate two different things, an endpoint difference and a
    # difference of changes (the baseline difference between the groups apart), or a difference
    # of means and one rebuilt from medians (the gap between the mean the route rebuilds and the
    # sample mean apart). High dispersion, Zero and Low CI overlap and Large min-max difference
    # compared them at thresholds made for two routes of one estimand: 23% of correct trials of
    # 5 to 20 per group were "High dispersion" under g, 30 to 42% of correct rows with means and
    # medians "Low CI overlap" (QH14 and QH16 of the broad audit of 59f8bb0, hH-04, hH-08). One
    # message names the two estimands instead and fires only beyond what chance gives between
    # them (.e14_rows(): the pair, its chance SD and the threshold). The four checks then read
    # the pairs of one plan of the row (fD-02 of the verification of 2026-11-22: a route that
    # differs from another route of its own plan is still compared with it), none when the row
    # has none. Under d, g, md, r, z and the log odds ratio (the last three on the d of the two
    # routes, fD-04). A value the user entered keeps the four checks unless a route of the row
    # gives it back at its printing (fD-06): on the bench of metaDETECT, a printed g against a
    # change route was called "endpoint" otherwise.
    e14_on <- if (!is.null(e14) && length(e14$on) >= i) e14$on[i] else NA
    # a row of one plan whose minimum and maximum the checks do not compare (a binary and a
    # continuous route, two standardizations of one change: eD-09, eG-03) reads its pairs of
    # routes they compare, as a row of two plans does, without E14
    e14_split <- !is.null(e14$split) && length(e14$split) >= i && isTRUE(e14$split[i])
    nt <- function(nm) {
      v <- if (is.null(e14_notes)) NULL else e14_notes[[nm]]
      if (is.null(v) || length(v) < i) NULL else v[i]
    }
    if (isTRUE(e14_on) || e14_split) {
      if (isTRUE(e14_on) && is.finite(e14$z[i]) && is.finite(e14$thr[i]) && e14$z[i] > e14$thr[i]) {
        rs_e14 <- nt("r_sens_pair")
        if (is.null(rs_e14)) rs_e14 <- rs_i
        mn_e14 <- nt("med_pair")
        if (is.null(mn_e14) || is.na(mn_e14)) mn_e14 <- mn_i
        flags[[i]] <- c(flags[[i]], paste0(
          .e14_message(e14, i, measure, on_exp_scale), if (isTRUE(rs_e14)) rsuf else "", mn_e14))
      }
      if (!is.finite(e14$sp$n[i]) || e14$sp$n[i] < 2) {
        skip_sp <- TRUE
      } else {
        mi <- e14$sp$min_info[i]; ma <- e14$sp$max_info[i]
        lo_es_i <- e14$sp$min_es[i]; hi_es_i <- e14$sp$max_es[i]
        lo_se_i <- e14$sp$min_se[i]; hi_se_i <- e14$sp$max_se[i]
        ov_i <- e14$sp$overlap[i]; disp_i <- e14$sp$disp[i]; dlog_i <- e14$sp$disp_log[i]
        diff_i <- e14$sp$diff[i]; nest_i <- e14$sp$n[i]
        lab_i <- list(pair = .e14_plan_words(e14$sp$plan[i], "pair"),
                      disp = .e14_plan_words(e14$sp$disp_plan[i], "set"))
        rs_sp <- nt("r_sens_sp")
        rs_i <- isTRUE(rs_sp)
        mn_sp <- nt("med_sp")
        mn_i <- if (is.null(mn_sp) || is.na(mn_sp)) "" else mn_sp
      }
    } else if (!is.null(e14$mm) && length(e14$mm$n) >= i && is.finite(e14$mm$n[i])) {
      # a row of one plan with a value a route represents, read as without that value: its
      # minimum, maximum and dispersion are those of the other routes (cA-08 of the verification
      # of 2026-11-26: the value at an end was opposed to the route that gives it back)
      if (e14$mm$n[i] < 2) {
        skip_sp <- TRUE
      } else {
        mi <- e14$mm$min_info[i]; ma <- e14$mm$max_info[i]
        lo_es_i <- e14$mm$min_es[i]; hi_es_i <- e14$mm$max_es[i]
        lo_se_i <- e14$mm$min_se[i]; hi_se_i <- e14$mm$max_se[i]
        ov_i <- e14$mm$overlap[i]; disp_i <- e14$mm$disp[i]; dlog_i <- e14$mm$disp_log[i]
        diff_i <- e14$mm$diff[i]; nest_i <- e14$mm$n[i]
        rs_i <- isTRUE(nt("r_sens_mm"))
        mn_mm <- nt("med_mm")
        mn_i <- if (is.null(mn_mm) || is.na(mn_mm)) "" else mn_mm
      }
    }
    # The r note of E2 / E2b names the correlation the standard errors of a pre-post route are built
    # with: a pair of two routes that read none (two endpoint routes, a value the user entered
    # beside one) reads none, on the minimum and the maximum of the row as on a pair of one plan
    # (cA-09 of the verification of 2026-11-26). Two ends not named (a direct call without the
    # routes) keep the note. The routes of the change read none under the change-SD standardizer
    # (morris_dz) or for a raw mean difference, as E10 reads them (r_free_row, bA-04)
    if (!is.na(mi) && !is.na(ma) && !any(.route_uses_r(c(mi, ma), r_free_row, pd_r_free_row, cd_r_free_row))) rsuf <- ""
    # a mean-change route called again with the pooled SD and the t or F of the changes read the same
    # correlation (yA-01): their gap does not depend on it
    if (any(.is_pooled_label(c(mi, ma)))) { rsuf <- ""; rs_i <- FALSE }

    # E1, E2, E2b and E3 on one pair of routes (the minimum and the maximum, a pair of one plan,
    # or a value of no known plan against one route): the messages, not yet added to the row
    e_four <- function(mi, ma, lo_es_i, hi_es_i, lo_se_i, hi_se_i, ov_i, disp_i, dlog_i, diff_i,
                       nest_i, rs_i, rsuf, mn_i, as_one_plan = FALSE, lab = NULL) {
    out_e <- character(0)
    # min/max method suffix for cross-method flags; a pair of one plan (or a value of no plan
    # against one route) is named by its two routes (eA-04)
    mmsuf <- if (is.null(lab)) .minmax_suffix(mi, ma) else paste0(" - ", mi, " and ", ma)
    rsuf_est <- if (rs_i) rsuf else ""
    # the exemptions below read the route of each end of the pair by its name, and a value the user
    # entered that a route gives back as that route (its twin, .e14_rows(); dA-01 of the
    # verification of 2026-11-25: a value the quartile route gives back was opposed to the range
    # route as two median routes are not)
    mi_r <- as_rt(mi); ma_r <- as_rt(ma)
    # two median routes are two estimators of one mean from the same quantiles: E1 and E3 do not
    # oppose them, as E2b does not (eA-08, A, decided by the maintainer on 2026-11-25), and E2 does
    # not under the standardized measures (dH-04, yes, decided by the maintainer on 2026-11-26: the
    # two d divide by two rebuilt SDs, the quartile one and the range one, and on correct rows of
    # 1000 per group skewed scores gave "Zero CI overlap" on 8 to 40% of them), nor under the log
    # odds ratio, which the two routes give by their d (cA-01 of the verification of 2026-11-26,
    # yes, decided by the maintainer on 2026-11-27); E2 still reads them under md, where it gave no
    # false alarm. On a row of two plans E1 reads the dispersion .e14_rows() gave, which leaves them
    # out already
    med_pair <- !is.na(mi_r) && !is.na(ma_r) && grepl("^med_", mi_r) && grepl("^med_", ma_r)
    med_e2 <- med_pair && !is.null(measure) && measure %in% c("d", "g", "r", "z", "logor")

    # Working values on the threshold's (log) scale
    disp_work <- disp_i
    diff_work <- diff_i
    scale_note <- ""
    if (on_exp_scale) {
      scale_note <- " (log scale)"
      diff_work <- if (!is.na(lo_es_i) && !is.na(hi_es_i) &&
                       is.finite(lo_es_i) && is.finite(hi_es_i) &&
                       lo_es_i > 0 && hi_es_i > 0) {
        log(hi_es_i) - log(lo_es_i)
      } else {
        NA_real_
      }
      # `dispersion` arrives on the NATURAL scale, and the old delta approximation
      # divided it by the hierarchy-SELECTED estimate rather than by the median it was
      # measured around. That is not the quantity the message names, the error factor
      # median/es_selected is unbounded (measured 1.5x on a realistic 2x2 + means_sd
      # row, 3.9x on v = c(3, 30)), it runs in both directions -- a large selected
      # estimate hides a genuine discordance -- and it is not invariant under swapping
      # the exposure and reference codings, which is the one thing the log scale is
      # there to give. Two replacements, in order of exactness:
      #   k = 2: max|v - median(v)| of two values IS half their range, so the log-scale
      #          dispersion is exactly diff_work/2. This also restores the E1 == E3
      #          identity at k = 2 that this file documents.
      #   k > 2: the per-method values are not carried here, so keep a delta form but
      #          centre it on sqrt(min max), the geometric mean, which is
      #          reversal-invariant and independent of which estimate was selected.
      #          (Exactness for k > 2 needs .dispersion_stat(log(v)) computed where the
      #          per-method values live, in .generate_df().)
      disp_work <- if (!is.na(dlog_i) && is.finite(dlog_i)) {
        # exact: .dispersion_stat(log(v)), computed in .generate_df() where the
        # per-method values live (by .e14_rows() for the pairs of one plan)
        dlog_i
      } else if (!is.na(nest_i) && nest_i == 2 &&
                 !is.na(diff_work) && is.finite(diff_work)) {
        # k = 2: max|v - median(v)| of two values IS half their range, so the
        # log-scale dispersion is exactly diff_work/2 without the per-method values.
        diff_work / 2
      } else {
        NA_real_
      }
    }

    # E2/E2b compare the intervals of the min and the max route. When the two point
    # estimates COINCIDE the intervals are concentric and the Jaccard ratio collapses
    # to the ratio of the two SEs, so two routes agreeing to the last digit but built
    # on different variance conventions (Welch vs pooled md, binomial vs delta-method
    # rd) were labelled [DISCORDANT] -- 20-32% of arithmetically exact 2x2 rows
    # (AUDIT-2026-09-07). An SE-only disagreement is D2/F1/F2's job, so E2/E2b are
    # skipped on those rows.
    identical_est <- !is.na(diff_work) && is.finite(diff_work) && abs(diff_work) < 1e-10
    # The routes of one SEM row are routinely different estimands -- a reported
    # test-retest SEM beside SD x sqrt(1 - alpha), which leaves out occasion error, or
    # an agreement SEM beside SD x sqrt(1 - ICC(3,1)) -- and their log-scale intervals
    # are narrow (SE ~ 0.7/sqrt(n)), so the overlap falls under the fence for any real
    # difference between the two designs at a few hundred participants. E1/E3 keep the
    # gross cases (an SDC entered as an SEM is 2.77x off); C11/E9 name the estimands.
    no_overlap_check <- identical_est || identical(measure, "sem") || handled("overlap", i)
    # A proportion with no event (or events only) that was also entered as 0 (or 1): the
    # counts route applies the continuity correction, (0 + 0.5) / (30 + 1) = 0.016, and
    # the two intervals differ by that alone (52% overlap against a Clopper-Pearson
    # interval at 0 of 30). An entered proportion that is not events / n is still read.
    if (!is.null(prop_edge_same) && length(prop_edge_same) >= i && isTRUE(prop_edge_same[i])) {
      no_overlap_check <- TRUE
    }

    # E2/E2b: the smallest difference worth reporting (see .default_flag_options()). With
    # a few hundred participants two intervals can fail to overlap, or overlap little,
    # around estimates that differ in the second decimal: a Spearman rho of 0.764
    # converted to 0.779 beside a published r of 0.79 [0.75, 0.83], n = 300, was a
    # "Low CI overlap 69.72%". The difference is read where the thresholds are stated:
    # the log scale for a ratio, the raw scale for a proportion, and as a share of the
    # larger absolute value for a mean difference, whose units are the study's own.
    min_gap <- if (measure %in% c("d", "g", "dw", "gw")) {
      opts$overlap_min_diff_smd
    } else if (measure %in% c("r", "z") && !is.null(opts$overlap_min_diff_smd) &&
               !end_binary(mi) && !end_binary(ma) && !end_cor(mi) && !end_cor(ma)) {
      # two continuous estimates converted from a standardized mean difference are read at the
      # minimum difference of their d carried onto the correlation: sqrt(2 pi) / 4 = 0.627 is the
      # slope of the biserial correlation in d at d = 0 with equal groups (Q-R1-1 of lot 2 of 2.0.2,
      # decided by the maintainer on 2026-12-01, the rule of cA-05 under the odds ratio). A pair with
      # a correlation the study reports keeps overlap_min_diff_r: there the minimum difference is the
      # smallest error of the correlation that can be seen (a gap of 0.06 between an r of 0.31 at
      # n = 1200 and a review's 0.37 [0.32, 0.42] is a low overlap of 24.85%)
      opts$overlap_min_diff_smd * sqrt(2 * pi) / 4
    } else if (measure %in% c("r", "z", "rp", "zp")) {
      opts$overlap_min_diff_r
    } else if (identical(measure, "logor") && !is.null(opts$overlap_min_diff_smd) &&
               !end_binary(mi) && !end_binary(ma)) {
      # two continuous estimates converted to the log odds ratio (pi / sqrt(3) times their d) are
      # read at the minimum difference of their d (cA-05 of the verification of 2026-11-26, yes,
      # decided by the maintainer on 2026-11-27: the 0.05 of the log odds ratio is 0.028 on the d,
      # and a correct change g printed by the review was reported under or and not under g)
      opts$overlap_min_diff_smd * pi / sqrt(3)
    } else if (measure %in% log_measures) {
      opts$overlap_min_diff_logor
    } else if (identical(measure, "rd") ||
               (identical(measure, "prop") && identical(prop_to_es, "raw"))) {
      opts$overlap_min_diff_prop
    } else if (measure %in% c("md", "mdw") && is.finite(lo_es_i) && is.finite(hi_es_i)) {
      opts$overlap_min_diff_rel * max(abs(lo_es_i), abs(hi_es_i))
    } else {
      0
    }
    # a ratio analysed on the log scale without exp = TRUE is already a log difference
    gap_small <- !is.na(diff_work) && is.finite(diff_work) && !is.na(min_gap) &&
      abs(diff_work) < min_gap
    no_overlap_check <- no_overlap_check || gap_small

    # the routes of a pre-post design: read by the "same design" rule of E2b below (and by E14)
    prepost_e2b <- .e14_change_routes()

    # E1: High dispersion across ES estimates (measure-specific threshold). The dispersion of a
    # row of two plans is that of the estimates of one plan, which the message names (eA-04)
    if (!arbitrary_units && !handled("disp", i) && !(med_pair && is.null(lab)) &&
        !is.na(disp_work) && is.finite(disp_work) && disp_work > dispersion_max) {
      out_e <- c(out_e,
        paste0("[DISCORDANT] High dispersion ",
               if (is.null(lab)) "across estimates" else if (isTRUE(lab$one)) paste("between", lab$pair) else
                 paste("across", lab$disp),
               ": max|ES - median| = ", round(disp_work, 3), scale_note,
               " (threshold: ", dispersion_max, ")", if (isTRUE(lab$one)) mmsuf else "", rsuf_est, mn_i))
    }

    # E2: Zero overlap between min/max CIs (not between two median routes under d, g, r and z)
    if (!no_overlap_check && !med_e2 && !is.na(ov_i) && is.finite(ov_i) && ov_i == 0) {
      out_e <- c(out_e,
        paste0("[DISCORDANT] Zero CI overlap between ",
               if (is.null(lab)) "min and max estimates" else lab$pair, mmsuf, rsuf, mn_i))
    }

    # E2b: Low overlap between min/max CIs. The 85% fence is crossed when two intervals
    # of similar width have centres 0.32 standard errors apart, so E2b fired on 84-98%
    # of clean rows whose routes are not the same estimator (proposal P1, audit
    # 2026-10-07). It now needs (a) estimates that differ by at least a quarter of the
    # standard error of their difference, sqrt(se_min^2 + se_max^2): below that, the
    # mismatch is in the standard errors, which D2/F1/F2/A6 and the within-subject check
    # read; (b) for a between-group SMD or MD, two routes of the same design (two
    # endpoint routes, or two pre-post change routes), since an endpoint and a pre-post
    # effect are different estimands; (c) not two estimators of different summaries of
    # the same data: the quartile- and range-based means and SDs, or a Pearson r and a
    # converted Spearman rho. E2 (no overlap at all) has none of these three conditions;
    # both need the minimum difference above.
    z_small <- FALSE
    if (!is.na(lo_se_i) && !is.na(hi_se_i) && lo_se_i > 0 && hi_se_i > 0 &&
        !is.na(diff_work) && is.finite(diff_work)) {
      z_small <- abs(diff_work) / sqrt(lo_se_i^2 + hi_se_i^2) < 0.25
    }
    # (b) holds for every measure the endpoint and pre/post routes give through their d: r, z
    # and the log odds ratio are conversions of the same two d (broad audit of 59f8bb0,
    # hH-01: 68% of correct rows with endpoint and pre/post data were "Low CI overlap" under
    # r, z and or, 7% under d)
    # (a value of no known plan read against one route is read as if it were of that route's
    # plan: that is the hypothesis its pair tests, Q-M1-7)
    other_design <- !as_one_plan && !is.null(measure) && measure %in% c("d", "g", "md", "r", "z", "logor") &&
      !is.na(mi_r) && !is.na(ma_r) && ((mi_r %in% prepost_e2b) != (ma_r %in% prepost_e2b))
    other_estimator <- !is.na(mi_r) && !is.na(ma_r) &&
      ((grepl("^med_", mi_r) && grepl("^med_", ma_r)) ||
       (any(c(mi_r, ma_r) == "spearman_r") && any(c(mi_r, ma_r) %in% c("pearson_r", "fisher_z"))))
    if (!no_overlap_check && !is.na(ov_i) && is.finite(ov_i) &&
        !z_small && !other_design && !other_estimator &&
        ov_i > 0 && ov_i < opts$overlap_min) {
      out_e <- c(out_e,
        paste0("[DISCORDANT] Low CI overlap between ",
               if (is.null(lab)) "min/max estimates" else lab$pair, ": ",
               # 2 dp, so a value just under the fence never prints AS the fence
               round(ov_i * 100, 2), "% (threshold: ",
               opts$overlap_min * 100, "%)", mmsuf, rsuf, mn_i))
    }

    # E3: Large difference between min and max ES
    if (!arbitrary_units && !handled("diff", i) && !med_pair && !is.na(diff_work) && is.finite(diff_work) &&
        diff_work > diff_max) {
      out_e <- c(out_e,
        paste0(if (is.null(lab)) "[DISCORDANT] Large min-max difference: " else
                 paste0("[DISCORDANT] Large difference between ", lab$pair, ": "),
               round(diff_work, 3), scale_note,
               " (threshold: ", diff_max, ")", mmsuf, rsuf_est, mn_i))
    }
    out_e
    }

    # A value the user entered that no route gives back, on a row whose minimum and maximum are
    # two estimands, or a binary and a continuous route of one plan (dA-04 of the verification of
    # 2026-11-25) (Q-M1-7, decided by the maintainer on 2026-11-23): its estimand is unknown,
    # so it is compared with each plan of the row without presuming one, and reported only where
    # the four checks fire against every plan (against each route of each plan: a plan agrees
    # when one of its routes raises none of them). The messages are those of its nearest pair,
    # the smallest gap, so that even the nearest estimate of the row disagrees with it.
    # on a row of two plans, on a row of one plan split by data type (dA-04), and on a row of one plan
    # whose routes the checks read by group (eA2, `un_mm`)
    e14_un_mm <- !is.null(e14$un_mm) && length(e14$un_mm) >= i && isTRUE(e14$un_mm[i])
    un_i <- if ((isTRUE(e14_on) || e14_split || e14_un_mm) && !is.null(e14$un) && length(e14$un) >= i) e14$un[[i]] else NULL
    if (length(un_i)) {
      nt_un <- function(nm) {
        v <- if (is.null(e14_notes)) NULL else e14_notes[[nm]]
        if (is.null(v) || length(v) < i) NULL else v[[i]]
      }
      un_rs <- nt_un("un_rs"); un_mn <- nt_un("un_mn")
      msgs_u <- lapply(seq_along(un_i), function(k) {
        cd <- un_i[[k]]
        e_four(cd$min_info, cd$max_info, cd$min_es, cd$max_es, cd$min_se, cd$max_se, cd$overlap,
               cd$disp, cd$disp_log, cd$diff, cd$n, isTRUE(un_rs[k]),
               if (any(.route_uses_r(c(cd$min_info, cd$max_info), r_free_row, pd_r_free_row, cd_r_free_row))) rsuf0 else "",
               if (is.null(un_mn) || length(un_mn) < k || is.na(un_mn[k])) "" else un_mn[k],
               as_one_plan = TRUE,
               lab = list(pair = paste("the entered value and", .e14_plan_words(cd$plan, "one")), one = TRUE))
      })
      users_u <- vapply(un_i, function(cd) cd$user, "")
      plans_u <- vapply(un_i, function(cd) cd$plan, "")
      gaps_u <- vapply(un_i, function(cd) cd$gap, 0)
      # every plan of the row votes: one whose routes were none read against the value cannot be
      # shown to disagree, and agrees (eA-03 of the verification of 2026-11-23)
      plans_row <- if (!is.null(e14$un_plans) && length(e14$un_plans) >= i) e14$un_plans[[i]] else NULL
      for (u in unique(users_u)) {
        ku <- which(users_u == u)
        agrees <- tapply(lengths(msgs_u[ku]) == 0L, plans_u[ku], any)
        unread <- setdiff(plans_row, names(agrees))
        # reported when every plan of the row was read against the value and none agrees: on a row
        # of two plans as on a row of one plan split by data type, where that one plan decides
        # (cA-02 of the verification of 2026-11-26: the rule asked for two plans, so a value of
        # another outcome beside the endpoint means and a 2x2 table of the endpoint was read by
        # nothing)
        if (length(agrees) >= 1L && !any(agrees) && !length(unread)) {
          flags[[i]] <- c(flags[[i]], msgs_u[[ku[which.min(gaps_u[ku])]]])
        }
      }
    }
    if (skip_sp) next
    flags[[i]] <- c(flags[[i]], e_four(mi, ma, lo_es_i, hi_es_i, lo_se_i, hi_se_i, ov_i, disp_i, dlog_i,
                                       diff_i, nest_i, rs_i, rsuf, mn_i, lab = lab_i))
  }
  return(flags)
}

#' The words of a plan in the messages of the checks of one estimand (eA-04)
#' @param plan "change", "endpoint" or "median"
#' @param form "pair" (two estimates of the plan), "set" (the estimates of the plan), "one" (an
#'   estimate of the plan)
#' @noRd
.e14_plan_words <- function(plan, form = "pair") {
  plan <- as.character(plan)
  if (length(plan) != 1L || is.na(plan) || !plan %in% c("change", "endpoint", "median")) {
    return(switch(form, pair = "two estimates of one kind", set = "the estimates of one kind",
                  one = "an estimate"))
  }
  switch(form,
         pair = switch(plan, change = "two change estimates", endpoint = "two endpoint estimates",
                       median = "two estimates from medians"),
         set = switch(plan, change = "the change estimates", endpoint = "the endpoint estimates",
                      median = "the estimates from medians"),
         one = switch(plan, change = "a change estimate", endpoint = "an endpoint estimate",
                      median = "an estimate from medians"))
}

#' The message of E14 for row i of .e14_rows()
#' @noRd
.e14_message <- function(e14, i, measure, on_exp_scale) {
  dsg <- isTRUE(e14$design[i]); sm <- isTRUE(e14$summary[i])
  sig <- function(v, k = 4) format(signif(v, k), trim = TRUE, scientific = FALSE)
  med_lab <- c(med_quarts = "the median and quartiles", med_min_max = "the median and range",
               med_min_max_quarts = "the median, quartiles and range")
  rebuilt <- if (sm && !is.na(e14$med_route[i]) && e14$med_route[i] %in% names(med_lab)) {
    paste0("the gap between the mean rebuilt from ", med_lab[[e14$med_route[i]]], " and the sample mean")
  } else "the gap between a mean rebuilt from medians and the sample mean"
  what <- if (dsg && sm) {
    "An endpoint estimate from medians and a change estimate"
  } else if (dsg) "Endpoint and change estimates" else "Estimates from the means and from the medians"
  cause <- if (dsg && sm) {
    paste0("a baseline difference between the groups and ", rebuilt, " give")
  } else if (dsg) "a baseline difference between the groups gives" else
    paste0(rebuilt, " gives in a normal sample")
  advice <- if (dsg) {
    "check the baseline means and which one the review pools"
  } else "the scores may be asymmetric, or a median may have been entered as a mean, check the primary report"
  lab <- if (on_exp_scale) sub("^log", "", measure) else measure
  # under r, z and the log odds ratio the gap is read on the d of the two routes; a change route
  # standardized by the SD of the change is brought to the SD of the scores first
  on_d <- isTRUE(e14$on_d)
  scaled <- isTRUE(e14$scaled[i])
  # a means / medians pair is read on the mean difference of its two routes
  d_txt <- if (isTRUE(e14$on_md[i])) {
    paste0(", md = ", sig(e14$x_mi[i]), " and ", sig(e14$x_ma[i]))
  } else if (on_d) {
    paste0(", d = ", sig(e14$x_mi[i]), " and ", sig(e14$x_ma[i]))
  } else ""
  # the correlation the change estimate was brought to the SD of the scores with, printed with the
  # decimals that keep it among those its row allows (0.996, not 1.00: eD-03 of the verification of
  # 2026-11-23): the one the route was computed with, or the row's own (each group its own, eD-02)
  f_txt <- if (scaled) {
    paste0(", the change estimate ",
           if (!is.null(e14$f_txt) && !is.na(e14$f_txt[i])) e14$f_txt[i] else
             "brought to the SD of the scores with the pre-post correlation of the row",
           if (!on_d) paste0(": ", sig(e14$x_mi[i]), " and ", sig(e14$x_ma[i])) else "")
  } else ""
  # a route with a d and no estimate of the measure (a z whose biserial correlation is above 1, eD-08)
  es_txt <- function(v, rt) paste0(if (is.finite(v)) sig(v) else "none", " (", rt, ")")
  # an endpoint against a change compared unscaled because the row's own correlation is above what
  # its sample gives for a true correlation in r_row_range (eD-05, decided by the maintainer on
  # 2026-11-24): a measure that hardly varies over time (body weight) has such a correlation, and
  # so has a row whose SE of the change was entered as its SD
  high <- if (!is.null(e14$high_r) && !is.na(e14$high_r[i])) e14$high_r[i] else NA_character_
  # an endpoint and a change mean difference (eB3): the gap beyond the rounding of the printed values
  # it is made of (condition a of the maintainer's answer 1 of 2026-12-07), and the multiple of its
  # chance SE that this gap is (the Welch t; the check reads its normal equivalent)
  mdc <- !is.null(e14$on_mdc) && isTRUE(e14$on_mdc[i])
  pad_i <- if (mdc && !is.null(e14$pad)) e14$pad[i] else NA_real_
  pad_txt <- if (mdc && is.finite(pad_i) && pad_i > 0) {
    paste0(" (", sig(max(0, abs(e14$gap[i]) - pad_i), 3), " beyond the rounding of the printed values)")
  } else ""
  mult <- if (mdc && !is.null(e14$ratio) && is.finite(e14$ratio[i])) e14$ratio[i] else e14$z[i]
  # an endpoint against a change: in a randomised study the gap is chance, otherwise it can be real
  # (condition b of the maintainer's answer 1 of 2026-12-07; Cochrane Handbook, section 10.5.2)
  nrand <- if (dsg) paste0(". In a non-randomised study the baseline difference can be real. An estimate adjusted ",
                           "for the baseline (ANCOVA), when the study reports one, is preferred to both.") else ""
  paste0(
    if (is.na(high)) "[DISCORDANT] " else "[UNUSUAL] ", what, " differ beyond chance: ", lab, " = ",
    es_txt(e14$es_mi[i], e14$mi[i]), " and ", es_txt(e14$es_ma[i], e14$ma[i]), d_txt, f_txt,
    ", a difference of ", sig(abs(e14$gap[i]), 3), pad_txt, ", ", round(mult, 1), " times what ", cause,
    " by chance (", sig(e14$chance[i], 3), ")",
    # the text of `high` says why a group is compared as it stands (its own correlation above the
    # band, or a statistic of the change no correlation gives, cD-04), what the comparison does with
    # it (the whole change estimate, or that group alone: dD-04), and what to check
    if (is.na(high)) paste0(" - they measure different things: ", advice) else paste0(" - ", high),
    nrand)
}

#' Whether the verdict of the pair E14 reports moves with the pre-post correlation
#'
#' bD-06 of the verification of 2026-11-27 (A, decided by the maintainer on 2026-11-27): the r note
#' of an E14 pair says that its verdict depends on the correlation assumed, so it is read on that
#' verdict. Each end of the pair whose estimate reads the correlation (.r_route_dependent(), the rule
#' of .r_est_dependent() where the route gives nothing) is called again (.route_reread()) at the
#' correlation the row was computed with, then at that correlation minus and plus 0.3 (kept within 0
#' to 0.99, both groups moved together), under the standardizer the end was compared under (cooper
#' for a change end brought to the SD of the scores under morris_dz, the row's otherwise), and the gap
#' is divided by the pair's chance SD (which reads no correlation). The verdict moves when the pair no
#' longer passes its threshold at one of the two. A value the user entered reads no correlation. An
#' end the route does not give back at the row's own correlation (an object of an earlier version, a
#' reading the route cannot repeat) leaves the note as it was.
#' @param e14 the result of .e14_rows()
#' @param rows the rows (of e14) whose pair is reported
#' @param raw_data,idx the input data and the row of raw_data of each element of `rows`
#' @param measure,pool_sd the measure analysed and pool_sd
#' @param eff_method,pd_type the standardizer and the paired_d_type of each element of `rows`
#' @param mixed NULL, or attr(<metaConvert>, "mixed_dispersion")
#' @return logical vector, one per element of `rows`
#' @noRd
.e14_r_verdict_moves <- function(e14, rows, raw_data, idx, measure, eff_method, pd_type, pool_sd, mixed = NULL) {
  m <- length(rows)
  if (!m) return(logical(0))
  on_d <- isTRUE(e14$on_d)
  el <- rep(seq_len(m), each = 2L); end1 <- rep(c(TRUE, FALSE), m)
  rr <- rows[el]
  rt <- ifelse(end1, e14$mi[rr], e14$ma[rr])
  x0 <- ifelse(end1, e14$x_mi[rr], e14$x_ma[rr])
  ix <- idx[el]; em <- as.character(eff_method)[el]; pt <- as.character(pd_type)[el]
  usr <- is.na(rt) | grepl("^user_input", rt)
  dep <- .r_route_dependent(ifelse(usr, NA_character_, rt), raw_data, ix, measure, em, pool_sd, mixed = mixed)
  rule <- .r_est_dependent(rt, rep(NA_character_, length(rt)), measure, em, pt)
  reads <- !usr & !(e14$on_md[rr] %in% TRUE) & ifelse(is.na(dep), rule, dep) %in% TRUE
  out <- rep(FALSE, m)
  w <- which(reads)
  if (!length(w)) return(out)
  # the change end of a pair brought to the SD of the scores was compared under d_rm (cooper)
  meth <- ifelse(e14$scaled[rr] %in% TRUE & rt %in% .e14_change_routes(), "cooper", em)
  rcol <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(raw_data[[nm]][ix])) else rep(NA_real_, length(ix))
  r0e <- rcol("r_pre_post_exp"); r0n <- rcol("r_pre_post_nexp")
  clamp <- function(v) pmin(pmax(v, 0), 0.99)
  at_r <- function(re, rn) {
    o <- .route_reread(rt[w], raw_data, ix[w],
                       override = list(pre_post_to_smd = meth[w], pool_sd = isTRUE(pool_sd),
                                       r_pre_post_exp = re[w], r_pre_post_nexp = rn[w]),
                       measure = measure, mixed = mixed)
    v <- rep(NA_real_, length(rt))
    v[w] <- if (on_d) o$d else o$value
    v
  }
  x_base <- at_r(r0e, r0n)
  x_lo <- at_r(clamp(r0e - 0.3), clamp(r0n - 0.3))
  x_hi <- at_r(clamp(r0e + 0.3), clamp(r0n + 0.3))
  for (j in seq_len(m)) {
    k <- which(el == j)
    rd_k <- reads[k]
    if (!any(rd_k)) next
    # the route does not give the compared value back at the row's own correlation: as it was
    if (any(rd_k & !(is.finite(x_base[k]) & abs(x_base[k] - x0[k]) <= 1e-6 * pmax(1, abs(x0[k]))))) {
      out[j] <- TRUE
      next
    }
    i <- rows[j]
    z_at <- function(xs) {
      v <- ifelse(rd_k, xs[k], x0[k])
      if (!all(is.finite(v))) return(NA_real_)
      abs(v[1] - v[2]) / e14$chance[i]
    }
    zs <- c(z_at(x_lo), z_at(x_hi))
    # the signed gap of the pair at the two ends and at the row's correlation: a change of sign between
    # them puts a gap of 0 inside the interval, where the pair is not reported (lot 2 of 2.0.2, aG-01 of
    # the verification of 2026-11-28: the d of a change route, falling with r, crossed the endpoint d
    # between the two ends read)
    g_at <- function(xs) {
      v <- ifelse(rd_k, xs[k], x0[k])
      if (!all(is.finite(v))) NA_real_ else v[1] - v[2]
    }
    gs <- c(g_at(x_lo), g_at(x_base), g_at(x_hi))
    gs <- gs[is.finite(gs) & gs != 0]
    crosses <- length(gs) >= 2L && length(unique(sign(gs))) > 1L
    out[j] <- if (all(is.na(zs))) TRUE else crosses || any(zs[is.finite(zs)] <= e14$thr[i])
  }
  out
}


#########

#' A within-group effect entered by the user against the pre/post means and SDs of its row
#'
#' E11. For dw / gw, an effect entered by the user (the value a meta-analysis published)
#' and the pre/post route of the row are the same quantity only when the standardizer and
#' the pre-post correlation r are the same, and a meta-analysis seldom states either. The
#' cross-method checks compared the entered effect with the route computed at the default
#' r (0.8) and the Bonett standardizer: E1 and E3, which are r-free for the route but not
#' for the entered effect, and E2 / E2b, annotated "r-sensitive". On the one pre/post
#' meta-analysis of the 2026-10 audit set (PMID 42751245, five analyses) that was 11
#' [DISCORDANT] rows on correct values, the review having standardized by the change SD
#' with r = 0.5 in one figure and 0.7 in the others without saying so.
#'
#' The question asked here is the other way round: is there a usual standardizer and a
#' plausible r that give the entered effect back from the pre/post means and SDs of the
#' row? With D = |mean_post - mean_pre|, s0 and s1 the pre and post SDs, n the group size,
#' u the absolute entered effect and c = J(n - 1) for gw, 1 for dw:
#'   * standardizers without r: c D / s0, c D / s1, 2 c D / (s0 + s1),
#'     c D / sqrt((s0^2 + s1^2) / 2) and, for gw, J(2n - 2) D / sqrt((s0^2 + s1^2) / 2),
#'     the Hedges' g of the two time points entered as two groups of n; u within 5% of
#'     one of them is explained;
#'   * change SD (d_z, "morris_dz"): SD_chg = c D / u and
#'     r_dz = (s0^2 + s1^2 - SD_chg^2) / (2 s0 s1);
#'   * d_rm ("morris_drm"): r_rm = (2 c^2 D^2 - u^2 (s0^2 + s1^2)) / (2 c^2 D^2 - 2 u^2 s0 s1),
#'     undefined when s0 = s1 (d_rm is then c D / s0 whatever r);
#'   * u is explained when r_dz or r_rm lies in opts$r_implied_range.
#' The two r-based conditions are read as intervals of u (d_z increases with r, d_rm
#' decreases), widened by half a unit of the last printed decimal of the entered effect:
#' an effect printed 0.10 stands for 0.095 to 0.105, which alone moves r_dz by 0.05.
#'
#' An explained effect gets an [INFO] naming the standardizer and the implied r, an
#' unexplained one a [DISCORDANT] with the attainable range. Either way the check has
#' taken over from E1 / E2 / E2b / E3 for that pair (`done`); E5 is untouched.
#'
#' The convention of the pool (within flag_group, on the comparison representatives). A
#' meta-analysis applies one formula to all its rows: the candidates are each standardizer
#' without r, d_z at one correlation, d_rm at one correlation and, for mdw, the interval at
#' one correlation. A row supports the candidate that reproduces it (5% or the rounding
#' without r, 0.03 in correlation or the rounding with one). The convention is the
#' candidate most rows support, when they are three at least and three quarters of the
#' rows some usual convention reproduces; candidates level on rows are all kept. A row
#' further from every kept candidate than opts$r_implied_tolerance in correlation (10% in
#' effect for a standardizer without r) is [UNUSUAL], even when explained on its own. One
#' [INFO] on the first row of the convention states it for the pool, with the arguments
#' that reproduce it, and the rows that follow it lose their own [INFO]: a row keeps it
#' only where the pool has no convention, or where the row is reproduced otherwise.
#'
#' Pre and post treated as two independent groups. An interval of a mean change that
#' implies r = 0 within its rounding, or a within-group SMD on the pooled SD with the
#' standard error of two groups of n, is paired data analysed as independent: the wrong
#' variance, hence the wrong weight. Such a row is [UNUSUAL] when its pool reads that way
#' (three rows at least and three quarters of the readable ones, or every row of a pool of
#' fewer than three), unless the input check on that case has named it already.
#'
#' mdw: the mean change does not depend on r, so the entered value is compared with the
#' route's (sign included) and reported when they differ by more than 5% and by more than
#' the rounding of the printed means. The entered standard error (from the interval when
#' that is what was entered) gives SD_chg = SE sqrt(n), hence the same r_dz, the same
#' decision and the same pool check. E2 / E2b, whose standard error is that of the imputed
#' r, are no longer read for the pair.
#'
#' @param measure "dw", "gw" or "mdw"
#' @param eligible logical vector: the row holds an entered effect and a pre/post means
#'   route, and its pre-post correlation was not supplied
#' @param u,u_se the entered effect and its standard error, on the analysis scale
#' @param u_pad,u_se_pad half a unit of the last printed decimal of the entered effect,
#'   and what the printed precision of its interval (or SE) leaves open on the SE
#' @param u_val_pad NULL, or half a unit of the last printed decimal of the entered value alone
#'   (mdw: the rounding of a mean change, read without its interval; NULL reads `u_pad`)
#' @param pp_val the pre/post route's estimate (read for mdw)
#' @param mean_pre,mean_post,sd_pre,sd_post,n_arm the pre/post summary of the row
#' @param mean_pad what the printed precision of the two means leaves open on their
#'   difference (mdw)
#' @param group_key,cmp_rep,cmp_key the pool of each row, the comparison representatives
#'   and the comparison each row belongs to
#' @param opts flag options
#' @param abs_only TRUE to compare magnitudes only (every row is an exact sign reversal
#'   and the user asked for that convention to be ignored)
#' @param indep_flagged logical vector, TRUE where the input check on paired data analysed
#'   as two independent groups has fired (the row is not named a second time)
#' @param r_explicit TRUE when the user passed the pre-post correlation to convert_df():
#'   the pool note does not advise passing it
#' @param own NULL, or what the row's own change statistic says (a list of vectors, one
#'   value per row): `dz`, `dz_lo`, `dz_hi` the change-score d it gives, `sdc`, `sdc_lo`,
#'   `sdc_hi` the SD of the change, `r` the correlation of the row, `label` the statistic.
#'   A careful review takes the SD of the change where the study gives one and imputes a
#'   correlation for the other studies only: an entered effect (or interval) that this
#'   statistic gives back is explained by the row's own data. It is neither unattainable
#'   nor off the convention of its pool, and does not count among the rows a convention
#'   has to gather (unless it follows it). The reading has to be of the kind of the
#'   pool: the change-score d of the row where a convention on d_z fits the pool, its
#'   rescaling to the raw-score metric at the row's own correlation where one on d_rm or
#'   on the pooled SD does, either where the pool has no convention. A pool
#'   standardized without correlation admits none (simulated: 65 of 2247 erroneous
#'   effects fell on their row's own d_z or d_rm, 37 once the reading has to be of the
#'   kind of the pool, for no correct row reported in mixed pools).
#' @return list(flags = list of character vectors, done = logical vector, r_dz,
#'   explained = the entered effect is given back by a usual convention or by the row's
#'   own data, own = by the row's own data, own_dz = as the change-score d of the row's
#'   own statistic)
#' @noRd
.flag_within_implied_r <- function(measure, eligible, u, u_se, u_pad, u_se_pad, pp_val,
                                   mean_pre, mean_post, sd_pre, sd_post, n_arm, mean_pad,
                                   group_key, cmp_rep, cmp_key, opts, abs_only = FALSE,
                                   indep_flagged = NULL, r_explicit = FALSE, own = NULL,
                                   u_from_ci = NULL, u_val_pad = NULL) {
  n <- length(eligible)
  if (is.null(u_from_ci)) u_from_ci <- rep(FALSE, n)
  flags <- vector("list", n)
  for (i in seq_len(n)) flags[[i]] <- character(0)
  done <- rep(FALSE, n)
  discordant <- rep(FALSE, n)
  # no usual convention gives the row back (a row whose mean alone differs is readable)
  unatt <- rep(FALSE, n)
  # the entered effect (or interval) is the one the row's own change statistic gives:
  # as the change-score d of that statistic (own_dz), as its rescaling to the raw-score
  # metric at the row's own correlation (own_rm), or, for a mean change, as its interval
  own_row <- own_dz <- own_rm <- rep(FALSE, n)
  own_info <- "^\\[INFO\\] .* reproduced from the row's own change statistic"
  # what the row says when it is read like any other (kept for the rows whose own-data
  # reading does not hold in their pool)
  ord_flags <- vector("list", n)
  for (i in seq_len(n)) ord_flags[[i]] <- character(0)
  ord_disc <- rep(FALSE, n)
  own_num <- function(nm, i) {
    v <- if (is.null(own)) NULL else own[[nm]]
    if (is.null(v) || length(v) < i) NA_real_ else v[i]
  }
  own_lab <- function(i) {
    v <- if (is.null(own)) NULL else own$label
    if (is.null(v) || length(v) < i || is.na(v[i])) "the change statistic" else v[i]
  }
  # the implied correlation, and the interval the rounding of the entered value leaves
  r_dz <- r_dz_lo <- r_dz_hi <- rep(NA_real_, n)
  # dw / gw: the relative gap between the entered effect and each of the standardizers
  # without r (five for gw, four for dw), and what the pool check needs to recompute
  # d_z and d_rm for a row
  n_plain <- 5L
  plain_fit <- matrix(NA_real_, nrow = n, ncol = n_plain)
  plain_ok <- matrix(FALSE, nrow = n, ncol = n_plain)
  plain_val <- matrix(NA_real_, nrow = n, ncol = n_plain)
  cd_v <- A_v <- B_v <- uu_v <- pad_v <- r_rm_v <- rep(NA_real_, n)
  # mdw: the SD of the change the entered interval implies, and what its rounding leaves;
  # the same with the interval read on t(n - 1) (an interval of a mean change), and the
  # correlations of that reading and of the one on t(2n - 2) (two independent groups)
  sdc_v <- sdc_pad_v <- rep(NA_real_, n)
  sdc_t_v <- sdc_t_pad_v <- r_dz_t <- r_dz_t2 <- rep(NA_real_, n)
  # the row reads as two independent groups (see "independent groups" below), and
  # whether the row holds what that reading needs
  indep_row <- indep_eval <- indep_amb <- rep(FALSE, n)
  if (is.null(indep_flagged)) indep_flagged <- rep(FALSE, n)
  out <- function() list(flags = flags, done = done, r_dz = r_dz,
                         explained = done & !discordant, own = own_row,
                         own_dz = own_row & own_dz)
  if (!any(eligible %in% TRUE)) return(out())

  r_lo <- opts$r_implied_range[1]
  r_hi <- opts$r_implied_range[2]
  # A row is read against the band a sample of its size gives around r_row_range, E12's band (Fisher z,
  # qnorm(0.999) / sqrt(n - 3)): a review that takes the study's own d_z reads the correlation of the sample, which
  # leaves r_implied_range when the true correlation is near 0 or near its upper end (uE-01, 2.0.3). The convention
  # of the pool (the correlation a review imputes) keeps r_implied_range, and so does d_rm (below, rng11_txt).
  band11 <- if (is.null(opts$r_row_range)) c(0, 0.99) else opts$r_row_range
  row_band <- function(nn) {
    if (!(is.finite(nn) && nn > 3)) return(c(r_lo, r_hi))
    zq <- stats::qnorm(0.999) / sqrt(nn - 3)
    c(tanh(atanh(max(band11[1], -0.9999)) - zq), tanh(atanh(min(band11[2], 0.9999)) + zq))
  }
  own_tol <- if (is.null(opts$r_row_rel_tolerance)) 0.05 else opts$r_row_rel_tolerance
  smd <- measure %in% c("dw", "gw")
  sig3 <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
  num <- function(v) format(round(v, 3), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  cor2 <- function(v) sprintf("%.2f", round(v, 2) + 0)   # + 0: never "-0.00"
  clamp <- function(v) min(max(v, r_lo), r_hi)
  pad0 <- function(v) if (is.finite(v)) v else 0
  rng_txt <- paste0("[", format(r_lo, trim = TRUE), ", ", format(r_hi, trim = TRUE), "]")
  # the messages of a row print the band it was read against, and a correlation inside it
  clamp_b <- function(v, rb) min(max(v, rb[1]), rb[2])
  # two decimals, or three where two would print a correlation inside the band as 1.00
  cor_b <- function(v) if (is.finite(v) && abs(v) < 1 && abs(round(v, 2)) >= 1) sig3(v) else cor2(v)
  band_txt <- function(rb, nn) {
    if (!(is.finite(nn) && nn > 3)) return(paste0("in ", rng_txt))
    paste0("from ", sig3(rb[1]), " to ", sig3(rb[2]), " (what a sample of ", format(nn, trim = TRUE),
           " gives around a true correlation of ", format(band11[1], trim = TRUE), " to ",
           format(band11[2], trim = TRUE), ")")
  }
  # the ranges of a [DISCORDANT] of an SMD: d_z reads the band of the row, d_rm r_implied_range, because with pre
  # and post SDs that differ d_rm falls to 0 as the correlation reaches 1, so the top of the band would admit almost
  # any value (H = e of the maintainer, 2026-12-08: Park 2017 of the published review in
  # test-flags-within-implied-r.R, another outcome, read as d_rm at 0.995)
  rng11_txt <- function(rb, nn, same_sd) {
    if (same_sd || !(is.finite(nn) && nn > 3))
      return(paste0(" for any pre-post correlation ", band_txt(rb, nn), " and the usual standardizers"))
    paste0(" for d_z at any pre-post correlation ", band_txt(rb, nn), ", d_rm at any correlation in ",
           rng_txt, " and the usual standardizers")
  }
  plain_lab <- c("the baseline SD", "the follow-up SD",
                 "the mean of the baseline and follow-up SDs",
                 "the pooled baseline and follow-up SD (d_av)",
                 "the pooled baseline and follow-up SD of two groups of n (Hedges' correction on 2n - 2)")
  row_info <- "^\\[INFO\\] .* reproduced from the pre/post"

  for (i in which(eligible %in% TRUE)) {
    s0 <- sd_pre[i]; s1 <- sd_post[i]; nn <- n_arm[i]
    rb11 <- row_band(nn)
    if (!(is.finite(s0) && is.finite(s1) && s0 > 0 && s1 > 0 && is.finite(nn) && nn >= 2)) next
    A <- s0^2 + s1^2
    B <- s0 * s1
    sd_chg <- function(r) sqrt(A - 2 * r * B)
    r_of <- function(sdc) (A - sdc^2) / (2 * B)

    if (smd) {
      if (!(is.finite(mean_pre[i]) && is.finite(mean_post[i]) && is.finite(u[i]))) next
      cj <- if (identical(measure, "gw")) suppressWarnings(.d_j(nn - 1)) else 1
      if (!is.finite(cj)) next
      cd <- cj * abs(mean_post[i] - mean_pre[i])
      uu <- abs(u[i])
      pad <- pad0(u_pad[i])
      done[i] <- TRUE
      d_z <- function(r) cd / sd_chg(r)
      d_rm <- function(r) cd * sqrt(2 * (1 - r)) / sd_chg(r)
      same_sd <- isTRUE(all.equal(s0, s1))
      # The fifth standardizer without r is the Hedges' g of the two time points entered
      # as two groups of n: the pooled SD, with the correction on 2n - 2 degrees of
      # freedom. Below n = 10 it is 5 to 20% away from the pooled SD corrected on n - 1
      # (0.871 against 0.728 at n = 4, 4.7 (1.7) to 2.5 (2.6), published -0.87), and the
      # row was read as a change-score standardizer at r = 0.71. dw has no correction, so
      # its fifth would be its fourth.
      cd2 <- if (identical(measure, "gw")) {
        suppressWarnings(.d_j(2 * nn - 2)) * abs(mean_post[i] - mean_pre[i])
      } else NA_real_
      plain <- c(cd / s0, cd / s1, 2 * cd / (s0 + s1), cd / sqrt(A / 2), cd2 / sqrt(A / 2))
      gap <- abs(uu - plain)
      ok_plain <- !is.na(plain) & gap <= pmax(0.05 * plain, pad)
      plain_ok[i, ] <- ok_plain
      plain_val[i, ] <- plain
      # Two independent groups: the effect of the pooled SD (either correction) with the
      # standard error of two groups of n, sqrt(2 / n + g^2 / (4 n)). Within 5% as for the
      # effect, or the rounding of the printed interval: the small-sample forms of that
      # variance (g^2 / (2 (2n - 3.94)) in RevMan) are 2 to 3% above it at n = 4 to 7.
      # That standard error and the one-group form sqrt(1 / n + g^2 / (2 n)) are one number
      # when |g| is about 2: such a row matches the pattern without being evidence of it.
      if (is.finite(u_se[i]) && u_se[i] > 0) {
        se_two <- sqrt(2 / nn + uu^2 / (4 * nn))
        se_one <- sqrt(1 / nn + uu^2 / (2 * nn))
        near_se <- function(v) abs(u_se[i] - v) <= max(0.05 * v, pad0(u_se_pad[i]))
        indep_eval[i] <- TRUE
        indep_row[i] <- any(ok_plain[4:5]) && near_se(se_two)
        indep_amb[i] <- indep_row[i] && near_se(se_one)
      }
      if (cd > 0) {
        plain_fit[i, ] <- gap / plain
        if (uu > 0) r_dz[i] <- r_of(cd / uu)
        r_dz_hi[i] <- r_of(cd / (uu + pad))
        r_dz_lo[i] <- if (uu - pad > 0) r_of(cd / (uu - pad)) else -Inf
      }
      # an entered effect of 0 is d_rm at a correlation of 1 (its limit)
      r_rm <- if (same_sd || cd == 0) NA_real_ else if (uu == 0) 1 else
        (2 * cd^2 - uu^2 * A) / (2 * cd^2 - 2 * uu^2 * B)
      in_dz <- uu + pad >= d_z(rb11[1]) && uu - pad <= d_z(rb11[2])
      in_rm <- !same_sd && uu + pad >= d_rm(r_hi) && uu - pad <= d_rm(r_lo)
      cd_v[i] <- cd; A_v[i] <- A; B_v[i] <- B; uu_v[i] <- uu; pad_v[i] <- pad
      if (in_rm && is.finite(r_rm)) r_rm_v[i] <- clamp(r_rm)

      # The row's own change statistic (the SD of its change, its paired t, a d_z the
      # study reports). A review that used it, and imputed a correlation for its other
      # rows only, computed this row with the correlation of the study itself: the
      # entered effect is then the change-score d of the row (a review on d_z), or its
      # rescaling to the raw-score metric at the row's own correlation (a review on
      # d_rm), within 5% or the rounding. Whether that reading holds is decided with the
      # pool (below): an erroneous effect falls on the row's own d_z or d_rm by chance
      # often enough (3% of the errors simulated, 6% of the SEs taken for SDs) for the
      # reading to be accepted only where the pool is read with the same formula.
      odz <- cj * own_num("dz", i)
      own_msg <- NULL
      if (is.finite(odz) && odz > 0 && cd > 0) {
        o_lo <- cj * own_num("dz_lo", i); o_hi <- cj * own_num("dz_hi", i)
        near_own <- function(f) {
          uu + pad >= min(f * o_lo, (1 - own_tol) * f * odz, na.rm = TRUE) &&
            uu - pad <= max(f * o_hi, (1 + own_tol) * f * odz, na.rm = TRUE)
        }
        o_r <- own_num("r", i)
        hit_dz <- near_own(1)
        hit_rm <- is.finite(o_r) && o_r < 1 && near_own(sqrt(2 * (1 - o_r)))
        if (hit_dz || hit_rm) {
          own_row[i] <- TRUE
          own_dz[i] <- hit_dz
          own_rm[i] <- hit_rm
          own_msg <- function(as_dz) paste0(
            "[INFO] Within-group SMD reproduced from the row's own change statistic (",
            own_lab(i), if (as_dz) ", change-score standardizer, d_z" else
              ", change-score standardizer rescaled to the raw-score metric, d_rm",
            ")", if (is.finite(o_r)) paste0(", pre-post correlation of the row ", cor2(o_r)) else "")
        }
      }

      if (in_dz || any(ok_plain) || in_rm) {
        k <- if (any(ok_plain)) which(ok_plain)[which.min(gap[ok_plain])] else NA_integer_
        pct <- if (!is.na(k)) max(1, ceiling(100 * gap[k] / plain[k])) else NA_real_
        # no change and no effect: nothing to name
        # (an entered effect of 0 is d_z at a correlation of minus infinity, its limit)
        ord_flags[[i]] <- if (cd == 0) character(0) else if (in_dz) {
          paste0(
            "[INFO] Within-group SMD reproduced from the pre/post means and SDs with a ",
            "pre-post correlation of ", cor_b(clamp_b(if (is.finite(r_dz[i])) r_dz[i] else -Inf, rb11)),
            " (change-score standardizer, d_z)",
            if (!is.na(k)) sprintf(", or within %d%% with %s as standardizer and no correlation",
                                   as.integer(pct), plain_lab[k]) else "")
        } else if (!is.na(k)) {
          sprintf(paste0("[INFO] Within-group SMD reproduced from the pre/post means and SDs ",
                         "within %d%% with %s as standardizer"), as.integer(pct), plain_lab[k])
        } else {
          paste0(
            "[INFO] Within-group SMD reproduced from the pre/post means and SDs with a ",
            "pre-post correlation of ", cor2(clamp(r_rm)),
            " (change-score standardizer rescaled to the raw-score metric, d_rm)")
        }
      } else {
        ord_disc[i] <- TRUE
        att <- c(plain[!is.na(plain)], d_z(rb11[1]), d_z(rb11[2]),
                 if (!same_sd) c(d_rm(r_lo), d_rm(r_hi)))
        ord_flags[[i]] <- paste0(
          "[DISCORDANT] Within-group SMD not attainable from the pre/post means and SDs: |",
          measure, "| = ", num(uu), ", attainable range ", sig3(min(att)), " to ",
          sig3(max(att)), rng11_txt(rb11, nn, same_sd),
          if (is.finite(r_dz[i])) paste0(" (implied correlation ", cor2(r_dz[i]), ")") else "",
          " - check the outcome, the time point, and whether an SE was entered as an SD")
      }
      if (own_row[i]) {
        # the own-data reading stands until the pool says otherwise
        flags[[i]] <- own_msg(own_dz[i])
      } else {
        flags[[i]] <- ord_flags[[i]]
        if (ord_disc[i]) {
          discordant[i] <- TRUE
          unatt[i] <- TRUE
          indep_row[i] <- FALSE
        }
      }
    } else {
      if (!(is.finite(u[i]) && is.finite(pp_val[i]))) next
      done[i] <- TRUE
      a <- if (abs_only) abs(u[i]) else u[i]
      b <- if (abs_only) abs(pp_val[i]) else pp_val[i]
      # one rule and one text with each group of a two-group row under morris_dz (cD-02): the
      # rounding of the entered change read on the value alone (the sister of bD-04 of the
      # verification of 2026-11-27: on the value and its interval, a change printed 0.4 beside
      # bounds printed to two decimals had a pad of 0.005), the severity against twice the SE of
      # the baseline mean (bD-05)
      v_pad <- if (!is.null(u_val_pad) && length(u_val_pad) >= i && is.finite(u_val_pad[i])) u_val_pad[i] else u_pad[i]
      if (.change_off_means(a, b, v_pad, mean_pad[i])) {
        discordant[i] <- TRUE
        flags[[i]] <- .change_off_means_msg(u[i], pp_val[i], se0 = s0 / sqrt(nn), gap = abs(a - b))
        next
      }
      se <- u_se[i]
      if (!(is.finite(se) && se > 0)) next
      sdc <- se * sqrt(nn)
      e <- pad0(u_se_pad[i]) * sqrt(nn)
      r_dz[i] <- r_of(sdc)
      r_dz_lo[i] <- r_of(sdc + e)
      r_dz_hi[i] <- if (sdc - e > 0) r_of(sdc - e) else r_of(0)
      A_v[i] <- A; B_v[i] <- B; sdc_v[i] <- sdc; sdc_pad_v[i] <- e
      # An entered interval may be built on t rather than on 1.96: t(n - 1) for the
      # interval of a mean change, t(2n - 2) for two independent groups. Read on 1.96 it
      # gives a larger SD of the change, hence a lower correlation, by a factor that
      # depends on n ((2.571 / 1.96)^2 = 1.72 at n = 6), which no single correlation can
      # fit across a pool. Both readings are kept. An entered SE is read as it is.
      r_t2_lo <- r_t2_hi <- NA_real_
      if (isTRUE(u_from_ci[i])) {
        f1 <- stats::qnorm(0.975) / stats::qt(0.975, nn - 1)
        f2 <- stats::qnorm(0.975) / stats::qt(0.975, 2 * nn - 2)
        sdc_t_v[i] <- sdc * f1
        sdc_t_pad_v[i] <- e * f1
        r_dz_t[i] <- r_of(sdc * f1)
        r_dz_t2[i] <- r_of(sdc * f2)
        r_t2_lo <- r_of(sdc * f2 + e * f2)
        r_t2_hi <- if (sdc * f2 - e * f2 > 0) r_of(sdc * f2 - e * f2) else r_of(0)
      }
      indep_eval[i] <- TRUE
      # The SD of the change the row itself reports: an entered interval that it gives
      # back (within 5% or the rounding) was computed from it, with no correlation to
      # impute. The entered interval is read on 1.96, as the package reads it, and on t
      # with n - 1 degrees of freedom, which a review may have used.
      o_sdc <- own_num("sdc", i)
      if (is.finite(o_sdc) && o_sdc > 0) {
        o_lo <- own_num("sdc_lo", i); o_hi <- own_num("sdc_hi", i)
        # (named apart from near_own() of the SMD branch, which takes a factor: two local
        # definitions of one name with different formals were an R CMD check NOTE)
        near_own_sd <- function(x) {
          x + e >= min(o_lo, (1 - own_tol) * o_sdc, na.rm = TRUE) &&
            x - e <= max(o_hi, (1 + own_tol) * o_sdc, na.rm = TRUE)
        }
        sdc_t <- sdc * stats::qnorm(0.975) / stats::qt(0.975, nn - 1)
        if (near_own_sd(sdc) || near_own_sd(sdc_t)) {
          own_row[i] <- TRUE
          flags[[i]] <- paste0(
            "[INFO] Interval of the within-group mean change reproduced from the row's own ",
            "change statistic (", own_lab(i), ")")
          next
        }
      }
      att_z <- sdc - e <= sd_chg(rb11[1]) && sdc + e >= sd_chg(rb11[2])
      att_t <- is.finite(sdc_t_v[i]) && sdc_t_v[i] - sdc_t_pad_v[i] <= sd_chg(rb11[1]) &&
        sdc_t_v[i] + sdc_t_pad_v[i] >= sd_chg(rb11[2])
      if (att_z || att_t) {
        # two independent groups: r = 0 is among the correlations the printed interval
        # allows (the standard error is then sqrt((s0^2 + s1^2) / n)), read on 1.96 or,
        # for an interval, on t(2n - 2)
        indep_row[i] <- (r_dz_lo[i] <= 0 && r_dz_hi[i] >= 0) ||
          (is.finite(r_t2_lo) && r_t2_lo <= 0 && r_t2_hi >= 0)
        flags[[i]] <- paste0(
          "[INFO] Interval of the within-group mean change reproduced from the pre/post ",
          "SDs with a pre-post correlation of ", cor_b(clamp_b(if (att_z) r_dz[i] else r_dz_t[i], rb11)))
      } else {
        discordant[i] <- TRUE
        unatt[i] <- TRUE
        flags[[i]] <- paste0(
          "[DISCORDANT] Interval of the within-group mean change not attainable from the ",
          "pre/post SDs: SE = ", sig3(se), ", attainable range ",
          sig3(sd_chg(rb11[2]) / sqrt(nn)), " to ", sig3(sd_chg(rb11[1]) / sqrt(nn)),
          " for any pre-post correlation ", band_txt(rb11, nn),
          " (implied correlation ", cor2(r_dz[i]), ")",
          " - check the sample size, and whether an SE was entered as an SD or the ",
          "interval belongs to another estimate")
      }
    }
  }

  if (!isTRUE(opts$enable_cross_row)) return(out())
  multi_grp <- length(unique(group_key)) > 1L
  grp_txt <- function(g) if (multi_grp) paste0(" (within group '", .group_label(g), "')") else ""
  # the rows the pool can be read from: complete, and given back by some usual convention
  # (a row no convention reproduces is reported for that, and says nothing of the pool's)
  readable <- done & !unatt & (if (smd) is.finite(uu_v) else is.finite(sdc_v))
  # the share of the readable rows a convention needs, three rows at least
  share <- if (is.null(opts$r_implied_share)) 0.75 else opts$r_implied_share

  # ---- pre and post treated as two independent groups ----
  # Paired measurements analysed as two independent groups carry the wrong variance, hence
  # the wrong weight: the interval of a mean change is then sqrt((s0^2 + s1^2) / n) wide,
  # which is a pre-post correlation of 0, and a within-group SMD is the Hedges' g of two
  # groups of n with its standard error. Four of eight before-after meta-analyses drawn at
  # random did exactly that (calibration of 2026-10), on every one of their rows. One row
  # at r = 0 says little, a paired analysis can meet a correlation near 0 in one study:
  # the row is reported when the pool reads that way, i.e. three rows at least and three
  # quarters of the rows that can be read, or every row of a pool of fewer than three.
  # One of those rows at least must be evidence of it: for a within-group SMD of about 2,
  # sqrt(2 / n + g^2 / (4 n)) and the one-group form sqrt(1 / n + g^2 / (2 n)) are one
  # number, and a pool of such rows (or one such row alone) decides nothing.
  # A row the input check on this very case has already named is not named twice.
  indep_pool <- character(0)
  indep_n <- list()
  for (g in unique(group_key[cmp_rep & indep_eval & readable])) {
    ev <- which(cmp_rep & indep_eval & readable & group_key == g)
    # a row its own change statistic explains is not one the pool is read from
    ev <- ev[!(own_row[ev] & !indep_row[ev])]
    ind <- ev[indep_row[ev]]
    whole <- if (length(ev) >= 3L) {
      length(ind) >= 3L && length(ind) >= share * length(ev)
    } else length(ind) == length(ev)
    if (!whole || !length(ind) || all(indep_amb[ind])) next
    indep_pool <- c(indep_pool, g)
    indep_n[[g]] <- c(length(ind), length(ev))
    # Once the pool reads that way, a mean change whose interval implies a correlation
    # within 0.03 of 0 is one of its rows, whether or not its printed precision reaches 0
    # exactly (the SDs a review worked from are not always the printed ones), on 1.96 or,
    # for an interval, on t(2n - 2). Not a row whose interval its own SD of the change
    # gives: that is the interval of a paired analysis, whatever the correlation.
    near0 <- (is.finite(r_dz) & abs(r_dz) <= 0.03) | (is.finite(r_dz_t2) & abs(r_dz_t2) <= 0.03)
    in_pool <- indep_row | (!smd & near0 & !discordant & !own_row)
    for (i in which(in_pool & readable & group_key == g)) {
      flags[[i]] <- flags[[i]][!grepl(row_info, flags[[i]])]
      if (isTRUE(indep_flagged[i])) next
      flags[[i]] <- c(flags[[i]], if (smd) {
        paste0(
          "[UNUSUAL] Reported effect and interval match pre and post treated as two ",
          "independent groups (pooled SD of the two time points, standard error of two ",
          "groups of ", num(n_arm[i]), "): the pairing was ignored, so the standard error ",
          "is not that of a within-group effect", grp_txt(g))
      } else {
        paste0(
          "[UNUSUAL] Reported interval matches pre and post treated as two independent ",
          "groups (implied pre-post correlation ", cor2(clamp(r_dz[i])), "): the pairing was ",
          "ignored, so the interval is wider than a paired analysis gives", grp_txt(g))
      })
    }
  }

  # ---- the convention of the pool ----
  # A meta-analysis applies one formula to all its rows. The candidates are each
  # standardizer without r, the change-score standardizer (d_z) at one correlation, its
  # raw-score rescaling (d_rm) at one correlation and, for a mean change, the interval at
  # one correlation. A row supports a candidate that reproduces it: within 5% or the
  # rounding for a standardizer without r, within 0.03 of the common correlation (or with
  # that correlation among those its printed value allows) for the others. The correlation
  # of a candidate is the one most rows support (searched on a grid of 0.01, then centred
  # on the rows found). The convention is the candidate with most rows, when they are
  # three at least and three quarters of the readable rows. Candidates level on rows are
  # all kept (d_z at 0.5, d_rm at 0.5 and the pooled SD are one number when the pre and
  # post SDs are alike), and a row is reported only when none of them gives it back.
  # A row is reported, [UNUSUAL], when it is further from the convention than
  # opts$r_implied_tolerance in correlation or, for a standardizer without r, than 10% in
  # effect (and the rounding). In between, it keeps its own note.
  tol <- opts$r_implied_tolerance
  rel_flag <- if (is.null(opts$r_implied_rel_tolerance)) 0.10 else opts$r_implied_rel_tolerance
  unusual <- rep(FALSE, n)
  rcl <- function(r) pmin(pmax(r, -0.99), 0.99)
  inside <- function(x, a, b, e) x >= pmin(a, b) - e & x <= pmax(a, b) + e
  dz_at <- function(ix, r) cd_v[ix] / sqrt(A_v[ix] - 2 * rcl(r) * B_v[ix])
  drm_at <- function(ix, r) cd_v[ix] * sqrt(2 * (1 - rcl(r))) / sqrt(A_v[ix] - 2 * rcl(r) * B_v[ix])
  sdc_at <- function(ix, r) sqrt(A_v[ix] - 2 * rcl(r) * B_v[ix])
  # does candidate `h` at correlation `r` give row(s) `ix` back, within `w` in correlation
  # and, for the two forms that need it, `rel` in effect
  # An entered interval of a mean change is read on 1.96 (`rd_mode` "z"), on t(n - 1)
  # ("t": an entered SE, which is no interval, is read as it is), or either ("either")
  sdc_tm <- ifelse(is.finite(sdc_t_v), sdc_t_v, sdc_v)
  sdc_tm_pad <- ifelse(is.finite(sdc_t_v), sdc_t_pad_v, sdc_pad_v)
  r_dz_tm <- ifelse(is.finite(r_dz_t), r_dz_t, r_dz)
  gives <- function(h, ix, r, w, rel, rd_mode = "either") {
    if (h == "dz") {
      inside(uu_v[ix], dz_at(ix, r - w), dz_at(ix, r + w), pad_v[ix])
    } else if (h == "drm") {
      inside(uu_v[ix], drm_at(ix, r + w), drm_at(ix, r - w),
             pmax(pad_v[ix], rel * drm_at(ix, r)))
    } else if (h == "ci") {
      on_z <- inside(sdc_v[ix], sdc_at(ix, r + w), sdc_at(ix, r - w), sdc_pad_v[ix])
      on_t <- inside(sdc_tm[ix], sdc_at(ix, r + w), sdc_at(ix, r - w), sdc_tm_pad[ix])
      switch(rd_mode, z = on_z, t = on_t, on_z | (on_t %in% TRUE))
    } else {
      k <- as.integer(sub("plain", "", h))
      v <- plain_val[ix, k]
      !is.na(v) & abs(uu_v[ix] - v) <= pmax(rel * v, pad_v[ix])
    }
  }
  r_grid <- seq(r_lo, r_hi, by = 0.01)
  # the correlation most rows of `ix` support under candidate `h`; NA when the rows do not
  # tell one correlation from another (pre and post SDs alike under d_rm)
  # (`rd_mode`: one reading of the entered intervals for the whole pool, "z" or "t")
  common_r <- function(h, ix, rd_mode = "z") {
    cnt <- vapply(r_grid, function(r) sum(gives(h, ix, r, 0.03, 0.05, rd_mode), na.rm = TRUE), numeric(1))
    if (!length(cnt) || max(cnt) == 0 || min(cnt) == max(cnt)) return(NA_real_)
    top <- r_grid[cnt == max(cnt)]
    r0 <- top[which.min(abs(top - stats::median(top)))]
    if (h %in% c("dz", "ci")) {
      # centred on the rows found, when that loses none of them
      sup <- ix[gives(h, ix, r0, 0.03, 0.05, rd_mode) %in% TRUE]
      r1 <- clamp(stats::median(if (h == "ci" && rd_mode == "t") r_dz_tm[sup] else r_dz[sup]))
      if (is.finite(r1) && sum(gives(h, ix, r1, 0.03, 0.05, rd_mode), na.rm = TRUE) >= max(cnt)) r0 <- r1
    }
    r0
  }
  conv_lab <- function(h, r) {
    if (h == "dz") paste0("the change-score standardizer (d_z) at a pre-post correlation of about ", cor2(r))
    else if (h == "drm") paste0("the change-score standardizer rescaled to the raw-score metric (d_rm) at a pre-post correlation of about ", cor2(r))
    else paste0(plain_lab[as.integer(sub("plain", "", h))], " and no pre-post correlation")
  }
  conv_arg <- function(h, r) {
    if (h == "dz") {
      if (isTRUE(r_explicit)) "pre_post_to_smd = 'morris_dz' reproduces the entered effects at that correlation" else
        paste0("r_pre_post = ", cor2(r), " with pre_post_to_smd = 'morris_dz' reproduces the entered effects")
    } else if (h == "drm") {
      if (isTRUE(r_explicit)) "pre_post_to_smd = 'morris_drm' reproduces the entered effects at that correlation" else
        paste0("r_pre_post = ", cor2(r), " with pre_post_to_smd = 'morris_drm' reproduces the entered effects")
    } else {
      c("pre_post_to_smd = 'bonett' reproduces the entered effects", "", "",
        "pre_post_to_smd = 'morris_dav' reproduces the entered effects", "")[as.integer(sub("plain", "", h))]
    }
  }

  for (g in unique(group_key[cmp_rep & readable])) {
    rd <- which(cmp_rep & readable & group_key == g)
    if (length(rd) < 3L) next
    cands <- if (smd) c(paste0("plain", seq_len(n_plain)), "dz", "drm") else "ci"
    r_c <- stats::setNames(rep(NA_real_, length(cands)), cands)
    # the reading of the entered intervals the convention was found with ("z" or "t")
    mode_c <- stats::setNames(rep("z", length(cands)), cands)
    supp <- stats::setNames(vector("list", length(cands)), cands)
    # A row its own change statistic explains is not asked to follow the convention: it
    # counts among the rows a candidate has to gather only when that candidate gives it
    # back as well. The reading must be of the candidate's kind: the change-score d of
    # the row for a pool on d_z, its raw-score rescaling for a pool on d_rm or on the
    # pooled SD (which d_rm is, when pre and post SDs are alike), the interval for a mean
    # change. A standardizer without r has no use for the correlation of a study: for
    # such a candidate the row counts like any other.
    admits <- function(h, ix) {
      if (h == "dz") own_dz[ix] else if (h %in% c("drm", "plain4")) own_rm[ix] else
        if (h == "ci") own_row[ix] else rep(FALSE, length(ix))
    }
    den_of <- function(h, sp) {
      adm <- own_row[rd] & admits(h, rd)
      sum(!own_row[rd]) + sum(adm & rd %in% sp) + sum(own_row[rd] & !adm & !ord_disc[rd])
    }
    for (h in cands) {
      if (h %in% c("dz", "drm", "ci")) {
        # The intervals of a mean change are read as the review built them, one way for
        # the whole pool: on 1.96, as the package reads them, or on t(n - 1) (intervals
        # built on t, whose reading on 1.96 moves with n, so that it gathers the larger
        # studies at a lower correlation and leaves the small ones out), whichever gives
        # more rows back (1.96 on a tie). Every row is then read that way, to follow the
        # convention or to be held against it.
        r_c[h] <- common_r(h, rd, "z")
        supp[[h]] <- if (is.finite(r_c[h])) rd[gives(h, rd, r_c[h], 0.03, 0.05, "z") %in% TRUE] else integer(0)
        if (h == "ci" && any(is.finite(sdc_t_v[rd]))) {
          r_t <- common_r(h, rd, "t")
          s_t <- if (is.finite(r_t)) rd[gives(h, rd, r_t, 0.03, 0.05, "t") %in% TRUE] else integer(0)
          if (length(s_t) > length(supp[[h]])) {
            r_c[h] <- r_t
            mode_c[h] <- "t"
            supp[[h]] <- s_t
          }
        }
      } else {
        supp[[h]] <- rd[plain_ok[rd, as.integer(sub("plain", "", h))]]
      }
    }
    n_supp <- lengths(supp)
    den <- vapply(cands, function(h) den_of(h, supp[[h]]), numeric(1))
    qual <- n_supp >= 3L & n_supp >= share * den
    if (!any(qual)) next
    conv <- cands[qual & n_supp == max(n_supp[qual])]
    # An own-data reading holds where a convention that fits the pool is of its kind
    # (not only the one most rows support: d_z at 0.5 and the pooled SD are one number
    # when pre and post SDs are alike, and which of the two gathers one row more is an
    # accident). Elsewhere the row is read like any other: what it says of itself, then
    # the convention of its pool.
    for (i in which(readable & group_key == g & own_row)) {
      if (any(vapply(cands[qual], function(h) isTRUE(admits(h, i)), logical(1)))) next
      own_row[i] <- own_dz[i] <- own_rm[i] <- FALSE
      kept <- flags[[i]][!grepl(own_info, flags[[i]])]
      ordf <- ord_flags[[i]]
      if (any(grepl("treated as two independent groups", kept, fixed = TRUE))) {
        ordf <- ordf[!grepl(row_info, ordf)]
      }
      flags[[i]] <- c(ordf, kept)
      if (ord_disc[i]) {
        discordant[i] <- TRUE
        unatt[i] <- TRUE
      }
    }
    gtxt <- grp_txt(g)
    # the one the notes name: the closest to its rows, a standardizer without r first
    fit <- vapply(conv, function(h) {
      ix <- supp[[h]]
      v <- if (h == "dz") dz_at(ix, r_c[h]) else if (h == "drm") drm_at(ix, r_c[h]) else
        if (h == "ci") sdc_at(ix, r_c[h]) else plain_val[ix, as.integer(sub("plain", "", h))]
      x <- if (h == "ci") sdc_v[ix] else uu_v[ix]
      gap_v <- ifelse(v > 0, abs(x - v) / v, 0)
      # an interval at whichever of its two readings is nearer
      if (h == "ci") gap_v <- pmin(gap_v, ifelse(v > 0, abs(sdc_t_v[ix] - v) / v, 0), na.rm = TRUE)
      stats::median(gap_v)
    }, numeric(1))
    lead <- conv[order(round(fit, 6), match(conv, cands))][1]
    n_lead <- length(supp[[lead]])
    n_rows <- sum(cmp_rep & done & is.finite(r_dz) & group_key == g)

    for (i in which(readable & group_key == g)) {
      if (discordant[i]) next
      follows <- vapply(conv, function(h) {
        if (h %in% c("dz", "drm", "ci")) isTRUE(gives(h, i, r_c[h], 0.03, 0.05, mode_c[[h]])) else
          isTRUE(plain_ok[i, as.integer(sub("plain", "", h))])
      }, logical(1))
      if (any(follows)) {
        # the pool note states the convention once: a row that follows it does not repeat it
        flags[[i]] <- flags[[i]][!grepl(row_info, flags[[i]]) & !grepl(own_info, flags[[i]])]
        next
      }
      # explained by its own change statistic: not a row to hold against the convention
      if (own_row[i]) next
      far <- vapply(conv, function(h) {
        if (h %in% c("dz", "drm", "ci")) !isTRUE(gives(h, i, r_c[h], tol, rel_flag, mode_c[[h]])) else
          !isTRUE(gives(h, i, NA_real_, 0, rel_flag))
      }, logical(1))
      if (!all(far)) next
      unusual[i] <- TRUE
      # one message for the row: "reproduced with r = 0.04" beside "probably not computed
      # from these means and SDs" would say two things about one number
      # the legitimate way to be off the convention: the review took the SD of the change
      # where the study gives one, and imputed a correlation for its other rows only
      what <- paste0(
        if (smd) "this row was probably not computed from these means and SDs" else
          "the interval of this row was probably not computed from these SDs and this sample size",
        ", unless the review used a change SD the study reports")
      # an entered effect of 0 has no implied correlation, only a bound: the largest its
      # rounding allows
      r_txt <- if (is.finite(r_dz[i])) cor2(r_dz[i]) else if (is.finite(r_dz_hi[i]) && r_dz_hi[i] >= -1) {
        paste0("of at most ", cor2(r_dz_hi[i]))
      } else "below -1"
      flags[[i]] <- c(flags[[i]][!grepl(row_info, flags[[i]])], if (lead %in% c("dz", "ci")) {
        paste0("[UNUSUAL] Implied pre-post correlation ", r_txt, ", against ",
               cor2(r_c[lead]), " for the ", n_lead, " other rows of this pool - ", what, gtxt)
      } else {
        v <- if (lead == "drm") drm_at(i, r_c[lead]) else plain_val[i, as.integer(sub("plain", "", lead))]
        paste0("[UNUSUAL] Within-group SMD of ", num(uu_v[i]), " where the convention of this ",
               "pool gives ", sig3(v), " (", conv_lab(lead, r_c[lead]), ", ", n_lead,
               " other rows) - ", what, gtxt)
      })
    }

    is_indep <- g %in% indep_pool
    # The other candidates level with the one named. With pre and post SDs alike several
    # are one number (d_rm at any correlation and d_z at 0.5 are the pooled SD, whose two
    # corrections differ by 1% from n = 30): the note names the closest of them and counts
    # the rest, leaving out those that only repeat another.
    others <- setdiff(conv, lead)
    if ("dz" %in% conv) others <- setdiff(others, "drm")
    if (identical(lead, "plain5")) others <- setdiff(others, "plain4") else
      if ("plain4" %in% conv) others <- setdiff(others, "plain5")
    others <- others[order(round(fit[others], 6), match(others, cands))]
    # the arguments that reproduce the pool are not given to a user who passed the
    # correlation already, nor for a correlation of 0, which reproduces an analysis that
    # ignored the pairing
    pool_msg <- if (!smd) {
      paste0("[INFO] Pre-post correlation implied by this pool: ", n_lead, " of ", n_rows,
             " rows with an entered interval and pre/post SDs agree on about ", cor2(r_c[lead]),
             if (is_indep) ", the standard error of two independent groups" else
               if (!isTRUE(r_explicit)) paste0(" - r_pre_post = ", cor2(r_c[lead]),
                                               " reproduces the entered intervals") else "",
             gtxt)
    } else {
      also <- if (length(others)) paste0(
        ", and as well with ", conv_lab(others[1], r_c[others[1]]),
        if (length(others) > 1L) paste0(" (and ", length(others) - 1L, " other standardizer",
                                        if (length(others) > 2L) "s" else "", ")") else "") else ""
      arg <- conv_arg(lead, r_c[lead])
      if (lead %in% c("dz", "drm")) {
        paste0("[INFO] Pre-post correlation implied by this pool: ", n_lead, " of ", n_rows,
               " rows with pre/post means and SDs agree on about ", cor2(r_c[lead]), " under ",
               if (lead == "dz") "the change-score standardizer" else
                 "the change-score standardizer rescaled to the raw-score metric (d_rm)",
               also, " - ", arg, gtxt)
      } else {
        paste0("[INFO] Standardizer implied by this pool: ", n_lead, " of ", n_rows,
               " rows with pre/post means and SDs are reproduced with ", conv_lab(lead, NA_real_),
               also,
               if (is_indep) paste0(", the entered intervals being those of two independent groups (",
                                    indep_n[[g]][1], " of ", indep_n[[g]][2], " rows)") else "",
               if (nzchar(arg) && !is_indep) paste0(" - ", arg) else "", gtxt)
      }
    }
    first <- supp[[lead]][1]
    for (i in which(cmp_key == cmp_key[first])) flags[[i]] <- c(flags[[i]], pool_msg)
  }
  out()
}


#########

#' Determine if a V-flag is relevant to a given suffix ("_crude" or "_adjusted").
#'
#' Extracts the column name from the flag string: adjusted columns (ancova_*,
#' *_adj, cov_outcome_*, n_cov_ancova) go to _adjusted only, sample sizes and
#' mean_sd_pooled to both, everything else to _crude only.
#'
#' @param flag_str single V-flag string, e.g. "Asymmetric CI for 'md' ..."
#' @param suffix "_crude" or "_adjusted"
#' @return logical: TRUE if the flag should appear in this scope
#' @noRd
.v_flag_matches_scope <- function(flag_str, suffix) {
  # Extract column name from the quoted part, e.g. 'md'
  m <- regmatches(flag_str, regexpr("'[^']+'", flag_str))
  if (length(m) == 0) return(TRUE)  # Can't determine -> show everywhere
  col <- gsub("'", "", m)

  # Adjusted-only columns. n_cov_ancova, not every n_cov*: n_covariates is the
  # covariate count of the regression routes, which are crude (rp / zp have no adjusted
  # scope), and its message landed beside an empty es_adjusted (audit 2026-11-02b, F-09).
  if (grepl("ancova|_adj$|^cov_outcome|^n_cov_ancova$", col)) {
    return(suffix == "_adjusted")
  }

  # Shared columns (sample sizes, and the pooled SD, which the crude means_sd_pooled
  # and the adjusted ancova_means_sd_pooled both read): appear in both
  shared <- c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls",
              "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp",
              "mean_sd_pooled")
  if (col %in% shared) return(TRUE)

  # Everything else is crude-only
  return(suffix == "_crude")
}

#########

#' Two standardizations of one two-group pre/post SMD that disagree (E13)
#'
#' Under pool_sd = FALSE (the default) the two-group pre/post means and mean-change
#' routes standardize each arm by its own SD and subtract (Becker 1988, Morris 2008's
#' d_ppc1); under pool_sd = TRUE they divide the difference in change by one SD pooled
#' across arms, the convention of most reviews (RevMan, Morris 2008's d_ppc2). The two
#' coincide only at equal arm SDs and can differ in sign: King 2009, changes 3.2 (6.5)
#' vs 2.9 (5.0), MD +0.30, g -0.055 per arm, +0.033 pooled; Song 2021 (Li Dan 2025),
#' -3.13 (2.03) vs -1.00 (0.67), g -0.03 per arm, -0.88 pooled, -1.385 printed
#' (metaDETECT bench, 2026-11-03, point 4, chosen by the maintainer). Both values are
#' computed here with the routes themselves, on the row's own SDs, correlation (the
#' convert_df() argument where the row has none) and standardizer, so they are the
#' package's numbers under each setting. [INFO]: neither is wrong, the note says
#' which convention the row's value follows. The SD routes only (an SE or CI route
#' converts to the same SDs).
#'
#' @param raw_data,idx the raw data and, per row of the summary, its raw row
#' @param measure "d" or "g" (any other: no note)
#' @param method per-row pre_post_to_smd
#' @param r_default the r_pre_post convert_df() ran with
#' @param diff_max the largest difference accepted between the two values
#' @param mixed NULL, or attr(<metaConvert>, "mixed_dispersion") (I-H1): a row of mixed dispersions
#'   is read on the SDs convert_df() passed to the SD route that computed it, under the name of the
#'   route the row sits under
#' @return list of character vectors (one per row)
#' @noRd
.flag_pool_sd_divergence <- function(raw_data, idx, measure, method, r_default, diff_max, mixed = NULL) {
  n <- length(idx)
  out <- vector("list", n); for (i in seq_len(n)) out[[i]] <- character(0)
  if (!measure %in% c("d", "g") || n == 0L || !is.finite(diff_max)) return(out)
  col <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(raw_data[[nm]][idx])) else rep(NA_real_, n)
  lgl <- function(nm) if (nm %in% colnames(raw_data)) as.logical(raw_data[[nm]][idx]) %in% TRUE else rep(FALSE, n)
  r0 <- if (length(r_default) == 1L && is.finite(r_default) && abs(r_default) < 1) r_default else 0.8
  r_e <- col("r_pre_post_exp"); r_n <- col("r_pre_post_nexp")
  r_e[!is.finite(r_e) | abs(r_e) >= 1] <- r0; r_n[!is.finite(r_n) | abs(r_n) >= 1] <- r0
  ne0 <- col("n_exp"); nn0 <- col("n_nexp")
  sets <- list(
    list(route = "means_sd_pre_post", fun = es_from_means_sd_pre_post, rev = "reverse_means_pre_post",
         args = list(mean_pre_exp = col("mean_pre_exp"), mean_exp = col("mean_exp"),
                     mean_pre_sd_exp = col("mean_pre_sd_exp"), mean_sd_exp = col("mean_sd_exp"),
                     mean_pre_nexp = col("mean_pre_nexp"), mean_nexp = col("mean_nexp"),
                     mean_pre_sd_nexp = col("mean_pre_sd_nexp"), mean_sd_nexp = col("mean_sd_nexp")),
         sds = c("mean_pre_sd_exp", "mean_sd_exp", "mean_pre_sd_nexp", "mean_sd_nexp"),
         stems = c(pre = "mean_pre", post = "mean"),
         kinds = c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post"),
         what = "difference in change"),
    list(route = "mean_change_sd", fun = es_from_mean_change_sd, rev = "reverse_mean_change",
         args = list(mean_change_exp = col("mean_change_exp"), mean_change_sd_exp = col("mean_change_sd_exp"),
                     mean_change_nexp = col("mean_change_nexp"), mean_change_sd_nexp = col("mean_change_sd_nexp")),
         sds = c("mean_change_sd_exp", "mean_change_sd_nexp"),
         stems = c(chg = "mean_change"),
         kinds = c("mean_change_sd", "mean_change_se", "mean_change_ci"),
         what = "difference in mean change"))
  fmt <- function(v) formatC(v, digits = 3, format = "fg", flag = "#")
  for (st in sets) {
    # The SDs each route of the family reads: an SD as entered, an SE times sqrt(n), a 95% CI over
    # 2 qt(.975, n - 1) times sqrt(n), with the sizes that route reads (.mixed_dispersion(), its
    # sizes `n`, interface I-I1), and the note names the route the row sits under (cF-01 of the
    # verification of 2026-11-26: a row entered with SEs alone or CIs alone, which convert_df()
    # computes as the same row with SDs, got no note)
    ne <- ne0; nn <- nn0
    mx <- .mixed_dispersion(raw_data, stems = st$stems, arms = c("exp", "nexp"), all_rows = TRUE)
    if (!is.null(mx$n)) {
      ne <- ifelse(is.finite(mx$n$exp[idx]), mx$n$exp[idx], ne0)
      nn <- ifelse(is.finite(mx$n$nexp[idx]), mx$n$nexp[idx], nn0)
    }
    cells <- names(mx$sd)
    for (k in seq_along(cells)) {
      v <- mx$sd[[cells[k]]][idx]
      st$args[[st$sds[k]]] <- ifelse(is.finite(v), v, st$args[[st$sds[k]]])
    }
    # the route of the row: the least direct kind of dispersion its cells report (1 an SD, 2 an SE,
    # 3 a CI, read by .time_point_sd() as the routes read them)
    kind_row <- do.call(pmax, lapply(cells, function(cl) {
      arm <- sub("^.*_", "", cl); stem <- st$stems[[sub("_[^_]*$", "", cl)]]
      .time_point_sd(col(paste0(stem, "_sd_", arm)), col(paste0(stem, "_se_", arm)),
                     col(paste0(stem, "_ci_lo_", arm)), col(paste0(stem, "_ci_up_", arm)),
                     if (arm == "exp") ne else nn)$kind
    }))
    # the kind the row was read with (.mixed_dispersion()$read_kind: on a row with two kinds in every
    # cell, the first whose route has its sizes, lot 1 of 2.0.2, aF-04), else the least direct kind
    rk <- suppressWarnings(as.integer(mx$read_kind[idx]))
    kind_row <- ifelse(rk %in% 1:3, rk, kind_row)
    lab <- ifelse(kind_row %in% 1:3, st$kinds[pmin(pmax(kind_row, 1L), 3L)], st$route)
    # a row the SD route computed on mixed dispersions sits under an SE or CI route: its SDs are
    # those convert_df() passed (I-H1 of the fifth round, a sister of dF-02), and the note names
    # the route the row sits under
    if (!is.null(mixed)) {
      for (fr in names(mixed$computed_by)[mixed$computed_by %in% st$route]) {
        if (!fr %in% names(mixed$rows)) next
        on <- mixed$rows[[fr]][idx] %in% TRUE
        if (!any(on)) next
        lab[on] <- fr
        for (sc in intersect(st$sds, names(mixed$sd))) {
          v <- suppressWarnings(as.numeric(mixed$sd[[sc]][idx]))
          st$args[[sc]] <- ifelse(on & is.finite(v), v, st$args[[sc]])
        }
      }
    }
    vals <- do.call(cbind, st$args)
    ok <- which(rowSums(!is.finite(vals)) == 0 & is.finite(ne) & is.finite(nn) & ne >= 2 & nn >= 2 &
                  rowSums(as.matrix(vals[, st$sds, drop = FALSE]) <= 0) == 0)
    if (!length(ok)) next
    meth <- as.character(method)[ok]
    meth[is.na(meth) | !nzchar(meth)] <- "bonett"
    # the mean-change routes have no baseline SD: bonett and morris_dav become cooper
    # there, as convert_df() does
    if (st$route == "mean_change_sd") meth[meth %in% c("bonett", "morris_dav")] <- "cooper"
    a_args <- c(lapply(st$args, `[`, ok),
                list(n_exp = ne[ok], n_nexp = nn[ok], r_pre_post_exp = r_e[ok], r_pre_post_nexp = r_n[ok],
                     pre_post_to_smd = meth))
    a_args[[if (st$route == "mean_change_sd") "reverse_mean_change" else "reverse_means_pre_post"]] <- lgl(st$rev)[ok]
    sep <- .flags_route_call(st$fun, c(a_args, list(pool_sd = FALSE)), measure)
    pool <- .flags_route_call(st$fun, c(a_args, list(pool_sd = TRUE)), measure)
    if (is.null(sep) || is.null(pool)) next
    for (k in seq_along(ok)) {
      i <- ok[k]
      v1 <- sep[[measure]][k]; v2 <- pool[[measure]][k]; md <- sep$md[k]
      if (!is.finite(v1) || !is.finite(v2)) next
      flip <- v1 != 0 && v2 != 0 && sign(v1) != sign(v2)
      if (!flip && !(abs(v1 - v2) > diff_max + 1e-12)) next
      out[[i]] <- c(out[[i]], sprintf(paste0(
        "[INFO] Standardizations disagree%s: %s = %s with each arm standardized by its own SD ",
        "(pool_sd = FALSE, from %s), %s with one SD pooled across arms (pool_sd = TRUE), for a ",
        "%s of %s - the two coincide only when the arms' SDs are equal"),
        if (flip) " in sign" else "", measure, fmt(v1), lab[i], fmt(v2), st$what,
        if (is.finite(md)) fmt(md) else "NA"))
    }
  }
  out
}


#' Apply all quality/plausibility flags to the summary dataframe
#' @param res data.frame, the assembled summary result
#' @param measure character, the effect size measure
#' @param exp logical, whether the measure is on exp() scale
#' @param suffix character, "" or "_crude" or "_adjusted"
#' @param raw_data data.frame, the original input data
#' @param opts list of flag options (thresholds)
#' @param input_validation character vector (one per raw_data row), or NULL.
#'   Contains semicolon-separated validation flags from .validate_input_data().
#' @param route_d NULL, or a named list of the d and d_se columns of every route, rows aligned
#'   with raw_data (E10 under r and z, mE-01; E14 under r, z and or, fD-04; the magnitude of a
#'   mean difference and the guard of E5 under md, fD-03)
#' @param user_no_se NULL, or attr(object, "user_no_se"): the user values without a usable
#'   SE or interval the user routes examined, with whether the route gave them an estimate
#'   (Q6; read by A6, kM-13)
#' @param scope_routes NULL, or list(crude, adjusted): the routes of each scope, for a frame
#'   that stacks both (E14)
#' @param med_to_mean the mean the median routes rebuilt ("luo" or "wan", E14)
#' @param logreg_ratio_read NULL, or attr(object, "logreg_ratio_read"): the ratio the
#'   logistic-regression route read on each row of raw_data ("or", "rr", NA), for the flag of
#'   its direction (.route_reversed()) and E10
#' @param mixed_dispersion NULL, or attr(object, "mixed_dispersion") (interface I-H1): the rows a
#'   SD route computed on mixed dispersions, the SDs it read, and which route that was
#' @return data.frame with added flags column
#' @noRd
.flag_es_quality <- function(res, measure, exp, suffix, raw_data, opts,
                             input_validation = NULL,
                             alpha_to_es = "bonett",
                             icc_to_es = "bonett",
                             omega_to_es = "bonett",
                             prop_to_es = "raw",
                             pre_post_to_smd = "bonett",
                             pool_sd = FALSE,
                             r_defaulted = NULL,
                             smd_denom = NULL,
                             es_order = NULL,
                             z_transform = NULL,
                             sem_to_es = "log",
                             route_es = NULL,
                             r_defaulted_exp = NULL,
                             pre_post_explicit = NULL,
                             r_pre_post_value = NULL,
                             route_d = NULL,
                             user_no_se = NULL,
                             scope_routes = NULL,
                             med_to_mean = "luo",
                             logreg_ratio_read = NULL,
                             table_empty_cell = NULL,
                             r_pre_post_entered = NULL,
                             mixed_dispersion = NULL,
                             mann_whitney_z = NULL) {
  n <- nrow(res)
  flag_col <- paste0("flags", suffix)
  # the |z| each route of a rank test read on each row of raw_data (attr "mann_whitney_z" of the
  # object, one column per route): E5 opposes such a route to another only where the test is
  # significant (.mann_whitney_significant(), decision 6 c of the maintainer, 2026-11-25). NULL for
  # an object of an earlier version, which has no such route
  if (!is.null(mann_whitney_z) &&
      (is.null(raw_data) || !is.data.frame(mann_whitney_z) || nrow(mann_whitney_z) != nrow(raw_data))) {
    mann_whitney_z <- NULL
  }
  # the rows of the SE and CI routes the SD route computed on mixed dispersions, and the SDs
  # convert_df() passed to it (interface I-H1 of the fifth round, dF-02, dF-04): a check that calls
  # such a route again calls the route that computed the row, on those SDs (.reread_target()). NULL
  # for an object of an earlier version: the route of the frame on the raw columns, as before
  if (!is.null(mixed_dispersion) &&
      (is.null(raw_data) || !is.list(mixed_dispersion) ||
       !all(c("rows", "sd", "computed_by") %in% names(mixed_dispersion)) ||
       !is.data.frame(mixed_dispersion$rows) || nrow(mixed_dispersion$rows) != nrow(raw_data) ||
       !is.data.frame(mixed_dispersion$sd) || nrow(mixed_dispersion$sd) != nrow(raw_data) ||
       !any(unlist(mixed_dispersion$rows) %in% TRUE))) {
    mixed_dispersion <- NULL
  }
  # the sizes convert_df() passed to the SD route of a mixed row (interface I-I1 of the sixth
  # round): optional, an object of an earlier version has none and the raw sizes are read
  if (!is.null(mixed_dispersion$n) &&
      (!is.data.frame(mixed_dispersion$n) || nrow(mixed_dispersion$n) != nrow(raw_data))) {
    mixed_dispersion$n <- NULL
  }
  # whether the 2x2 table each phi / chi-square route rebuilt has an empty cell, on each row of
  # raw_data (interface I-G1 of the fourth round of the broad audit of 59f8bb0, eF-05, eF-06): a
  # data.frame with one logical column per route; NULL for an object of an earlier version, whose
  # checks keep their reading (B5 allows the correction gap on any phi / chi-square row, E10 and
  # F4 read the cells of the row only)
  tec_routes <- c("phi", "chisq", "chisq_pval")
  if (!is.null(table_empty_cell) &&
      (is.null(raw_data) || !is.data.frame(table_empty_cell) || nrow(table_empty_cell) != nrow(raw_data))) {
    table_empty_cell <- NULL
  }
  # which arms' pre-post correlation the user entered, on each row of raw_data (I-G3, eD-04): a
  # data.frame (exp, nexp); NULL for an object of an earlier version
  if (!is.null(r_pre_post_entered) &&
      (is.null(raw_data) || !is.data.frame(r_pre_post_entered) || nrow(r_pre_post_entered) != nrow(raw_data))) {
    r_pre_post_entered <- NULL
  }
  # the ratio es_from_logreg_t() read on each row of raw_data (interface I-F2 of the third round
  # of the broad audit of 59f8bb0, fF-01); NULL for an object of an earlier version
  if (!is.null(logreg_ratio_read) && (is.null(raw_data) || length(logreg_ratio_read) != nrow(raw_data))) {
    logreg_ratio_read <- NULL
  }
  if (is.null(pre_post_explicit)) {
    pre_post_explicit <- c(r_pre_post = FALSE, pre_post_to_smd = FALSE)
  }
  # The r-sensitivity note of A6 / E2 / E2b says "the default r_pre_post". When the user
  # passed the correlation to convert_df() it is not a default any more: the note gives it.
  r_note_txt <- if (isTRUE(pre_post_explicit[["r_pre_post"]]) && !is.null(r_pre_post_value) &&
                    length(r_pre_post_value) == 1L && is.finite(r_pre_post_value)) {
    paste0(" (r-sensitive: computed at the r_pre_post passed to convert_df() (",
           format(round(r_pre_post_value, 4), nsmall = 2, trim = TRUE, scientific = FALSE),
           ") - re-check with the true pre-post correlation)")
  } else NULL

  es <- suppressWarnings(as.numeric(as.character(res[[paste0("es", suffix)]])))
  se <- suppressWarnings(as.numeric(as.character(res[[paste0("se", suffix)]])))
  ci_lo <- suppressWarnings(as.numeric(as.character(res[[paste0("es_ci_lo", suffix)]])))
  ci_up <- suppressWarnings(as.numeric(as.character(res[[paste0("es_ci_up", suffix)]])))

  row_idx_map <- match(res$row_id, raw_data$row_id)
  # Per-row grouping key for the cross-row checks (D1/D2/D3, G, H, E4/E6/E7).
  # NULL flag_group -> a single "__all__" pool (unchanged whole-dataset behaviour).
  group_key <- .build_group_key(raw_data, opts$flag_group, idx = row_idx_map, n = n)
  # The key the user defined (flag_group), kept for the labels of the pools: the scope
  # folded into group_key below is not a group of the user's ("within group 'crude'",
  # audit 2026-11-02b F-15). Identical to group_key in the wide layout.
  group_key_user <- group_key
  # Under format_adjusted = "long" (and main_es = FALSE with split_adjusted = TRUE)
  # this function runs ONCE, with suffix = "", on a frame that stacks each
  # comparison's crude and its adjusted row. Those are two estimands from one study:
  # pooled together, Category H flagged every row as a duplicate of itself (3 studies
  # with distinct study_ids: 6 of 6 rows flagged) and the D1 IQR pool absorbed the
  # second cluster, hiding a genuine outlier the wide format reports
  # (AUDIT-2026-09-07). Scope every cross-row check by estimation scope, which is
  # what the wide format does by calling this function once per suffix. The
  # comparison representatives below are unchanged (they were already keyed on
  # adjusted_input).
  if (identical(suffix, "") && "adjusted_input" %in% colnames(res)) {
    scope_lab <- ifelse(res$adjusted_input %in% TRUE, "adjusted", "crude")
    if (length(unique(scope_lab)) > 1L) {
      group_key <- ifelse(group_key == "__all__", scope_lab,
                          paste(group_key, scope_lab, sep = "\r"))
    }
  }
  # " (within group '<label>')" for a pool of group_key, the label being the user's
  # group, and only when the user's key defines several pools
  multi_grp_user <- length(unique(group_key_user)) > 1L
  .gtxt <- function(g) {
    if (!multi_grp_user) return("")
    paste0(" (within group '", .group_label(group_key_user[match(g, group_key)]), "')")
  }

  # ---- Comparison representatives (route view) --------------------------------
  # Every cross-row check below assumes one row is one comparison, since it compares
  # a study against its peers. Under main_es = FALSE a comparison occupies one row
  # per estimation route, which breaks that invariant and changes the checks' unit of
  # analysis without saying so: a study with k routes enters the IQR pool k times,
  # masking its own outlier status, counts k times toward the direction-conflict
  # floor, and matches its own study_id k times in the duplication check.
  #
  # Every cross-row property is therefore decided on one representative row per
  # (row_id, scope), and the verdict is broadcast back to that comparison's rows.
  # When main_es = TRUE every row is its own representative, cmp_map is the identity,
  # and this step does nothing, so the default path is unchanged.
  cmp_key <- paste(res$row_id,
                   if ("adjusted_input" %in% colnames(res)) res$adjusted_input else "",
                   sep = "\r")
  # The representative is the route the hierarchy would actually SELECT, not simply the
  # first row of the group. Under main_es = FALSE the rows of a comparison appear in the
  # internal list-construction order, which is not the hierarchy order, so taking the
  # first row picked an arbitrary route: every cross-row verdict was then computed from
  # an estimate the user never sees, and an outlier carried by the selected route could
  # go unreported (main_es = TRUE flagged it, main_es = FALSE did not).
  # es_order is the vector of info_used values ranked by the hierarchy, supplied by
  # summary(). Rows whose method is absent from it rank last, and when it is unavailable
  # the previous first-row behaviour is kept. Under main_es = TRUE each comparison has a
  # single row, so the choice is vacuous and the default path stays bit-for-bit identical.
  cmp_rank <- if (!is.null(es_order) && "info_used" %in% colnames(res)) {
    rk <- match(as.character(res$info_used), as.character(es_order))
    ifelse(is.na(rk), .Machine$integer.max, rk)
  } else {
    seq_len(n)
  }
  cmp_rep_i <- if (n > 0L) {
    sort(unname(vapply(split(seq_len(n), cmp_key),
                       function(ix) ix[which.min(cmp_rank[ix])], integer(1))))
  } else {
    integer(0)
  }
  cmp_map <- match(cmp_key, cmp_key[cmp_rep_i])     # every row -> its representative slot
  cmp_rep <- seq_len(n) %in% cmp_rep_i              # logical mask over all rows
  # Expand a length(cmp_rep_i) list of flag tokens back to all n rows.
  .cmp_broadcast <- function(sub) {
    out <- vector("list", n)
    for (i in seq_len(n)) out[[i]] <- sub[[cmp_map[i]]]
    out
  }
  # Per-row r_pre_post-default flag (aligned to raw_data rows, like input_validation)
  r_def_row <- if (!is.null(r_defaulted)) {
    as.logical(r_defaulted[row_idx_map])
  } else {
    rep(FALSE, n)
  }
  # per-row endpoint-SMD standardizer (Glass rows use control-df CIs -- A6)
  smd_denom_row <- if (!is.null(smd_denom)) {
    as.character(smd_denom[row_idx_map])
  } else {
    NULL
  }
  n_sample <- if ("n_sample" %in% colnames(raw_data)) {
    raw_data$n_sample[row_idx_map]
  } else {
    rep(NA_real_, n)
  }
  n_exp_vec <- if ("n_exp" %in% colnames(raw_data)) {
    raw_data$n_exp[row_idx_map]
  } else {
    rep(NA_real_, n)
  }
  n_nexp_vec <- if ("n_nexp" %in% colnames(raw_data)) {
    raw_data$n_nexp[row_idx_map]
  } else {
    rep(NA_real_, n)
  }
  # Total N: prefer n_sample, fall back to n_exp + n_nexp
  n_total <- ifelse(!is.na(n_sample), n_sample,
                    ifelse(!is.na(n_exp_vec) & !is.na(n_nexp_vec),
                           n_exp_vec + n_nexp_vec, NA_real_))
  # A within-group estimate (dw, gw, mdw) is the pre-post change of ONE arm, which the
  # single-group routes read from n_exp: its size is n_exp, then n_sample. Taking
  # n_exp + n_nexp doubled it, and n_exp alone gave no size at all, so F1/F2 were
  # skipped and D2 compared raw SEs (proposal P7).
  if (measure %in% c("dw", "gw", "mdw")) {
    n_total <- ifelse(!is.na(n_exp_vec), n_exp_vec, n_sample)
  }

  n_est_col <- paste0("n_estimations", suffix)
  disp_col <- paste0("dispersion_es", suffix)
  overlap_col <- paste0("overlap_min_max", suffix)
  diff_col <- paste0("diff_min_max", suffix)

  n_estimations <- suppressWarnings(as.numeric(as.character(res[[n_est_col]])))
  dispersion <- suppressWarnings(as.numeric(as.character(res[[disp_col]])))
  disp_log_col <- paste0("dispersion_es_log", suffix)
  dispersion_log <- if (disp_log_col %in% colnames(res)) {
    suppressWarnings(as.numeric(as.character(res[[disp_log_col]])))
  } else NULL
  overlap <- suppressWarnings(as.numeric(as.character(res[[overlap_col]])))
  diff_mm <- suppressWarnings(as.numeric(as.character(res[[diff_col]])))

  info_col <- paste0("info_used", suffix)
  min_info_col <- paste0("min_info", suffix)
  max_info_col <- paste0("max_info", suffix)
  info_used <- if (info_col %in% colnames(res)) as.character(res[[info_col]]) else NULL
  min_info_vec <- if (min_info_col %in% colnames(res)) as.character(res[[min_info_col]]) else NULL
  max_info_vec <- if (max_info_col %in% colnames(res)) as.character(res[[max_info_col]]) else NULL
  # The group sizes the route each row ends with read (interface I-J1 of the seventh round of the
  # broad audit, .route_read_sizes()): a route of .n_sample_fill_routes() completes a group from
  # n_sample, and the row is then read with that size, as the same row entered with both sizes
  # (bF-02 of the verification of 2026-11-27: F2 read n_nexp as entered beside a route that had
  # completed it, and kept its flat ceiling beside a correct SE). Read by F1 to F5, by the
  # magnitude of a mean difference and C10 (.flag_plausibility()), by D2 and D3. A6 keeps the
  # sizes as entered: it reads the quantile each interval was built with (I-A6), and its sizes
  # only for an object of an earlier version, whose routes did not complete a group. B5 reads the
  # size of the control group of a 2x2 table, whose routes complete none
  # The rule of each route (lot 1 of 2.0.2, aF-01 to aF-03, aF-06 of the verification of 2026-11-28):
  # the routes of .fill_arms_routes() and of .margin_fill_routes() complete a group too, and a value
  # entered by the user reads the sizes of the native column of its type; rrs() passes each reader
  # the outcome margins and the user types of the rows (one per row, n rows)
  rc_rd <- function(nm) if (nm %in% colnames(raw_data)) suppressWarnings(as.numeric(raw_data[[nm]][row_idx_map])) else rep(NA_real_, n)
  ut_rd <- function(sc) {
    lab_nm <- paste0("user_es_original_measure_", sc)
    lab <- if (lab_nm %in% colnames(raw_data)) raw_data[[lab_nm]][row_idx_map] else rep(NA, n)
    if (!length(lab)) return(character(0))
    tt <- .user_normalise_type(lab)
    ifelse(tt$blank, measure, tt$type)
  }
  n_cases_rd <- rc_rd("n_cases"); n_controls_rd <- rc_rd("n_controls")
  ut_crude_rd <- ut_rd("crude"); ut_adj_rd <- ut_rd("adj")
  rrs <- function(routes, ne = n_exp_vec, nn = n_nexp_vec, ns = n_sample) {
    .route_read_sizes(routes, ne, nn, ns, n_cases = n_cases_rd, n_controls = n_controls_rd,
                      user_type_crude = ut_crude_rd, user_type_adj = ut_adj_rd)
  }
  rd_sz <- if (n > 0L) {
    rrs(if (is.null(info_used)) rep(NA_character_, n) else info_used)
  } else list(n_exp = n_exp_vec, n_nexp = n_nexp_vec)
  n_exp_rd <- rd_sz$n_exp
  n_nexp_rd <- rd_sz$n_nexp

  # baseline columns for the min NNT flag (B5)
  baseline_risk_vec <- if ("baseline_risk" %in% colnames(raw_data)) {
    raw_data$baseline_risk[match(res$row_id, raw_data$row_id)]
  } else {
    NULL
  }
  # B5's person-time floor needs the rate es_from_cases_time() ACTUALLY used, which is
  # the baseline_rate column when supplied and n_cases_nexp / time_nexp otherwise
  # (R/es_from_stand_IRR.R). Reading only the column left every auto-computed row with
  # no lower bound at all once B3 stopped applying the risk-scale one to it.
  baseline_rate_vec <- if ("baseline_rate" %in% colnames(raw_data)) {
    raw_data$baseline_rate[match(res$row_id, raw_data$row_id)]
  } else {
    NULL
  }
  if (all(c("n_cases_nexp", "time_nexp") %in% colnames(raw_data))) {
    idx_br <- match(res$row_id, raw_data$row_id)
    cases_n <- suppressWarnings(as.numeric(raw_data$n_cases_nexp[idx_br]))
    time_n  <- suppressWarnings(as.numeric(raw_data$time_nexp[idx_br]))
    derived <- ifelse(!is.na(cases_n) & !is.na(time_n) & is.finite(time_n) & time_n > 0,
                      cases_n / time_n, NA_real_)
    if (is.null(baseline_rate_vec)) {
      baseline_rate_vec <- derived
    } else {
      miss_br <- is.na(baseline_rate_vec)
      baseline_rate_vec[miss_br] <- derived[miss_br]
    }
  }

  # B5's floor is the uncorrected baseline risk or rate, but a table or a person-time
  # pair with an empty cell is computed on +0.5-corrected counts, whose NNT can sit just
  # below that floor with nothing wrong: 0/1000 vs 2/20 gives 8.44 against a floor of 10,
  # and metafor's RD on the same counts agrees with the route. [INVALID] fell on valid
  # data (audit 2026-10-07). On such a row, a baseline equal to the table's own control
  # risk (or rate) is replaced by its corrected value, the one the route used; a baseline
  # that contradicts the table keeps its floor, which is what the check is for.
  .b5_num <- function(nm) if (nm %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data[[nm]][match(res$row_id, raw_data$row_id)]))
  } else rep(NA_real_, nrow(res))
  .b5_ce <- .b5_num("n_cases_exp"); .b5_cn <- .b5_num("n_cases_nexp")
  .b5_ke <- .b5_num("n_controls_exp"); .b5_kn <- .b5_num("n_controls_nexp")
  .b5_nn <- .b5_num("n_nexp")
  .b5_ke[is.na(.b5_ke)] <- (.b5_num("n_exp") - .b5_ce)[is.na(.b5_ke)]
  .b5_kn[is.na(.b5_kn)] <- (.b5_nn - .b5_cn)[is.na(.b5_kn)]
  .b5_n2 <- .b5_cn + .b5_kn
  .b5_t2 <- .b5_num("time_nexp")
  .b5_same <- function(a, b) !is.na(a) & !is.na(b) & abs(a - b) <= 1e-6 * pmax(abs(b), 1e-12)
  # risk branch: an empty cell anywhere in the table. Its NNT is read with the correction gap
  # 0.5 / (n_nexp + 1) beside a baseline risk at its rounding (.rd_bound_verdict(), the rule
  # B6c shares; second round of the broad audit of 59f8bb0, gD-09, gD-10 = A). The baseline
  # risk was replaced by the corrected control risk only where it equalled the raw one to
  # 1e-6, which a risk printed to two decimals almost never does: 143 of 1083 correct tables
  # with an empty exposed cell were [INVALID] beside the risk printed to two decimals.
  .b5_zero2x2 <- (.b5_ce %in% 0) | (.b5_cn %in% 0) | (.b5_ke %in% 0) | (.b5_kn %in% 0)
  # A table entered by the proportion of cases of each group (route 2x2_prop) has an empty cell
  # where a proportion is 0 or 1 (fA-01 of the verification of 2026-11-22: the same table entered
  # by its cells had no flag, by its proportions an [INVALID])
  .b5_zero2x2 <- .b5_zero2x2 | (.b5_num("prop_cases_exp") %in% c(0, 1)) |
    (.b5_num("prop_cases_nexp") %in% c(0, 1))
  # the size of the non-exposed group, by the rule of the margins where the row gives neither it
  # nor its cells (.complete_margins(), read by the routes)
  .b5_nn_m <- .complete_margins(.b5_num("n_exp"), .b5_nn, .b5_num("n_cases"), .b5_num("n_controls"),
                                .b5_num("n_sample"))$n_nexp
  rd_cc_vec <- .rd_cc_margin(ifelse(is.finite(n_nexp_vec), n_nexp_vec,
                                    ifelse(is.finite(.b5_n2), .b5_n2, .b5_nn_m)))
  # B5 on a table a phi or a chi-square rebuilds with its margins: the route records whether the
  # table it rebuilt has an empty cell (interface I-G1, eF-05 of the verification of 2026-11-23),
  # and the correction gap is allowed where it has one only (a wrong baseline risk was missed on
  # 26 of 150 full tables entered by their chi-square). NA, no table rebuilt, is no empty cell. An
  # object of an earlier version has no record: the gap is allowed on every such row, as before
  # (fA-01; the table is not rebuilt here, which would copy the route).
  # The empty cell of the table each route of a row used: the cells (or the proportions) of the
  # row for every route, the record of the route for a phi or chi-square route
  tec_at <- function(rt) {
    rt <- as.character(rt)
    out <- .b5_zero2x2
    on <- !is.na(rt) & rt %in% tec_routes
    if (!any(on)) return(out)
    if (is.null(table_empty_cell)) {
      out[on] <- TRUE
    } else {
      for (u in unique(rt[on])) {
        w <- which(on & rt == u)
        v <- if (u %in% names(table_empty_cell)) table_empty_cell[[u]][row_idx_map[w]] else rep(NA, length(w))
        out[w] <- v %in% TRUE
      }
    }
    out
  }
  .b5_empty <- if (is.null(info_used)) .b5_zero2x2 else tec_at(info_used)
  # person-time branch: no events in either arm
  .b5_zero_pt <- (.b5_ce %in% 0) | (.b5_cn %in% 0)
  if (!is.null(baseline_rate_vec)) {
    raw_rate <- .b5_cn / .b5_t2
    fix <- .b5_zero_pt & .b5_same(baseline_rate_vec, raw_rate)
    baseline_rate_vec[fix] <- ((.b5_cn + 0.5) / .b5_t2)[fix]
  }

  # covariate count, for the A6 CI-width check: .es_from_d() builds the d/g interval
  # of an ADJUSTED row on qt(.975, N - 2 - q), so A6 must expect the same df
  n_cov_row <- if ("n_cov_ancova" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$n_cov_ancova[match(res$row_id, raw_data$row_id)]))
  } else {
    NULL
  }

  # Same, for the regression covariate count: a partial-correlation ("rp") row has
  # Fisher-z variance 1/(n_sample - n_covariates - 3), while its raw-scale SE uses
  # one additional residual df. A6 needs this count separately from n_cov_ancova.
  n_covariates_row <- if ("n_covariates" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$n_covariates[match(res$row_id, raw_data$row_id)]))
  } else {
    NULL
  }

  # The user rows whose interval the route built from the sizes (Q6, estimate = TRUE in
  # convert_df()'s record): the scope is the one of the route the row ended with, which
  # holds in every layout. An object without the record keeps the user rule.
  route_ci_row <- rep(FALSE, n)
  if (is.data.frame(user_no_se) && nrow(user_no_se) > 0L && !is.null(info_used) &&
      all(c("row", "scope", "estimate") %in% names(user_no_se))) {
    scope_u <- ifelse(info_used %in% "user_input_crude", "crude",
                      ifelse(info_used %in% "user_input_adj", "adjusted", NA_character_))
    est_u <- user_no_se$estimate %in% TRUE & !(user_no_se$has_var %in% TRUE)
    key_u <- paste(user_no_se$row[est_u], user_no_se$scope[est_u], sep = "\r")
    route_ci_row <- !is.na(scope_u) & paste(res$row_id, scope_u, sep = "\r") %in% key_u
  }
  # The quantile each interval was built with (interface I-A6 of the second round of the
  # broad audit of 59f8bb0): a native route's from .generate_df() (.ci_crit<suffix>), a user
  # value's from the record of the user route (its ci_crit column, NA where the interval is
  # the one the study prints)
  crit_nm <- paste0(".ci_crit", suffix)
  ci_crit_row <- if (crit_nm %in% colnames(res)) {
    suppressWarnings(as.numeric(res[[crit_nm]]))
  } else rep(NA_real_, n)
  if (!is.null(info_used) && is.data.frame(user_no_se) && nrow(user_no_se) > 0L &&
      all(c("row", "scope", "ci_crit") %in% names(user_no_se))) {
    scope_c <- ifelse(info_used %in% "user_input_crude", "crude",
                      ifelse(info_used %in% "user_input_adj", "adjusted", NA_character_))
    rec_c <- user_no_se[is.finite(suppressWarnings(as.numeric(user_no_se$ci_crit))), , drop = FALSE]
    m_c <- match(paste(res$row_id, scope_c, sep = "\r"), paste(rec_c$row, rec_c$scope, sep = "\r"))
    on_c <- !is.na(scope_c) & !is.na(m_c)
    ci_crit_row[on_c] <- as.numeric(rec_c$ci_crit[m_c[on_c]])
  }
  f_a <- .flag_numeric_integrity(es, se, ci_lo, ci_up, info_used,
                                  measure = measure, exp = exp,
                                  n_total = n_total, n_exp = n_exp_vec,
                                  n_nexp = n_nexp_vec,
                                  enable_informational = isTRUE(opts$enable_informational),
                                  r_defaulted = r_def_row,
                                  prop_to_es = prop_to_es,
                                  smd_denom = smd_denom_row,
                                  n_cov_ancova = n_cov_row,
                                  n_covariates = n_covariates_row,
                                  r_note = r_note_txt,
                                  route_ci = route_ci_row,
                                  ci_crit = ci_crit_row)
  # where the row's route reversed its estimate (B5's side, D2's table: B-02 / B-06)
  reversed_vec <- if (is.null(info_used)) rep(FALSE, n) else
    .route_reversed(info_used, raw_data, row_idx_map, ratio_read = logreg_ratio_read)
  # the type (the measure requested for an empty label) and the value of the user entry the
  # row's user route read, for the rounding B5 gives an NNT (audit 2026-11-15, jB-03)
  user_type_vec <- rep(NA_character_, n)
  user_value_vec <- rep(NA_real_, n)
  if (!is.null(info_used)) {
    for (sc in c("crude", "adj")) {
      w <- which(info_used %in% paste0("user_input_", sc))
      if (!length(w)) next
      lab_nm <- paste0("user_es_original_measure_", sc)
      lab <- if (lab_nm %in% colnames(raw_data)) raw_data[[lab_nm]][row_idx_map[w]] else rep(NA, length(w))
      tt <- .user_normalise_type(lab)
      user_type_vec[w] <- ifelse(tt$blank, measure, tt$type)
      val_nm <- paste0("user_es_", sc)
      if (val_nm %in% colnames(raw_data)) {
        user_value_vec[w] <- suppressWarnings(as.numeric(raw_data[[val_nm]][row_idx_map[w]]))
      }
    }
    # the risk difference entered in the rd routes is read at its rounding too, by B5 as by
    # B6c (gD-09: the two readers of one bound read the same cases)
    w <- which(info_used %in% c("rd_se", "rd_ci", "rd_pval"))
    if (length(w) && "rd" %in% colnames(raw_data)) {
      user_type_vec[w] <- "rd"
      user_value_vec[w] <- suppressWarnings(as.numeric(raw_data$rd[row_idx_map[w]]))
    }
  }
  f_b <- .flag_bounds_violations(es, se, ci_lo, ci_up, measure, exp, info_used,
                                 user_type = user_type_vec, user_value = user_value_vec,
                                 rd_cc_margin = rd_cc_vec, empty_cell = .b5_empty,
                                 omega_to_es = omega_to_es,
                                  baseline_risk = baseline_risk_vec,
                                  baseline_rate = baseline_rate_vec,
                                  alpha_to_es = alpha_to_es,
                                  icc_to_es = icc_to_es,
                                  prop_to_es = prop_to_es,
                                  reversed = reversed_vec)
  icc_k_vec <- if ("n_measurements" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$n_measurements[row_idx_map]))
  } else NULL
  # the d of each route, rows aligned with res (route_d is built by summary() under every
  # measure): under md the magnitude check and the guard of E5 read a mean difference in the
  # SD its route's d is standardized by (fD-03 of the verification of 2026-11-22)
  route_d_at <- function(rt, i) {
    fr <- if (is.null(route_d) || is.na(rt) || is.na(row_idx_map[i])) NULL else route_d[[rt]]
    if (is.null(fr) || is.null(fr$d) || length(fr$d) < row_idx_map[i]) return(NA_real_)
    suppressWarnings(as.numeric(as.character(fr$d[row_idx_map[i]])))
  }
  # Under md the magnitude check and the guard of E5 read the mean difference in the SD the route
  # gives under the default standardizers of the SMDs, pooled over the two groups (eF-03, eG-02,
  # and eF-04, decided by the maintainer on 2026-11-24): a route whose d depends on pre_post_to_smd,
  # pool_sd or smd_denom is called again (.route_reread()) with the default pre_post_to_smd (cooper
  # on a change route, as convert_df() gives it), pool_sd = TRUE and smd_denom = "pooled", so that
  # |md / d| is an SD of the scores: under pool_sd = FALSE the d of two groups standardized each by
  # its own SD is divided by no single SD (|md / d| was 4.58 for SDs of 4.74 and 9.49), and the
  # options read under d (morris_dz, glass) change nothing of an md. Other routes keep their d.
  # Called on the routes the two checks read only (the selected, the smallest and the largest).
  md_reread_args <- c("pre_post_to_smd", "pool_sd", "smd_denom")
  md_def <- list()
  md_d_at <- function(rt, i) {
    rt <- as.character(rt)
    if (is.na(rt) || is.na(row_idx_map[i])) return(NA_real_)
    f <- .route_function(rt)
    if (is.null(f) || !any(md_reread_args %in% names(formals(f)))) return(route_d_at(rt, i))
    if (is.null(md_def[[rt]])) {
      on_rt <- which((if (is.null(info_used)) FALSE else info_used %in% rt) |
                       (if (is.null(min_info_vec)) FALSE else min_info_vec %in% rt) |
                       (if (is.null(max_info_vec)) FALSE else max_info_vec %in% rt))
      v <- rep(NA_real_, n)
      if (length(on_rt)) {
        # a row of mixed dispersions on the route that computed it, with the SDs convert_df()
        # passed to it (I-H1, dF-02: called on the raw columns, the SE route of a change SD in one
        # group and an SE in the other gave no d, and the check read the SD the SE implies)
        v[on_rt] <- .route_reread(rep(rt, length(on_rt)), raw_data, row_idx_map[on_rt],
                                  override = list(pre_post_to_smd = "bonett", pool_sd = TRUE,
                                                  smd_denom = "pooled"),
                                  mixed = mixed_dispersion)$d
      }
      md_def[[rt]] <<- v
    }
    md_def[[rt]][i]
  }
  sel_d_vec <- if (identical(measure, "md") && !is.null(info_used)) {
    vapply(seq_len(n), function(i) md_d_at(as.character(info_used[i]), i), numeric(1))
  } else NULL
  f_c <- .flag_plausibility(es, se, measure, opts, n_sample, info_used,
                            n_exp = n_exp_rd, n_nexp = n_nexp_rd,
                            exp = exp, prop_to_es = prop_to_es,
                            alpha_to_es = alpha_to_es, icc_to_es = icc_to_es,
                            omega_to_es = omega_to_es, icc_k = icc_k_vec,
                            sel_d = sel_d_vec)
  # D3's branch (i) must be on the same scale as its SE-implied branch (ii), and that
  # scale depends on the measure and on the scope:
  #   within-subject (mdw/dw/gw) -> the CHANGE-score SD, which is what the paired SE
  #     inverts to. The endpoint SD is a different quantity entirely
  #     (SD_change = SD sqrt(2 - 2r), i.e. 0.63x at the package's default r = 0.8), and
  #     feeding it in split one pool across two estimands and false-fired at the
  #     default gate on error-free data.
  #   adjusted scope -> the ANCOVA residual SD, which is what the adjusted SE inverts
  #     to; the crude endpoint SD is a marginal quantity and is larger by 1/sqrt(1-R^2).
  .d3_sd_col <- function(nm) if (nm %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data[[nm]][match(res$row_id, raw_data$row_id)]))
  } else NULL
  .d3_sd_pick <- function(arm, adjusted = identical(suffix, "_adjusted")) {
    cands <- if (measure %in% c("mdw", "dw", "gw")) {
      paste0("mean_change_sd_", arm)
    } else if (adjusted) {
      c(paste0("ancova_mean_sd_", arm), paste0("mean_sd_", arm))
    } else {
      paste0("mean_sd_", arm)
    }
    out <- NULL
    for (nm in cands) {
      v <- .d3_sd_col(nm)
      if (is.null(v)) next
      if (is.null(out)) out <- v else out[is.na(out)] <- v[is.na(out)]
    }
    out
  }
  sd_exp_vec  <- .d3_sd_pick("exp")
  sd_nexp_vec <- .d3_sd_pick("nexp")
  # Under format_adjusted = "long" (suffix "") an adjusted row reads the residual SDs, as
  # the adjusted scope of the wide layout does: it read the crude endpoint SDs, and its SD
  # outlier was the crude row's (audit 2026-11-06, found with nE-02).
  if (identical(suffix, "") && "adjusted_input" %in% colnames(res) &&
      !measure %in% c("mdw", "dw", "gw") && !is.null(sd_exp_vec) && !is.null(sd_nexp_vec)) {
    adj_r3 <- res$adjusted_input %in% TRUE
    if (any(adj_r3)) {
      sd_exp_vec[adj_r3] <- .d3_sd_pick("exp", TRUE)[adj_r3]
      sd_nexp_vec[adj_r3] <- .d3_sd_pick("nexp", TRUE)[adj_r3]
    }
  }
  # D3's rules for the SMDs read the endpoint means beside those SDs (d / g, crude) and
  # the instrument of each row
  mean_exp_vec <- if (measure %in% c("d", "g")) .d3_sd_col("mean_exp") else NULL
  mean_nexp_vec <- if (measure %in% c("d", "g")) .d3_sd_col("mean_nexp") else NULL
  instrument_vec <- if ("instrument" %in% colnames(raw_data)) {
    as.character(raw_data$instrument[match(res$row_id, raw_data$row_id)])
  } else NULL
  # D1/D2/D3 and G run WITHIN each group (NULL flag_group -> one "__all__" pool).
  # NULL vector args index to NULL, which the checks already tolerate. Their messages
  # are self-contained, so .by_group can tag each with its group label.
  # Run on comparison representatives only (identity when main_es = TRUE), then
  # broadcast, so route replicates cannot inflate the pool or mask their own study.
  nR <- length(cmp_rep_i)
  esR <- es[cmp_rep_i]; seR <- se[cmp_rep_i]
  ci_loR <- ci_lo[cmp_rep_i]; ci_upR <- ci_up[cmp_rep_i]
  info_usedR <- if (is.null(info_used)) NULL else info_used[cmp_rep_i]
  n_totalR <- n_total[cmp_rep_i]
  # the sizes the route of each representative read (I-J1, bF-02)
  n_expR <- n_exp_rd[cmp_rep_i]; n_nexpR <- n_nexp_rd[cmp_rep_i]
  sd_expR <- if (is.null(sd_exp_vec)) NULL else sd_exp_vec[cmp_rep_i]
  sd_nexpR <- if (is.null(sd_nexp_vec)) NULL else sd_nexp_vec[cmp_rep_i]
  mean_expR <- if (is.null(mean_exp_vec)) NULL else mean_exp_vec[cmp_rep_i]
  mean_nexpR <- if (is.null(mean_nexp_vec)) NULL else mean_nexp_vec[cmp_rep_i]
  instrumentR <- if (is.null(instrument_vec)) NULL else instrument_vec[cmp_rep_i]
  # D2's logOR reconstruction needs a margin the reported SE did not supply; see the
  # circularity note in .flag_cross_row_outliers(). n_cases/n_controls are taken from
  # the raw input when present, and derived from the 2x2 cells when they are not.
  .d2_margin <- function(nm, cells) {
    v <- if (nm %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(raw_data[[nm]][match(res$row_id, raw_data$row_id)]))
    } else rep(NA_real_, nrow(res))
    for (cc in cells) {
      if (!cc %in% colnames(raw_data)) return(v)
    }
    parts <- lapply(cells, function(cc)
      suppressWarnings(as.numeric(raw_data[[cc]][match(res$row_id, raw_data$row_id)])))
    derived <- Reduce(`+`, parts)
    v[is.na(v)] <- derived[is.na(v)]
    v
  }
  n_cases_vec <- .d2_margin("n_cases", c("n_cases_exp", "n_cases_nexp"))
  n_controls_vec <- .d2_margin("n_controls", c("n_controls_exp", "n_controls_nexp"))
  baseline_risk_vec <- if ("baseline_risk" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$baseline_risk[match(res$row_id, raw_data$row_id)]))
  } else rep(NA_real_, nrow(res))
  n_casesR <- n_cases_vec[cmp_rep_i]
  n_controlsR <- n_controls_vec[cmp_rep_i]
  baseline_riskR <- baseline_risk_vec[cmp_rep_i]
  group_keyR <- group_key[cmp_rep_i]
  group_key_userR <- group_key_user[cmp_rep_i]
  reversedR <- reversed_vec[cmp_rep_i]
  # the scope of each row under format_adjusted = "long" (NULL in the wide layout, whose
  # suffix says it; nE-02)
  adjusted_rowR <- if (identical(suffix, "") && "adjusted_input" %in% colnames(res)) {
    (res$adjusted_input %in% TRUE)[cmp_rep_i]
  } else NULL

  f_d <- if (!any(!is.na(es) & is.finite(es))) {
    out <- vector("list", n); for (i in seq_len(n)) out[[i]] <- character(0); out
  } else .cmp_broadcast(.by_group_lab(group_keyR, group_key_userR, nR, function(idx)
    .flag_cross_row_outliers(esR[idx], seR[idx], opts, info_usedR[idx], measure,
                             n_total = n_totalR[idx],
                             n_exp = n_expR[idx], n_nexp = n_nexpR[idx],
                             sd_exp = sd_expR[idx], sd_nexp = sd_nexpR[idx],
                             n_cases = n_casesR[idx], n_controls = n_controlsR[idx],
                             baseline_risk = baseline_riskR[idx],
                             suffix = suffix, exp = exp,
                             rel_scale = switch(measure, "alpha" = alpha_to_es,
                                               "icc" = icc_to_es,
                                               "omega" = omega_to_es,
                                               "sem" = sem_to_es,
                                               "prop" = prop_to_es, "bonett"),
                             reversed = reversedR[idx],
                             mean_exp = mean_expR[idx], mean_nexp = mean_nexpR[idx],
                             instrument = instrumentR[idx],
                             adjusted_row = adjusted_rowR[idx])))
  f_g <- .cmp_broadcast(.by_group_lab(group_keyR, group_key_userR, nR, function(idx)
    .flag_cross_row_direction_conflict(esR[idx], ci_loR[idx], ci_upR[idx], opts,
                                       info_usedR[idx], measure, exp)))

  # H: cross-row study duplication, reading study_id from raw_data. Always pass a
  # length-n vector so f_dup[[i]] is safe downstream. Scoped within group_key,
  # because sharing a study_id across different groups, as when one trial reports
  # several outcomes, is expected in multivariate data and must not be flagged.
  study_id_vec <- if ("study_id" %in% colnames(raw_data)) {
    as.character(raw_data$study_id[match(res$row_id, raw_data$row_id)])
  } else {
    rep(NA_character_, n)
  }
  # Representatives only: otherwise a single comparison's k route rows all share
  # its study_id and the check reports the comparison as a duplicate of itself,
  # recommending aggregate_df() or dropping rows -- both destructive here.
  # a scope with no estimate at all (an adjusted column on a crude-only sheet) has no
  # pool for a cross-row verdict to belong to; H and D3 read raw columns and used to
  # fire there beside "Adjusted estimates: 0/n" (AUDIT-2026-09-07)
  scope_has_es <- any(!is.na(es) & is.finite(es))
  f_dup <- if (scope_has_es) .cmp_broadcast(
    .flag_cross_row_duplicates(study_id_vec[cmp_rep_i], opts, info_usedR,
                               group_key = group_keyR, n_sample = n_totalR,
                               group_label = group_key_userR,
                               # the input row of each comparison, the number V23 and
                               # the other messages cite (F-06)
                               row_num = res$row_id[cmp_rep_i])) else {
    out <- vector("list", n); for (i in seq_len(n)) out[[i]] <- character(0); out
  }

  # the covariate-outcome correlation, for F1's floor on adjusted rows (item 5 above)
  cov_r_row <- if ("cov_outcome_r" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$cov_outcome_r[match(res$row_id, raw_data$row_id)]))
  } else {
    NULL
  }
  r_pp_row <- if ("r_pre_post_exp" %in% colnames(raw_data)) {
    suppressWarnings(as.numeric(raw_data$r_pre_post_exp[match(res$row_id, raw_data$row_id)]))
  } else {
    NULL
  }
  # F4 reads the row's events (n_cases, or both arms' cases, as D2 does), skips a 2x2
  # table with an empty cell (B5's indicator), and reads only rows of binary origin: the
  # routes F2 treats as binary, and user entries of a binary measure
  f4_binary <- if (is.null(info_used)) NULL else {
    iu4 <- as.character(info_used)
    um4 <- rep(NA_character_, n)
    for (sfx4 in c("crude", "adj")) {
      mcol4 <- paste0("user_es_original_measure_", sfx4)
      if (!mcol4 %in% colnames(raw_data)) next
      hit4 <- !is.na(iu4) & iu4 == paste0("user_input_", sfx4)
      # read as the user route reads it ('OR ', 'odds ratio'; audit 2026-11-02b, C-02)
      um4[hit4] <- .user_normalise_type(raw_data[[mcol4]][row_idx_map[hit4]])$type
    }
    (!is.na(iu4) & grepl("^(2x2|phi|chisq|or|rr|rd|logreg|cases_time)", iu4)) |
      (!is.na(um4) & um4 %in% c("or", "logor", "rr", "logrr", "rd", "nnt", "hr", "loghr"))
  }
  # F5 reads the d or g a user entered in the crude scope: typed 'd' or 'g', or blank (the
  # passthrough keeps the value as the measure requested). A value typed as another
  # measure (dw / gw included: a paired design) has the SE of its own conversion.
  f5_user <- NULL
  if (measure %in% c("d", "g") && !is.null(info_used)) {
    iu5 <- as.character(info_used)
    f5_user <- !is.na(iu5) & iu5 == "user_input_crude"
    if (any(f5_user) && "user_es_original_measure_crude" %in% colnames(raw_data)) {
      t5 <- .user_normalise_type(raw_data$user_es_original_measure_crude[row_idx_map])
      f5_user <- f5_user & (t5$blank | t5$type %in% c("d", "g"))
    }
  }
  # Per-row effective pre/post standardizer: a per-row pre_post_to_smd column (which the
  # pipeline applies per row) overrides the dataset-wide scalar. Reading only the scalar
  # would miss a mixed column -- the very configuration most likely to mix standardizers.
  # Read by F2 (dw / gw), by E10 (is the SE of a mean-change route built with r?) and by
  # E6 below.
  eff_method <- rep(as.character(pre_post_to_smd), n)
  if (!is.null(raw_data) && "pre_post_to_smd" %in% colnames(raw_data)) {
    col_method <- as.character(raw_data$pre_post_to_smd[row_idx_map])
    eff_method <- ifelse(is.na(col_method) | col_method == "", eff_method, col_method)
  }
  # F2's ceiling for a within-group SMD from the pre/post means: the leading term of the
  # variance of the standardizer the route used, as a multiple of 1/n (the kernels of
  # .single_group_pre_post_to_smd()), from the SDs the route read (an SE or a CI at a time
  # point converted as the route converts it) and the correlation it used (the one
  # supplied, else the default convert_df() filled in).
  within_lead <- NULL
  if (measure %in% c("dw", "gw") && !is.null(info_used) && n > 0L) {
    pp_lead_routes <- c("means_sd_pre_post_single_group", "means_se_pre_post_single_group",
                        "means_ci_pre_post_single_group")
    on_pp <- which(as.character(info_used) %in% pp_lead_routes)
    if (length(on_pp)) {
      # the SDs of the kind of dispersion the route of the row reads (1 the SD route, 2 the SE route,
      # 3 the CI route): a row that reports two kinds at every time point is read by two routes, and
      # the SE route reads SE x sqrt(n) where the SD route reads the SD (the sister of bD-01 of the
      # verification of 2026-11-27)
      kind_pp <- match(as.character(info_used), pp_lead_routes)
      s0 <- s1 <- rep(NA_real_, n)
      for (kk in unique(kind_pp[on_pp])) {
        w_k <- on_pp[kind_pp[on_pp] == kk]
        sd_pp <- .pre_post_mixed_dispersion(raw_data, arms = "exp", all_rows = TRUE, kind = kk)$sd
        s0[w_k] <- sd_pp$pre_exp[row_idx_map[w_k]]; s1[w_k] <- sd_pp$post_exp[row_idx_map[w_k]]
      }
      r_l <- if (is.null(r_pp_row)) rep(NA_real_, n) else r_pp_row
      n_l <- n_total
      v_chg <- s0^2 + s1^2 - 2 * r_l * s0 * s1
      meth_l <- ifelse(eff_method %in% "cooper", "morris_drm", eff_method)
      lead_l <- ifelse(meth_l %in% "bonett", v_chg / s0^2 * n_l / (n_l - 1),
                ifelse(meth_l %in% "morris_dav", v_chg / ((s0^2 + s1^2) / 2) * n_l / (n_l - 1),
                ifelse(meth_l %in% "morris_drm", 2 * (1 - r_l),
                ifelse(meth_l %in% "morris_dz", 1, NA_real_))))
      within_lead <- rep(NA_real_, n)
      within_lead[on_pp] <- lead_l[on_pp]
    }
  }
  # The same for a d or g from two groups (audit 2026-11-02b, F-02 / F-03): F2's ceiling
  # on the pre/post means routes takes the leading term of the standardizer they used,
  # (sd_chg_exp^2 / n_exp + sd_chg_nexp^2 / n_nexp) / S^2 as a multiple of 1/n_exp +
  # 1/n_nexp, S^2 the pooled baseline variance (bonett) or the df-weighted mean of the
  # baseline and follow-up variances (morris_dav); F1's floor is scaled by the
  # correlation of the row on every route that builds its SE with it (the larger of the
  # two arms' correlations, the one that lowers the floor most).
  two_lead <- r_floor <- NULL
  if (measure %in% c("d", "g") && !is.null(info_used) && n > 0L) {
    iu_f <- as.character(info_used)
    pp2_routes <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
    chg2_routes <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
                     "paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
                     "paired_d", "paired_g",
                     # the t or F of the changes: its SE under "cooper" carries sqrt(2 (1 - r)),
                     # r the mean of the two correlations weighted by the degrees of freedom,
                     # never above the larger of the two (and so the difference of the mean
                     # changes and a d or g of the changes, read as the t they give)
                     .change_pooled_routes(),
                     # the z, U and p-value of a Mann-Whitney test of the changes, read as that t
                     .mann_whitney_change_routes())
    r_n_row <- if ("r_pre_post_nexp" %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(raw_data$r_pre_post_nexp[row_idx_map]))
    } else rep(NA_real_, n)
    r_e_row <- if (is.null(r_pp_row)) rep(NA_real_, n) else r_pp_row
    r_hi_row <- suppressWarnings(pmax(r_e_row, r_n_row, na.rm = TRUE))
    on_r <- iu_f %in% pp2_routes | (iu_f %in% chg2_routes & !(eff_method %in% "morris_dz"))
    r_floor <- ifelse(on_r, r_hi_row, NA_real_)
    on_pp2 <- which(iu_f %in% pp2_routes)
    if (length(on_pp2)) {
      # the SDs the route of the row reads, of its own kind of dispersion (1 SD, 2 SE, 3 CI: the
      # sister of bD-01), and the sizes it read them with (I-I1: a group completed from n_sample by
      # the SE route; the sizes of the route, I-J1, where the record has none)
      kind_pp2 <- match(iu_f, pp2_routes)
      s0e <- s1e <- s0n <- s1n <- rep(NA_real_, n)
      ne <- suppressWarnings(as.numeric(n_exp_rd)); nn2 <- suppressWarnings(as.numeric(n_nexp_rd))
      for (kk in unique(kind_pp2[on_pp2])) {
        w_k <- on_pp2[kind_pp2[on_pp2] == kk]
        ix_k <- row_idx_map[w_k]
        mx2 <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE, kind = kk)
        sd2 <- mx2$sd
        s0e[w_k] <- sd2$pre_exp[ix_k]; s1e[w_k] <- sd2$post_exp[ix_k]
        s0n[w_k] <- sd2$pre_nexp[ix_k]; s1n[w_k] <- sd2$post_nexp[ix_k]
        if (!is.null(mx2$n)) {
          ne[w_k] <- ifelse(is.finite(mx2$n$exp[ix_k]), mx2$n$exp[ix_k], ne[w_k])
          nn2[w_k] <- ifelse(is.finite(mx2$n$nexp[ix_k]), mx2$n$nexp[ix_k], nn2[w_k])
        }
      }
      v_e <- s0e^2 + s1e^2 - 2 * r_e_row * s0e * s1e
      v_n <- s0n^2 + s1n^2 - 2 * r_n_row * s0n * s1n
      df_e <- ne - 1; df_n <- nn2 - 1
      S2_pre <- (df_e * s0e^2 + df_n * s0n^2) / (df_e + df_n)
      S2_av <- (df_e * (s0e^2 + s1e^2) / 2 + df_n * (s0n^2 + s1n^2) / 2) / (df_e + df_n)
      meth2 <- ifelse(eff_method %in% "cooper", "morris_drm", eff_method)
      lead_num <- (v_e / ne + v_n / nn2) / (1 / ne + 1 / nn2)
      lead2 <- ifelse(meth2 %in% "bonett", lead_num / S2_pre,
               ifelse(meth2 %in% "morris_dav", lead_num / S2_av, NA_real_))
      # under pool_sd = FALSE (the default) the route standardizes each group by its own SD, the
      # baseline SD under bonett and the average of the two time points under morris_dav, and adds the two
      # variances: the leading term is read the same way (lot 2 of 2.0.2, aG-02 of the verification of
      # 2026-11-28: at 3 / 3 with baseline SDs of 9.87 and 2.25 the pooled reading gave a ceiling of 2.05
      # beside the correct SE 2.439 of the route, whose own term gives 4.96)
      if (!isTRUE(pool_sd)) {
        lead_own <- ifelse(meth2 %in% "bonett", (v_e / (ne * s0e^2) + v_n / (nn2 * s0n^2)),
                    ifelse(meth2 %in% "morris_dav",
                           (v_e / (ne * (s0e^2 + s1e^2) / 2) + v_n / (nn2 * (s0n^2 + s1n^2) / 2)), NA_real_)) /
          (1 / ne + 1 / nn2)
        lead2 <- ifelse(is.finite(lead_own), lead_own, lead2)
      }
      two_lead <- rep(NA_real_, n)
      two_lead[on_pp2] <- lead2[on_pp2]
    }
  }
  # the sizes the route of each row read (I-J1, bF-02: the ceiling of F2 on two groups reads both)
  f_f <- .flag_se_sample_size(es, se, measure, n_total, info_used,
                              n_exp = n_exp_rd, n_nexp = n_nexp_rd,
                              cov_outcome_r = cov_r_row, r_pre_post = r_pp_row,
                              # a table a phi or chi-square route rebuilt with an empty cell is
                              # skipped as an entered one is (I-G1, eF-05); without the record,
                              # the cells of the row only
                              n_events = n_cases_vec,
                              zero_cell = if (is.null(table_empty_cell) || is.null(info_used)) .b5_zero2x2 else
                                tec_at(info_used),
                              binary_origin = f4_binary, opts = opts,
                              within_lead = within_lead,
                              two_lead = two_lead, r_floor = r_floor,
                              two_group_user = f5_user)
  min_es_col <- paste0("min_es_value", suffix)
  max_es_col <- paste0("max_es_value", suffix)
  min_es_vec <- if (min_es_col %in% colnames(res)) {
    suppressWarnings(as.numeric(as.character(res[[min_es_col]])))
  } else NULL
  max_es_vec <- if (max_es_col %in% colnames(res)) {
    suppressWarnings(as.numeric(as.character(res[[max_es_col]])))
  } else NULL

  min_se_col <- paste0("min_es_se", suffix)
  max_se_col <- paste0("max_es_se", suffix)
  min_se_vec <- if (min_se_col %in% colnames(res)) {
    suppressWarnings(as.numeric(as.character(res[[min_se_col]])))
  } else NULL
  max_se_vec <- if (max_se_col %in% colnames(res)) {
    suppressWarnings(as.numeric(as.character(res[[max_se_col]])))
  } else NULL

  # (eff_method, the per-row standardizer, is computed above F2)

  # E10 (2026-11-02): the measure each user route was entered as, and for md the ratio of
  # the Welch SE to the pooled-SD SE of the row's two arms, from the SDs the endpoint
  # means routes read (an SE or a CI converted as they convert it).
  user_measure_e10 <- lapply(c(crude = "crude", adj = "adj"), function(sfx) {
    mcol <- paste0("user_es_original_measure_", sfx)
    if (!is.null(raw_data) && mcol %in% colnames(raw_data)) {
      # read as the user route reads it (audit 2026-11-02b, C-02)
      .user_normalise_type(raw_data[[mcol]][row_idx_map])$type
    } else rep(NA_character_, n)
  })
  # md: per Welch route, the ratio of its SE to the pooled-SD SE on the SDs it reads
  # (audit 2026-11-02b, F-01). means_sd / _se / _ci read the endpoint SDs (an SE or a CI
  # converted as they convert it), means_plot the error bars, the median routes the SDs
  # of Wan et al., the ANCOVA means routes the adjusted SDs (their CIs on the model df).
  welch_pooled_e10 <- NULL
  if (identical(measure, "md") && !is.null(raw_data) && n > 0L) {
    n_e <- suppressWarnings(as.numeric(n_exp_vec)); n_n <- suppressWarnings(as.numeric(n_nexp_vec))
    # the sizes are the row's, or those a route read its SDs with (I-I1: the endpoint SE route
    # completes a group from n_sample)
    wp10 <- function(s_e, s_n, ne_w = n_e, nn_w = n_n) {
      ok_w <- is.finite(s_e) & is.finite(s_n) & s_e > 0 & s_n > 0 &
        is.finite(ne_w) & is.finite(nn_w) & ne_w >= 2 & nn_w >= 2
      sp2 <- ((ne_w - 1) * s_e^2 + (nn_w - 1) * s_n^2) / (ne_w + nn_w - 2)
      suppressWarnings(ifelse(ok_w, sqrt((s_e^2 / ne_w + s_n^2 / nn_w) / (sp2 * (1 / ne_w + 1 / nn_w))),
                              NA_real_))
    }
    rc10 <- function(nm) {
      if (nm %in% colnames(raw_data)) {
        suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map]
      } else rep(NA_real_, n)
    }
    pos10 <- function(v) ifelse(is.finite(v) & v > 0, v, NA_real_)
    # an arm's SD from a plot: the SD bar, else the SE bar times sqrt(n), else the CI bar
    # (es_from_plot_means() / es_from_plot_ancova_means())
    plot_sd10 <- function(stem, arm, nn, df_ci) {
      m <- rc10(paste0(stem, "_", arm))
      half <- function(kind) {
        lo <- m - rc10(paste0(stem, "_", kind, "_lo_", arm))
        up <- rc10(paste0(stem, "_", kind, "_up_", arm)) - m
        ifelse(is.na(lo) & is.na(up), NA_real_, rowMeans(cbind(lo, up), na.rm = TRUE))
      }
      ci_se <- abs(rc10(paste0(stem, "_ci_up_", arm)) - rc10(paste0(stem, "_ci_lo_", arm))) /
        (2 * suppressWarnings(stats::qt(0.975, df_ci)))
      sd_b <- pos10(half("sd")); se_b <- pos10(half("se"))
      ifelse(!is.na(sd_b), sd_b, ifelse(!is.na(se_b), se_b * sqrt(nn), pos10(ci_se) * sqrt(nn)))
    }
    # The sizes each route read (interface I-J1 of the seventh round): the routes of
    # .n_sample_fill_routes() complete a group from n_sample (bF-03 of the verification of
    # 2026-11-27: the plotted means, the adjusted means with SEs and the plotted adjusted means read
    # n_nexp as entered, their ratio was NA, and a correct pair was reported)
    sz10 <- function(rt) rrs(rt, n_e, n_n, n_sample)
    # The endpoint means, each route on its own kind of dispersion (means_sd the SDs, means_se the SEs
    # times sqrt(n), means_ci the intervals): a row that reports two kinds in every cell is read by
    # two routes (the sister of bD-01 of the verification of 2026-11-27: the ratio of the SE route was
    # read on the SDs), with the sizes the record of that reading gives (I-I1)
    w_end_k <- function(kk) {
      mx_ep <- .mixed_dispersion(raw_data, stems = c(end = "mean"), arms = c("exp", "nexp"),
                                 all_rows = TRUE, kind = kk)
      sz <- sz10(c("means_sd", "means_se", "means_ci")[kk])
      n_e_ep <- sz$n_exp; n_n_ep <- sz$n_nexp
      if (!is.null(mx_ep$n)) {
        n_e_ep <- ifelse(is.finite(mx_ep$n$exp[row_idx_map]), mx_ep$n$exp[row_idx_map], n_e_ep)
        n_n_ep <- ifelse(is.finite(mx_ep$n$nexp[row_idx_map]), mx_ep$n$nexp[row_idx_map], n_n_ep)
      }
      wp10(mx_ep$sd$end_exp[row_idx_map], mx_ep$sd$end_nexp[row_idx_map], n_e_ep, n_n_ep)
    }
    q10 <- rc10("n_cov_ancova"); q10[!is.finite(q10)] <- 0
    df_mod <- n_e + n_n - 2 - q10
    sz_pl <- sz10("means_plot"); sz_as <- sz10("ancova_means_se"); sz_ap <- sz10("ancova_means_plot")
    df_mod_ap <- sz_ap$n_exp + sz_ap$n_nexp - 2 - q10
    med_sd10 <- function(fun, arm) {
      nn <- if (arm == "exp") n_e else n_n
      tryCatch(suppressWarnings(switch(fun,
        quarts = .mean_sd_from_quarts(rc10(paste0("q1_", arm)), rc10(paste0("med_", arm)),
                                      rc10(paste0("q3_", arm)), nn)$sd,
        range = .mean_sd_from_range(rc10(paste0("min_", arm)), rc10(paste0("med_", arm)),
                                    rc10(paste0("max_", arm)), nn)$sd,
        five = .mean_sd_from_five(rc10(paste0("min_", arm)), rc10(paste0("q1_", arm)),
                                  rc10(paste0("med_", arm)), rc10(paste0("q3_", arm)),
                                  rc10(paste0("max_", arm)), nn)$sd)),
        error = function(e) rep(NA_real_, n))
    }
    anc_ci_sd10 <- function(arm, nn) {
      pos10(abs(rc10(paste0("ancova_mean_ci_up_", arm)) - rc10(paste0("ancova_mean_ci_lo_", arm))) /
              (2 * suppressWarnings(stats::qt(0.975, df_mod)))) * sqrt(nn)
    }
    welch_pooled_e10 <- list(
      means_sd = w_end_k(1L), means_se = w_end_k(2L), means_ci = w_end_k(3L),
      means_plot = wp10(plot_sd10("plot_mean", "exp", sz_pl$n_exp, sz_pl$n_exp - 1),
                        plot_sd10("plot_mean", "nexp", sz_pl$n_nexp, sz_pl$n_nexp - 1),
                        sz_pl$n_exp, sz_pl$n_nexp),
      med_quarts = wp10(med_sd10("quarts", "exp"), med_sd10("quarts", "nexp")),
      med_min_max = wp10(med_sd10("range", "exp"), med_sd10("range", "nexp")),
      med_min_max_quarts = wp10(med_sd10("five", "exp"), med_sd10("five", "nexp")),
      ancova_means_sd = wp10(pos10(rc10("ancova_mean_sd_exp")), pos10(rc10("ancova_mean_sd_nexp"))),
      ancova_means_se = wp10(pos10(rc10("ancova_mean_se_exp")) * sqrt(sz_as$n_exp),
                             pos10(rc10("ancova_mean_se_nexp")) * sqrt(sz_as$n_nexp),
                             sz_as$n_exp, sz_as$n_nexp),
      ancova_means_ci = wp10(anc_ci_sd10("exp", n_e), anc_ci_sd10("nexp", n_n)),
      ancova_means_plot = wp10(plot_sd10("plot_ancova_mean", "exp", sz_ap$n_exp, df_mod_ap),
                               plot_sd10("plot_ancova_mean", "nexp", sz_ap$n_nexp, df_mod_ap),
                               sz_ap$n_exp, sz_ap$n_nexp))
  }

  # A proportion with no event, or with events only (E10 does not compare the standard
  # errors of its routes: they are those of the continuity correction or of the interval
  # method, and of nothing else)
  prop_edge <- prop_edge_same <- rep(FALSE, n)
  if (identical(measure, "prop")) {
    raw_col <- function(nm) {
      if (nm %in% colnames(raw_data)) {
        suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map]
      } else rep(NA_real_, n)
    }
    p_e <- raw_col("prop"); k_e <- raw_col("n_cases"); n_e <- raw_col("n_sample")
    prop_edge <- (p_e %in% c(0, 1)) | (k_e %in% 0) | (is.finite(k_e) & is.finite(n_e) & k_e == n_e)
    # ... and every proportion ENTERED on the row (the `prop` column, an effect entered as
    # a proportion) is at that bound too, within its printed precision: the routes then
    # differ by the continuity correction of the counts alone (E2 / E2b)
    bound_e <- ifelse((k_e %in% 0) | (p_e %in% 0), 0,
                      ifelse((is.finite(k_e) & is.finite(n_e) & k_e == n_e) | (p_e %in% 1), 1, NA_real_))
    at_bound <- function(v) is.na(v) | abs(v - bound_e) <= 0.5 * 10^(-.printed_dec(v))
    u_e <- raw_col("user_es_crude")
    u_is_prop <- if ("user_es_original_measure_crude" %in% colnames(raw_data)) {
      .user_normalise_type(raw_data$user_es_original_measure_crude[row_idx_map])$type %in% "prop"
    } else rep(FALSE, n)
    u_e[!u_is_prop] <- NA_real_
    # a value entered reversed (reverse_user_es_crude, 2.0.2) and the native columns reversed
    # (reverse_prop) are compared in one direction: the value is turned when exactly one of the
    # two flags is set
    lg_col <- function(nm) {
      if (nm %in% colnames(raw_data)) as.logical(raw_data[[nm]])[row_idx_map] %in% TRUE else rep(FALSE, n)
    }
    u_flip <- xor(lg_col("reverse_user_es_crude"), lg_col("reverse_prop"))
    u_e <- ifelse(u_flip, 1 - u_e, u_e)
    prop_edge_same <- prop_edge & !is.na(bound_e) & at_bound(p_e) & at_bound(u_e)
  }

  # One of the two estimates of a cross-method message is converted from a median with
  # quartiles or a range (Wan et al.): the difference is then as much the conversion's as
  # an error's, and the more so as the quartiles are skewed. Under a lognormal
  # distribution the converted mean is 3% low at (Q3 - median) / (median - Q1) = 1.2, 12%
  # at 1.5, 31% at 2 and 62% at 3, and the mean difference of two arms of 40 is outside
  # x[0.67, 1.5] of the true one in 14% of comparisons at 1.5, 58% at 2, 86% at 3. The
  # message is kept and says so: a median-based route is also where an IQR taken for a
  # range, or a difference of medians entered as a mean difference, shows.
  med_routes <- c("med_quarts", "med_min_max", "med_min_max_quarts")
  # The quantile columns of the rows, read once for every call of med_note_for() (eA-06 of the
  # verification of 2026-11-23: read inside its loop, once per row and per call, they made
  # summary(flags = TRUE) grow with the number of rows times the number of median rows)
  med_q_cols <- NULL
  raw_q <- function(nm) {
    if (is.null(med_q_cols)) {
      nms <- as.vector(outer(c("med", "q1", "q3", "min", "max"), c("exp", "nexp"), paste, sep = "_"))
      med_q_cols <<- lapply(stats::setNames(nm = nms), function(cl) {
        if (cl %in% colnames(raw_data)) {
          suppressWarnings(as.numeric(as.character(raw_data[[cl]])))[row_idx_map]
        } else rep(NA_real_, n)
      })
    }
    med_q_cols[[nm]]
  }
  # the note of a pair of routes (the minimum and the maximum, or the pairs E14 reads)
  med_note_for <- function(min_info_vec, max_info_vec) {
  med_note <- rep("", n)
  if (!is.null(min_info_vec) && !is.null(max_info_vec) && n > 0L) {
    one_med <- xor(min_info_vec %in% med_routes, max_info_vec %in% med_routes)
    fmt_ratio <- function(v) {
      if (!is.finite(v) || v > 100) "above 100" else if (v < 0.01) "below 0.01" else
        format(signif(v, 2), trim = TRUE, scientific = FALSE)
    }
    for (i in which(one_med %in% TRUE)) {
      rt <- if (min_info_vec[i] %in% med_routes) min_info_vec[i] else max_info_vec[i]
      on_range <- identical(rt, "med_min_max")
      lo_nm <- if (on_range) "min" else "q1"
      up_nm <- if (on_range) "max" else "q3"
      skew <- vapply(c("exp", "nexp"), function(arm) {
        md <- raw_q(paste0("med_", arm))[i]
        d_lo <- md - raw_q(paste0(lo_nm, "_", arm))[i]
        d_up <- raw_q(paste0(up_nm, "_", arm))[i] - md
        if (!is.finite(d_lo) || !is.finite(d_up) || d_lo < 0 || d_up < 0 ||
            (d_lo == 0 && d_up == 0)) NA_real_ else d_up / d_lo
      }, numeric(1))
      out_band <- skew[!is.na(skew) & (skew > 1.5 | skew < 1 / 1.5)]
      med_note[i] <- paste0(
        " (conversion-sensitive: one estimate is converted from a median with quartiles or range",
        if (length(out_band)) paste0(
          " - skewed ", if (on_range) "range" else "quartiles", " (ratio",
          if (length(out_band) > 1L) "s " else " ",
          paste(vapply(out_band, fmt_ratio, ""), collapse = " and "),
          "): the converted mean is unreliable") else "",
        ")")
    }
  }
  med_note
  }
  med_note <- med_note_for(min_info_vec, max_info_vec)

  # E11 and the correlation of the row. A within-group effect entered by the user is read
  # against the pre/post means and SDs of its row (.flag_within_implied_r()), and the
  # change statistics of the row (the SD, the SE or the interval of its change, a paired
  # t, a within-group d or g of the change-score type) against its pre/post SDs
  # (.within_change_stats(), .within_row_r()). Needs the per-route estimates (`route_es`,
  # built by summary() from the object: one frame per route, rows aligned with raw_data),
  # since min / max alone do not say which value is the entered one once a row has three
  # routes. Crude scope only: the within-group measures have no adjusted route. The
  # pre/post SDs are the ones the routes used, an SE or a CI at one time point included
  # (.pre_post_mixed_dispersion()).
  f_within <- vector("list", n)
  f_rowr <- vector("list", n)
  for (i in seq_len(n)) f_within[[i]] <- f_rowr[[i]] <- character(0)
  within_handled <- NULL
  # The cross-method statistics the checks of .flag_internal_consistency() read. They are
  # replaced on the rows where pairs of routes are dealt with one by one, so that what is
  # left to those checks does not depend on which route happens to be the smallest or the
  # largest (.within_e_stats()).
  e_n <- n_estimations; e_disp <- dispersion; e_overlap <- overlap; e_diff <- diff_mm
  e_min_info <- min_info_vec; e_max_info <- max_info_vec
  e_min_es <- min_es_vec; e_max_es <- max_es_vec
  e_min_se <- min_se_vec; e_max_se <- max_se_vec
  # the pair of routes on which the standard errors alone are still compared (an entered
  # effect and the route whose change-score d it is, see below)
  p_n <- rep(NA_real_, n)
  p_min_info <- p_max_info <- rep(NA_character_, n)
  p_min_es <- p_max_es <- p_min_se <- p_max_se <- rep(NA_real_, n)
  pp_sg_routes <- c("means_sd_pre_post_single_group", "means_se_pre_post_single_group",
                    "means_ci_pre_post_single_group")
  # A user who passed both the pre-post correlation and the standardizer to convert_df()
  # has stated the convention: the routes are then computed under it, and the
  # cross-method checks compare the entered effect with them as they do anywhere else.
  pp_stated <- isTRUE(pre_post_explicit[["r_pre_post"]]) &&
    isTRUE(pre_post_explicit[["pre_post_to_smd"]])
  if (measure %in% c("dw", "gw", "mdw") && !identical(suffix, "_adjusted") &&
      !is.null(route_es) && n > 0L) {
    smd11 <- measure %in% c("dw", "gw")
    rv <- function(route, what) {
      fr <- route_es[[route]]
      if (is.null(fr) || is.null(fr[[what]])) return(rep(NA_real_, n))
      suppressWarnings(as.numeric(as.character(fr[[what]])))[row_idx_map]
    }
    raw_num <- function(nm) {
      if (nm %in% colnames(raw_data)) {
        suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map]
      } else rep(NA_real_, n)
    }
    cor2 <- function(v) sprintf("%.2f", round(v, 2) + 0)   # + 0: never "-0.00"
    sig3 <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
    num3 <- function(v) format(round(v, 3), trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
    u11 <- rv("user_input_crude", "value")
    u11_se <- rv("user_input_crude", "se_value")
    pp11 <- rep(NA_real_, n)
    # a pre/post means route of the row gives an estimate (the note on the row's own correlation
    # names that route only then, eF-07 of the verification of 2026-11-23)
    pp_any11 <- rep(FALSE, n)
    for (rt in pp_sg_routes) {
      v <- rv(rt, "value")
      fill <- is.na(pp11) & is.finite(v) & is.finite(rv(rt, "se_value"))
      pp11[fill] <- v[fill]
      pp_any11 <- pp_any11 | is.finite(v)
    }
    r_def_exp_row <- if (!is.null(r_defaulted_exp)) {
      as.logical(r_defaulted_exp[row_idx_map])
    } else r_def_row
    crude_row <- if ("adjusted_input" %in% colnames(res)) !(res$adjusted_input %in% TRUE) else rep(TRUE, n)
    n_arm11 <- raw_num("n_exp")
    mean_pre11 <- raw_num("mean_pre_exp"); mean_post11 <- raw_num("mean_exp")
    r_lo11 <- opts$r_implied_range[1]; r_hi11 <- opts$r_implied_range[2]
    rng11 <- paste0("[", format(r_lo11, trim = TRUE), ", ", format(r_hi11, trim = TRUE), "]")
    # the correlations a study's own data are admitted to show
    rr_range11 <- if (is.null(opts$r_row_range)) opts$r_implied_range else opts$r_row_range
    rr_lo11 <- max(rr_range11[1], 0); rr_hi11 <- min(rr_range11[2], 0.9999)
    own_tol11 <- if (is.null(opts$r_row_rel_tolerance)) 0.05 else opts$r_row_rel_tolerance
    rng_row11 <- paste0("[", format(rr_lo11, trim = TRUE), ", ", format(rr_hi11, trim = TRUE), "]")

    # An effect entered without a standard error or an interval gives no estimate (its
    # route is dropped). It is still the value a review published: it is read against the
    # pre/post means of its row like any other, without the checks that need its SE.
    no_se11 <- crude_row & is.finite(u11) & !is.finite(u11_se)
    eligible11 <- crude_row & is.finite(u11) & is.finite(pp11) & (r_def_exp_row %in% TRUE) &
      !pp_stated & !is.na(n_estimations) &
      ((is.finite(u11_se) & n_estimations >= 2) | (no_se11 & n_estimations >= 1))

    # the change statistics a row may carry beside its pre/post means
    chg_cols <- intersect(c("mean_change_sd_exp", "mean_change_se_exp",
                            "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                            "mean_change_pval_exp", "paired_t_exp", "paired_t_pval_exp",
                            "paired_f_exp", "paired_f_pval_exp", "paired_d_exp", "paired_g_exp"),
                          colnames(raw_data))
    has_chg <- length(chg_cols) > 0L &&
      any(!is.na(raw_data[row_idx_map, chg_cols, drop = FALSE]))

    sd0 <- sd1 <- rep(NA_real_, n)
    if (any(eligible11) || has_chg) {
      sd11 <- .pre_post_mixed_dispersion(raw_data, arms = "exp", all_rows = TRUE)$sd
      sd0 <- sd11$pre_exp[row_idx_map]; sd1 <- sd11$post_exp[row_idx_map]
    }
    ue <- raw_num("user_es_crude"); ul <- raw_num("user_ci_lo_crude")
    uh <- raw_num("user_ci_up_crude"); us <- raw_num("user_se_crude")
    # printed precision: the decimals R stores, 0 for a whole number. The largest of a
    # set of values is the precision of the set (a trailing zero is not stored).
    dp_es <- .printed_dec_max(ue, ul, uh)
    # an SMD is printed to two decimals at least; a mean difference to those of its scale
    u_pad11 <- if (smd11) 0.5 * 10^(-pmax(2, dp_es, na.rm = TRUE)) else 0.5 * 10^(-dp_es)

    # ---- the change statistics of the row, and the correlation they give ----
    cs <- rr <- own11 <- NULL
    pd_type11 <- if ("paired_d_type" %in% colnames(raw_data)) {
      as.character(raw_data$paired_d_type)[row_idx_map]
    } else rep(NA_character_, n)
    # the entered effect is judged against the change statistic alone (no pre/post means)
    u6_judged <- u6_expl <- u6_dz <- rep(FALSE, n)
    k_own11 <- rep(NA_integer_, n)
    # a within-group d or g of the raw-score type, judged against the pre/post means
    raw_judged <- raw_expl <- matrix(FALSE, nrow = n, ncol = 2,
                                     dimnames = list(NULL, c("paired_d_single_group", "paired_g_single_group")))
    pd_val11 <- list(paired_d_exp = raw_num("paired_d_exp"), paired_g_exp = raw_num("paired_g_exp"))
    if (has_chg) {
      cs <- .within_change_stats(raw_data, row_idx_map, n_arm11, mean_pre11, mean_post11)
      # what the printed precision leaves open on each SD, an SD read from an SE or an
      # interval included (the SE's decimals times sqrt(n), the bounds' over 2 qt(.975, n - 1))
      s_pad11 <- .within_sd_pad(raw_data, row_idx_map, n_arm11)
      rr <- .within_row_r(cs, sd0, sd1, s_pad11$pre, s_pad11$post)
      # The statistic the row's own data are read from: the one its correlation comes
      # from, else the most direct that gives a value (not a p-value read as a bound).
      k_own <- rr$prim
      val_own <- if (smd11) cs$dz else cs$sdc
      lo_own <- if (smd11) cs$dz_lo else cs$sdc_lo
      hi_own <- if (smd11) cs$dz_hi else cs$sdc_hi
      for (i in which(crude_row & is.na(k_own) & rowSums(cs$present) > 0)) {
        cand <- which(cs$present[i, ] & is.finite(val_own[i, ]) & is.finite(hi_own[i, ]) &
                        (lo_own[i, ] > 0) %in% TRUE)
        if (length(cand)) k_own[i] <- cand[1]
      }
      k_own11 <- k_own
      pick <- function(m) vapply(seq_len(n), function(i) {
        if (is.na(k_own[i])) NA_real_ else m[i, k_own[i]]
      }, numeric(1))
      own11 <- list(dz = pick(cs$dz), dz_lo = pick(cs$dz_lo), dz_hi = pick(cs$dz_hi),
                    sdc = pick(cs$sdc), sdc_lo = pick(cs$sdc_lo), sdc_hi = pick(cs$sdc_hi),
                    r = rr$r_row,
                    label = ifelse(is.na(k_own), NA_character_, cs$label[k_own]))
      # a statistic whose interval is open on one side explains nothing by itself
      open_own <- !(is.finite(pick(hi_own)) & (pick(lo_own) > 0) %in% TRUE)
      for (nm in c("dz", "dz_lo", "dz_hi", "sdc", "sdc_lo", "sdc_hi")) own11[[nm]][open_own] <- NA_real_

      # The row against itself. A change statistic that no correlation between -1 and 1
      # can give from these pre/post SDs (the SD of the change is outside |s0 - s1| to
      # s0 + s1, rounding included) is a discordance of the row's own data. One that some
      # correlation gives states that correlation, which the default no longer has to
      # stand for: the note gives it with the argument that passes it.
      r_used11 <- raw_num("r_pre_post_exp")
      fmt_r <- function(v) format(round(v, 4), nsmall = 2, trim = TRUE, scientific = FALSE)
      for (i in which(crude_row & rowSums(rr$judged) > 0)) {
        bad <- which(rr$judged[i, ] & (rr$too_small[i, ] | rr$too_large[i, ]))
        if (length(bad)) {
          k <- bad[1]
          val <- cs$sdc[i, k]
          sdc_txt <- if (rr$too_small[i, k]) {
            if (cs$open[i, k] %in% TRUE || cs$sdc_hi[i, k] > 1.05 * val) {
              paste0("at most ", sig3(cs$sdc_hi[i, k]))
            } else sig3(val)
          } else if (cs$sdc_lo[i, k] < 0.95 * val) {
            paste0("at least ", sig3(cs$sdc_lo[i, k]))
          } else sig3(val)
          f_rowr[[i]] <- c(f_rowr[[i]], paste0(
            "[DISCORDANT] Change statistic not compatible with the pre/post SDs of this row: ",
            cs$label[k],
            if (identical(cs$stat[k], "chg_sd")) " is " else " gives an SD of the change of ", sdc_txt,
            ", where pre and post SDs of ", sig3(sd0[i]), " and ", sig3(sd1[i]), " allow ",
            sig3(abs(sd0[i] - sd1[i])), " to ", sig3(sd0[i] + sd1[i]),
            " for any pre-post correlation",
            if (is.finite(rr$r[i, k])) paste0(" (implied correlation ", cor2(rr$r[i, k]), ")") else "",
            " - check whether an SE was entered as an SD, whether the statistic or the SDs ",
            "belong to another outcome or time point, and the sample size"))
          next
        }
        k <- rr$prim[i]
        if (is.na(k)) next
        r_i <- min(max(rr$r_row[i], -1), 1)
        src <- paste0(" (pre/post SDs and ", cs$label[k], ")")
        # Possible, but not plausible: outside what a sample of this size gives for a true
        # correlation of the range (the SD of a change that is in fact its SE sits just
        # under 1, the statistic of another outcome anywhere).
        nn_i <- n_arm11[i]
        if (is.finite(nn_i) && nn_i > 3 && !is.null(opts$r_row_range)) {
          zq <- stats::qnorm(0.999) / sqrt(nn_i - 3)
          b_lo <- tanh(atanh(opts$r_row_range[1]) - zq)
          b_hi <- tanh(atanh(opts$r_row_range[2]) + zq)
          below <- rr$r_row_hi[i] < b_lo
          if (below || rr$r_row_lo[i] > b_hi) {
            # the decimals that keep the correlation among those the row allows, as in the
            # [INFO] below: two decimals printed 1.00 for 0.996, a correlation the row
            # cannot have beside "possible" (audit 2026-11-02b, F-16)
            r_unu <- .r_advice_txt(rr$r_row[i], rr$r_row_lo[i], rr$r_row_hi[i])
            if (is.na(r_unu)) {
              r_unu <- paste0(if (r_i > 0) "1" else "-1",
                              " (reached only within the rounding of the printed values)")
            }
            f_rowr[[i]] <- c(f_rowr[[i]], paste0(
              "[UNUSUAL] Pre-post correlation of ", r_unu, " from this row's own data", src,
              ": possible, but ", if (below) "below" else "above", " what a sample of ", num3(nn_i),
              " gives for a true correlation of ",
              if (below) paste0(format(opts$r_row_range[1], trim = TRUE), " or more") else
                paste0(format(opts$r_row_range[2], trim = TRUE), " or less"),
              if (below) paste0(" - check whether the statistic or the SDs belong to another ",
                                "outcome or time point, and whether an SE was entered as an SD") else
                paste0(" - check whether the SE of the change was entered as its SD, and ",
                       "whether the statistic belongs to another outcome or time point")))
            next
          }
        }
        # The correlation is given with the decimals that keep it among those the rounding
        # of the row allows, so that passing it reproduces the row (0.996, not 1.00), and
        # no value to pass when the row reaches 1 or -1 only through that rounding: the
        # routes give no estimate at a correlation of 1 in absolute value.
        r_adv <- .r_advice_txt(rr$r_row[i], rr$r_row_lo[i], rr$r_row_hi[i])
        r_txt <- if (!is.na(r_adv)) r_adv else if (rr$r_row[i] > 0) "1 or more" else "-1 or less"
        # The estimate the row ends with may not read the correlation at all (a mean-change
        # route, retained before the pre/post means under mdw and under morris_dz since QH6):
        # passing r then changes nothing of it (fE-01 of the verification of 2026-11-22). Read
        # on the route itself, as the r note of the cross-method checks is.
        # A value the user entered is the review's own and keeps the note: passing r then sets
        # the pre/post means the entered value is read against.
        rt_i <- if (is.null(info_used)) NA_character_ else as.character(info_used[i])
        reads_r <- if (is.na(rt_i) || grepl("^user_input", rt_i)) NA else
          .r_route_dependent(rt_i, raw_data, row_idx_map[i], measure, eff_method[i], pool_sd, what = "any",
                             mixed = mixed_dispersion)
        if (r_def_exp_row[i] %in% TRUE && reads_r %in% FALSE) {
          f_rowr[[i]] <- c(f_rowr[[i]], paste0(
            "[INFO] Pre-post correlation of this row from its own data: ", r_txt, src,
            " - the estimate of this row (from ", rt_i, ") uses no correlation",
            if (is.finite(r_used11[i]) && pp_any11[i]) paste0(", which only the pre/post means route reads (",
                                                              fmt_r(r_used11[i]), " here)") else ""))
        } else if (r_def_exp_row[i] %in% TRUE) {
          f_rowr[[i]] <- c(f_rowr[[i]], if (!is.na(r_adv)) {
            paste0(
              "[INFO] Pre-post correlation of this row from its own data: ", r_adv, src,
              " - r_pre_post_exp = ", r_adv, " passes it to the calculation",
              if (is.finite(r_used11[i])) paste0(", which uses ", fmt_r(r_used11[i]), " here") else "")
          } else {
            paste0(
              "[INFO] Pre-post correlation of this row from its own data: ", r_txt, src,
              ", reached only within the rounding of the printed values - no correlation to ",
              "pass in r_pre_post_exp",
              if (is.finite(r_used11[i])) paste0(", the calculation uses ", fmt_r(r_used11[i]), " here") else "")
          })
        } else if (is.finite(r_used11[i]) &&
                   !(r_used11[i] >= rr$r_row_lo[i] - 0.03 && r_used11[i] <= rr$r_row_hi[i] + 0.03)) {
          f_rowr[[i]] <- c(f_rowr[[i]], paste0(
            "[INFO] Pre-post correlation of this row from its own data: ", r_txt, src,
            ", where 'r_pre_post_exp' gives ", fmt_r(r_used11[i])))
        }
      }

      # A within-group d or g of the raw-score type is the mean change over an SD of the
      # raw scores, or d_rm: the row's pre/post means and SDs give it back, or it is not
      # a value of this row. Same test as for an effect entered by the review, without the
      # change-score reading that the type excludes.
      if (smd11) {
        plain_lab11 <- c("the baseline SD", "the follow-up SD",
                         "the mean of the baseline and follow-up SDs",
                         "the pooled baseline and follow-up SD (d_av)",
                         "the pooled baseline and follow-up SD of two groups of n (Hedges' correction on 2n - 2)")
        for (i in which(crude_row & pd_type11 %in% "raw_score")) {
          s0 <- sd0[i]; s1 <- sd1[i]; nn <- n_arm11[i]
          if (!(is.finite(s0) && is.finite(s1) && s0 > 0 && s1 > 0 && is.finite(nn) && nn >= 2 &&
                is.finite(mean_pre11[i]) && is.finite(mean_post11[i]))) next
          D <- abs(mean_post11[i] - mean_pre11[i])
          if (!(D > 0)) next
          A <- s0^2 + s1^2; B <- s0 * s1
          # The study computed its d from its data, the sheet holds its printed means and
          # SDs: what their rounding leaves open is part of the comparison (an SD of 0.6
          # printed to one decimal is known to 8%, a change of 0.1 between two means
          # printed to one decimal to 100%).
          sp0 <- if (is.finite(s_pad11$pre[i])) s_pad11$pre[i] else 0
          sp1 <- if (is.finite(s_pad11$post[i])) s_pad11$post[i] else 0
          dpad <- 10^(-.printed_dec_max(mean_pre11[i], mean_post11[i]))
          if (!is.finite(dpad)) dpad <- 0
          D_lo <- max(D - dpad, 0); D_hi <- D + dpad
          s0_lo <- max(s0 - sp0, 0); s0_hi <- s0 + sp0
          s1_lo <- max(s1 - sp1, 0); s1_hi <- s1 + sp1
          for (col in c("paired_d_exp", "paired_g_exp")) {
            v <- abs(pd_val11[[col]][i])
            if (!is.finite(v)) next
            is_g <- identical(col, "paired_g_exp")
            cj <- if (is_g) suppressWarnings(.d_j(nn - 1)) else 1
            if (!is.finite(cj)) next
            what <- if (is_g) "g" else "d"
            rt <- if (is_g) "paired_g_single_group" else "paired_d_single_group"
            pad <- 0.5 * 10^(-max(2, .printed_dec(v), na.rm = TRUE))
            cd <- cj * D
            # The fifth, for a g only: the Hedges' g of the two time points entered as two
            # groups of n (pooled SD, correction on 2n - 2 degrees of freedom), the form an
            # independent-samples calculator gives. It is 6 to 13% above the pooled SD
            # corrected on n - 1 at n = 8 to 5 (the B2 standardizer of an entered effect).
            cj2 <- if (is_g) suppressWarnings(.d_j(2 * nn - 2)) else NA_real_
            plain <- c(cd / s0, cd / s1, 2 * cd / (s0 + s1), cd / sqrt(A / 2), cj2 * D / sqrt(A / 2))
            plain_lo <- c(cj * D_lo * c(1 / s0_hi, 1 / s1_hi, 2 / (s0_hi + s1_hi),
                                        1 / sqrt((s0_hi^2 + s1_hi^2) / 2)),
                          cj2 * D_lo / sqrt((s0_hi^2 + s1_hi^2) / 2))
            plain_hi <- c(cj * D_hi * c(1 / s0_lo, 1 / s1_lo, 2 / (s0_lo + s1_lo),
                                        1 / sqrt((s0_lo^2 + s1_lo^2) / 2)),
                          cj2 * D_hi / sqrt((s0_lo^2 + s1_lo^2) / 2))
            gap <- abs(v - plain)
            okp <- v + pad >= pmin(plain_lo, 0.95 * plain) & v - pad <= pmax(plain_hi, 1.05 * plain)
            okp[is.na(okp)] <- FALSE
            # d_rm falls as the correlation rises (it is the pooled SD at r = 0). The
            # correlation is the one of the study's own data, read over the range such a
            # correlation is admitted in (r_row_range), not the one a review would impute.
            d_rm <- function(r, a = s0, b = s1, dd = cd) {
              dd * sqrt(2 * (1 - r)) / sqrt(pmax(a^2 + b^2 - 2 * r * a * b, 0))
            }
            same_sd <- isTRUE(all.equal(s0, s1))
            corners <- expand.grid(a = c(s0_lo, s0_hi), b = c(s1_lo, s1_hi))
            rm_lo <- suppressWarnings(min(d_rm(rr_hi11, corners$a, corners$b, cj * D_lo), na.rm = TRUE))
            rm_hi <- suppressWarnings(max(d_rm(rr_lo11, corners$a, corners$b, cj * D_hi), na.rm = TRUE))
            in_rm <- !same_sd && is.finite(rm_lo) && is.finite(rm_hi) &&
              v + pad >= min(rm_lo, 0.95 * d_rm(rr_hi11)) && v - pad <= max(rm_hi, 1.05 * d_rm(rr_lo11))
            raw_judged[i, rt] <- TRUE
            if (any(okp) || in_rm) {
              raw_expl[i, rt] <- TRUE
              f_rowr[[i]] <- c(f_rowr[[i]], if (any(okp)) {
                k <- which(okp)[which.min(gap[okp])]
                if (gap[k] <= max(0.05 * plain[k], pad)) {
                  sprintf(paste0("[INFO] Within-group %s reported by the study reproduced from the ",
                                 "pre/post means and SDs within %d%% with %s as standardizer"),
                          what, as.integer(max(1, ceiling(100 * gap[k] / plain[k]))), plain_lab11[k])
                } else {
                  sprintf(paste0("[INFO] Within-group %s reported by the study reproduced from the ",
                                 "pre/post means and SDs with %s as standardizer, within the ",
                                 "rounding of the printed means and SDs"), what, plain_lab11[k])
                }
              } else {
                r_rm <- (2 * cd^2 - v^2 * A) / (2 * cd^2 - 2 * v^2 * B)
                # 0 / 0 where v^2 B = cd^2 = v^2 A / 2 (pre and post SDs alike): any r
                if (is.nan(r_rm)) r_rm <- rr_hi11
                paste0("[INFO] Within-group ", what, " reported by the study reproduced from the ",
                       "pre/post means and SDs with a pre-post correlation of ",
                       cor2(min(max(r_rm, rr_lo11), rr_hi11)),
                       " (change-score standardizer rescaled to the raw-score metric, d_rm)")
              })
            } else {
              att <- c(plain[!is.na(plain)], if (!same_sd) c(d_rm(rr_lo11), d_rm(rr_hi11)))
              f_rowr[[i]] <- c(f_rowr[[i]], paste0(
                "[DISCORDANT] Within-group ", what, " reported by the study not attainable from ",
                "the pre/post means and SDs: |", what, "| = ", num3(v), ", attainable range ",
                sig3(min(att)), " to ", sig3(max(att)), " for the standardizers of the raw-score ",
                "type and any pre-post correlation in ", rng_row11,
                " - check the outcome, the time point, the type given in 'paired_d_type', and ",
                "whether an SE was entered as an SD"))
            }
          }
        }
      }

      # A within-group d or g of the change-score type that is the only statistic of its
      # row is returned on the raw-score metric unless the change-score one is requested,
      # that is, multiplied by sqrt(2 (1 - r)): 0.63 at the default correlation.
      if (smd11 && !is.null(info_used)) {
        for (i in which(crude_row & pd_type11 %in% "change_score" & n_estimations %in% 1 &
                        info_used %in% c("paired_d_single_group", "paired_g_single_group") &
                        !(eff_method %in% "morris_dz") & is.finite(es))) {
          is_g <- identical(info_used[i], "paired_g_single_group")
          v <- pd_val11[[if (is_g) "paired_g_exp" else "paired_d_exp"]][i]
          # nothing to say when the value comes back as it was (a correlation of 0.5)
          if (!is.finite(v) || abs(abs(es[i]) - abs(v)) <= 0.005) next
          f_rowr[[i]] <- c(f_rowr[[i]], paste0(
            "[INFO] Within-group ", if (is_g) "g" else "d", " of the change-score type returned ",
            "on the raw-score metric: ", num3(v), " reported, ", num3(es[i]), " returned",
            if (is.finite(r_used11[i])) paste0(
              " with a pre-post correlation of ", fmt_r(r_used11[i]),
              if (!(r_def_exp_row[i] %in% TRUE)) "" else
                if (isTRUE(pre_post_explicit[["r_pre_post"]])) " (the r_pre_post passed to convert_df())" else
                  " (assumed)") else "",
            " - pre_post_to_smd = 'morris_dz' returns the value as reported"))
        }
      }
    }

    # An entered effect left out for want of a standard error or an interval. Under dw and
    # gw the standard error of a within-group d cannot come from the group sizes (it
    # depends on the pre-post correlation and on the standardizer), so the note names the
    # columns that read a d reported by the study with its type (decision Q6 of the audit
    # of 2026-11-07, mB-01): not on a row that already gives one, nor under mdw, whose
    # pre/post routes compute the SE of the change from the SDs.
    pd_given11 <- is.finite(pd_val11$paired_d_exp) | is.finite(pd_val11$paired_g_exp)
    for (i in which(no_se11)) {
      f_rowr[[i]] <- c(f_rowr[[i]], paste0(
        "[INFO] Entered effect not used: 'user_es_crude' has neither a standard error nor a ",
        "confidence interval, so it gives no estimate",
        if (eligible11[i]) " (it is still read against the pre/post means of its row)" else "",
        if (smd11 && !pd_given11[i]) {
          if (identical(measure, "gw")) paste0(
            " - enter a within-group d or g reported by the study in 'paired_d_exp' or ",
            "'paired_g_exp' with 'paired_d_type'") else paste0(
            " - enter a within-group d reported by the study in 'paired_d_exp' with ",
            "'paired_d_type'")
        } else ""))
    }

    w11 <- NULL
    if (any(eligible11)) {
      # An interval leaves on its SE the rounding of its two bounds and the critical value
      # it was built with: 1.96 by hand, 1.959964 here, 0.002% that alone put an interval
      # printed to three decimals outside "any correlation from 0" when the review had
      # used a correlation of exactly 0 (7% of such rows in simulation).
      se_pad11 <- ifelse(is.finite(us), 0.5 * 10^(-.printed_dec(us)),
                         10^(-.printed_dec_max(ul, uh)) / (2 * stats::qnorm(0.975)) +
                           abs(u11_se) * (1.96 / stats::qnorm(0.975) - 1))
      mean_pad11 <- 10^(-.printed_dec_max(mean_pre11, mean_post11))
      rev11 <- isTRUE(opts$ignore_sign_reversal) &&
        .rows_all_reversed(n_estimations, min_es_vec, max_es_vec, FALSE)
      w11 <- .flag_within_implied_r(
        measure = measure, eligible = eligible11, u = u11, u_se = u11_se,
        u_pad = u_pad11, u_se_pad = se_pad11, pp_val = pp11,
        mean_pre = mean_pre11, mean_post = mean_post11,
        sd_pre = sd0, sd_post = sd1,
        n_arm = n_arm11, mean_pad = mean_pad11,
        group_key = group_key, cmp_rep = cmp_rep, cmp_key = cmp_key, opts = opts,
        abs_only = rev11,
        # the input check on paired data analysed as two independent groups has already
        # named these rows
        indep_flagged = if (is.null(input_validation)) NULL else
          grepl("'user_ci_lo_crude' matches an independent-groups SE",
                input_validation[row_idx_map], fixed = TRUE),
        r_explicit = isTRUE(pre_post_explicit[["r_pre_post"]]),
        own = own11,
        # the entered SE was read from an interval (which may be built on t)
        u_from_ci = !is.finite(us) & is.finite(ul) & is.finite(uh),
        # the rounding of the entered mean change alone (mdw, the sister of bD-04)
        u_val_pad = if (smd11) NULL else 0.5 * 10^(-.printed_dec(ue)))
      f_within <- w11$flags
    }

    # An entered effect beside a change statistic and no pre/post means: the statistic
    # gives the change-score d of the row, and the entered effect is explained when it is
    # that d, or its rescaling to the raw-score metric for a correlation of the usual
    # range. For a mean change, when the entered interval is the one the SD of the change
    # of the row gives.
    if (!is.null(own11)) {
      chg_val11 <- rep(NA_real_, n)
      for (rt in c("mean_change_sd_single_group", "mean_change_se_single_group",
                   "mean_change_ci_single_group", "mean_change_pval_single_group")) {
        v <- rv(rt, "value")
        fill <- is.na(chg_val11) & is.finite(v)
        chg_val11[fill] <- v[fill]
      }
      for (i in which(crude_row & is.finite(u11) & !is.finite(pp11) & (r_def_exp_row %in% TRUE) &
                      !pp_stated)) {
        nn <- n_arm11[i]
        if (!(is.finite(nn) && nn >= 2)) next
        pad <- if (is.finite(u_pad11[i])) u_pad11[i] else 0
        if (smd11) {
          cj <- if (identical(measure, "gw")) suppressWarnings(.d_j(nn - 1)) else 1
          odz <- cj * own11$dz[i]
          if (!(is.finite(cj) && is.finite(odz) && odz > 0)) next
          o_lo <- cj * own11$dz_lo[i]; o_hi <- cj * own11$dz_hi[i]
          uu <- abs(u11[i])
          hit_dz <- uu + pad >= min(o_lo, (1 - own_tol11) * odz) &&
            uu - pad <= max(o_hi, (1 + own_tol11) * odz)
          f_lo <- sqrt(2 * (1 - r_hi11)); f_hi <- sqrt(2 * (1 - r_lo11))
          hit_rm <- uu + pad >= f_lo * o_lo && uu - pad <= f_hi * o_hi
          u6_judged[i] <- TRUE
          u6_dz[i] <- hit_dz
          if (hit_dz || hit_rm) {
            u6_expl[i] <- TRUE
            f_within[[i]] <- c(f_within[[i]], if (hit_dz) {
              paste0("[INFO] Within-group SMD reproduced from the row's own change statistic (",
                     own11$label[i], ", change-score standardizer, d_z)")
            } else {
              paste0("[INFO] Within-group SMD reproduced from the row's own change statistic (",
                     own11$label[i], ", change-score standardizer rescaled to the raw-score ",
                     "metric, d_rm) with a pre-post correlation of ",
                     cor2(min(max(1 - (uu / odz)^2 / 2, r_lo11), r_hi11)))
            })
          } else {
            f_within[[i]] <- c(f_within[[i]], paste0(
              "[DISCORDANT] Within-group SMD not attainable from the change statistic of this ",
              "row: |", measure, "| = ", num3(uu), ", where ", own11$label[i], " gives ",
              sig3(odz), " on the change-score metric and ", sig3(f_lo * odz), " to ",
              sig3(f_hi * odz), " on the raw-score metric for any pre-post correlation in ",
              rng11, " - check the outcome, the time point and the statistic entered"))
          }
        } else {
          o_sdc <- own11$sdc[i]
          if (!(is.finite(o_sdc) && o_sdc > 0 && is.finite(u11_se[i]) && u11_se[i] > 0 &&
                is.finite(chg_val11[i]))) next
          same_chg <- abs(u11[i] - chg_val11[i]) <= max(own_tol11 * abs(chg_val11[i]), 2 * pad)
          sdc <- u11_se[i] * sqrt(nn)
          e <- (if (is.finite(us[i])) 0.5 * 10^(-.printed_dec(us[i])) else
            10^(-.printed_dec_max(ul[i], uh[i])) / (2 * stats::qnorm(0.975))) * sqrt(nn)
          if (!is.finite(e)) e <- 0
          near <- function(x) {
            x + e >= min(own11$sdc_lo[i], (1 - own_tol11) * o_sdc) &&
              x - e <= max(own11$sdc_hi[i], (1 + own_tol11) * o_sdc)
          }
          if (same_chg && (near(sdc) || near(sdc * stats::qnorm(0.975) / stats::qt(0.975, nn - 1)))) {
            u6_judged[i] <- u6_expl[i] <- TRUE
            f_within[[i]] <- c(f_within[[i]], paste0(
              "[INFO] Interval of the within-group mean change reproduced from the row's own ",
              "change statistic (", own11$label[i], ")"))
          }
        }
      }
    }

    # ---- what is left to the cross-method checks ----
    # E1 / E2 / E2b / E3 give way where they were about a pair the checks above have dealt
    # with. On a row whose only routes are the entered effect and the pre/post means this
    # is as it was: E2, E2b and E3 when the smallest and the largest estimate are the
    # entered effect and a pre/post means route, E1 (a deviation from the median of ALL
    # routes) when the row has no other route besides.
    mi11 <- if (is.null(min_info_vec)) rep(NA_character_, n) else min_info_vec
    ma11 <- if (is.null(max_info_vec)) rep(NA_character_, n) else max_info_vec
    done11 <- if (is.null(w11)) rep(FALSE, n) else w11$done
    expl11 <- if (is.null(w11)) rep(FALSE, n) else w11$explained
    own_dz11 <- if (is.null(w11) || is.null(w11$own_dz)) rep(FALSE, n) else w11$own_dz
    pair11 <- (mi11 %in% "user_input_crude" & ma11 %in% pp_sg_routes) |
      (ma11 %in% "user_input_crude" & mi11 %in% pp_sg_routes)
    im_col <- paste0("info_measure", suffix)
    only11 <- if (im_col %in% colnames(res)) {
      vapply(strsplit(as.character(res[[im_col]]), " + ", fixed = TRUE), function(r) {
        length(r) > 0 && all(r %in% c("user_input_crude", pp_sg_routes))
      }, logical(1))
    } else rep(FALSE, n)
    # A row with a change statistic, or a within-group d or g, has more than that pair:
    # its pairs of routes are taken one by one. Dealt with: a pre/post means route and a
    # change route read against the same SDs (whether the correlation they give is
    # possible or reported as impossible), two change routes that give the same SD of the
    # change, a raw-score d or g judged against the means, the entered effect and the
    # pre/post means once E11 has read it, and the entered effect and any other route
    # once it is explained.
    new11 <- rep(FALSE, n)
    if (!is.null(cs)) {
      new11 <- crude_row & (rowSums(rr$judged) > 0 | rowSums(raw_judged) > 0 | u6_judged)
      routes11 <- intersect(if (is.null(es_order)) names(route_es) else as.character(es_order),
                            names(route_es))
      R11 <- length(routes11)
      stat_of <- match(routes11, cs$route)   # the statistic behind each change route
      is_m <- routes11 %in% pp_sg_routes
      is_u <- routes11 %in% "user_input_crude"
      rows11 <- which(new11 & !is.na(n_estimations) & n_estimations >= 2)
      # one column per route (read once: a lookup per row made the loop quadratic)
      rmat <- function(what) {
        matrix(vapply(routes11, function(rt) rv(rt, what), numeric(n)), nrow = n,
               dimnames = list(NULL, routes11))
      }
      if (length(rows11)) {
        V11 <- rmat("value"); S11 <- rmat("se_value")
        L11 <- rmat("value_ci_lo"); U11 <- rmat("value_ci_up")
      }
      for (i in rows11) {
        v <- V11[i, ]; se_i <- S11[i, ]; lo_i <- L11[i, ]; up_i <- U11[i, ]
        # per route: a change statistic read against the SDs, a raw-score value judged
        judged_c <- !is.na(stat_of) & vapply(stat_of, function(k) {
          !is.na(k) && isTRUE(rr$judged[i, k])
        }, logical(1))
        raw_rt <- routes11 %in% colnames(raw_judged) &
          vapply(routes11, function(rt) rt %in% colnames(raw_judged) && raw_judged[i, rt], logical(1))
        raw_ok <- vapply(routes11, function(rt) rt %in% colnames(raw_expl) && raw_expl[i, rt], logical(1))
        coh_c <- !is.na(stat_of) & vapply(stat_of, function(k) {
          !is.na(k) && isTRUE(rr$coherent[i, k])
        }, logical(1))
        u_other <- (done11[i] && expl11[i]) || u6_judged[i]
        H <- matrix(FALSE, R11, R11)
        for (a in seq_len(R11 - 1L)) for (b in (a + 1L):R11) {
          h <- if ((is_u[a] && is_m[b]) || (is_m[a] && is_u[b])) {
            done11[i]
          } else if (is_u[a] || is_u[b]) {
            u_other
          } else if ((is_m[a] && (judged_c[b] || raw_rt[b])) || (is_m[b] && (judged_c[a] || raw_rt[a]))) {
            TRUE
          } else if (judged_c[a] && judged_c[b]) {
            .within_stats_agree(cs, i, stat_of[a], stat_of[b])
          } else if ((raw_rt[a] && judged_c[b]) || (raw_rt[b] && judged_c[a])) {
            (if (raw_rt[a]) raw_ok[a] && coh_c[b] else raw_ok[b] && coh_c[a])
          } else if (!is.na(stat_of[a]) && !is.na(stat_of[b])) {
            # two change routes of a row without pre/post SDs
            .within_stats_agree(cs, i, stat_of[a], stat_of[b])
          } else FALSE
          H[a, b] <- H[b, a] <- isTRUE(h)
        }
        st <- .within_e_stats(v, se_i, lo_i, up_i, routes11, H)
        if (is.null(st)) {
          e_n[i] <- 1
        } else {
          e_n[i] <- st$n_est; e_disp[i] <- st$dispersion
          e_overlap[i] <- st$overlap; e_diff[i] <- st$diff
          if (!is.null(e_min_info)) e_min_info[i] <- st$min_info
          if (!is.null(e_max_info)) e_max_info[i] <- st$max_info
          if (!is.null(e_min_es)) e_min_es[i] <- st$min_es
          if (!is.null(e_max_es)) e_max_es[i] <- st$max_es
          if (!is.null(e_min_se)) e_min_se[i] <- st$min_se
          if (!is.null(e_max_se)) e_max_se[i] <- st$max_se
        }
        # An entered effect that is the change-score d of the row's own statistic is the
        # same quantity as the route of that statistic: nothing is left to compare
        # between the two estimates, but an interval far narrower or wider than that d
        # allows is explained by no correlation. The comparison of the two standard
        # errors stays for that pair (it reads them only where the route does not use an
        # assumed correlation).
        if (smd11 && (own_dz11[i] || u6_dz[i]) && !is.na(k_own11[i]) && any(is_u)) {
          a <- which(is_u)[1]
          same_stat <- !is.na(stat_of) & is.finite(v) & is.finite(se_i) &
            vapply(stat_of, function(k) {
              !is.na(k) && (k == k_own11[i] || isTRUE(.within_stats_agree(cs, i, k, k_own11[i])))
            }, logical(1))
          if (any(same_stat) && is.finite(v[a]) && is.finite(se_i[a])) {
            b <- which(same_stat)[1]
            Hp <- matrix(TRUE, R11, R11)
            Hp[a, b] <- Hp[b, a] <- FALSE
            stp <- .within_e_stats(v, se_i, lo_i, up_i, routes11, Hp)
            if (!is.null(stp)) {
              p_n[i] <- 2
              p_min_info[i] <- stp$min_info; p_max_info[i] <- stp$max_info
              p_min_es[i] <- stp$min_es; p_max_es[i] <- stp$max_es
              p_min_se[i] <- stp$min_se; p_max_se[i] <- stp$max_se
            }
          }
        }
      }
    }
    if (!is.null(w11)) {
      within_handled <- list(overlap = done11 & pair11 & !new11, diff = done11 & pair11 & !new11,
                             disp = done11 & pair11 & only11 & !new11)
    }
  }

  # the N of an adjusted SMD's variance (nE-07), and of E14's threshold (fD-07)
  n_two_vec <- ifelse(is.finite(suppressWarnings(as.numeric(n_exp_vec))) &
                        is.finite(suppressWarnings(as.numeric(n_nexp_vec))),
                      suppressWarnings(as.numeric(n_exp_vec)) +
                        suppressWarnings(as.numeric(n_nexp_vec)),
                      suppressWarnings(as.numeric(n_sample)))
  pd_type_row <- if ("paired_d_type" %in% colnames(raw_data)) {
    as.character(raw_data$paired_d_type[row_idx_map])
  } else rep(NA_character_, n)
  # and that of a d or g comparing the changes of two groups (2026-12-01)
  cd_type_row <- if ("cohen_d_change_type" %in% colnames(raw_data)) {
    as.character(raw_data$cohen_d_change_type[row_idx_map])
  } else rep(NA_character_, n)
  # E14 reads every route of the row's scope (.e14_rows(), the verification of 2026-11-22:
  # fD-01, fD-02, fD-04, fD-06, fD-07, fG-03): their estimate, SE, interval and d, from the
  # frames summary() passes (route_es, route_d), rows aligned with raw_data
  e14_res <- e14_notes <- NULL
  # a group's entered change that is not the difference of its pre/post means, under morris_dz (cD-02)
  f_chg14 <- vector("list", n)
  for (i in seq_len(n)) f_chg14[[i]] <- character(0)
  if (measure %in% c("d", "g", "md", "r", "z", "logor") && !is.null(route_es) && n > 0L &&
      !is.null(e_min_info) && !is.null(e_max_info)) {
    sc_all <- if (is.null(es_order)) names(route_es) else
      intersect(as.character(es_order), names(route_es))
    rcol <- function(fr, nm) {
      if (is.null(fr) || is.null(fr[[nm]])) return(rep(NA_real_, n))
      suppressWarnings(as.numeric(as.character(fr[[nm]])))[row_idx_map]
    }
    mat <- function(nm, src) {
      m <- vapply(sc_all, function(rt) rcol(src[[rt]], nm), numeric(n))
      matrix(m, nrow = n, dimnames = list(NULL, sc_all))
    }
    V <- mat("value", route_es); SE <- mat("se_value", route_es)
    LO <- mat("value_ci_lo", route_es); UP <- mat("value_ci_up", route_es)
    rdl <- if (is.null(route_d)) list() else route_d
    D <- mat("d", rdl); DSE <- mat("d_se", rdl); MD <- mat("md", rdl); MDSE <- mat("md_se", rdl)
    G14 <- mat("g", rdl); R14 <- mat("r", rdl); Z14 <- mat("z", rdl); LOR14 <- mat("logor", rdl)
    # the SE of each of those columns: a value is represented by the route that gives it back only
    # when that route gives back its precision too (cA-03 of the verification of 2026-11-26)
    GSE14 <- mat("g_se", rdl); RSE14 <- mat("r_se", rdl); ZSE14 <- mat("z_se", rdl)
    LORSE14 <- mat("logor_se", rdl)
    # a frame that stacks the two scopes reads, on each row, the routes of its own
    sc_row <- if (identical(suffix, "") && "adjusted_input" %in% colnames(res) && !is.null(scope_routes)) {
      ifelse(res$adjusted_input %in% TRUE, "adjusted", "crude")
    } else NULL
    # under r, z and the log odds ratio a route with a d and its SE is read even without an estimate
    # of the measure (a z whose biserial correlation is above 1, eD-08, yes, decided by the
    # maintainer on 2026-11-24)
    on_d14 <- measure %in% c("r", "z", "logor")
    # the group sizes each route read (interface I-J1 of the seventh round, bF-04): the chance gap of
    # a pair of E14 and the band of a represented value read them
    sz14 <- lapply(sc_all, function(rt) rrs(rt))
    NE14 <- matrix(vapply(sz14, function(s) as.numeric(s$n_exp), numeric(n)), nrow = n,
                   dimnames = list(NULL, sc_all))
    NN14 <- matrix(vapply(sz14, function(s) as.numeric(s$n_nexp), numeric(n)), nrow = n,
                   dimnames = list(NULL, sc_all))
    rows14 <- lapply(seq_len(n), function(i) {
      keep <- (is.finite(V[i, ]) & is.finite(SE[i, ])) | (on_d14 & is.finite(D[i, ]) & is.finite(DSE[i, ]))
      if (!is.null(sc_row)) keep <- keep & sc_all %in% scope_routes[[sc_row[i]]]
      if (sum(keep) < 2L) return(NULL)
      list(routes = sc_all[keep], v = V[i, keep], se = SE[i, keep], lo = LO[i, keep],
           up = UP[i, keep], d = D[i, keep], d_se = DSE[i, keep], md = MD[i, keep], md_se = MDSE[i, keep],
           g = G14[i, keep], r = R14[i, keep], z = Z14[i, keep], logor = LOR14[i, keep],
           g_se = GSE14[i, keep], r_se = RSE14[i, keep], z_se = ZSE14[i, keep], logor_se = LORSE14[i, keep],
           n_e = NE14[i, keep], n_n = NN14[i, keep])
    })
    raw_n14 <- function(nm) if (nm %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map]
    } else rep(NA_real_, n)
    # A value the user entered, as printed (fD-06): its type (a blank label read as the measure
    # requested), its value, half a unit of the last decimal printed with its interval (two
    # decimals at least but for a mean difference), and whether it is binary. It is compared with
    # the column of its own type on each route (eA-01 of the verification of 2026-11-23: a d typed
    # 'd' under g was read only against the g of the routes, and kept its E1 / E3)
    user_print <- list()
    blank_type <- switch(measure, d = "d", g = "g", md = "md", r = "r", z = "z", logor = NA_character_)
    for (sc in c("crude", "adj")) {
      rt <- paste0("user_input_", sc)
      if (!rt %in% sc_all) next
      lab <- paste0("user_es_original_measure_", sc)
      ty <- .user_normalise_type(if (lab %in% colnames(raw_data)) raw_data[[lab]][row_idx_map] else rep(NA, n))
      type14 <- ifelse(ty$blank, blank_type, ty$type)
      dec <- .printed_dec_max(raw_n14(paste0("user_es_", sc)), raw_n14(paste0("user_ci_lo_", sc)),
                              raw_n14(paste0("user_ci_up_", sc)))
      dec <- pmax(dec, ifelse(type14 %in% "md", 0, 2), na.rm = TRUE)
      on_col <- type14 %in% c("d", "g", "md", "r", "z", "logor", "or")
      # the value in the direction the route returns it (reverse_user_es_crude / _adj, 2.0.2): its
      # sign changed, 1/x for an odds ratio on its natural scale, whose rounding then scales by 1/x^2
      rev_nm <- paste0("reverse_user_es_", sc)
      rev14 <- if (rev_nm %in% colnames(raw_data)) {
        as.logical(raw_data[[rev_nm]])[row_idx_map] %in% TRUE
      } else rep(FALSE, n)
      v14 <- raw_n14(paste0("user_es_", sc))
      pad14 <- ifelse(on_col, 0.5 * 10^(-dec), NA_real_)
      is_or14 <- type14 %in% "or"
      user_print[[rt]] <- list(type = type14,
                               value = ifelse(rev14, ifelse(is_or14, 1 / v14, -v14), v14),
                               pad = ifelse(rev14 & is_or14, pad14 / v14^2, pad14),
                               pad_raw = pad14,
                               binary = .user_type_binary(type14))
    }
    # the correlation of each arm under morris_dz (fG-03): the one entered (raw_data holds the
    # default where none was: an r equal to it counts as entered only where the row's correlation
    # was not defaulted), else the one the row's own SDs and change statistic give (E12), read
    # only inside E12's band: a correlation a sample of n gives for a true one in r_row_range
    # (Q-M1-6 of the third round, decided by the maintainer on 2026-11-23). A group whose own
    # correlation is outside the band, or which no value from -1 to 1 gives, is left as it stands
    # by the rescaling of a change route (below): the SE of the change entered as its SD gives an
    # own r near 1, which made the pair consistent again (seen on 52.9% of such rows, 67.1% so,
    # correct rows unchanged)
    dz_row <- eff_method %in% "morris_dz"
    dz_scaled <- NULL
    if (any(dz_row) && !identical(measure, "md")) {
      r_arg <- if (is.null(r_pre_post_value) || !is.finite(r_pre_post_value[1])) 0.8 else r_pre_post_value[1]
      rg <- if (is.null(opts$r_row_range)) c(0, 0.99) else opts$r_row_range
      mx_dz <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE)
      sd_dz <- mx_dz$sd
      # the sizes the mean-change routes read their dispersions with (I-I1): an SE of the change in
      # every cell is read by the SE route, which completes a group from n_sample (bF-07 of the
      # verification of 2026-11-27: the change statistics were read with the sizes of the pre/post
      # family, whose SD route completes none)
      mx_chg <- .mixed_dispersion(raw_data, stems = c(chg = "mean_change"), arms = c("exp", "nexp"),
                                  all_rows = TRUE)
      # read on the rows under morris_dz only, the others keep no correlation (eG-04 of the
      # verification of 2026-11-23: one row under morris_dz made the statistics of the change be
      # read on every row of the data)
      w_dz <- which(dz_row & !is.na(row_idx_map))
      arms_dz <- lapply(c("exp", "nexp"), function(arm) {
        r_out <- rep(NA_real_, n); bad_out <- rep(FALSE, n); high_out <- rep(NA_character_, n)
        incoh_out <- rep(NA_character_, n); small_out <- rep(NA, n); chg_off_out <- rep(NA_character_, n)
        incoh_lab_out <- rep(NA_character_, n); incoh_sd_out <- rep(FALSE, n)
        high_lab_out <- rep(NA_character_, n); high_sd_out <- rep(FALSE, n)
        if (!length(w_dz)) {
          return(list(r = r_out, bad = bad_out, high = high_out, incoh = incoh_out, small = small_out,
                      chg_off = chg_off_out, incoh_lab = incoh_lab_out, incoh_sd = incoh_sd_out,
                      high_lab = high_lab_out, high_sd = high_sd_out))
        }
        rw <- function(nm) raw_n14(nm)[w_dz]
        idx_w <- row_idx_map[w_dz]
        raw_r <- rw(paste0("r_pre_post_", arm))
        # an arm's correlation is entered where convert_df() did not fill it with the default
        # (I-G3, eD-04 of the verification of 2026-11-23: 0.80 typed on a row without pre/post
        # means was read as the default, 0.79 was not); an object without that record keeps the
        # reading of the third round (an r equal to the default counts as entered on a row with
        # pre/post means whose correlation was not defaulted)
        entered <- if (!is.null(r_pre_post_entered) && arm %in% names(r_pre_post_entered)) {
          (r_pre_post_entered[[arm]][idx_w] %in% TRUE) & is.finite(raw_r) & abs(raw_r) < 1
        } else {
          has_pp <- is.finite(rw(paste0("mean_pre_", arm))) & is.finite(rw(paste0("mean_", arm)))
          is.finite(raw_r) & abs(raw_r) < 1 &
            (abs(raw_r - r_arg) > 1e-12 | (has_pp & !(r_def_row[w_dz] %in% TRUE)))
        }
        n_a <- rw(paste0("n_", arm))
        # the size the route of the row read the SDs with (interface I-I1 of the sixth round: a
        # group completed from n_sample by the SE route); the raw column where the record is absent
        n_rec <- if (is.null(mx_dz$n) || is.null(mx_dz$n[[arm]])) NULL else mx_dz$n[[arm]][idx_w]
        if (!is.null(n_rec)) n_a <- ifelse(is.finite(n_rec), n_rec, n_a)
        # the pre/post SDs keep the sizes of their family (their pads), the change statistics take
        # those of the change routes where these read one, and the band of the group's own
        # correlation the size it is read with (bF-07)
        n_pp <- n_a
        n_rc <- if (is.null(mx_chg$n) || is.null(mx_chg$n[[arm]])) NULL else mx_chg$n[[arm]][idx_w]
        if (!is.null(n_rc)) n_a <- ifelse(is.finite(n_rc), n_rc, n_a)
        cs_a <- .within_change_stats(raw_data, idx_w, n_a, rw(paste0("mean_pre_", arm)),
                                     rw(paste0("mean_", arm)), arm = arm)
        pad_a <- .within_sd_pad(raw_data, idx_w, n_pp, arm = arm)
        rr_a <- .within_row_r(cs_a, sd_dz[[paste0("pre_", arm)]][idx_w],
                              sd_dz[[paste0("post_", arm)]][idx_w], pad_a$pre, pad_a$post)
        own_a <- rr_a$r_row
        # E12's band (Fisher z, qnorm(0.999) / sqrt(n - 3)), and a statistic of the change no
        # correlation gives from these SDs
        zq <- stats::qnorm(0.999) / sqrt(pmax(n_a - 3, 1e-9))
        incoh <- rowSums(rr_a$judged & (rr_a$too_small | rr_a$too_large)) > 0 & !is.finite(own_a)
        above <- (rr_a$r_row_lo > tanh(atanh(rg[2]) + zq)) %in% TRUE
        out_band <- is.finite(own_a) & is.finite(n_a) & n_a > 3 &
          ((rr_a$r_row_hi < tanh(atanh(rg[1]) - zq)) %in% TRUE | above)
        r_out[w_dz] <- ifelse(entered, raw_r, ifelse(!out_band & is.finite(own_a) & abs(own_a) < 1, own_a, NA_real_))
        bad_out[w_dz] <- !entered & (incoh | out_band)
        # the row's own correlation above the band (eD-05), with the decimals that keep it among
        # those the row allows (.r_advice_txt(), as E12 prints it)
        # The statistic it is read on is named, and whether it is an SD of the change, the one statistic an
        # SE entered as an SD makes too small (lot 2 of 2.0.2, aD-02 of the verification of 2026-11-28, the
        # sister of bD-02: a correlation read on a paired t was followed by "check the SD of the change")
        hi <- which(!entered & out_band & above)
        for (h in hi) {
          tx <- .r_advice_txt(own_a[h], rr_a$r_row_lo[h], rr_a$r_row_hi[h])
          k_h <- rr_a$prim[h]
          sd_h <- is.finite(k_h) && identical(cs_a$stat[k_h], "chg_sd")
          lab_h <- if (is.finite(k_h)) cs_a$label[k_h] else NA_character_
          high_lab_out[w_dz[h]] <- lab_h
          high_sd_out[w_dz[h]] <- sd_h
          high_out[w_dz[h]] <- paste0(
            if (is.na(tx)) "1 (reached only within the rounding of the printed values)" else tx,
            " (", if (arm == "exp") "exposed" else "non-exposed", " group",
            if (!is.na(lab_h) && !sd_h) paste0(", from ", lab_h) else "", ")")
        }
        # a group whose statistic of the change no correlation gives from its SDs (cD-04 of the
        # verification of 2026-11-26): the SD of the change it implies, and the bound it is beyond,
        # named like a correlation above the band (the SE of the change entered as its SD gives
        # both); E12, which names such a group under dw, gw and mdw, does not run under d or g
        grp <- if (arm == "exp") "exposed" else "non-exposed"
        s0a <- sd_dz[[paste0("pre_", arm)]][idx_w]; s1a <- sd_dz[[paste0("post_", arm)]][idx_w]
        sg3 <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
        # The statistic read is named, and only an SD of the change is given the advice on an SE
        # entered as an SD (bD-02 of the verification of 2026-11-27: a paired t of another outcome,
        # on a row without any SD of the change, was told to check the SD of the change)
        for (h in which(!entered & incoh)) {
          bad_k <- which(rr_a$judged[h, ] & (rr_a$too_small[h, ] | rr_a$too_large[h, ]))
          if (!length(bad_k)) next
          k <- bad_k[1]
          small <- isTRUE(rr_a$too_small[h, k])
          is_sd <- identical(cs_a$stat[k], "chg_sd")
          small_out[w_dz[h]] <- small
          incoh_sd_out[w_dz[h]] <- is_sd
          incoh_lab_out[w_dz[h]] <- if (is_sd) "the SD of the change" else cs_a$label[k]
          incoh_out[w_dz[h]] <- paste0(
            "the ", grp, " group (", if (is_sd) "" else "an SD of the change of ", sg3(cs_a$sdc[h, k]), ", ",
            if (small) paste0("below |", sg3(s0a[h]), " - ", sg3(s1a[h]), "| = ", sg3(abs(s0a[h] - s1a[h]))) else
              paste0("above ", sg3(s0a[h]), " + ", sg3(s1a[h]), " = ", sg3(s0a[h] + s1a[h])), ")")
        }
        # a change entered beside the group's pre/post means that is not their difference (cD-02 of
        # the verification of 2026-11-26, yes, decided by the maintainer on 2026-11-27): the group's
        # correlation cannot be read and the pair is not compared, so the row says why (the rule
        # and the text of E11 under mdw, .change_off_means())
        # (the SE of the group's baseline mean with its SD and size as the routes read them, bD-05)
        chg_off_out[w_dz] <- .change_off_msgs(cs_a, rw(paste0("mean_pre_", arm)), rw(paste0("mean_", arm)),
                                              rw(paste0("mean_change_", arm)), arm, se0 = s0a / sqrt(n_a))
        list(r = r_out, bad = bad_out, high = high_out, incoh = incoh_out, small = small_out,
             chg_off = chg_off_out, incoh_lab = incoh_lab_out, incoh_sd = incoh_sd_out,
             high_lab = high_lab_out, high_sd = high_sd_out)
      })
      # The change routes of each row under morris_dz brought to the SD of the scores by the route
      # itself, called again under d_rm (eD-01, eD-02 of the verification of 2026-11-23):
      #   * a pre/post means route with the correlation it was computed with (the one entered, else
      #     the default convert_df() filled in: d_z(r) x sqrt(2 (1 - r)) at that r is the change over
      #     the SD of the scores), whatever the row's own correlation, which that rescaling does not
      #     read (dD-03 of the verification of 2026-11-25: a stable control group cut the rescaling of
      #     the whole row, and the pre/post route at the default r was compared as it stood on 14% of
      #     correct trials);
      #   * a route of the change, which reads no correlation for its d_z, group by group (dD-04 = B,
      #     decided by the maintainer on 2026-11-26): each group with its correlation (entered, else
      #     its own inside E12's band), a group whose own correlation is outside the band (or which
      #     no correlation gives) left as it stands (r = 0.5 in the route, where sqrt(2 (1 - r)) is 1);
      #     the [UNUSUAL] of eD-05 names such a group only. A group whose correlation is unknown does
      #     not borrow the other group's (dD-02 = B): the pair is not compared, as on a row with no
      #     known correlation. Under pool_sd = TRUE one SD of the change is pooled over the two
      #     groups, so the route can be brought to the SD of the scores only as a whole: a group left
      #     as it stands leaves the whole route as it stands, as before.
      raw_re <- raw_n14("r_pre_post_exp"); raw_rn <- raw_n14("r_pre_post_nexp")
      chg_all <- .e14_change_routes()
      pp_all <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
      w_sc <- which(dz_row & !is.na(row_idx_map) & !vapply(rows14, is.null, logical(1)))
      sc_i <- unlist(lapply(w_sc, function(i) rep(i, sum(rows14[[i]]$routes %in% chg_all))))
      sc_rt <- unlist(lapply(w_sc, function(i) rows14[[i]]$routes[rows14[[i]]$routes %in% chg_all]))
      if (length(sc_i)) {
        on_pp <- sc_rt %in% pp_all
        # A within-group d or g the study reports on the SD of the raw scores (paired_d_type
        # 'raw_score') is on the SD of the scores already: called again under d_rm, the route gives
        # it back whatever the correlation. It is neither left as it stands nor of unknown
        # correlation (cD-03 of the verification of 2026-11-26: "the exposed group as it stands" was
        # printed beside the raw-score value the route compared)
        raw_pd <- (sc_rt %in% c("paired_d", "paired_g") & pd_type_row[sc_i] %in% "raw_score") |
          # and so is a d or g of the changes of two groups of the raw-score type (2026-12-01)
          (sc_rt %in% .change_d_routes() & cd_type_row[sc_i] %in% "raw_score")
        fixed <- on_pp | raw_pd
        r_e <- arms_dz[[1]]$r[sc_i]; r_n <- arms_dz[[2]]$r[sc_i]
        bad_e <- arms_dz[[1]]$bad[sc_i]; bad_n <- arms_dz[[2]]$bad[sc_i]
        unknown <- !fixed & ((is.na(r_e) & !bad_e) | (is.na(r_n) & !bad_n))
        # a change route left as it stands as a whole: both groups out of the band, or one under
        # pool_sd = TRUE. The t or F that compares the changes of the two groups carries one SD of
        # the change pooled over them whatever pool_sd says (.change_t_routes()), so it is read as
        # a route under pool_sd = TRUE: one group out of the band leaves the whole route as it
        # stands
        pooled_sc <- isTRUE(pool_sd) | sc_rt %in% .change_pooled_routes()
        as_is <- !fixed & !unknown & ((bad_e & bad_n) | (pooled_sc & (bad_e | bad_n)))
        part_e <- !fixed & !unknown & !as_is & bad_e
        part_n <- !fixed & !unknown & !as_is & bad_n
        re_u <- ifelse(on_pp, raw_re[sc_i], ifelse(raw_pd | part_e, 0.5, r_e))
        rn_u <- ifelse(on_pp, raw_rn[sc_i], ifelse(raw_pd | part_n, 0.5, r_n))
        go <- fixed | (!unknown & !as_is)
        re_u[!go] <- NA_real_; rn_u[!go] <- NA_real_
        rr14 <- list(d = rep(NA_real_, length(sc_i)), value = rep(NA_real_, length(sc_i)))
        reread14 <- function(r_e_go, r_n_go, w) {
          # a row of mixed dispersions is read on the route that computed it, on the SDs convert_df()
          # passed to it (I-H1, dF-04: the SE route of a change SD in one group and an SE in the other
          # gave nothing on the raw columns, and the pair was not compared)
          rg <- .route_reread(sc_rt[w], raw_data, row_idx_map[sc_i[w]],
                              override = list(pre_post_to_smd = "cooper", pool_sd = isTRUE(pool_sd),
                                              r_pre_post_exp = r_e_go, r_pre_post_nexp = r_n_go),
                              measure = measure, mixed = mixed_dispersion)
          if (measure %in% c("r", "z", "logor")) rg$d else rg$value
        }
        if (any(go)) {
          rg_go <- .route_reread(sc_rt[go], raw_data, row_idx_map[sc_i[go]],
                                 override = list(pre_post_to_smd = "cooper", pool_sd = isTRUE(pool_sd),
                                                 r_pre_post_exp = re_u[go], r_pre_post_nexp = rn_u[go]),
                                 measure = measure, mixed = mixed_dispersion)
          rr14$d[go] <- rg_go$d; rr14$value[go] <- rg_go$value
        }
        # The scaled value the message prints, and the correlation printed with the decimals that give
        # it back (.r_scale_txt(), dD-01: 0.99 for 0.99486 moved the factor by 39%). One correlation for
        # the two groups sets one factor, so its decimals are read on that factor. Two correlations, or
        # one group left as it stands, set the value through each group's own part: the decimals of
        # each are read on a shared tolerance, half a unit of the fourth significant digit of the value
        # over the sum of what each correlation moves it by, read on the route called again a little
        # away from it (cD-01 of the verification of 2026-11-26: 0.6779 and 0.7916 gave back 0.004301
        # for the 0.003999 printed)
        v_pr <- if (measure %in% c("r", "z", "logor")) rr14$d else rr14$value
        ok_sc <- is.finite(re_u) & is.finite(rn_u)
        two_r <- go & ok_sc & !raw_pd & is.finite(v_pr) & v_pr != 0 &
          (part_e | part_n | abs(re_u - rn_u) > 1e-12)
        tol_abs <- rep(NA_real_, length(sc_i))
        if (any(two_r)) {
          w2 <- which(two_r)
          del <- 1e-4
          slope <- function(on_e) {
            out_s <- rep(0, length(w2))
            mv <- if (on_e) !part_e[w2] else !part_n[w2]
            if (!any(mv)) return(out_s)
            wm <- w2[mv]
            r_e2 <- re_u[wm]; r_n2 <- rn_u[wm]
            if (on_e) r_e2 <- r_e2 - del else r_n2 <- r_n2 - del
            v2 <- reread14(r_e2, r_n2, wm)
            out_s[mv] <- abs(v2 - v_pr[wm]) / del
            out_s
          }
          s_sum <- slope(TRUE) + slope(FALSE)
          # The printed value is v at four significant digits, so the correlations printed must give
          # it back within what its own rounding leaves: half a unit of the fourth digit less the gap
          # between v and its printed form (bD-03 of the verification of 2026-11-27: bounded by the half
          # unit alone, 0.51 and 0.41 gave 0.926475 back where 0.9264 was printed). A small share of it
          # is kept for the linear reading of the two slopes
          half <- 0.5 * 10^(floor(log10(abs(v_pr[w2]))) - 3)
          room <- 0.9 * pmax(half - abs(v_pr[w2] - signif(v_pr[w2], 4)), 0)
          tol_abs[w2] <- ifelse(is.finite(s_sum) & s_sum > 0, room / s_sum, NA_real_)
        }
        txt_e <- ifelse(part_e | raw_pd, NA_character_, .r_scale_txt(re_u, v_pr, tol_abs))
        txt_n <- ifelse(part_n | raw_pd, NA_character_, .r_scale_txt(rn_u, v_pr, tol_abs))
        r_txt <- ifelse(!is.na(txt_e) & !is.na(txt_n) & txt_e != txt_n,
                        paste0(txt_e, " and ", txt_n, " in the two groups"), ifelse(is.na(txt_e), txt_n, txt_e))
        # what the change estimate is brought to the SD of the scores with (.e14_message() prints it
        # after "the change estimate")
        f_lab <- paste0("brought to the SD of the scores with ", ifelse(
          on_pp, paste0("the pre-post correlation it was computed with (", r_txt, ")"),
          ifelse(part_e, paste0("the pre-post correlation of the non-exposed group (", r_txt,
                                "), the exposed group as it stands"),
                 ifelse(part_n, paste0("the pre-post correlation of the exposed group (", r_txt,
                                       "), the non-exposed group as it stands"),
                        paste0("the pre-post correlation of the row (", r_txt, ")")))))
        f_lab[raw_pd] <- paste0("read on the SD of the scores, on which the study reports its within-group ",
                                ifelse(sc_rt[raw_pd] %in% "paired_g", "g", "d"), " (raw-score type)")
        # Why a group is compared as it stands (eD-05; dD-04: only that group): its own correlation
        # above E12's band, or a statistic of the change no correlation gives from its SDs (cD-04)
        hi_e <- arms_dz[[1]]$high[sc_i]; hi_n <- arms_dz[[2]]$high[sc_i]
        hi_e[!(as_is | part_e)] <- NA_character_; hi_n[!(as_is | part_n)] <- NA_character_
        in_e <- arms_dz[[1]]$incoh[sc_i]; in_n <- arms_dz[[2]]$incoh[sc_i]
        in_e[!(as_is | part_e)] <- NA_character_; in_n[!(as_is | part_n)] <- NA_character_
        sm_e <- arms_dz[[1]]$small[sc_i] %in% TRUE & !is.na(in_e)
        sm_n <- arms_dz[[2]]$small[sc_i] %in% TRUE & !is.na(in_n)
        # the statistic of each group no correlation gives (its label), and whether it is an SD of the
        # change, the one statistic an SE entered as an SD gives too small (bD-02)
        lb_e <- arms_dz[[1]]$incoh_lab[sc_i]; lb_n <- arms_dz[[2]]$incoh_lab[sc_i]
        sd_e <- arms_dz[[1]]$incoh_sd[sc_i] %in% TRUE & !is.na(in_e)
        sd_n <- arms_dz[[2]]$incoh_sd[sc_i] %in% TRUE & !is.na(in_n)
        two_txt <- function(a, b, sep) ifelse(!is.na(a) & !is.na(b), paste(a, sep, b), ifelse(is.na(a), b, a))
        hi_v <- two_txt(hi_e, hi_n, "and")
        in_v <- ifelse(!is.na(in_e) & !is.na(in_n),
                       ifelse(lb_e == lb_n, paste0(lb_e, " of ", in_e, " nor of ", in_n),
                              paste0(lb_e, " of ", in_e, " nor ", lb_n, " of ", in_n)),
                       ifelse(is.na(in_e), paste0(lb_n, " of ", in_n), paste0(lb_e, " of ", in_e)))
        cl_hi <- ifelse(is.na(hi_v), NA_character_, paste0(
          "the pre-post correlation of this row from its own data, ", hi_v,
          ", is above what a sample of this size gives for a true correlation of ",
          format(rg[2], trim = TRUE), " or less"))
        cl_in <- ifelse(is.na(in_e) & is.na(in_n), NA_character_, paste0("no pre-post correlation gives ", in_v))
        so_txt <- ifelse(as_is, "the change estimate is compared as it stands", "that group is compared as it stands")
        # the statistics the correlations above the band are read on, and whether one is an SD of the change
        # (aD-02): only then does the SE of the change entered as its SD explain the value
        mrg <- function(a, b) ifelse(is.na(a), b, ifelse(is.na(b) | a == b, a, paste(a, "and", b)))
        hl_e <- ifelse(is.na(hi_e), NA_character_, arms_dz[[1]]$high_lab[sc_i])
        hl_n <- ifelse(is.na(hi_n), NA_character_, arms_dz[[2]]$high_lab[sc_i])
        hsd <- (arms_dz[[1]]$high_sd[sc_i] %in% TRUE & !is.na(hi_e)) | (arms_dz[[2]]$high_sd[sc_i] %in% TRUE & !is.na(hi_n))
        hi_lab <- mrg(hl_e, hl_n)
        hi_lab[is.na(hi_lab)] <- "the SD of the change"
        tail_hi <- paste0(". A measure that hardly varies over time gives such a correlation",
                          ifelse(hsd, ", and so does the SE of the change entered as its SD", ""), ": check ", hi_lab)
        chk_in <- ifelse(!is.na(in_e) & !is.na(in_n) & lb_e != lb_n, paste(lb_e, "and", lb_n),
                         ifelse(is.na(in_e), lb_n, lb_e))
        tail_in <- ifelse((sm_e & sd_e) | (sm_n & sd_n),
                          paste0(". The SE of the change entered as its SD gives such a value: check ", chk_in),
                          paste0(". Check ", chk_in))
        # beside an incoherent group the check of its statistic is kept (aD-02: "Check the paired t" was lost)
        tail_both <- paste0(". A measure that hardly varies over time gives such a correlation",
                            ifelse(hsd | (sm_e & sd_e) | (sm_n & sd_n), ", and so does the SE of the change entered as its SD", ""),
                            ": check ", mrg(chk_in, hi_lab))
        high_txt <- ifelse(!is.na(cl_hi) & !is.na(cl_in), paste0(cl_in, " and ", cl_hi, ", so ", so_txt, tail_both),
                    ifelse(!is.na(cl_hi), paste0(cl_hi, ", so ", so_txt, tail_hi),
                    ifelse(!is.na(cl_in), paste0(cl_in, ", so ", so_txt, tail_in), NA_character_)))
        dz_scaled <- vector("list", n)
        for (i in unique(sc_i)) {
          w <- which(sc_i == i)
          dz_scaled[[i]] <- list(v = stats::setNames(ifelse(ok_sc[w], rr14$value[w], NA_real_), sc_rt[w]),
                                 d = stats::setNames(ifelse(ok_sc[w], rr14$d[w], NA_real_), sc_rt[w]),
                                 txt = stats::setNames(f_lab[w], sc_rt[w]),
                                 as_is = stats::setNames(as_is[w], sc_rt[w]),
                                 high = stats::setNames(high_txt[w], sc_rt[w]))
        }
      }
      # the groups whose entered change is not the difference of their pre/post means (cD-02), on the
      # rows whose routes of this scope read the change
      # (the t or F of the changes reads the two mean changes of its row: their difference sets
      # its direction)
      mc_routes <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
                     .change_pooled_routes())
      for (i in w_dz) {
        if (is.null(rows14[[i]]) || !any(rows14[[i]]$routes %in% mc_routes)) next
        m_i <- c(arms_dz[[1]]$chg_off[i], arms_dz[[2]]$chg_off[i])
        f_chg14[[i]] <- m_i[!is.na(m_i)]
      }
    }
    # A group whose entered change is not the difference of its pre/post means (cD-02) is named under
    # every standardizer (2.0.3, the false alarms of pre/post rows): under the baseline or average-SD
    # standardizer, and under md, it was seen only through the checks between estimates (a third of
    # the rows of two groups whose changes are those of the completers, against 99% under morris_dz).
    # The rows read above under morris_dz are not read again
    w_cd <- which(!(dz_row & !identical(measure, "md")) & !is.na(row_idx_map))
    mc_cd <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval", .change_pooled_routes())
    if (length(w_cd)) {
      w_cd <- w_cd[vapply(w_cd, function(i) !is.null(rows14[[i]]) && any(rows14[[i]]$routes %in% mc_cd),
                          logical(1))]
    }
    if (length(w_cd)) {
      sd_cd <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE)$sd
      # the sizes the mean-change routes read their dispersions with (I-I1), as under morris_dz
      mx_cd <- .mixed_dispersion(raw_data, stems = c(chg = "mean_change"), arms = c("exp", "nexp"),
                                 all_rows = TRUE)
      idx_cd <- row_idx_map[w_cd]
      rw_cd <- function(nm) raw_n14(nm)[w_cd]
      for (arm in c("exp", "nexp")) {
        n_a <- rw_cd(paste0("n_", arm))
        n_rc <- if (is.null(mx_cd$n) || is.null(mx_cd$n[[arm]])) NULL else mx_cd$n[[arm]][idx_cd]
        if (!is.null(n_rc)) n_a <- ifelse(is.finite(n_rc), n_rc, n_a)
        pre_a <- rw_cd(paste0("mean_pre_", arm)); post_a <- rw_cd(paste0("mean_", arm))
        cs_cd <- .within_change_stats(raw_data, idx_cd, n_a, pre_a, post_a, arm = arm)
        m_cd <- .change_off_msgs(cs_cd, pre_a, post_a, rw_cd(paste0("mean_change_", arm)), arm,
                                 se0 = sd_cd[[paste0("pre_", arm)]][idx_cd] / sqrt(n_a))
        for (h in which(!is.na(m_cd))) f_chg14[[w_cd[h]]] <- c(f_chg14[[w_cd[h]]], m_cd[h])
      }
    }
    # under the baseline or average-SD standardizer the pre/post means routes and the routes of the
    # change are two standardizations of one change (eG-03); under md the two give one mean
    # difference, unstandardized, and stay compared
    std_split14 <- eff_method %in% c("bonett", "morris_dav") & !(measure %in% c("md", "mdw"))
    # The mean-change routes of a row that also carries the t or F of the changes, called again with
    # one SD of the change pooled over the two groups, as the t or F pools it (yA-01 of the
    # verification of 2026-11-29, decided by the maintainer on 2026-12-01): the checks of one
    # estimand compare that version with the t or F, so the gap of the two standardizations is no
    # longer read, and an SD of one group entered wrong still is. With the standardizer and the
    # correlation the route read (raw_data), bonett and morris_dav given as cooper, as convert_df()
    # gives them to the mean-change routes
    pooled_chg14 <- NULL
    mc4 <- c("mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval")
    if (!isTRUE(pool_sd)) {
      w_pc <- which(!is.na(row_idx_map) & vapply(rows14, function(r) {
        !is.null(r) && any(r$routes %in% .change_pooled_routes()) && any(r$routes %in% mc4)
      }, logical(1)))
      if (length(w_pc)) {
        pc_i <- unlist(lapply(w_pc, function(i) rep(i, sum(rows14[[i]]$routes %in% mc4))))
        pc_rt <- unlist(lapply(w_pc, function(i) rows14[[i]]$routes[rows14[[i]]$routes %in% mc4]))
        std_pc <- ifelse(eff_method[pc_i] %in% c("bonett", "morris_dav"), "cooper", eff_method[pc_i])
        rr_pc <- .route_reread(pc_rt, raw_data, row_idx_map[pc_i],
                               override = list(pool_sd = TRUE, pre_post_to_smd = std_pc),
                               measure = measure, mixed = mixed_dispersion, exp = exp)
        pooled_chg14 <- vector("list", n)
        for (i in w_pc) {
          w <- which(pc_i == i)
          pooled_chg14[[i]] <- list(routes = pc_rt[w], v = rr_pc$value[w], se = rr_pc$se[w],
                                    lo = rr_pc$lo[w], up = rr_pc$up[w], d = rr_pc$d[w], d_se = rr_pc$d_se[w])
        }
      }
    }
    # The SE of the difference of the two baseline means and its Welch degrees of freedom (eB3): an
    # endpoint and a change route that both give a mean difference are compared on it. The baseline
    # SDs and the sizes they are read with (I-I1: an SE in every cell is read as SE x sqrt(n) with
    # the sizes of the SE route), the sizes of the row elsewhere
    mx_b14 <- .pre_post_mixed_dispersion(raw_data, arms = c("exp", "nexp"), all_rows = TRUE)
    nb_e14 <- mx_b14$n$exp[row_idx_map]; nb_n14 <- mx_b14$n$nexp[row_idx_map]
    nb_e14 <- ifelse(is.finite(nb_e14), nb_e14, suppressWarnings(as.numeric(n_exp_vec)))
    nb_n14 <- ifelse(is.finite(nb_n14), nb_n14, suppressWarnings(as.numeric(n_nexp_vec)))
    va14 <- mx_b14$sd$pre_exp[row_idx_map]^2 / nb_e14
    vb14 <- mx_b14$sd$pre_nexp[row_idx_map]^2 / nb_n14
    se_base14 <- sqrt(va14 + vb14)
    df_base14 <- (va14 + vb14)^2 / (va14^2 / (nb_e14 - 1) + vb14^2 / (nb_n14 - 1))
    e14_res <- .e14_rows(measure, exp, rows14, e_min_info, e_max_info,
                         pval_bnd = .rows_pval_bound(rows14, raw_data, row_idx_map),
                         se_base = se_base14, df_base = df_base14,
                         md_terms = .md_print_terms(rows14, raw_data, row_idx_map),
                         suppressWarnings(as.numeric(n_exp_vec)), suppressWarnings(as.numeric(n_nexp_vec)),
                         n_two_vec, opts, med_to_mean = med_to_mean, dz_row = dz_row, dz_scaled = dz_scaled,
                         user_print = user_print, r_imputed = r_def_row %in% TRUE,
                         r_free = measure %in% c("md", "mdw") | eff_method %in% "morris_dz",
                         pd_r_free = eff_method %in% "morris_dz" & pd_type_row %in% "change_score",
                         std_split = std_split14, pooled_chg = pooled_chg14, pool_sd = isTRUE(pool_sd),
                         cd_r_free = eff_method %in% "morris_dz" & cd_type_row %in% "change_score",
                         cd_raw = cd_type_row %in% "raw_score")
    # the r note and the median note of the pair E14 reads and of the pair of one plan
    on14 <- e14_res$on %in% TRUE
    pick14 <- function(v) ifelse(on14, v, NA_character_)
    # the pairs of one plan are read on rows of two plans and on rows of one plan split by the
    # checks (eD-09, eG-03)
    sp14 <- on14 | e14_res$split %in% TRUE
    pick_sp14 <- function(v) ifelse(sp14, v, NA_character_)
    rs14 <- function(a, b) {
      if (!any(sp14) && !any(is.finite(e14_res$mm$n) & e14_res$mm$n >= 2)) return(rep(FALSE, n))
      .r_est_dependent(a, b, measure, eff_method, pd_type_row,
                       dep_min = .r_route_dependent(a, raw_data, row_idx_map, measure, eff_method, pool_sd,
                                                    mixed = mixed_dispersion),
                       dep_max = .r_route_dependent(b, raw_data, row_idx_map, measure, eff_method, pool_sd,
                                                    mixed = mixed_dispersion))
    }
    # the minimum and the maximum of a row of one plan read without a value a route represents (cA-08)
    mm14 <- !sp14 & is.finite(e14_res$mm$n) & e14_res$mm$n >= 2
    pick_mm14 <- function(v) ifelse(mm14, v, NA_character_)
    # The r note of the pair E14 reports is read on its verdict (bD-06 of the verification of
    # 2026-11-27, A, decided by the maintainer on 2026-11-27): each end of the pair whose estimate reads
    # the correlation is called again at r - 0.3 and r + 0.3 (from 0 to 0.99, both groups), with the
    # standardizer it was compared under (cooper for a pre/post means route brought to the SD of the
    # scores under morris_dz, the row's otherwise), and the note is put only where the pair no longer
    # passes its threshold at one of them. Under cooper the d_rm of a pre/post means route hardly moves
    # with r, and carried the note on 167 of 167 pairs whose verdict moved on one; under morris_dz the
    # note had been taken off every pair brought to the SD of the scores (cD-05), whatever r did to its
    # verdict. Called on the rows whose pair is reported only. An end the route does not give back at
    # its own correlation (an object of an earlier version) keeps the note
    r_sens_pair14 <- rep(FALSE, n)
    fire14 <- on14 & is.finite(e14_res$z) & is.finite(e14_res$thr) & e14_res$z > e14_res$thr
    w_rs14 <- which(fire14 & (r_def_row %in% TRUE))
    if (length(w_rs14)) {
      r_sens_pair14[w_rs14] <- .e14_r_verdict_moves(e14_res, w_rs14, raw_data, row_idx_map[w_rs14], measure,
                                                    eff_method[w_rs14], pd_type_row[w_rs14], pool_sd,
                                                    mixed_dispersion)
    }
    e14_notes <- list(
      r_sens_pair = r_sens_pair14,
      med_pair = med_note_for(pick14(e14_res$mi), pick14(e14_res$ma)),
      r_sens_sp = rs14(pick_sp14(e14_res$sp$min_info), pick_sp14(e14_res$sp$max_info)),
      med_sp = med_note_for(pick_sp14(e14_res$sp$min_info), pick_sp14(e14_res$sp$max_info)),
      r_sens_mm = rs14(pick_mm14(e14_res$mm$min_info), pick_mm14(e14_res$mm$max_info)),
      med_mm = med_note_for(pick_mm14(e14_res$mm$min_info), pick_mm14(e14_res$mm$max_info)))
    # the same notes for the pairs of a value of no known plan with each route (Q-M1-7), by row,
    # one element per pair of e14_res$un, read slot by slot (the k-th pair of every row)
    k14 <- max(0L, lengths(e14_res$un))
    if (k14 > 0L) {
      slot14 <- function(k, what) vapply(e14_res$un, function(cl) {
        if (length(cl) >= k) as.character(cl[[k]][[what]]) else NA_character_
      }, "")
      rs_k <- mn_k <- vector("list", k14)
      for (k in seq_len(k14)) {
        a_k <- slot14(k, "user"); b_k <- slot14(k, "route")
        rs_k[[k]] <- rs14(a_k, b_k)
        mn_k[[k]] <- med_note_for(a_k, b_k)
      }
      e14_notes$un_rs <- lapply(seq_len(n), function(i) {
        vapply(seq_along(e14_res$un[[i]]), function(k) isTRUE(rs_k[[k]][i]), logical(1))
      })
      e14_notes$un_mn <- lapply(seq_len(n), function(i) {
        vapply(seq_along(e14_res$un[[i]]), function(k) as.character(mn_k[[k]][i]), "")
      })
    }
  }

  f_e <- .flag_internal_consistency(e_n, e_disp, e_overlap,
                                     # the two standardizations of one change (eG-03), read by E10
                                     std_split = eff_method %in% c("bonett", "morris_dav") &
                                       !(measure %in% c("md", "mdw")),
                                     e_diff, opts, measure,
                                     e_min_info, e_max_info,
                                     min_es = e_min_es, max_es = e_max_es,
                                     exp = exp, es = es,
                                     r_defaulted = r_def_row,
                                     dispersion_log = dispersion_log,
                                     sem_to_es = sem_to_es,
                                     min_se = e_min_se, max_se = e_max_se,
                                     prop_to_es = prop_to_es,
                                     change_r_free = eff_method %in% "morris_dz",
                                     # a within-group d or g reported by the study: free
                                     # of r only when it is of the change-score type and
                                     # the change-SD standardizer is requested
                                     paired_d_r_free = eff_method %in% "morris_dz" &
                                       (if ("paired_d_type" %in% colnames(raw_data)) {
                                         as.character(raw_data$paired_d_type[row_idx_map])
                                       } else rep(NA_character_, n)) %in% "change_score",
                                     # and a d or g of the changes of two groups (2026-12-01)
                                     change_d_r_free = eff_method %in% "morris_dz" &
                                       cd_type_row %in% "change_score",
                                     within_handled = within_handled,
                                     zero_cell = .b5_zero2x2,
                                     # the table a phi or chi-square route rebuilt (I-G1, eF-06)
                                     table_empty = if (is.null(table_empty_cell)) NULL else
                                       lapply(stats::setNames(nm = tec_routes), function(u) {
                                         if (u %in% names(table_empty_cell)) {
                                           table_empty_cell[[u]][row_idx_map] %in% TRUE
                                         } else rep(FALSE, n)
                                       }),
                                     or_table_known = is.finite(n_exp_vec) & is.finite(n_nexp_vec) &
                                       (is.finite(n_cases_vec) | is.finite(n_controls_vec)),
                                     prop_edge = prop_edge, med_note = med_note,
                                     prop_edge_same = prop_edge_same,
                                     r_note = r_note_txt,
                                     user_measure = user_measure_e10,
                                     welch_pooled = welch_pooled_e10,
                                     cov_r = cov_r_row,
                                     # the row's OR <-> RR conversion (per-row column,
                                     # filled with the argument by convert_df())
                                     ratio_conv = lapply(c(or_to_rr = "or_to_rr", rr_to_or = "rr_to_or"),
                                                         function(nm) {
                                       if (!is.null(raw_data) && nm %in% colnames(raw_data)) {
                                         tolower(trimws(as.character(raw_data[[nm]][row_idx_map])))
                                       } else rep(NA_character_, n)
                                     }),
                                     # the ratio the logistic-regression t carries, as
                                     # es_from_logreg_t() recorded it (nE-01; read on the
                                     # route since fF-01, the rule of the route on the columns
                                     # for an object of an earlier version)
                                     logreg_rr = if (!is.null(logreg_ratio_read)) {
                                       logreg_ratio_read[row_idx_map] %in% "rr"
                                     } else local({
                                       has10 <- function(nm) if (nm %in% colnames(raw_data)) {
                                         !is.na(suppressWarnings(as.numeric(raw_data[[nm]][row_idx_map])))
                                       } else rep(FALSE, n)
                                       (has10("rr") | has10("logrr")) & !(has10("or") | has10("logor"))
                                     }),
                                     # the two group sizes, for the chance difference of two
                                     # estimands (QH14 and QH16 of the broad audit of 59f8bb0),
                                     # read without the routes of each row (e14 NULL): those the
                                     # minimum or the maximum route read (I-J1, bF-04)
                                     n_arms = local({
                                       mm_sz <- function(arm) {
                                         a <- rrs(if (is.null(e_min_info)) rep(NA_character_, n) else e_min_info)[[arm]]
                                         b <- rrs(if (is.null(e_max_info)) rep(NA_character_, n) else e_max_info)[[arm]]
                                         ifelse(is.finite(a), a, b)
                                       }
                                       if (n > 0L) list(e = mm_sz("n_exp"), n = mm_sz("n_nexp")) else
                                         list(e = numeric(0), n = numeric(0))
                                     }),
                                     # the N of an adjusted SMD's variance (nE-07)
                                     n_two = n_two_vec,
                                     # the pairs of two estimands and of one plan of each row
                                     e14 = e14_res, e14_notes = e14_notes,
                                     # the d of each route, under r and z (mE-01)
                                     route_d = if (!is.null(route_d) && measure %in% c("r", "z")) {
                                       lapply(route_d, function(fr) {
                                         num <- function(v) if (is.null(v)) rep(NA_real_, n) else
                                           suppressWarnings(as.numeric(as.character(v)))[row_idx_map]
                                         list(d = num(fr$d), d_se = num(fr$d_se))
                                       })
                                     } else NULL,
                                     # the rows whose min or max estimate depends on r (hH-03)
                                     r_sens_est = .r_est_dependent(
                                       e_min_info, e_max_info, measure, eff_method,
                                       if ("paired_d_type" %in% colnames(raw_data)) {
                                         as.character(raw_data$paired_d_type[row_idx_map])
                                       } else rep(NA_character_, n),
                                       cd_type = cd_type_row,
                                       dep_min = .r_route_dependent(e_min_info, raw_data, row_idx_map,
                                                                    measure, eff_method, pool_sd,
                                                                    mixed = mixed_dispersion),
                                       dep_max = .r_route_dependent(e_max_info, raw_data, row_idx_map,
                                                                    measure, eff_method, pool_sd,
                                                                    mixed = mixed_dispersion)))
  # the entered change of a group that is not the difference of its pre/post means (cD-02), beside
  # the checks of one row
  for (i in which(lengths(f_chg14) > 0L)) f_e[[i]] <- c(f_e[[i]], f_chg14[[i]])
  # A value the user entered that a route represents (it gives back its point and its precision on the
  # type entered) is the row's estimate, and is read as that route by the checks between methods
  # (cA-03, cA-08). Its conversion to the measure analysed can still differ from the route's: an
  # interval of a mean difference gives the SD it implies as if the two groups had equal variances,
  # which unequal groups and SDs set apart from the pooled SD of the means. Where the estimate the row
  # ends with is that value and it is more than 10% from its twin's, an [INFO] names the two (bA-02 of
  # the verification of 2026-11-27, B, decided by the maintainer on 2026-11-27: 15% of correct rows of
  # this kind were more than 20% apart, with no message)
  if (!is.null(e14_res) && !is.null(info_used)) {
    lab_a2 <- if (isTRUE(exp) && identical(measure, "logor")) "or" else measure
    type_words <- c(md = "mean difference", d = "d", g = "g", r = "correlation", z = "Fisher's z",
                    logor = "log odds ratio", or = "odds ratio")
    sig_a2 <- function(v) format(signif(v, 4), trim = TRUE, scientific = FALSE)
    # the range of the estimate the user route gives over the rounding box of the printed value, its SE
    # and its bounds (each moved by half a unit of its printing: the pad of the value and its interval,
    # the SE at its own decimals, two at least); NULL where the route called again at the printed values
    # does not give the row's estimate back (aA-01)
    a2_box <- function(rt, i, pad) {
      sc <- sub("^user_input_", "", rt)
      f <- if (identical(sc, "crude")) es_from_user_crude else if (identical(sc, "adj")) es_from_user_adj else NULL
      ix <- row_idx_map[i]
      if (is.null(f) || is.na(ix)) return(NULL)
      args <- .reread_args(names(formals(f)), raw_data, ix)
      args[[paste0("user_es_target_measure_", sc)]] <- measure
      args$measure <- measure
      cols <- paste0(c("user_es_", "user_se_", "user_ci_lo_", "user_ci_up_"), sc)
      base <- vapply(cols, function(cl) {
        v <- if (!is.null(args[[cl]])) suppressWarnings(as.numeric(args[[cl]])) else NA_real_
        if (length(v) == 1L) v else NA_real_
      }, numeric(1))
      pads <- c(pad, 0.5 * 10^(-max(.printed_dec(base[2]), 2, na.rm = TRUE)), pad, pad)
      run <- function(v) {
        a <- args
        for (k in which(!is.na(base))) a[[cols[k]]] <- v[k]
        e <- .flags_route_call(f, a, measure)
        if (!is.data.frame(e) || nrow(e) != 1L) return(NA_real_)
        suppressWarnings(as.numeric(.extract_es(e, measure, exp = exp)$value))
      }
      center <- run(base)
      if (!is.finite(center) || abs(center - es[i]) > 1e-8 * max(1, abs(es[i]))) return(NULL)
      present <- which(!is.na(base))
      grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(present))))
      vals <- apply(grid, 1, function(sg) {
        v <- base
        v[present] <- base[present] + sg * pads[present]
        run(v)
      })
      vals <- vals[is.finite(vals)]
      if (!length(vals)) NULL else range(c(vals, center))
    }
    for (i in which(lengths(e14_res$rep) > 0L)) {
      rp <- e14_res$rep[[i]]
      u_rt <- as.character(info_used[i])
      if (is.na(u_rt) || !u_rt %in% names(rp) || is.null(rows14[[i]])) next
      j_rt <- unname(rp[[u_rt]])
      vj <- rows14[[i]]$v[match(j_rt, rows14[[i]]$routes)]
      if (!is.finite(es[i]) || !length(vj) || !is.finite(vj) || vj == 0 ||
          abs(es[i] - vj) <= 0.10 * abs(vj)) next
      # The gap must also exceed the rounding of the value as printed, carried to the measure
      # analysed: the conversion of a value is proportional (md to d or g) or monotone, so its
      # relative rounding, pad / |value| (half a unit of its last printed decimal, as the twin reads
      # it), carries over. A value entered as the measure analysed never has the note, since its twin
      # gives it back within that pad on that very column (the bench of the integration of
      # 2026-11-27: a g of -0.01 that means_sd gives back at -0.01176 was 15% apart by its rounding)
      pv_a2 <- user_print[[u_rt]]$value[i]; pad_a2 <- user_print[[u_rt]]$pad[i]
      # the box below moves the values as printed (the route reads their direction itself)
      pad_a2r <- if (is.null(user_print[[u_rt]]$pad_raw)) pad_a2 else user_print[[u_rt]]$pad_raw[i]
      # The rounding of the value and of its interval or SE is carried through the conversion itself:
      # the user route is called again, as convert_df() called it, at the corners of the box the printed
      # values leave, and the note is written only where the twin's value is outside what they give (lot
      # 2 of 2.0.2, aA-01 of the verification of 2026-11-28: the linear rule read an OR of 1.01 to 0.5%
      # where its log moves by 50%, and missed the rounding of an interval an md is read through). Where
      # the route does not give the row's estimate back at the printed values, the linear rule stays.
      box_a2 <- if (is.finite(pad_a2r)) a2_box(u_rt, i, pad_a2r) else NULL
      if (!is.null(box_a2)) {
        # the 10% of the note is counted from the nearest value the printing allows
        if (max(0, box_a2[1] - vj, vj - box_a2[2]) <= 0.10 * abs(vj) + 1e-9 * max(1, abs(vj))) next
      } else if (is.finite(pv_a2) && is.finite(pad_a2)) {
        if (pv_a2 == 0 ||
            abs(es[i] - vj) <= abs(es[i]) * pad_a2 / abs(pv_a2) + 1e-9 * max(1, abs(es[i]))) next
      }
      ty <- as.character(user_print[[u_rt]]$type[i])
      ty_w <- if (!is.na(ty) && ty %in% names(type_words)) type_words[[ty]] else "value"
      f_e[[i]] <- c(f_e[[i]], paste0(
        "[INFO] Entered value converted to ", lab_a2, " = ", sig_a2(es[i]), ", where ", j_rt, " gives ",
        sig_a2(vj), " for the same ", ty_w,
        if (identical(ty, "md")) paste0(": the ", lab_a2, " of an entered mean difference reads the SD ",
                                        "its interval implies, as if the two groups had equal variances") else
          paste0(": the two conversions to ", lab_a2, " read different inputs")))
    }
  }
  # a p-value the route of the row reads that is as often a bound as a value (fE-06)
  f_pbound <- if (is.null(info_used)) vector("list", n) else
    .flag_pval_bound(info_used, raw_data, row_idx_map, measure, eff_method, pool_sd)
  # the standard errors of an entered effect and of the route whose change-score d it is
  if (any(p_n %in% 2)) {
    f_p <- .flag_internal_consistency(
      p_n, rep(0, n), rep(NA_real_, n), rep(0, n), opts, measure, p_min_info, p_max_info,
      min_es = p_min_es, max_es = p_max_es, exp = exp, es = es, r_defaulted = r_def_row,
      sem_to_es = sem_to_es, min_se = p_min_se, max_se = p_max_se, prop_to_es = prop_to_es,
      change_r_free = eff_method %in% "morris_dz",
      paired_d_r_free = eff_method %in% "morris_dz" &
        (if ("paired_d_type" %in% colnames(raw_data)) {
          as.character(raw_data$paired_d_type[row_idx_map])
        } else rep(NA_character_, n)) %in% "change_score",
      change_d_r_free = eff_method %in% "morris_dz" & cd_type_row %in% "change_score",
      r_note = r_note_txt)
    for (i in which(p_n %in% 2)) {
      add <- f_p[[i]][grepl("^\\[DISCORDANT\\] Precision disagreement between estimates", f_p[[i]])]
      if (length(add) && !any(grepl("Precision disagreement between estimates", f_e[[i]], fixed = TRUE))) {
        f_e[[i]] <- c(add, f_e[[i]])
      }
    }
  }

  # M1: the pre-post correlation of a row of two groups from a statistic comparing its changes
  # (2.0.2, the music-therapy audit of 2026-12-03): E12's rules for two groups
  # (.flag_two_group_row_r()), under the measures the routes of the changes give, crude scope
  f_rowr2 <- vector("list", n)
  for (i in seq_len(n)) f_rowr2[[i]] <- character(0)
  if (measure %in% .change_t_measures() && !identical(suffix, "_adjusted") && !is.null(raw_data) && n > 0L) {
    rn2 <- function(nm) if (nm %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(as.character(raw_data[[nm]])))[row_idx_map]
    } else rep(NA_real_, n)
    crude2 <- if ("adjusted_input" %in% colnames(res)) !(res$adjusted_input %in% TRUE) else rep(TRUE, n)
    # the correlation the routes of the changes read: the df-weighted mean of the two groups' (the
    # default convert_df() filled in where none was entered)
    r_used2 <- .change_d_r_avg(rn2("n_exp"), rn2("n_nexp"), rn2("r_pre_post_exp"), rn2("r_pre_post_nexp"))
    entered2 <- if (!is.null(r_pre_post_entered) && all(c("exp", "nexp") %in% names(r_pre_post_entered))) {
      (r_pre_post_entered$exp[row_idx_map] %in% TRUE) & (r_pre_post_entered$nexp[row_idx_map] %in% TRUE)
    } else !(r_def_row %in% TRUE)
    # whether the estimate of the row reads a correlation (a value the user entered keeps the note,
    # as in E12; a row without an estimate has none)
    iu2 <- if (is.null(info_used)) rep(NA_character_, n) else as.character(info_used)
    reads2 <- rep(FALSE, n)
    on2 <- which(!is.na(iu2) & !grepl("^user_input", iu2))
    if (length(on2)) {
      reads2[on2] <- .r_route_dependent(iu2[on2], raw_data, row_idx_map[on2], measure, eff_method[on2], pool_sd,
                                        what = "any", mixed = mixed_dispersion)
    }
    reads2[grepl("^user_input", iu2)] <- NA
    # another route of the row that reads the correlation gives an estimate (a pre/post means route
    # or a route of the changes, the routes E14 compares the estimate with)
    other2 <- rep(FALSE, n)
    for (rt in c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post", .change_pooled_routes(),
                 "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval")) {
      fr <- route_es[[rt]]
      if (is.null(fr) || is.null(fr$value)) next
      v <- suppressWarnings(as.numeric(as.character(fr$value)))[row_idx_map]
      other2 <- other2 | is.finite(v)
    }
    f_rowr2 <- .flag_two_group_row_r(raw_data, row_idx_map, crude2, r_used2, entered2, reads2,
                                     info_used = iu2, other_reads = other2,
                                     r_row_range = if (is.null(opts$r_row_range)) c(0, 0.99) else opts$r_row_range)
  }

  # E4: Cross-row NNT type mixing (risk-based vs rate-based), scoped WITHIN group_key
  # (only rows that would actually be pooled together can be "mixed").
  f_nnt_mix <- vector("list", n)
  for (i in seq_len(n)) f_nnt_mix[[i]] <- character(0)
  if (isTRUE(opts$enable_cross_row) && measure %in% c("nnt","rd") && !is.null(info_used)) {
    rate_methods <- .rate_scale_methods()
    # The gate covers both measures; the WORDING has to follow the measure, or an rd
    # pool is told about a mix of "NNT types" it never asked for and never hears the
    # risk-difference / incidence-rate-difference distinction that is the real hazard.
    rd_pool <- identical(measure, "rd")
    head_lbl  <- if (rd_pool) "Mixed difference types" else "Mixed NNT types"
    rate_sing <- if (rd_pool) "an incidence rate difference (events per person-time)" else "a rate-based (person-time) NNT"
    risk_sing <- if (rd_pool) "a risk difference (a probability)" else "a risk-based NNT"
    rate_plur <- if (rd_pool) "incidence rate differences" else "rate-based (person-time) NNTs"
    risk_plur <- if (rd_pool) "risk differences" else "risk-based NNTs"
    multi_grp <- length(unique(group_key)) > 1L
    for (g in unique(group_key)) {
      gi <- which(group_key == g & !is.na(info_used) & nchar(info_used) > 0 & !is.na(es))
      # Whether the POOL mixes NNT types is decided on the routes that would
      # actually be selected; a non-selected cases_time route on one comparison
      # must not make every other comparison report "Mixed NNT types".
      gi_rep <- gi[cmp_rep[gi]]
      if (length(gi_rep) < 2) next
      vg <- info_used[gi_rep]
      if (any(vg %in% rate_methods) && any(!vg %in% rate_methods)) {
        gtxt <- .gtxt(g)
        for (i in gi) {
          is_rate <- info_used[i] %in% rate_methods
          this_type  <- if (is_rate) rate_sing else risk_sing
          other_type <- if (is_rate) risk_plur else rate_plur
          msuf <- .method_suffix(info_used[i])
          f_nnt_mix[[i]] <- paste0(
            "[DISCORDANT] ", head_lbl, ": this row is ", this_type, msuf,
            ", but other rows are ", other_type,
            " - these have different units and should not be pooled together", gtxt)
        }
      }
    }
  }

  # E6: Cross-row SMD standardizer mixing (change-SD vs raw-score-SD metric)
  #
  # [INFO] rather than [DISCORDANT], since DISCORDANT is reserved for a single row
  # whose several input sources disagree with one another. This is a cross-row
  # property of the pool, and every row may be individually correct.
  #
  # An SMD standardized by the change SD (morris_dz on pre/post or mean-change data)
  # is not on the same scale as an SMD standardized by a raw-score SD: under equal
  # pre/post SDs, sd_change = sd_raw * sqrt(2(1-r)), so the two differ by a factor
  # 1/sqrt(2(1-r)) and coincide only at r = 0.5. The Cochrane Handbook (v6, section
  # 10.5.2) advises against combining change-score SMDs with post-intervention SMDs,
  # "because the SDs used in the standardization reflect different things". The
  # package's own docs say the same of d_rm against d_z.
  #
  # Rows are classified by the standardizer their info_used and pre_post_to_smd
  # imply. Endpoint (means_sd and similar), baseline-SD (bonett) and raw-metric d_rm
  # rows all live on a raw-score SD, so they are pooled into one raw-score-SD class
  # and mixing them raises nothing; d_rm is precisely the transformation onto that
  # metric. Only morris_dz rows sit on the change-SD metric.
  f_std_mix <- vector("list", n)
  for (i in seq_len(n)) f_std_mix[[i]] <- character(0)
  smd_measures <- c("d", "g", "dw", "gw")
  # eff_method, the per-row effective standardizer, is computed above (E10 reads it too)
  if (isTRUE(opts$enable_cross_row) && measure %in% smd_measures &&
      !is.null(info_used) && any(eff_method == "morris_dz", na.rm = TRUE)) {
    # methods whose standardizer is the change SD when pre_post_to_smd is dz
    change_metric_methods <- c(
      "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
      "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
      "paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
      "means_sd_pre_post_single_group", "means_se_pre_post_single_group",
      "means_ci_pre_post_single_group",
      "mean_change_sd_single_group", "mean_change_se_single_group",
      "mean_change_ci_single_group", "mean_change_pval_single_group",
      "paired_t_single_group",
      # a within-group d or g reported by the study is returned on the requested
      # standardizer whatever the one it was computed with (converted with r if needed)
      "paired_d", "paired_g", "paired_d_single_group", "paired_g_single_group",
      # the t or F that compares the changes of the two groups (d_z under morris_dz), the
      # difference of their mean changes and a d or g of their changes, and the z, U and p-value
      # of a Mann-Whitney test of the changes, read as that t
      .change_pooled_routes(), .mann_whitney_change_routes()
    )
    # A row is on the change-SD metric iff it used a change-eligible method AND its
    # effective standardizer is morris_dz (a means_sd_pre_post row on bonett/d_rm is
    # on the raw-score metric, not the change-SD metric).
    row_is_change_all <- (info_used %in% change_metric_methods) & (eff_method == "morris_dz")
    valid_idx <- which(!is.na(info_used) & nchar(info_used) > 0 & !is.na(es))
    # Mixing is only meaningful among rows that would actually be pooled: decide it
    # WITHIN each group_key so a change-SD outcome and a raw-SD outcome in a
    # multivariate sheet are not cross-flagged.
    multi_grp <- length(unique(group_key)) > 1L
    for (g in unique(group_key[valid_idx])) {
      gsel <- valid_idx[group_key[valid_idx] == g]
      # Trigger on the routes that would actually be selected: under the route
      # view a single comparison legitimately offers both an endpoint and a
      # pre/post route, which is a within-comparison estimand difference (E1/E3),
      # not the cross-row standardizer mixing this check is about.
      ic <- row_is_change_all[gsel[cmp_rep[gsel]]]
      if (!(any(ic) && any(!ic))) next
      gtxt <- .gtxt(g)
      for (i in gsel) {
        row_is_change <- row_is_change_all[i]
        this_metric <- if (row_is_change) "the change-SD metric (d_z)" else "a raw-score-SD metric"
        other_metric <- if (row_is_change) "a raw-score-SD metric" else "the change-SD metric (d_z)"
        msuf <- .method_suffix(info_used[i])
        f_std_mix[[i]] <- paste0(
          "[INFO] Mixed SMD standardizers: this row is on ", this_metric, msuf,
          ", but other rows are on ", other_metric,
          " - these differ by a factor 1/sqrt(2(1-r)) and should not be pooled ",
          "(Cochrane Handbook 10.5.2). Use pre_post_to_smd = 'morris_drm' (or ",
          "'bonett') to put pre/post rows on the raw-score-SD metric of the ",
          "endpoint rows", gtxt)
      }
    }
  }

  # E7: paired t/F rows coexisting with pooled-standardizer rows
  #
  # A paired t (or F) statistic identifies each arm's mean_change / sd_change ratio
  # but not the two arms' SD ratio, so the pooled standardizing SD is not
  # recoverable: these routes have to standardize each arm by its own SD and
  # subtract. When the user has opted into a pooled standardizer (pool_sd = TRUE) for
  # the rows that can be pooled, the two constructions differ whenever a study's arm
  # SDs differ. Informational, because the paired-t rows are not wrong; they are
  # simply the best obtainable from the reported statistic. Silent under the default
  # (pool_sd = FALSE), where every row uses the per-arm construction.
  f_paired_t_mix <- vector("list", n)
  for (i in seq_len(n)) f_paired_t_mix[[i]] <- character(0)
  if (isTRUE(opts$enable_cross_row) && measure %in% smd_measures &&
      !is.null(info_used) && isTRUE(pool_sd)) {
    # the within-group d or g of each arm, reported by the study, is in the same case:
    # two within-group values do not give the ratio of the two arms' SDs either
    per_arm_only_methods <- c("paired_t", "paired_t_pval", "paired_f", "paired_f_pval",
                              "paired_d", "paired_g")
    pooled_capable_methods <- c(
      "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
      "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
      # a t or F that compares the changes of the two groups always pools one SD of the change, as
      # the difference of the mean changes, a d or g of the changes and the statistics of a
      # Mann-Whitney test of the changes read as that t
      .change_pooled_routes(), .mann_whitney_change_routes()
    )
    valid_idx <- which(!is.na(info_used) & nchar(info_used) > 0 & !is.na(es))
    # P25: under pool_sd = TRUE the per-arm fallback contradicts the user's explicit
    # pooling request even when no pooled-capable row coexists, so a pool made only
    # of paired t/F rows is disclosed too, with a message that fits each situation.
    # Scoped within group_key, so the coexistence is decided among rows that would
    # actually be pooled.
    multi_grp <- length(unique(group_key)) > 1L
    for (g in unique(group_key[valid_idx])) {
      gsel <- valid_idx[group_key[valid_idx] == g]
      # Coexistence decided on selected routes (see E4/E6 above).
      gsel_rep <- gsel[cmp_rep[gsel]]
      has_per_arm <- any(info_used[gsel_rep] %in% per_arm_only_methods)
      has_pooled  <- any(info_used[gsel_rep] %in% pooled_capable_methods)
      if (!has_per_arm) next
      gtxt <- .gtxt(g)
      for (i in gsel) {
        if (!info_used[i] %in% per_arm_only_methods) next
        msuf <- .method_suffix(info_used[i])
        stat_lbl <- if (info_used[i] %in% c("paired_d", "paired_g")) {
          "a within-group d or g of each arm"
        } else "a paired t/F statistic"
        f_paired_t_mix[[i]] <- if (has_pooled) {
          paste0(
            "[INFO] Per-arm standardizer: ", stat_lbl, " does not identify ",
            "the two arms' SD ratio", msuf, ", so this row standardizes each arm by ",
            "its own SD, while other rows in this pool use an SD pooled across arms ",
            "(you set pool_sd = TRUE). The two constructions coincide only when a ",
            "study's arm SDs are equal", gtxt)
        } else {
          paste0(
            "[INFO] Per-arm standardizer: ", stat_lbl, " does not identify ",
            "the two arms' SD ratio", msuf, ", so this row standardizes each arm by ",
            "its own SD although you set pool_sd = TRUE. The pooled construction ",
            "is not recoverable from ", stat_lbl, gtxt)
        }
      }
    }
  }

  # E15: a t or F comparing the changes of the two groups under pool_sd = FALSE (option (a),
  # decided by the maintainer on 2026-11-24)
  #
  # The mirror of E7. A Student's t of the changes, the F of the group by time interaction and
  # their p-values carry one SD of the change, pooled over the two groups: the SD of each group
  # is not recoverable from them, so their routes (.change_t_routes()) divide the difference by
  # the pooled SD whatever pool_sd says. Under the default (pool_sd = FALSE) the other pre/post
  # rows standardize each group by its own SD, and the two constructions differ whenever a
  # study's group SDs differ. Informational: the row is the best obtainable from the statistic.
  # Silent under pool_sd = TRUE, where every row that can be pooled is. Written on the rows the
  # route of which is one of the four, the coexistence decided on the selected routes, within
  # each group of flag_group, as E7.
  f_change_t_pool <- vector("list", n)
  for (i in seq_len(n)) f_change_t_pool[[i]] <- character(0)
  if (isTRUE(opts$enable_cross_row) && measure %in% c("d", "g") &&
      !is.null(info_used) && !isTRUE(pool_sd)) {
    pooled_only_methods <- c(.change_pooled_routes(), .mann_whitney_change_routes())
    # the routes that standardize each group by its own SD under pool_sd = FALSE
    per_arm_methods <- c(
      "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
      "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
      "paired_t", "paired_t_pval", "paired_f", "paired_f_pval", "paired_d", "paired_g"
    )
    valid_idx <- which(!is.na(info_used) & nchar(info_used) > 0 & !is.na(es))
    for (g in unique(group_key[valid_idx])) {
      gsel <- valid_idx[group_key[valid_idx] == g]
      # coexistence decided on the selected routes (see E4 / E6 / E7 above)
      gsel_rep <- gsel[cmp_rep[gsel]]
      if (!any(info_used[gsel_rep] %in% pooled_only_methods)) next
      has_per_arm <- any(info_used[gsel_rep] %in% per_arm_methods)
      gtxt <- .gtxt(g)
      for (i in gsel) {
        if (!info_used[i] %in% pooled_only_methods) next
        msuf <- .method_suffix(info_used[i])
        # (the statistics of a Mann-Whitney test of the changes, the difference of the mean changes
        # and a d or g of the changes are read as the t of the changes they give)
        what <- if (info_used[i] %in% .mann_whitney_change_routes()) {
          "a Mann-Whitney test comparing the two groups' changes"
        } else if (info_used[i] %in% .md_change_routes()) {
          "a mean difference of the changes with its standard error"
        } else if (info_used[i] %in% .change_d_routes()) {
          "a d or g comparing the two groups' changes"
        } else "a t or F comparing the two groups' changes"
        f_change_t_pool[[i]] <- if (has_per_arm) {
          paste0(
            "[INFO] Pooled standardizer: ", what, " does not ",
            "identify the SD of each group", msuf, ", so this row divides the difference by ",
            "one SD pooled across the groups, while other rows in this pool standardize each ",
            "group by its own SD (pool_sd = FALSE). The two constructions coincide only when a ",
            "study's group SDs are equal", gtxt)
        } else {
          paste0(
            "[INFO] Pooled standardizer: ", what, " does not ",
            "identify the SD of each group", msuf, ", so this row divides the difference by ",
            "one SD pooled across the groups although pool_sd = FALSE. The two constructions ",
            "coincide only when a study's group SDs are equal", gtxt)
        }
      }
    }
  }

  # E16: an effect size from a rank test (decision 6 a of the maintainer, 2026-11-25). The d of the
  # ranks equals the d of the scores only under normal scores: it is larger when the scores are
  # skewed or heavy-tailed, smaller for a large effect when the groups differ much in size, and
  # slightly smaller when many scores are tied and the z was not corrected for them
  # (audit/2026-11-25-mann-whitney/mesure_01_simulation.txt). The figures stay in that folder, the
  # message says it in words. On every row whose route is one of .mann_whitney_routes(), under the
  # measures they give.
  f_rank <- vector("list", n)
  for (i in seq_len(n)) f_rank[[i]] <- character(0)
  if (!is.null(info_used) && measure %in% .mann_whitney_measures()) {
    for (i in which(as.character(info_used) %in% .mann_whitney_routes() & !is.na(es))) {
      f_rank[[i]] <- paste0(
        "[INFO] Effect size from a rank test", .method_suffix(info_used[i]), ": the conversion ",
        "assumes normal scores, so it overstates the effect when the scores are skewed or ",
        "heavy-tailed, and understates a large effect when the groups differ much in size or ",
        "when many scores are tied")
    }
  }

  # E13: the two standardizations of a two-group pre/post SMD disagree (see
  # .flag_pool_sd_divergence()). Under the default pool_sd = FALSE only, in the crude
  # scope, on comparison representatives; read whatever route the row selected (on the
  # bench the printed value is selected and the per-arm route sits beside it).
  f_pool_div <- vector("list", n)
  for (i in seq_len(n)) f_pool_div[[i]] <- character(0)
  if (measure %in% c("d", "g") && !isTRUE(pool_sd) && !identical(suffix, "_adjusted") &&
      is.finite(opts$pool_sd_diff_max)) {
    pd <- .flag_pool_sd_divergence(raw_data, row_idx_map, measure, eff_method,
                                   r_pre_post_value, opts$pool_sd_diff_max, mixed = mixed_dispersion)
    # under format_adjusted = "long" (suffix "") the crude rows only, as flags_crude in
    # the wide layout (audit 2026-11-06, nE-02)
    pd_crude <- if ("adjusted_input" %in% colnames(res)) !(res$adjusted_input %in% TRUE) else rep(TRUE, n)
    for (i in which(cmp_rep & pd_crude)) f_pool_div[[i]] <- pd[[i]]
  }

  # E8: Cross-row z-transform mixing (Fisher's z vs a variance-stabilising z)
  #
  # [INFO] rather than [DISCORDANT], and scoped within group_key, on the same
  # reasoning as E6 above: every row may be individually correct, and this is a
  # property of the pool. E6 is the direct precedent and this check mirrors it.
  #
  # measure = "z" is supposed to hold one quantity so the column can be pooled. It did
  # not before the second audit of 2026-11-02: the SMD family under smd_to_cor =
  # "viechtbauer", the default, reported a variance-stabilising transform. Since C-10
  # every route writes Fisher's z of its own r, so this check finds no mix on the
  # routes of the package and stays as a guard (a route writing another z would be
  # named). The per-row classification asked for in C-15 has no object while that holds.
  #
  # This is not the estimand difference between viechtbauer (biserial) and
  # lipsey_cooper (point-biserial), which is a documented choice about which
  # correlation to estimate. It is about the column not being atanh() of the r column
  # on every route.
  #
  # Rows are classified from `z_transform`, built in convert_df() by asking each route
  # whether its own z equals atanh() of its own r, rather than from a hardcoded list
  # of route names.
  f_ztrans_mix <- vector("list", n)
  for (i in seq_len(n)) f_ztrans_mix[[i]] <- character(0)
  if (isTRUE(opts$enable_cross_row) && measure == "z" &&
      !is.null(info_used) && !is.null(z_transform) && length(z_transform)) {
    row_trans <- unname(z_transform[as.character(info_used)])
    valid_idx <- which(!is.na(info_used) & nchar(info_used) > 0 & !is.na(es) &
                         !is.na(row_trans))
    multi_grp <- length(unique(group_key)) > 1L
    for (g in unique(group_key[valid_idx])) {
      gsel <- valid_idx[group_key[valid_idx] == g]
      # Decided on the routes that would actually be SELECTED, as E4/E6/E7 do: under
      # the route view one comparison legitimately offers several routes, which is a
      # within-comparison difference (E1/E3), not cross-row mixing.
      tr <- row_trans[gsel[cmp_rep[gsel]]]
      if (length(unique(tr[!is.na(tr)])) < 2L) next
      gtxt <- .gtxt(g)
      for (i in gsel) {
        this_t <- row_trans[i]
        if (is.na(this_t)) next
        this_lab <- switch(this_t,
                           fisher = "Fisher's z, atanh(r)",
                           vst = "a variance-stabilising transform, not atanh(r)",
                           "an inconsistent transform")
        other_lab <- if (identical(this_t, "fisher"))
          "a variance-stabilising transform" else "Fisher's z"
        msuf <- .method_suffix(info_used[i])
        f_ztrans_mix[[i]] <- paste0(
          "[INFO] Mixed z transforms: this row is on ", this_lab, msuf,
          ", but other rows are on ", other_lab,
          " - these are different functions of the correlation and should not be ",
          "pooled: put every row on Fisher's z of its correlation", gtxt)
      }
    }
  }

  # C11 and E9: the basis of a standard error of measurement (measure = "sem").
  #
  # Two SEMs of one instrument need not measure the same error. A test-retest (or
  # inter-rater) SEM is estimated across occasions; SD x sqrt(1 - alpha or omega) uses
  # one occasion with the items as the replications. The first counts transient
  # (day-to-day) error and treats stable item-specific variance as true score; the
  # second does the opposite (Schmidt, Le & Ilies 2003), so neither bounds the other:
  # on the COLIVE RCADS sheet, in the four studies reporting both (the alpha on the full
  # sample, the ICC on its retest subsample), SEM(alpha)/SEM(ICC) ran from 0.48 to 1.68
  # over 27 subscale and total scores (median 0.97): above 1 on about half of the
  # subscales and below 1 on all four long total scores (audit 2026-09-27, which
  # corrected an earlier 1.08 computed with average-measures ICCs read as single
  # measures). Every version of the
  # COSMIN Risk of Bias checklist rates the second
  # "inadequate" as a measurement-error estimate, and it is also by far the easiest to
  # obtain: an RG extraction sheet usually holds an alpha and an SD for every study and
  # a retest for few.
  #
  # The basis is read off the route that was SELECTED (info_used), not re-derived from
  # the input columns, so a user hierarchy is honoured: sd_diff and sd_icc are
  # test-retest, sd_alpha and sd_omega internal consistency, and a reported SEM or SDC
  # takes the row's sem_basis. "unspecified" is not a level (V39's rule): most papers
  # do not say how their SEM was obtained, and counting blanks would fire on a guess.
  #
  # C11 notes every internal-consistency row, E9 flags a pool holding both bases (the
  # E4/E6/E8 pattern: decided on the comparison representatives, scoped by group_key,
  # gated by enable_cross_row). Both [INFO]: each SEM is correct for its design, and
  # what is questionable is pooling them.
  f_sem_ic <- vector("list", n)
  for (i in seq_len(n)) f_sem_ic[[i]] <- character(0)
  f_sem_mix <- vector("list", n)
  for (i in seq_len(n)) f_sem_mix[[i]] <- character(0)
  if (identical(measure, "sem") && !is.null(info_used)) {
    basis_col <- if (!is.null(raw_data) && "sem_basis" %in% colnames(raw_data)) {
      .normalise_sem_basis(raw_data$sem_basis[row_idx_map], warn = FALSE)
    } else rep("unspecified", n)
    sem_basis_row <- ifelse(info_used %in% c("sd_diff", "sd_icc"), "test_retest",
                     ifelse(info_used %in% c("sd_alpha", "sd_omega"), "internal_consistency",
                     ifelse(info_used %in% c("sem", "sdc"), basis_col, NA_character_)))
    for (i in which(!is.na(es) & sem_basis_row %in% "internal_consistency")) {
      how <- if (info_used[i] %in% c("sd_alpha", "sd_omega")) {
        paste0("this SEM is SD x sqrt(1 - ", sub("^sd_", "", info_used[i]), ")")
      } else {
        "this SEM is recorded as sem_basis = 'internal_consistency'"
      }
      f_sem_ic[[i]] <- paste0(
        "[INFO] Internal-consistency SEM: ", how, ", i.e. one occasion with the items ",
        "as the replications. It counts item-specific variance as error and leaves out ",
        "day-to-day (transient) error, so it is not the test-retest SEM and can sit ",
        "above it (short subscales) or below it (long scales). The COSMIN Risk of Bias ",
        "checklist rates it inadequate as a measurement-error estimate. Report it apart ",
        "from test-retest SEMs", .method_suffix(info_used[i]))
    }
    if (isTRUE(opts$enable_cross_row)) {
      known <- which(!is.na(es) & sem_basis_row %in% c("test_retest", "internal_consistency"))
      multi_grp <- length(unique(group_key)) > 1L
      lab <- c(test_retest = "test-retest", internal_consistency = "internal-consistency")
      for (g in unique(group_key[known])) {
        gsel <- known[group_key[known] == g]
        present <- unique(sem_basis_row[gsel[cmp_rep[gsel]]])
        if (length(present) < 2L) next
        gtxt <- .gtxt(g)
        for (i in gsel) {
          other <- setdiff(present, sem_basis_row[i])
          f_sem_mix[[i]] <- paste0(
            "[INFO] Pool mixes SEM bases: this row is ",
            if (identical(sem_basis_row[i], "internal_consistency")) "an " else "a ",
            lab[[sem_basis_row[i]]],
            " SEM", .method_suffix(info_used[i]), ", but the pool also holds ",
            lab[[other[1]]], " SEMs - the two designs count different sources of error ",
            "(item-specific against day-to-day), so they are different estimands and ",
            "pooling them blends the two. Split by basis, or enter it as a moderator and ",
            "report the contrast", gtxt)
        }
      }
    }
  }

  # E9b: a pool mixing internal-consistency SEMs from alpha and from omega (lot 3, A5;
  # audit 2026-09-27, C-8). E9 compares bases, and both are "internal_consistency", so a
  # pool holding SD x sqrt(1 - alpha) beside SD x sqrt(1 - omega) was silent -- nine RCADS
  # pools do. omega_total >= alpha (equality only under tau-equivalence), so on the same
  # scores the omega-based SEM is at most the alpha-based one: two estimands, the
  # SEM-scale echo of V38/V54. Read off the SELECTED route like E9, decided on the
  # comparison representatives, scoped by group_key, gated by enable_cross_row. [INFO].
  f_sem_src <- vector("list", n)
  for (i in seq_len(n)) f_sem_src[[i]] <- character(0)
  if (identical(measure, "sem") && !is.null(info_used) && isTRUE(opts$enable_cross_row)) {
    src_known <- which(!is.na(es) & info_used %in% c("sd_alpha", "sd_omega"))
    multi_grp <- length(unique(group_key)) > 1L
    for (g in unique(group_key[src_known])) {
      gsel <- src_known[group_key[src_known] == g]
      present <- unique(info_used[gsel[cmp_rep[gsel]]])
      if (length(present) < 2L) next
      gtxt <- .gtxt(g)
      for (i in gsel) {
        this <- sub("^sd_", "", info_used[i])
        other <- setdiff(c("alpha", "omega"), this)
        f_sem_src[[i]] <- paste0(
          "[INFO] Pool mixes the coefficients behind internal-consistency SEMs: this row is ",
          "SD x sqrt(1 - ", this, ")", .method_suffix(info_used[i]), ", but the pool also ",
          "holds SD x sqrt(1 - ", other, ") - omega_total is at least alpha (equal only ",
          "under tau-equivalence), so on the same scores the omega-based SEM is at most the ",
          "alpha-based one and the two are different estimands. Split by coefficient, or ",
          "enter it as a moderator and report the contrast", gtxt)
      }
    }
  }

  # C12: an SEM computed from an absolute-agreement ICC (audit 2026-09-27, C-2), the
  # SEM counterpart of V31. SD x sqrt(1 - ICC_agreement) counts the occasion (rater)
  # variance as error, but the df-based standard error behind it leaves out the
  # sampling of that variance, which rests on k - 1 degrees of freedom. Simulated with
  # two occasions (audit script 31, 2000 replications per cell), at 5% occasion variance
  # the reported SE was 0.55 of the Monte Carlo SD at n = 100 and 0.20 at n = 1000
  # (coverage 0.67 and 0.19), and with a fixed shift between occasions SD x sqrt(1 - ICC)
  # sat 1 to 5% below the agreement SEM at 2 to 10% occasion variance; the consistency
  # SEM was calibrated in every cell. Read off the SELECTED route like C11, and the type
  # from the row (blank = agreement, the package default). [INFO]: the number is the
  # study's, and its precision is what needs the caveat.
  #
  # With the mean retest difference (lot 3, A7; audit script 62) the route computes
  # sqrt(SD^2 + d^2/2) x sqrt(1 - ICC_A), which IS the agreement SEM (the variance-component
  # one exactly, up to an O(1/n) term): for a fixed shift between occasions it lands within
  # 1% of the agreement SEM where the uncorrected form sat 1 to 5% below, and for random
  # occasions it shares the variance-component estimate's own small-sample bias (-7% at
  # 10% occasion variance, against -12% uncorrected). What d cannot supply is the
  # sampling of the occasion variance when the occasions are a random facet: the
  # df-based SE stays anti-conservative (5% occasion variance: coverage 0.65 at n = 100
  # and 0.17 at n = 1000, against 0.68 and 0.18 without it). The note says which of the
  # two cases the row is in.
  f_sem_agree <- vector("list", n)
  for (i in seq_len(n)) f_sem_agree[[i]] <- character(0)
  if (identical(measure, "sem") && !is.null(info_used)) {
    it_col <- if (!is.null(raw_data) && "icc_type" %in% colnames(raw_data)) {
      raw_data$icc_type[row_idx_map]
    } else rep(NA_character_, n)
    agree_row <- .icc_is_agreement(.normalise_icc_type(it_col, warn = FALSE))
    d_col <- if (!is.null(raw_data) && "retest_mean_diff" %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(raw_data$retest_mean_diff[row_idx_map]))
    } else rep(NA_real_, n)
    k_col <- if (!is.null(raw_data) && "n_measurements" %in% colnames(raw_data)) {
      suppressWarnings(as.numeric(raw_data$n_measurements[row_idx_map]))
    } else rep(NA_real_, n)
    with_d <- is.finite(d_col) & (is.na(k_col) | k_col == 2)
    for (i in which(!is.na(es) & info_used %in% "sd_icc" & agree_row)) {
      f_sem_agree[[i]] <- if (with_d[i]) paste0(
        "[INFO] SEM from an absolute-agreement ICC, with the mean retest difference: ",
        "sqrt(SD^2 + d^2/2) x sqrt(1 - ICC) targets the agreement SEM, ",
        "but its df-based standard error still leaves out the sampling of the ",
        "occasion (rater) variance, which rests on k - 1 degrees of freedom (1 with two ",
        "occasions): when the occasions are a random facet it is anti-conservative and ",
        "worsens with n. A consistency ICC, or the SD of the test-retest differences ('sd_diff'), ",
        "does not have this problem", .method_suffix(info_used[i])) else paste0(
        "[INFO] SEM from an absolute-agreement ICC: SD x sqrt(1 - ICC) sits below the ",
        "agreement SEM when scores shift between occasions, and its df-based standard ",
        "error leaves out the sampling of the occasion (rater) variance, which rests on ",
        "k - 1 degrees of freedom (1 with two occasions): anti-conservative when the ",
        "occasions are a random facet, and worse as n grows. The mean retest difference, ",
        "'retest_mean_diff', corrects the first (de Vet et al. 2006), a consistency ICC or ",
        "the SD of the test-retest differences ('sd_diff') avoids both",
        .method_suffix(info_used[i]))
    }
  }

  # E5: min and max ES on opposite sides of the null (0, or 1 when exp = TRUE)
  # suppressed with E1-E3 when all rows show min ~ -max
  f_direction <- vector("list", n)
  for (i in seq_len(n)) f_direction[[i]] <- character(0)
  signed_measures <- c("d", "g", "dw", "gw", "md", "mdw", "r", "z", "rp", "zp",
                       "logor", "logrr", "logirr", "loghr")
  log_measures_e5 <- c("logor", "logrr", "logirr", "loghr")
  on_exp_scale_e5 <- isTRUE(exp) && measure %in% log_measures_e5
  null_ref <- if (on_exp_scale_e5) 1 else 0
  all_reversed <- isTRUE(opts$ignore_sign_reversal) &&
    .rows_all_reversed(n_estimations, min_es_vec, max_es_vec, on_exp_scale_e5)
  # near-null guard: both sides must sit >= direction_disagreement_min from the null
  dd_min <- if (!is.null(opts$direction_disagreement_min)) {
    opts$direction_disagreement_min
  } else {
    0.1
  }
  null_dist <- function(v) {
    if (on_exp_scale_e5) {
      if (v <= 0) Inf else abs(log(v))
    } else {
      abs(v)
    }
  }
  # Under md and mdw the guard is read in standard deviations, as under d (maintainer, QH13 of
  # the broad audit of 59f8bb0, hH-02): 0.1 raw unit made the verdict of a correct row depend on
  # the unit of the score (+1 / -1 cm flagged, +0.01 / -0.01 m not). Each estimate is divided by
  # the SD its own standard error implies, .md_sd_from_se(); without group sizes the raw reading
  # stays.
  sd_units_e5 <- measure %in% c("md", "mdw")
  # under md the SD of each estimate is the one its route gives under the default standardizers,
  # pooled over the groups, as in the magnitude check (fD-03 of the verification of 2026-11-22,
  # eG-02 of that of 2026-11-23)
  # An estimate without a d is read in the SD its SE implies with the group sizes its own route read
  # (I-J1, rrs(); lot 1 of 2.0.2, aF-05 of the verification of 2026-11-28: an adjusted md without
  # cov_outcome_r beside n_sample alone was read on the halves of n_sample, 0.063 SD for 0.144)
  e5_sz <- if (sd_units_e5 && n > 0L) {
    list(min = rrs(if (is.null(min_info_vec)) rep(NA_character_, n) else min_info_vec),
         max = rrs(if (is.null(max_info_vec)) rep(NA_character_, n) else max_info_vec))
  } else NULL
  e5_dist <- function(v, se, i, rt = NA_character_, end = "min", sz = NULL) {
    if (!sd_units_e5) return(null_dist(v))
    d_rt <- if (identical(measure, "md")) md_d_at(as.character(rt), i) else NA_real_
    ne5 <- if (is.null(sz)) e5_sz[[end]]$n_exp[i] else sz[1]
    nn5 <- if (is.null(sz)) e5_sz[[end]]$n_nexp[i] else sz[2]
    s <- if (is.finite(d_rt) && d_rt != 0 && is.finite(v)) abs(v / d_rt) else
      .md_sd_from_se(se, ne5, nn5, n_total[i], within = identical(measure, "mdw"))
    if (is.finite(s) && s > 0) abs(v) / s else null_dist(v)
  }
  if (!all_reversed && measure %in% signed_measures) {
    min_es_col <- paste0("min_es_value", suffix)
    max_es_col <- paste0("max_es_value", suffix)
    # the r-sensitivity note where one of the two estimates depends on r (hH-03)
    r_sens_e5 <- .r_est_dependent(
      min_info_vec, max_info_vec, measure, eff_method,
      if ("paired_d_type" %in% colnames(raw_data)) {
        as.character(raw_data$paired_d_type[row_idx_map])
      } else rep(NA_character_, n),
      cd_type = cd_type_row,
      dep_min = .r_route_dependent(min_info_vec, raw_data, row_idx_map, measure, eff_method, pool_sd,
                                   mixed = mixed_dispersion),
      dep_max = .r_route_dependent(max_info_vec, raw_data, row_idx_map, measure, eff_method, pool_sd,
                                   mixed = mixed_dispersion))
    # Two median routes of one row read the same medians with the same direction flag: an exchange
    # of the groups reverses both, and their opposite signs come from the skewness and the two
    # estimators (the mean of the quartiles against that of the range). E5 does not oppose them,
    # as E1, E2b, E3 and E2 do not, a value the user entered read as the route that gives it back
    # (cH-02 of the verification of 2026-11-26, yes under every measure, decided by the maintainer
    # on 2026-11-27: 6.3% of correct rows of skewed five-number summaries under g, and ranges
    # exchanged between the groups seen at about the same rate)
    med_e5 <- function(i, a_rt = NA_character_, b_rt = NA_character_) {
      tw5 <- if (is.null(e14_res$twin) || length(e14_res$twin) < i) NULL else e14_res$twin[[i]]
      rt5 <- function(rt) {
        rt <- as.character(rt)
        if (is.na(rt)) return(NA_character_)
        if (!is.null(tw5) && rt %in% names(tw5)) unname(tw5[[rt]]) else rt
      }
      a <- rt5(a_rt)
      b <- rt5(b_rt)
      !is.na(a) && !is.na(b) && grepl("^med_", a) && grepl("^med_", b)
    }
    # E5 does not oppose a pair the checks of one estimand set aside (yA-01, yF-01), and reads a pair
    # of an endpoint and a change route as E14 reads it, beyond what chance gives between the two
    # estimands (yF-03 of the verification of 2026-11-29, decided by the maintainer on 2026-12-01:
    # endpoint means beside the t of the changes, "check group labeling" on 2.3% to 8.7% of correct
    # rows whose two intervals overlapped). The gap is read on E14's chance SD, at estimand_gap_z_small
    # at any size (thr5 of .e14_rows(), a pair with a median route at estimand_gap_z; decided by the
    # maintainer on 2026-12-01, sign errors first). Under the change-SD standardizer, a change route E14 cannot
    # bring to the SD of the scores (its correlation unknown) is read as it stands: the sign does not
    # depend on the scale (exchanged endpoint means beside a t of the changes were seen on 72% of rows
    # before, 0% if such a pair was not read). A pair E14 does not read otherwise is not read
    e5_reads <- function(i, a_rt, b_rt) {
      if (is.null(e14_res) || is.na(a_rt) || is.na(b_rt)) return(TRUE)
      key <- paste(sort(c(as.character(a_rt), as.character(b_rt))), collapse = "\r")
      hx <- if (is.null(e14_res$hx) || length(e14_res$hx) < i) NULL else e14_res$hx[[i]]
      if (key %in% hx) return(FALSE)
      cz <- if (is.null(e14_res$cz) || length(e14_res$cz) < i) NULL else e14_res$cz[[i]]
      if (is.null(cz)) return(TRUE)
      k <- match(key, cz$key)
      if (is.na(k)) return(TRUE)
      thr5 <- if (is.null(cz$thr5)) cz$thr[k] else cz$thr5[k]
      is.finite(cz$z[k]) && is.finite(thr5) && cz$z[k] > thr5
    }
    # The t or F of the changes against a mean change standardized group by group is not opposed
    # (yA-01: unequal SDs can reverse the sign of that difference on correct data). The version of that
    # mean change at one SD pooled over the two groups keeps the sign of the difference of the mean
    # changes and is read in its place, so a reverse flag set on one of the two and not on the other is
    # still named (lot 2 of 2.0.2, found by the suites: the t of the changes beside reversed mean changes
    # was seen only as a zero overlap). Returns the end to replace, or NULL
    pooled_e5 <- if (exists("pooled_chg14", inherits = FALSE)) pooled_chg14 else NULL
    e5_pooled <- function(i, a_rt, b_rt) {
      if (is.null(e14_res) || is.null(pooled_e5) || length(pooled_e5) < i || is.null(pooled_e5[[i]]) ||
          is.na(a_rt) || is.na(b_rt)) return(NULL)
      key <- paste(sort(c(as.character(a_rt), as.character(b_rt))), collapse = "\r")
      hx <- if (is.null(e14_res$hx) || length(e14_res$hx) < i) NULL else e14_res$hx[[i]]
      if (!key %in% hx) return(NULL)
      pc <- pooled_e5[[i]]
      for (end in c("min", "max")) {
        k <- match(as.character(if (end == "min") a_rt else b_rt), pc$routes)
        if (!is.na(k) && is.finite(pc$v[k])) return(list(end = end, v = pc$v[k], se = pc$se[k]))
      }
      NULL
    }
    # the routes of each row with their values (E14's rows, where they were built): the ends of a row
    # whose rank test is not significant are read among them (yF-02)
    rows14_e5 <- if (exists("rows14", inherits = FALSE)) rows14 else NULL
    # A route of a rank test is opposed to another route only where its test is significant at 5%,
    # read on the |z| the route read (.mann_whitney_significant(), decision 6 c of the maintainer,
    # 2026-11-25): below it the sign of the ranks and that of the means disagree by chance. Without
    # the record (a direct call) such a pair is not read.
    rank_e5 <- function(i) {
      for (rt in c(if (is.null(min_info_vec)) NA_character_ else as.character(min_info_vec[i]),
                   if (is.null(max_info_vec)) NA_character_ else as.character(max_info_vec[i]))) {
        if (is.na(rt) || !rt %in% .mann_whitney_routes()) next
        z <- if (is.null(mann_whitney_z) || !rt %in% names(mann_whitney_z) || is.na(row_idx_map[i])) {
          NA_real_
        } else mann_whitney_z[[rt]][row_idx_map[i]]
        if (!.mann_whitney_significant(z)) return(TRUE)
      }
      FALSE
    }
    if (min_es_col %in% colnames(res) && max_es_col %in% colnames(res)) {
      min_es <- suppressWarnings(as.numeric(as.character(res[[min_es_col]])))
      max_es <- suppressWarnings(as.numeric(as.character(res[[max_es_col]])))
      for (i in seq_len(n)) {
        mn_v <- min_es[i]; mx_v <- max_es[i]
        mn_rt <- if (is.null(min_info_vec)) NA_character_ else as.character(min_info_vec[i])
        mx_rt <- if (is.null(max_info_vec)) NA_character_ else as.character(max_info_vec[i])
        mn_se <- if (is.null(min_se_vec)) NA_real_ else min_se_vec[i]
        mx_se <- if (is.null(max_se_vec)) NA_real_ else max_se_vec[i]
        sz_mn <- sz_mx <- NULL
        if (rank_e5(i)) {
          # A rank test that is not significant at one end leaves the ends of the row, which are read
          # among the other routes, as E1 to E3 read them (mm_moved): it no longer silences the whole row
          # (lot 2 of 2.0.2, yF-02 of the verification of 2026-11-29: 41 of 3000 exchanged means were
          # no longer seen once the study's z was entered). Without the routes of the row, as before.
          rr5 <- if (!is.null(rows14_e5) && length(rows14_e5) >= i) rows14_e5[[i]] else NULL
          if (is.null(rr5)) next
          sig5 <- vapply(rr5$routes, function(rt) {
            if (!rt %in% .mann_whitney_routes()) return(TRUE)
            z <- if (is.null(mann_whitney_z) || !rt %in% names(mann_whitney_z) || is.na(row_idx_map[i])) NA_real_ else
              mann_whitney_z[[rt]][row_idx_map[i]]
            .mann_whitney_significant(z)
          }, logical(1))
          k5 <- which(sig5 & is.finite(rr5$v))
          if (length(k5) < 2L) next
          a5 <- k5[which.min(rr5$v[k5])]; b5 <- k5[which.max(rr5$v[k5])]
          mn_v <- rr5$v[a5]; mx_v <- rr5$v[b5]; mn_rt <- rr5$routes[a5]; mx_rt <- rr5$routes[b5]
          mn_se <- rr5$se[a5]; mx_se <- rr5$se[b5]
          sz_mn <- c(rr5$n_e[a5], rr5$n_n[a5]); sz_mx <- c(rr5$n_e[b5], rr5$n_n[b5])
        }
        lab_mn <- mn_rt; lab_mx <- mx_rt
        ps5 <- e5_pooled(i, mn_rt, mx_rt)
        if (!is.null(ps5)) {
          if (ps5$end == "min") {
            mn_v <- ps5$v; mn_se <- ps5$se; lab_mn <- .pooled_label(mn_rt)
          } else {
            mx_v <- ps5$v; mx_se <- ps5$se; lab_mx <- .pooled_label(mx_rt)
          }
        }
        # Where both ends give a mean difference, the direction is read on it (2.0.3, the false alarms
        # of pre/post rows): a d standardized group by group (pool_sd = FALSE: each group's own
        # baseline SD, SD of the change or paired t) can take the other sign than the difference of
        # the raw means when the SDs of the two groups differ, on correct rows (measured in
        # audit/2026-12-07-fausses-alertes-prepost/MESURES.md); the difference of the means cannot.
        # A value entered with the wrong sign moves its mean difference too. An end without one (a
        # paired t of two groups, a value the user entered) is read on its estimate, as before
        md_agree5 <- FALSE
        if (is.null(ps5) && !(measure %in% c("md", "mdw"))) {
          rr_md5 <- if (!is.null(rows14_e5) && length(rows14_e5) >= i) rows14_e5[[i]] else NULL
          if (!is.null(rr_md5) && !is.null(rr_md5$md)) {
            a_md5 <- rr_md5$md[match(as.character(mn_rt), as.character(rr_md5$routes))]
            b_md5 <- rr_md5$md[match(as.character(mx_rt), as.character(rr_md5$routes))]
            md_agree5 <- length(a_md5) == 1L && length(b_md5) == 1L && is.finite(a_md5) && is.finite(b_md5) &&
              a_md5 * b_md5 >= 0
          }
        }
        if (!md_agree5 && !med_e5(i, mn_rt, mx_rt) && e5_reads(i, lab_mn, lab_mx) && !is.na(mn_v) && !is.na(mx_v) &&
            is.finite(mn_v) && is.finite(mx_v) &&
            mn_v < null_ref && mx_v > null_ref &&
            e5_dist(mn_v, mn_se, i, mn_rt, "min", sz_mn) >= dd_min &&
            e5_dist(mx_v, mx_se, i, mx_rt, "max", sz_mx) >= dd_min) {
          mmsuf <- .minmax_suffix(lab_mn, lab_mx)
          f_direction[[i]] <- paste0(
            "[DISCORDANT] Direction disagreement: min ES = ", round(mn_v, 3),
            ", max ES = ", round(mx_v, 3),
            " - check group labeling", mmsuf,
            if (is.null(ps5) && isTRUE(if (is.null(sz_mn)) r_sens_e5[i] else
                  .r_est_dependent(mn_rt, mx_rt, measure, eff_method[i],
                                   if ("paired_d_type" %in% colnames(raw_data)) as.character(raw_data$paired_d_type[row_idx_map[i]]) else NA_character_,
                                   cd_type = cd_type_row[i])) &&
                !is.null(r_def_row) && length(r_def_row) >= i) {
              .r_sensitive_note(r_def_row[i], r_note_txt)
            } else "", med_note[i])
        }
      }
    }
  }

  # Merge all flags per row (V-flags first, then A-F)
  # Under format_adjusted = "long" a row is one scope of its comparison (adjusted_input),
  # and the messages of the input checks are routed to it as the wide layout routes them
  # to flags_crude / flags_adjusted: each row keeps those of its own scope, plus those of
  # the other scope when the comparison has no row for it, so that nothing is dropped.
  # Without this every input message was printed on both rows of a comparison (audit
  # 2026-11-02b, F-12).
  long_scope <- identical(suffix, "") && "adjusted_input" %in% colnames(res)
  if (long_scope) {
    row_adj <- res$adjusted_input %in% TRUE
    has_adj_row <- res$row_id %in% res$row_id[row_adj]
    has_crude_row <- res$row_id %in% res$row_id[!row_adj]
  }
  res[[flag_col]] <- vapply(seq_len(n), function(i) {
    # Prepend input validation flags (V1-V4) if available
    v_flags <- character(0)
    if (!is.null(input_validation)) {
      row_idx <- match(res$row_id[i], raw_data$row_id)
      if (!is.na(row_idx) && nchar(input_validation[row_idx]) > 0) {
        v_flags <- strsplit(input_validation[row_idx], "; ")[[1]]
        # Filter V-flags by crude/adjusted scope when split
        if (suffix %in% c("_crude", "_adjusted")) {
          v_flags <- v_flags[vapply(v_flags, function(f) {
            .v_flag_matches_scope(f, suffix)
          }, logical(1))]
        } else if (long_scope) {
          own <- if (row_adj[i]) "_adjusted" else "_crude"
          other <- if (row_adj[i]) "_crude" else "_adjusted"
          other_here <- if (row_adj[i]) has_crude_row[i] else has_adj_row[i]
          v_flags <- v_flags[vapply(v_flags, function(f) {
            .v_flag_matches_scope(f, own) || (!other_here && .v_flag_matches_scope(f, other))
          }, logical(1))]
        }
      }
    }
    # V66 names a user interval that escapes its measure's range on the input. On a row
    # that keeps its measure the output interval is that interval, and its own check (B1b,
    # B6b, B7b, B8b, B9b) already names it: that message stays as it was (B1b's [INFO] on a
    # user correlation interval is a pinned disclosure, test-r-ci-out-of-bounds.R) and V66
    # is not repeated. V66 remains where nothing else sees the bound: a proportion, a
    # measure converted to another, a reliability coefficient on the Bonett scale.
    if (any(grepl(paste0("^\\[INFO\\] Correlation CI |^\\[UNUSUAL\\] RD CI bound outside|",
                         "^\\[UNUSUAL\\] Raw-scale (alpha|omega|ICC) CI"), f_b[[i]]))) {
      v_flags <- v_flags[!startsWith(v_flags, "[UNUSUAL] Reported CI bound outside the valid range")]
    }
    # The sign of a mean change against the change of its pre/post means (lot 3, (B)) is not
    # repeated where cD-02 or E11 already names that change against those means (L, decided by
    # the maintainer on 2026-12-08); it stays in attr(, "input_validation").
    v_flags <- .drop_named_change_sign(v_flags, c(f_e[[i]], f_within[[i]], f_rowr[[i]], f_rowr2[[i]]))
    combined <- c(v_flags, f_a[[i]], f_b[[i]], f_c[[i]], f_d[[i]], f_e[[i]], f_pbound[[i]], f_within[[i]], f_rowr[[i]], f_rowr2[[i]], f_f[[i]], f_g[[i]], f_dup[[i]], f_nnt_mix[[i]], f_std_mix[[i]], f_paired_t_mix[[i]], f_change_t_pool[[i]], f_rank[[i]], f_pool_div[[i]], f_ztrans_mix[[i]], f_sem_ic[[i]], f_sem_agree[[i]], f_sem_mix[[i]], f_sem_src[[i]], f_direction[[i]])
    if (length(combined) == 0) return("")
    paste(combined, collapse = "; ")
  }, character(1))

  return(res)
}


#' The SEM route summary() will select for each row, and the source of its SE
#'
#' Replays the six SEM routes of convert_df() in the default hierarchy (a reported SEM,
#' an SDC, the SD of differences or limits of agreement, then SD x sqrt(1 - rho) from
#' an ICC, an alpha and an omega) and returns, per row, the first route with both an
#' estimate and a standard error, with that route's sem_se_source. Built from the routes
#' themselves, as V44 reads es_from_cronbach_alpha() for alpha, so a Tier-1 flag about
#' the SEM's standard error cannot disagree with the weight the row gets. A user
#' hierarchy (es_selected = "hierarchy") is not replayed.
#' @return list(route, se_source), two character vectors of length nrow(x)
#' @noRd
.sem_selected_route <- function(x, sem_to_es = "log", sem_df = "n") {
  n <- nrow(x)
  col <- function(nm, chr = FALSE) {
    if (nm %in% colnames(x)) x[[nm]] else if (chr) rep(NA_character_, n) else rep(NA_real_, n)
  }
  route <- rep(NA_character_, n)
  src <- rep(NA_character_, n)
  if (!n) return(list(route = route, se_source = src))
  sd_rel <- function(rel, k, type, ...) {
    es_from_sd_reliability(scale_sd = col("scale_sd"), reliability = col(rel),
                           n_sample = col("n_sample"), k = col(k), reliability_type = type,
                           sem_to_es = sem_to_es, sem_df = sem_df, ...)
  }
  routes <- suppressWarnings(list(
    sem = es_from_sem(sem = col("sem"), sem_se = col("sem_se"), sem_ci_lo = col("sem_ci_lo"),
                      sem_ci_up = col("sem_ci_up"), n_sample = col("n_sample"),
                      n_measurements = col("n_measurements"), n_items = col("n_items"),
                      sem_basis = col("sem_basis", TRUE), sem_to_es = sem_to_es,
                      sem_df = sem_df),
    sdc = es_from_sdc(sdc = col("sdc"), sdc_level = col("sdc_level"),
                      sdc_ci_lo = col("sdc_ci_lo"), sdc_ci_up = col("sdc_ci_up"),
                      n_sample = col("n_sample"), n_measurements = col("n_measurements"),
                      n_items = col("n_items"), sem_basis = col("sem_basis", TRUE),
                      sem_to_es = sem_to_es, sem_df = sem_df),
    sd_diff = es_from_sd_diff(sd_diff = col("sd_diff"), loa_lo = col("loa_lo"),
                              loa_up = col("loa_up"), n_sample = col("n_sample"),
                              sem_to_es = sem_to_es),
    sd_icc = sd_rel("icc", "n_measurements", "icc", icc_type = col("icc_type", TRUE),
                    retest_mean_diff = col("retest_mean_diff")),
    sd_alpha = sd_rel("cronbach_alpha", "n_items", "alpha",
                      alpha_type = col("alpha_type", TRUE)),
    sd_omega = sd_rel("omega", "n_items", "omega", omega_matrix = col("omega_matrix", TRUE),
                      omega_type = col("omega_type", TRUE))))
  for (nm in names(routes)) {
    r <- routes[[nm]]
    ok <- is.na(route) & is.finite(r$sem) & is.finite(r$sem_se)
    route[ok] <- nm
    src[ok] <- r$sem_se_source[ok]
  }
  list(route = route, se_source = src)
}
