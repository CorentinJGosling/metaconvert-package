## Permanent sweep: parity between the Tier-1 validation and the routes (audit of the diff
## 079b3b0..0e78fae, corrector F3; from audit/2026-11-07-diff-audit/scripts/main/10_tier1_route_parity.R).
## A value that .validate_input_data() sets to missing must not give, in a direct call of an
## exported route, a number that the missing value does not give. The rules are read from the
## code: .positive_columns(), .bounded_columns(), the tables .sd_columns, .se_columns and ratio_p
## of .validate_input_data(), and its for-loops over a literal list of columns that write an
## [INVALID] "set to missing" message (a loop whose message this file does not know fails the
## first block). Every [INVALID] message of .validate_input_data() is read from its body too, a
## loop, an if () block or a closure alike, and must be one this file classifies
## (.par_openings): a new rule fails the first block until it is read here, whatever its form
## (audit of the diff 0e78fae..0222fd2, jB-11: an if () block escaped). The rules on two inputs
## that a route guards itself (an ICC below the floor of its number of measurements, a phi or a
## chi-square its margins cannot attain, quantiles out of order) have a case of their own
## (.par_pairs, third block). The routes are every exported es_from_* / es_variab_* function
## taking the column as a formal (the two user routes have their own sweeps). Guard pin: it
## found nothing undecided on 0e78fae and passes there too.

skip_on_cran()

# valid values for every input a route may take (the defaults of the call)
.par_V <- list(
  n_exp = 40, n_nexp = 60, n_sample = 100,
  mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
  mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
  md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
  student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
  student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
  slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
  ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
  ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
  # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
  mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
  mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
  # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
  md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
  cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
  pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
  cov_outcome_r = .3, n_cov_ancova = 1, n_covariates = 1,
  ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
  ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
  ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
  ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
  ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
  linreg_b = 2, linreg_b_se = .6, linreg_b_ci_lo = .8, linreg_b_ci_up = 3.2, linreg_b_pval = .002, linreg_t = 3,
  logreg_t = 2.5, beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 1.5, unit_increase_iv = 1,
  or = 2, logor_se = .3, or_ci_lo = 1.11, or_ci_up = 3.6, or_pval = .02,
  rr = 1.5, logrr_se = .2, rr_ci_lo = 1.01, rr_ci_up = 2.22, rr_pval = .04,
  rd = .15, rd_se = .05, rd_ci_lo = .05, rd_ci_up = .25, rd_pval = .003, baseline_risk = .3,
  n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45, n_cases = 31, n_controls = 69,
  prop_cases_exp = .4, prop_cases_nexp = .25, chisq = 3.2, chisq_pval = .07, phi = .18,
  pearson_r = .3, fisher_z = .31, spearman_r = .3,
  mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
  mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
  mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
  mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
  mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
  mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001,
  mean_change_pval_nexp = .3,
  paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002, paired_t_pval_nexp = .28,
  paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002, paired_f_pval_nexp = .28,
  paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15, paired_d_type = "change_score",
  med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
  med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
  plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
  plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
  plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
  plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
  prop = .3, time_exp = 100, time_nexp = 120, baseline_rate = .1,
  cronbach_alpha = .85, n_items = 10, icc = .8, n_measurements = 2, omega = .85, omega_se = .02,
  sem = 3, sem_se = .3, sdc = 8, sdc_level = 95, sd_diff = 4, scale_sd = 10, small_margin_prop = .3,
  cronbach_alpha_se = .02, icc_se = .03, logirr_se = .2)

# The messages of the for-loops of .validate_input_data() over a literal list of columns that
# set a value to missing, and the impossible value each loop names. A loop over the two user
# scopes ("crude", "adj") is the user routes', not a route column.
.par_loop_values <- list(
  "Zero sample size" = function(col) 0,
  "Zero person-time" = function(col) 0,
  "Perfect correlation" = function(col) if (col == "fisher_z") 25 else 1,
  "Out-of-range eta-squared" = function(col) 1)
# The two single-column rules written as an if () block, found by their message
.par_if_rules <- list(
  list(sig = "Degenerate covariate-outcome correlation", col = "cov_outcome_r", value = c(1, -1)),
  list(sig = "with the group as the only predictor a standardized coefficient", col = "beta_std",
       value = c(1, 1.2)))

# Every [INVALID] message the body of .validate_input_data() writes (its string literals that
# start with "[INVALID]"), by the start of its text, and how this sweep reads it. A message that
# starts with none of these fails the first block. "single": a rule on one input, read by
# .par_rules() above (the tables, the loops, the two if () rules, V51); "pair": a rule on two
# inputs, with a case in .par_pairs below; the others are said why they have no route case.
.par_openings <- c(
  "[INVALID] Negative input:" = "single",
  "[INVALID] Zero sample size:" = "single",
  "[INVALID] Zero person-time:" = "single",
  "[INVALID] Zero %s: '%s' = 0" = "single",
  "[INVALID] Perfect correlation:" = "single",
  "[INVALID] Out-of-range eta-squared:" = "single",
  "[INVALID] Out-of-range %s:" = "single",
  "[INVALID] Non-finite input:" = "single",
  "[INVALID] Degenerate covariate-outcome correlation:" = "single",
  "[INVALID] 'beta_std' =" = "single",
  "[INVALID] '%s' = 0: a p-value of 0" = "single",
  "[INVALID] '%s' = 1: the standard error is read as" = "single",
  "[INVALID] Impossible ICC for" = "pair",
  "[INVALID] 'phi' =" = "pair",
  "[INVALID] 'chisq' =" = "pair",
  "[INVALID] 'chisq_pval' =" = "pair",
  "[INVALID] Non-monotonic quantile summary for" = "pair",
  # the statistics of a Mann-Whitney test against the sizes of the two groups (V69): a U above
  # n_exp x n_nexp, a z above sqrt(N - 1)
  # (one message for the U of the scores and of the changes since 2026-12-01)
  "[INVALID] '%s' = %s is above n_exp x n_nexp" = "pair",
  "[INVALID] '%s' = %s: |z| is above sqrt(N - 1)" = "pair",
  # an exact p-value (mann_whitney_pval_exact = TRUE) below the smallest one of the two groups
  # (question 7 of the Mann-Whitney batch, 2026-11-29)
  "[INVALID] 'mann_whitney_pval' =" = "pair",
  # an interval or a bar: the routes read its width (a transposed interval is the same
  # interval) and refuse a zero width, pinned by test-input-guards.R and test-zero-se.R
  "[INVALID] Inverted CI for" = "interval",
  "[INVALID] Value outside CI for" = "interval",
  "[INVALID] Zero-width" = "interval",
  # a plotted bar whose mean half-width is negative (its ends inverted, or its one end on the
  # wrong side of the mean): the plot routes read it as missing (second correction round of the
  # broad audit, the maintainer's answer to point 2 of L2's handoff)
  "[INVALID] Inverted %s bar for" = "interval",
  # group sizes, margins and cells against one another: every route reads a size of 0 or
  # fewer as missing (Q-P2-1, the size sweep of test-input-guards.R)
  "[INVALID] Inconsistent input:" = "sizes",
  "[INVALID] 2x2 inconsistency:" = "sizes",
  "[INVALID] '%s' and '%s' set to missing: the 2x2 cells" = "sizes",
  "[INVALID] Empty group:" = "sizes",
  "[INVALID] ANCOVA residual df <= 0:" = "sizes",
  "[INVALID] %s = 1: the SD of a single participant" = "sizes",
  # the value is kept (warn only): nothing is set to missing
  # (V72, an SD that looks like an SE, 2.0.3, is an [UNUSUAL] that keeps the value: the first block reads the
  # [INVALID] messages only, so this entry is never hit and only says where the rule stands)
  "[UNUSUAL] '%s' = %s is about the other SDs of this row" = "kept",
  "[INVALID] Mean outside its reported range" = "kept",
  "[INVALID] Value outside the possible range of the score" = "kept",
  "[INVALID] SD larger than the possible range of the score" = "kept",
  "[INVALID] Mean change beyond the possible range of the score" = "kept",
  "[INVALID] Range/SD ratio arithmetically impossible" = "kept",
  "[INVALID] Proportion inconsistent with counts" = "kept",
  "[INVALID] Scale mean outside its own range" = "kept",
  # labels, counts and ranges that no route reads as a value (the reliability routes read
  # the number of measurements and items through their own guards)
  "[INVALID] 'icc_type' value" = "label",
  "[INVALID] 'n_measurements' =" = "label",
  "[INVALID] Average-measures ICC needs" = "label",
  "[INVALID] 'sdc_level' =" = "label",
  "[INVALID] 'ci_level' =" = "label",
  "[INVALID] '%s' = %g: %s, so no standard error" = "label",
  "[INVALID] '%s' = %g: %s. The row is pooled" = "label",
  "[INVALID] 'n_response_categories' =" = "label",
  "[INVALID] Item score range empty or inverted" = "label",
  "[INVALID] Possible score range empty or inverted" = "label")

# The rules on two inputs, each with a route that refuses the combination itself: the
# impossible combination must give no poolable estimate that the inputs Tier 1 sets to missing
# (`na`) do not give. Values: an ICC of -0.8 at three measurements (floor -1/2 for a
# consistency ICC); a phi of 0.9 at 40 / 60 and 31 / 69 out of 100 (largest phi
# sqrt(0.31 x 0.6 / (0.69 x 0.4)) = 0.821), the chi-square it implies and a p-value below it;
# quartiles, a minimum or a maximum out of order (V24 sets the quantiles of the group to missing).
.par_pairs <- list(
  list(rule = "Impossible ICC for", route = "es_from_icc", na = "icc",
       args = list(icc = -0.8, n_sample = 50, n_measurements = 3, icc_type = "consistency")),
  list(rule = "'phi' =", route = "es_from_phi", na = "phi", args = list(phi = 0.9)),
  list(rule = "'chisq' =", route = "es_from_chisq", na = "chisq", args = list(chisq = 81)),
  list(rule = "'chisq_pval' =", route = "es_from_chisq_pval", na = "chisq_pval", args = list(chisq_pval = 1e-19)),
  # a phi, a chi-square or its p-value beside an empty margin (no case among the 100): the table
  # has no association, so any phi other than 0 and any chi-square above 0 comes from no table
  # (broad audit of 59f8bb0, hC-08, interface I-3: the routes gave the odds ratio of the
  # continuity corrections of the empty table, the same for phi = +0.3 and -0.3)
  list(rule = "'phi' =", route = "es_from_phi", na = "phi", args = list(phi = 0.3, n_cases = 0)),
  list(rule = "'chisq' =", route = "es_from_chisq", na = "chisq", args = list(chisq = 9, n_cases = 0)),
  list(rule = "'chisq_pval' =", route = "es_from_chisq_pval", na = "chisq_pval",
       args = list(chisq_pval = 0.003, n_cases = 0)),
  list(rule = "Non-monotonic quantile summary for", route = "es_from_med_quarts",
       na = c("q1_exp", "med_exp", "q3_exp"), args = list(q1_exp = 8, med_exp = 10, q3_exp = 9)),
  list(rule = "Non-monotonic quantile summary for", route = "es_from_med_min_max",
       na = c("min_exp", "med_exp", "max_exp"), args = list(min_exp = 4, med_exp = 10, max_exp = 9)),
  list(rule = "Non-monotonic quantile summary for", route = "es_from_med_min_max_quarts",
       na = c("min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp"),
       args = list(min_exp = 9, q1_exp = 8, med_exp = 10, q3_exp = 12, max_exp = 16)),
  # a U above 40 x 60 = 2400, a z (and a z of the changes) above sqrt(99) = 9.95 (V69)
  list(rule = "'%s' = %s is above n_exp x n_nexp", route = "es_from_mann_whitney_u", na = "mann_whitney_u",
       args = list(mann_whitney_u = 2401)),
  # and the U, the z and the exact p-value of a test of the changes (2026-12-01)
  list(rule = "'%s' = %s is above n_exp x n_nexp", route = "es_from_mann_whitney_u_change",
       na = "mann_whitney_u_change", args = list(mann_whitney_u_change = 2401)),
  list(rule = "'%s' = %s: |z| is above sqrt(N - 1)", route = "es_from_mann_whitney_z", na = "mann_whitney_z",
       args = list(mann_whitney_z = 10.5)),
  list(rule = "'%s' = %s: |z| is above sqrt(N - 1)", route = "es_from_mann_whitney_z_change",
       na = "mann_whitney_z_change", args = list(mann_whitney_z_change = -10.5)),
  # an exact p-value of 1e-30 at 40 and 60, below 2 / choose(100, 40) = 1.5e-28
  list(rule = "'mann_whitney_pval' =", route = "es_from_mann_whitney_pval", na = "mann_whitney_pval",
       args = list(mann_whitney_pval = 1e-30, mann_whitney_pval_exact = TRUE)),
  list(rule = "'mann_whitney_pval' =", route = "es_from_mann_whitney_pval_change",
       na = "mann_whitney_pval_change",
       args = list(mann_whitney_pval_change = 1e-30, mann_whitney_pval_change_exact = TRUE)))

.par_rules <- function() {
  ns <- asNamespace("metaConvert")
  b <- body(get(".validate_input_data", envir = ns))
  tabs <- list(); loops <- list(); lits <- character(0)
  walk <- function(e) {
    if (is.character(e) && length(e) == 1L && !is.na(e) && startsWith(e, "[INVALID]")) lits <<- c(lits, e)
    if (!is.call(e)) return(invisible())
    h <- e[[1]]
    if (identical(h, as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% c(".bounded_columns", ".sd_columns", ".se_columns", "ratio_p"))
      # evaluated in the namespace: the SD and SE tables are read from .zero_dispersion_columns()
      # since the broad audit of 59f8bb0 (a literal list before, which the namespace reads too)
      tabs[[as.character(e[[2]])]] <<- eval(e[[3]], ns)
    # the ratio bounds of exactly 0 that Tier 1 keeps beside an estimate (a printed 0.00)
    if (identical(h, as.name("<-")) && identical(e[[2]], as.name("lo_zero_ok")))
      tabs[["lo_zero_ok"]] <<- setdiff(names(as.list(e[[3]])), "")
    if (identical(h, as.name("for"))) {
      sq <- e[[3]]
      if (is.call(sq) && identical(sq[[1]], as.name("c")) &&
          all(vapply(as.list(sq)[-1], is.character, logical(1)))) {
        txt <- paste(deparse(e[[4]], width.cutoff = 500L), collapse = " ")
        if (grepl("[INVALID]", txt, fixed = TRUE) && grepl("set to missing", txt, fixed = TRUE))
          loops[[length(loops) + 1]] <<- list(cols = unlist(as.list(sq)[-1]), txt = txt)
      }
    }
    for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
    invisible()
  }
  walk(b)
  # the bounded columns are read from .bounded_columns(), a function since 2026-11-16 (H-C5-3,
  # for pool_arms() to read the same bounds); a tree where they are a list local to the body
  # keeps them from the walk above
  bc_fun <- get0(".bounded_columns", envir = ns, mode = "function")
  if (!is.null(bc_fun)) tabs[[".bounded_columns"]] <- bc_fun()
  btxt <- paste(deparse(b, width.cutoff = 500L), collapse = " ")
  sp <- list()
  add <- function(col, value, rule) for (v in value) sp[[length(sp) + 1]] <<- list(col = col, value = v, rule = rule)
  for (c in get(".positive_columns", envir = ns)()) {
    v0 <- .par_V[[c]]
    add(c, -abs(if (is.numeric(v0)) v0 else 2) - 1, "negative")
  }
  for (c in unique(c(tabs$.sd_columns, tabs$.se_columns))) add(c, 0, "zero SD or SE")
  for (bc in tabs$.bounded_columns) {
    if (is.finite(bc$up)) add(bc$col, bc$up + 0.2, paste("above the range of", bc$label))
    if (is.finite(bc$lo)) {
      add(bc$col, bc$lo - 0.5, paste("below the range of", bc$label))
      if (isTRUE(bc$open_lo) && !bc$col %in% tabs$lo_zero_ok) add(bc$col, bc$lo, paste("at the open bound of", bc$label))
    }
    if (identical(bc$label, "p-value")) add(bc$col, 0, "p = 0")
  }
  for (c in names(tabs$ratio_p)) add(c, 1, "p = 1 where the SE is |estimate| / z")
  unmapped <- character(0)
  for (l in loops) {
    if (all(l$cols %in% c("crude", "adj"))) next
    key <- names(.par_loop_values)[vapply(names(.par_loop_values), function(k) grepl(k, l$txt, fixed = TRUE),
                                          logical(1))]
    if (length(key) != 1) {
      unmapped <- c(unmapped, paste(l$cols, collapse = ","))
      next
    }
    for (c in l$cols) add(c, .par_loop_values[[key]](c), key)
  }
  missing_if <- character(0)
  for (r in .par_if_rules) {
    if (!grepl(r$sig, btxt, fixed = TRUE)) { missing_if <- c(missing_if, r$sig); next }
    add(r$col, r$value, r$sig)
  }
  # a non-finite number in any numeric input (V51)
  for (c in names(.par_V)) if (is.numeric(.par_V[[c]])) add(c, Inf, "non-finite")
  # every [INVALID] message, each read by exactly one entry of .par_openings
  lits <- unique(lits)
  hits <- vapply(lits, function(s) sum(startsWith(s, names(.par_openings))), integer(1))
  list(specs = sp, unmapped = unmapped, missing_if = missing_if,
       tables = setdiff(names(tabs), "lo_zero_ok"), n_messages = length(lits),
       unknown = lits[hits == 0L], ambiguous = lits[hits > 1L],
       pairs_missing = setdiff(sub("^\\[INVALID\\] ", "", names(.par_openings)[.par_openings == "pair"]),
                               vapply(.par_pairs, `[[`, "", "rule")))
}

# Decided or documented exceptions, each a rule rather than a case:
# - a zero SD (or the SE of a mean) beside a positive one, in the other arm or at the other time
#   point, is kept, as metafor keeps it (2026-09-13);
# - an omega outside [0, 1] is kept in a direct call (?es_from_omega: "A direct call keeps it").
# (A correlation of exactly +-1 keeps r with no standard error, 2026-10-07: not poolable, so
# the criterion below does not count it.)
.par_documented <- function(fn, col, value) {
  fm <- names(formals(get(fn, envir = asNamespace("metaConvert"))))
  m <- regmatches(col, regexec("^(mean|mean_pre|mean_change|ancova_mean)_(sd|se)_(exp|nexp)$", col))[[1]]
  if (identical(value, 0) && length(m)) {
    other_arm <- paste0(m[2], "_", m[3], "_", if (m[4] == "exp") "nexp" else "exp")
    other_time <- if (m[2] %in% c("mean", "mean_pre"))
      paste0(if (m[2] == "mean") "mean_pre" else "mean", "_", m[3], "_", m[4]) else NA_character_
    if (any(c(other_arm, other_time) %in% fm)) return("a zero SD beside a positive one is kept")
  }
  if (identical(fn, "es_from_omega") && identical(col, "omega")) return("an omega outside [0, 1] is kept in a direct call")
  NA_character_
}

# Gaps this sweep found and that are reported but not yet fixed (a route, a column and the
# rule): remove an entry once the route refuses the value. The four of the audit of the diff
# 079b3b0..0e78fae (n_sample = Inf in es_from_prop_single_group(), an infinite control cell in
# es_from_2x2(), linreg_b = Inf in es_from_linreg_b_pval()) were fixed at the integration of
# its corrections, so none is left.
.par_reported <- data.frame(route = character(0), col = character(0), rule = character(0),
                            stringsAsFactors = FALSE)

.par_sweep <- function() {
  ns <- asNamespace("metaConvert")
  rl <- .par_rules()
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  routes <- setdiff(routes, c("es_from_user_crude", "es_from_user_adj"))
  fms <- lapply(routes, function(f) names(formals(get(f, envir = ns)))); names(fms) <- routes
  call1 <- function(fn, a) suppressWarnings(suppressMessages(
    tryCatch(as.data.frame(do.call(get(fn, envir = ns), a)), error = function(e) e)))
  same <- function(x, y) (is.na(x) && is.na(y)) || (!is.na(x) && !is.na(y) && isTRUE(all.equal(x, y)))
  echo <- c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls")
  bad <- list(); n_checked <- 0L; n_differ <- 0L; err <- list(); loose <- list()
  for (s in rl$specs) for (fn in routes) {
    if (!s$col %in% fms[[fn]]) next
    a <- .par_V[intersect(names(.par_V), fms[[fn]])]
    a_na <- a; a_na[[s$col]] <- NA_real_
    a_b <- a; a_b[[s$col]] <- s$value
    e_na <- call1(fn, a_na); e_b <- call1(fn, a_b); n_checked <- n_checked + 1L
    if (inherits(e_b, "error") || inherits(e_na, "error")) {
      if (inherits(e_b, "error") != inherits(e_na, "error"))
        err[[length(err) + 1]] <- data.frame(route = fn, col = s$col, value = s$value, rule = s$rule,
                                             what = if (inherits(e_b, "error")) "impossible value: error" else "NA: error")
      next
    }
    kk <- setdiff(intersect(names(e_b)[vapply(e_b, is.numeric, logical(1))],
                            names(e_na)[vapply(e_na, is.numeric, logical(1))]), echo)
    diff <- kk[!vapply(kk, function(k) same(e_b[[k]][1], e_na[[k]][1]), logical(1))]
    if (!length(diff)) next
    n_differ <- n_differ + 1L
    # for the record (not enforced): any finite number the missing value does not give
    fin <- diff[vapply(diff, function(k) is.finite(e_b[[k]][1]), logical(1))]
    if (length(fin)) loose[[length(loose) + 1]] <- data.frame(route = fn, col = s$col, value = s$value,
                                                             rule = s$rule, cols = paste(fin, collapse = ","))
    # what the impossible value gives that the missing one does not: an estimate with a finite
    # standard error, i.e. a row that would enter a pool (an estimate without an SE does not)
    est <- kk[paste0(kk, "_se") %in% kk]
    gives <- est[vapply(est, function(k) {
      se <- paste0(k, "_se")
      is.finite(e_b[[k]][1]) && is.finite(e_b[[se]][1]) &&
        !(same(e_b[[k]][1], e_na[[k]][1]) && same(e_b[[se]][1], e_na[[se]][1]))
    }, logical(1))]
    if (!length(gives)) next
    bad[[length(bad) + 1]] <- data.frame(
      route = fn, col = s$col, value = s$value, rule = s$rule,
      what = paste(sprintf("%s = %.4g, SE %.4g (NA gives %s)", gives, vapply(gives, function(k) e_b[[k]][1], 0),
                           vapply(gives, function(k) e_b[[paste0(k, "_se")]][1], 0),
                           vapply(gives, function(k) format(e_na[[k]][1], digits = 4), "")), collapse = ", "),
      documented = .par_documented(fn, s$col, s$value))
  }
  # the rules on two inputs (.par_pairs): the same criterion, on the inputs Tier 1 sets to missing
  pair_bad <- character(0); pair_err <- character(0)
  for (p in .par_pairs) {
    a <- .par_V[intersect(names(.par_V), fms[[p$route]])]
    for (k in names(p$args)) a[[k]] <- p$args[[k]]
    a_na <- a
    for (k in p$na) a_na[[k]] <- NA_real_
    e_b <- call1(p$route, a); e_na <- call1(p$route, a_na)
    if (inherits(e_na, "error")) { pair_err <- c(pair_err, paste(p$route, p$rule)); next }
    if (inherits(e_b, "error")) next
    kk <- setdiff(intersect(names(e_b)[vapply(e_b, is.numeric, logical(1))],
                            names(e_na)[vapply(e_na, is.numeric, logical(1))]), echo)
    est <- kk[paste0(kk, "_se") %in% kk]
    gives <- est[vapply(est, function(k) {
      se <- paste0(k, "_se")
      is.finite(e_b[[k]][1]) && is.finite(e_b[[se]][1]) &&
        !(same(e_b[[k]][1], e_na[[k]][1]) && same(e_b[[se]][1], e_na[[se]][1]))
    }, logical(1))]
    if (length(gives)) pair_bad <- c(pair_bad, sprintf("%s [%s]: %s", p$route, p$rule,
      paste(sprintf("%s = %.4g, SE %.4g", gives, vapply(gives, function(k) e_b[[k]][1], 0),
                    vapply(gives, function(k) e_b[[paste0(k, "_se")]][1], 0)), collapse = ", ")))
  }
  list(n_checked = n_checked, n_differ = n_differ,
       bad = if (length(bad)) do.call(rbind, bad) else
         data.frame(route = character(0), col = character(0), value = numeric(0), rule = character(0),
                    what = character(0), documented = character(0)),
       errors = if (length(err)) do.call(rbind, err) else NULL,
       loose = if (length(loose)) do.call(rbind, loose) else NULL,
       unmapped = rl$unmapped, missing_if = rl$missing_if, tables = rl$tables,
       n_messages = rl$n_messages, unknown = rl$unknown, ambiguous = rl$ambiguous,
       pairs_missing = rl$pairs_missing, pair_bad = pair_bad, pair_err = pair_err)
}

.par_res <- NULL
.par_get <- function() {
  if (is.null(.par_res)) .par_res <<- .par_sweep()
  .par_res
}

test_that("sweep: every [INVALID] message of the Tier-1 checks is known, and every rule that sets a single input to missing is read from the code (jB-11)", {
  r <- .par_get()
  expect_setequal(r$tables, c(".bounded_columns", ".sd_columns", ".se_columns", "ratio_p"))
  expect_identical(r$unmapped, character(0))
  expect_identical(r$missing_if, character(0))
  expect_gt(r$n_checked, 400L)
  # a message this file does not classify (a new rule, whatever its form, or a rule reworded)
  expect_gt(r$n_messages, 50L)
  expect_identical(r$unknown, character(0), info = paste(r$unknown, collapse = "\n"))
  expect_identical(r$ambiguous, character(0), info = paste(r$ambiguous, collapse = "\n"))
  # every rule on two inputs has its case
  expect_identical(r$pairs_missing, character(0))
})

test_that("sweep: a value Tier 1 sets to missing gives, in a direct call, no poolable estimate that NA does not give (documented exceptions aside)", {
  r <- .par_get()
  und <- r$bad[is.na(r$bad$documented), , drop = FALSE]
  key <- function(d) paste(d$route, d$col, d$rule)
  und <- und[!key(und) %in% key(.par_reported), , drop = FALSE]
  expect_identical(nrow(und), 0L,
                   info = paste(sprintf("%s(%s = %s) [%s]: %s", und$route, und$col, und$value, und$rule, und$what),
                                collapse = "\n"))
  # an error on the impossible value is a refusal (0e78fae stopped on n_cases = Inf in the OR and
  # RR routes, which the count guard of this round makes missing); the missing value must never
  # be the one that errors
  expect_false(any(r$errors$what %in% "NA: error"))
})

test_that("sweep: two inputs that Tier 1 refuses together (an ICC below its floor, a phi or a chi-square beyond its margins, quantiles out of order) give no poolable estimate in a direct call (jB-11)", {
  r <- .par_get()
  expect_identical(r$pair_bad, character(0), info = paste(r$pair_bad, collapse = "\n"))
  expect_identical(r$pair_err, character(0))
})
