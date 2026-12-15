# Shared fallback for the phi family, called by es_from_phi() and es_from_chisq(). It
# lives in one place because the two entry points already drifted once: commit 2b6f141
# added the estimand disclosure below to the phi route only, leaving the byte-identical
# chisq copy silent for a release.
#
# `miss` names the rows whose 2x2 table could NOT be reconstructed, and `r_vec` holds the
# phi coefficient for those rows -- supplied directly by es_from_phi(), and as
# phi = sqrt(chisq / n_sample) by es_from_chisq(). A phi coefficient is the Pearson
# correlation of two binary variables, so R/Z/D/G are delivered by delegating to the
# es_from_pearson_r() engine. That gives the standard sampling variances
# (z_se = 1/sqrt(n-3), r_se = (1-r^2)/sqrt(n-1), matching metafor) rather than an ad hoc
# formula, which would inflate the SE by up to about 22% at large phi, so a phi-only row
# yields the same R/Z/D/G as an equivalent pearson_r row. Note that the R -> D step
# assumes balanced groups; OR/RR/NNT require the 2x2 margins and remain NA.
#
# `fn` is the calling entry point (it names itself in the notice), `quantity` is how that
# entry point should describe the correlation it substitutes, and `info` is the info_used
# label the rows carry.
# metafor::conv.2x2() stop()s -- it does not warn -- on a margin larger than the sample
# size or on a negative count. convert_df() calls es_from_phi() / es_from_chisq() on
# EVERY row whatever the measure and whether or not the row carries a phi or a
# chi-square, so one row with n_exp > n_sample (or n_cases > n_sample under
# correct_inputs = FALSE, the mode that preserves flagged values on purpose) aborted
# the whole run, valid rows included; the random fuzz put 108 of its 152 incidents on
# this one call (AUDIT-2026-09-07). |phi| > 1 had been contained at the route since
# 2.0.1; the margins had not. Rows whose margins cannot describe any table have them
# blanked here, so conv.2x2() returns NA cells for them and computes the rest, and the
# call is wrapped so that no future metafor stop() can take a run down either. The
# blanked rows are returned in attr(, "bad_margins") so the phi-as-Pearson fallback
# does not treat them as "margins missing".
.conv_2x2_guarded <- function(ni, n1i, n2i, ...) {
  n <- length(ni)
  bad <- (!is.na(ni) & ni < 0) |
    (!is.na(n1i) & (n1i < 0 | (!is.na(ni) & n1i > ni))) |
    (!is.na(n2i) & (n2i < 0 | (!is.na(ni) & n2i > ni)))
  ni[bad] <- NA_real_; n1i[bad] <- NA_real_; n2i[bad] <- NA_real_
  out <- tryCatch(
    suppressWarnings(metafor::conv.2x2(ni = ni, n1i = n1i, n2i = n2i, ...)),
    error = function(e) {
      warning(paste0("metafor::conv.2x2() could not reconstruct the 2x2 tables (",
                     conditionMessage(e), "); every row of this call returns NA."),
              call. = FALSE)
      NULL
    }
  )
  if (is.null(out) || !is.data.frame(out) || nrow(out) != n) {
    out <- data.frame(ai = rep(NA_real_, n), bi = rep(NA_real_, n),
                      ci = rep(NA_real_, n), di = rep(NA_real_, n))
  }
  attr(out, "bad_margins") <- bad
  out
}

# The margins of the table a phi coefficient or a chi-square is rebuilt on, for es_from_phi()
# and es_from_chisq() (es_from_chisq_pval() delegates). They are completed by the one rule of
# the package (.complete_margins(), R/internal_or_rr_fit.R; I-1 of the broad audit of
# 59f8bb0): the table is identified by one margin of each pair and its total, whichever member
# of a pair was entered. hF-01: the phi routes read n_exp and n_cases only, so a table entered
# with n_nexp and n_controls beside n_sample was converted as if it had no margins (g 30%
# smaller, no OR, RR, RD or NNT), where the OR and RR routes rebuilt it.
# A margin of 0 or equal to the total (no cases, no controls, an empty group), or outcome
# margins that leave a group empty, describe a table where no association exists: phi is not
# defined there, and conv.2x2() returned the table of the continuity corrections alone, the same
# OR for phi = 0.3 and -0.3 (hC-08). Such rows (`empty`) are rebuilt on no table, give no effect
# size and are named by a warning (rows of `has_stat` only).
# @return list(n_exp, n_cases, n_sample = the total of the table, missing = rows without one
#   margin of each pair and a total, empty)
.phi_margins <- function(n_exp, n_nexp, n_cases, n_controls, n_sample, has_stat, fn) {
  mg <- .complete_margins(n_exp, n_nexp, n_cases, n_controls, n_sample)
  tot <- mg$n_sample
  at_end <- function(x) !is.na(x) & !is.na(tot) & (x == 0 | x == tot)
  empty <- mg$void | at_end(mg$n_cases) | at_end(mg$n_controls) |
    (!is.na(mg$n_exp) & !is.na(tot) & mg$n_exp == tot) |
    (!is.na(mg$n_nexp) & !is.na(tot) & mg$n_nexp == tot)
  named <- which(empty & has_stat %in% TRUE)
  if (length(named)) {
    .mcv_row_warning(named, function(r) paste0(
      fn, "(): on row(s) ", paste(r, collapse = ", "), ", a margin of the 2x2 table is 0 ",
      "(no cases, no controls or an empty group), so no association exists and the ",
      "statistic describes no table. These rows give no effect size. Check 'n_cases', ",
      "'n_controls', 'n_exp', 'n_nexp' and 'n_sample'."))
  }
  n1 <- mg$n_exp; n2 <- mg$n_cases
  n1[empty] <- NA_real_; n2[empty] <- NA_real_
  list(n_exp = n1, n_cases = n2, n_sample = tot,
       missing = !empty & (is.na(mg$n_exp) | is.na(mg$n_cases) | is.na(tot)), empty = empty)
}

# Whether the 2x2 table a phi or chi-square route rebuilt (`cells`, the frame .conv_2x2_guarded()
# returns) has a cell of 0, per row: TRUE or FALSE, and NA where the route rebuilt no table (no
# statistic, the phi read as a Pearson r for want of margins, margins refused or a statistic they
# cannot attain). It is the rule of es_from_2x2(), which adds 0.5 to every cell of such a table,
# so the standard errors of the row are those of the corrected table. es_from_phi(),
# es_from_chisq() and es_from_chisq_pval() (through es_from_chisq()) return it as
# attr(, "table_empty_cell"), convert_df() copies it onto the rows of the data and summary()'s
# checks read it instead of rebuilding the table (interface I-G1 of the fourth correction round of
# the broad audit of 59f8bb0, eF-05, eF-06: B5's correction gap, E10's threshold of 3 and F4's skip
# were granted to every phi or chi-square row, full tables included).
.table_empty_cell <- function(cells) {
  rebuilt <- !is.na(cells$ai) & !is.na(cells$bi) & !is.na(cells$ci) & !is.na(cells$di)
  ifelse(rebuilt, cells$ai == 0 | cells$bi == 0 | cells$ci == 0 | cells$di == 0, NA)
}

.phi_family_fallback <- function(es, r_vec, n_sample, reverse, miss, fn, quantity, info) {
  if (length(miss) == 0) return(es)

  pr <- es_from_pearson_r(
    pearson_r = r_vec[miss], n_sample = n_sample[miss],
    reverse_pearson_r = reverse[miss]
  )
  fb_cols <- intersect(
    c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "g_ci_lo", "g_ci_up",
      "r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up"),
    intersect(colnames(es), colnames(pr))
  )
  es[miss, fb_cols] <- pr[, fb_cols]
  # the copied rows carry the quantiles of the Pearson route, as the CI-width check of
  # summary() reads them (interface I-A6 of the second round of the broad audit of 59f8bb0;
  # `miss` holds the row indices, `pr` one row per index)
  es <- .ci_crit_copy(es, pr, miss, seq_len(nrow(pr)))

  # The estimand changes here, so the message says so. The reconstructed path returns the
  # tetrachoric correlation of the two latent continua, typically 1.5x-3.2x the supplied
  # phi, whereas this fallback returns phi itself. Which one a row receives depends only
  # on whether the user happened to record n_cases and n_exp, and both rows carry the
  # same info_used. A single call producing both therefore mixes two different
  # correlations in one column, and phi is additionally not comparable across studies
  # with different margins (see ?convert_df).
  .mixed <- any(!is.na(es$r[-miss]))
  .notify_once(
    paste0(if (.mixed) "phi_estimand_mixed" else "phi_estimand_fallback", "_", fn),
    if (.mixed) {
      paste0(
        fn, "(): this call returned two different correlation estimands. ",
        length(miss), " row(s) lack a group size or an outcome margin, so their 2x2 ",
        "table could not be reconstructed and R/Z are ", quantity, ". The remaining rows ",
        "have R/Z as the tetrachoric correlation derived from the reconstructed ",
        "table, which is typically 1.5-3x larger. Both are reported as ",
        "info_used = '", info, "'. Do not pool them together: supply the margins of the ",
        "table for every row, or analyse the two groups separately. See ?", fn, ".")
    } else {
      paste0(
        fn, "(): the 2x2 table could not be reconstructed, because it needs one group ",
        "size ('n_exp' or 'n_nexp'), one outcome margin ('n_cases' or 'n_controls') and ",
        "the total ('n_sample', or the two members of a pair). R and Z are ", quantity,
        ", not the tetrachoric correlation returned when the table is available. phi is ",
        "bounded by the margins and is not comparable across studies with different event ",
        "rates (see ?convert_df). OR, RR and NNT need the margins and are NA. Supply them ",
        "to obtain the tetrachoric instead.")
    })

  es
}

#' Convert a phi coefficient
#'
#' Rebuilds the 2x2 table from a phi coefficient and the margins of the table, then computes
#' the effect sizes as [es_from_2x2()] does
#'
#' @param phi Value of the phi coefficient
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_exp Number of participants in the exposed group
#' @param reverse_phi If `TRUE`, the direction of the effect sizes is reversed
#' @param n_nexp Number of participants in the non-exposed group
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#'
#' @details
#' The function rebuilds the 2x2 table from the phi coefficient and the margins (Viechtbauer,
#' 2023), then computes the effect sizes as [es_from_2x2()]. The odds ratio (OR), risk
#' ratio (RR), risk difference (RD) and number needed to treat (NNT) come from that table.
#'
#' The Cohen's d (D), the Hedges' g (G) and the correlations (R, Z) come from the rebuilt
#' table too, so R and Z are tetrachoric correlations, not the phi coefficient. The
#' tetrachoric correlation needs the suggested package mvtnorm. Without it, R and Z are `NA`
#' (with a message).
#'
#' ## Without the margins
#' The table cannot be rebuilt without one group size, one of `n_cases` and `n_controls`, and
#' the total of the table. The phi coefficient is then taken as a Pearson correlation and
#' passed to [es_from_pearson_r()]
#' \deqn{r = phi \qquad r\_se = \frac{1 - r^2}{\sqrt{n\_sample - 1}} \qquad z\_se = \frac{1}{\sqrt{n\_sample - 3}}}
#'
#' D and G then come from R as in [es_from_pearson_r()], with the groups taken as balanced.
#' The OR, RR, RD and NNT are `NA`.
#'
#' With the margins, a phi coefficient outside the range they allow describes no table and
#' gives no effect size. A margin of 0 (no cases, no controls or an empty group) leaves no
#' association to measure, so the row gives no effect size (with a warning).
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
#'  \code{natural effect size measure} \tab OR + RR + RD + NNT\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Phi or chi-square'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Viechtbauer (2023). Accessed at https://wviechtb.github.io/metafor/reference/conv.2x2.html.
#'
#' @export es_from_phi
#'
#' @md
#'
#' @examples
#' es_from_phi(phi = 0.3, n_sample = 120, n_cases = 20, n_exp = 40)
es_from_phi <- function(phi, n_cases, n_exp,
                        n_sample,
                        reverse_phi, n_nexp, n_controls) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("phi", "n_cases", "n_exp", "n_sample", "n_nexp",
                        "n_controls"), environment(), "es_from_phi")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  if (missing(reverse_phi)) reverse_phi <- FALSE
  reverse_phi <- .read_flag_argument(reverse_phi, "reverse_phi", "es_from_phi")

  if (missing(n_sample)) n_sample <- rep(NA, length(phi))
  if (missing(n_exp)) n_exp <- rep(NA, length(phi))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(phi))
  if (missing(n_cases)) n_cases <- rep(NA, length(phi))
  if (missing(n_controls)) n_controls <- rep(NA, length(phi))
  # the reverse flag is recycled with the other per-row arguments: a vector flag beside
  # a scalar phi was refused (audit 2026-11-02b, MAIN-02)
  .a <- .recycle_rows(list(phi = phi, n_sample = n_sample, n_exp = n_exp, n_cases = n_cases,
                           reverse_phi = reverse_phi, n_nexp = n_nexp, n_controls = n_controls),
                      .n_rows(phi, n_sample, n_exp, n_cases, reverse_phi, n_nexp, n_controls),
                      "es_from_phi")
  list2env(.a, environment())

  if (length(reverse_phi) == 1) reverse_phi = c(rep(reverse_phi, length(phi)))
  if (length(reverse_phi) != length(phi)) stop("The length of the 'reverse_phi' argument is incorrectly specified.")

  # A phi coefficient is a correlation and must lie in [-1, 1]; metafor::conv.2x2()
  # raises an error rather than a warning on |phi| > 1, which would abort an entire
  # convert_df() run over the other (valid) rows. Guard here so a single out-of-range
  # value degrades to an all-NA row (the package's one-bad-cell-cannot-abort contract).
  # convert_df()'s Tier-1 validation already NA's such values under correct_inputs =
  # TRUE; this is the backstop for direct es_from_phi() calls.
  phi_valid <- phi
  phi_valid[!is.na(phi_valid) & abs(phi_valid) > 1] <- NA_real_

  # the margins of the table by the rule of the package, and the total of the table
  # (.phi_margins(), I-1 of the broad audit of 59f8bb0, hF-01, hC-08)
  mg <- .phi_margins(n_exp, n_nexp, n_cases, n_controls, n_sample,
                     has_stat = !is.na(phi), fn = "es_from_phi")
  n_sample <- mg$n_sample
  cont_table <- .conv_2x2_guarded(
    ri = phi_valid, ni = n_sample,
    n1i = mg$n_exp, n2i = mg$n_cases
  )
  bad_margins <- attr(cont_table, "bad_margins")
  es <- es_from_2x2(
    n_cases_exp = cont_table$ai,
    n_controls_exp = cont_table$bi,
    n_cases_nexp = cont_table$ci,
    n_controls_nexp = cont_table$di,
    reverse_2x2 = reverse_phi
  )

  # Rows where the 2x2 table could not be reconstructed, because n_cases or n_exp is
  # missing, so conv.2x2() returns NA cells and OR/RR/NNT are NA. The gate keys on the
  # CAUSE (no rebuilt table), not on the symptom (es$r is NA): es$r is also NA when the
  # tetrachoric solve is unavailable for an unrelated reason -- notably a missing
  # 'mvtnorm', which is CRAN's noSuggests flavour and any plain
  # install.packages("metafor"), since mvtnorm is a Suggests of metafor rather than an
  # Imports. On the old symptom gate such a row fell back even though its margins WERE
  # supplied, overwriting the d/g that came correctly from the reconstructed table's log
  # OR and never needed mvtnorm at all (d fell 0.8897 -> 0.4962, -44%), under a message
  # asserting a cause that was false. A rebuilt row now keeps its 2x2-derived estimates
  # and leaves r/z as NA, with .tet_r()'s mvtnorm notice standing alone.
  # The fallback is for rows whose margins are MISSING, which is what its message
  # says. A row that carries both margins and still has no table is a phi the margins
  # cannot attain (max |phi| = 0.33 at n_exp = 10, n_cases = 50, N = 100, say) or a
  # margin larger than N: a quadruple that describes no 2x2 table, i.e. the same
  # transcription-error signature V7 catches for cell triples. Such a row used to be
  # converted as a Pearson r under a message asserting its margins were missing, and
  # reached summary() as an ordinary d (1.10, se 0.15) with no flag; it now stays NA,
  # and convert_df()'s Tier-1 check names the bound.
  # The margins are missing when one member of a pair, or the total, is not known once the
  # rule has completed them (.phi_margins()); a margin of 0 is not a missing one (hC-08).
  rebuilt <- !is.na(cont_table$ai)
  margins_missing <- mg$missing
  miss <- which(!rebuilt & margins_missing & !bad_margins &
                  !is.na(phi) & !is.na(n_sample) & abs(phi) < 1)
  es <- .phi_family_fallback(
    es, r_vec = phi, n_sample = n_sample, reverse = reverse_phi, miss = miss,
    fn = "es_from_phi", quantity = "the phi coefficient itself", info = "phi"
  )

  es$info_used <- "phi"
  # the empty cell of the table rebuilt above, NA on the rows read as a Pearson r (I-G1)
  attr(es, "table_empty_cell") <- .table_empty_cell(cont_table)

  return(es)
}

#' Convert a chi-square statistic
#'
#' Converts a chi-square statistic into a phi coefficient, then computes the effect sizes as
#' [es_from_phi()] does
#'
#' @param chisq Chi-square statistic, with one degree of freedom
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param yates_chisq Whether the chi-square used the Yates continuity correction, one
#'   logical value or one per row. Missing values count as `FALSE`
#' @param reverse_chisq If `TRUE`, the association is negative, with fewer events among the
#'   exposed than their share of the sample. A chi-square has no sign, so this flag gives
#'   the direction (see Details)
#'
#' @details
#' The function converts the chi-square into a phi coefficient (Lipsey and Wilson, 2001),
#' then computes the effect sizes as [es_from_phi()]
#' \deqn{phi = \sqrt{\frac{chisq}{n\_sample}}}
#'
#' With `yates_chisq = TRUE`, the chi-square is taken as Yates-corrected when the 2x2 table
#' is rebuilt.
#'
#' ## Direction
#' A chi-square has no sign, so with the margins it matches two tables, one with a positive
#' association and one with a negative association. The positive one is rebuilt by default.
#'
#' `reverse_chisq = TRUE` gives the chi-square a negative sign before the table is rebuilt,
#' as `metafor::conv.2x2()` reads a signed `x2i`. The table of the negative association is
#' then used, and its effect sizes are reported as they are.
#'
#' With balanced margins the two tables mirror each other, and this equals flipping the
#' effect sizes. With unequal margins it does not.
#'
#' For example, with `n_sample = 200`, `n_exp = 50` and `n_cases = 80`, `chisq = 40.1` with
#' `reverse_chisq = TRUE` rebuilds the table with 1 case and 49 controls among the exposed
#' (79 and 71 among the non-exposed), an OR of 0.018. Flipping the positive table (39 and 11
#' among the exposed, 41 and 109 among the non-exposed) would give 0.106, as if the group of
#' 50 had 78% events rather than 2%.
#'
#' A signed phi, `phi = -sqrt(chisq / n_sample)`, entered with the same margins in
#' [es_from_phi()], gives the same table.
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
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
#'  \code{natural effect size measure} \tab OR + RR + RD + NNT\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Phi or chi-square'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_chisq
#'
#' @md
#'
#' @examples
#' es_from_chisq(chisq = 4.21, n_sample = 78, n_cases = 51, n_exp = 50)
es_from_chisq <- function(chisq, n_sample, n_cases, n_exp,
                          yates_chisq = FALSE,
                          reverse_chisq,
                          n_nexp, n_controls) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("chisq", "n_sample", "n_cases", "n_exp", "n_nexp",
                        "n_controls"), environment(), "es_from_chisq")) {
    return(.route_empty(sys.function(), environment()))
  }
  .es_from_chisq_core(chisq = chisq, n_sample = n_sample, n_cases = n_cases, n_exp = n_exp,
                      yates_chisq = yates_chisq, reverse_chisq = reverse_chisq,
                      n_nexp = n_nexp, n_controls = n_controls,
                      caller = "es_from_chisq", info = "chisq")
}

# The computation of es_from_chisq(), which es_from_chisq_pval() calls too. `caller` and `info`
# name the exported route in the messages and the fallback row (the function and the info_used
# its row came from). They were two arguments of es_from_chisq() itself, `.caller` and `.info`,
# which an exported function should not carry (tM-05 of the submission audit of 2.0.2). An
# argument left out of the route reaches this function as missing.
.es_from_chisq_core <- function(chisq, n_sample, n_cases, n_exp, yates_chisq, reverse_chisq,
                                n_nexp, n_controls, caller, info) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03);
  # es_from_chisq_pval() delegates here
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  if (missing(n_sample)) n_sample <- rep(NA, length(chisq))
  if (missing(n_exp)) n_exp <- rep(NA, length(chisq))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(chisq))
  if (missing(n_cases)) n_cases <- rep(NA, length(chisq))
  if (missing(n_controls)) n_controls <- rep(NA, length(chisq))
  if (missing(reverse_chisq)) reverse_chisq <- FALSE
  # the reverse flag and yates_chisq are recycled with the other per-row arguments: a
  # vector flag beside a scalar chi-square was refused (audit 2026-11-02b, MAIN-02).
  # yates_chisq does not set the number of rows, so a mismatch names it.
  .a <- .recycle_rows(list(chisq = chisq, n_sample = n_sample, n_exp = n_exp, n_cases = n_cases,
                           reverse_chisq = reverse_chisq, yates_chisq = yates_chisq,
                           n_nexp = n_nexp, n_controls = n_controls),
                      .n_rows(chisq, n_sample, n_exp, n_cases, reverse_chisq, n_nexp,
                              n_controls),
                      caller)
  list2env(.a, environment())
  reverse_chisq <- .read_flag_argument(reverse_chisq, "reverse_chisq", "es_from_chisq")

  if (length(reverse_chisq) == 1) reverse_chisq = c(rep(reverse_chisq, length(chisq)))
  if (length(reverse_chisq) != length(chisq)) stop("The length of the 'reverse_chisq' argument is incorrectly specified.")

  if (length(yates_chisq) == 1) yates_chisq <- rep(yates_chisq, length(chisq))
  if (length(yates_chisq) != length(chisq)) stop("The length of the 'yates_chisq' argument is incorrectly specified.")
  yates_chisq[is.na(yates_chisq)] <- FALSE
  # A chi-square is non-negative. metafor::conv.2x2() reads the SIGN of x2i as the
  # direction of association, so a negative value (impossible, and only Tier-1 guards
  # it inside convert_df()) was converted as a negative association on a direct call
  # while the no-margin fallback returned NA for the same input. Direction is
  # reverse_chisq's job; the value itself is refused.
  chisq[!is.na(chisq) & chisq < 0] <- NA_real_

  # The direction has to be given to the chi-square BEFORE the table is rebuilt. With its
  # margins, a chi-square admits two tables, one per sign of the association, and with
  # unequal margins they are not mirror images: chisq = 40.1 on n_exp = 50, n_cases = 80,
  # N = 200 is (39, 11, 41, 109) or (1, 49, 79, 71), OR 9.43 or 0.018. Flipping the
  # effect sizes of the positive table afterwards returned OR 0.106 with the positive
  # table's SE (0.387 instead of 1.02) -- the OR of a design whose 50-person arm had 78%
  # events, not 2% (audit 2026-09-23, BR2). metafor::conv.2x2() reads a negative x2i as a
  # negative association, so reverse_chisq signs the statistic, and the rebuilt table,
  # which then carries the direction itself, is not flipped a second time. With balanced
  # margins the two tables mirror each other and nothing changes.
  # the margins of the table by the rule of the package, and the total of the table
  # (.phi_margins(), I-1 of the broad audit of 59f8bb0, hF-01, hC-08)
  mg <- .phi_margins(n_exp, n_nexp, n_cases, n_controls, n_sample,
                     has_stat = !is.na(chisq), fn = caller)
  n_sample <- mg$n_sample
  cont_table <- .conv_2x2_guarded(
    x2i = ifelse(reverse_chisq, -chisq, chisq), ni = n_sample,
    n1i = mg$n_exp, n2i = mg$n_cases,
    correct = yates_chisq
  )
  bad_margins <- attr(cont_table, "bad_margins")

  es <- es_from_2x2(
    n_cases_exp = cont_table$ai,
    n_controls_exp = cont_table$bi,
    n_cases_nexp = cont_table$ci,
    n_controls_nexp = cont_table$di,
    reverse_2x2 = rep(FALSE, length(chisq))
  )

  # Rows where the 2x2 table could not be reconstructed, because n_cases or n_exp is
  # missing. For a 1-df chi-square, phi = sqrt(chisq / n) is the Pearson correlation of
  # the two binary variables; its sign is not identified by chisq alone, so it is taken
  # positive and flipped by reverse_chisq. Same cause-based gate as es_from_phi() (see
  # the note there), and now the same disclosure: the estimand switch is identical, and
  # this entry point was silent about it for a release.
  r_chi <- suppressWarnings(sqrt(chisq / n_sample))
  rebuilt <- !is.na(cont_table$ai)
  margins_missing <- mg$missing   # see es_from_phi()
  miss <- which(!rebuilt & margins_missing & !bad_margins &
                  !is.na(r_chi) & is.finite(r_chi) & r_chi < 1 & !is.na(n_sample))
  es <- .phi_family_fallback(
    es, r_vec = r_chi, n_sample = n_sample, reverse = reverse_chisq, miss = miss,
    # Labels come from the caller: es_from_chisq_pval() delegates here, and a message
    # naming es_from_chisq()/"chisq" would send the reader to a function and an
    # info_used its row never used.
    fn = caller, quantity = "phi = sqrt(chisq/n) itself", info = info
  )

  es$info_used <- "chisq"
  # the empty cell of the table rebuilt above, NA on the rows read as a Pearson r (I-G1)
  attr(es, "table_empty_cell") <- .table_empty_cell(cont_table)

  return(es)
}

#' Convert the p-value of a chi-square test
#'
#' Converts the p-value of a chi-square test into the chi-square it implies, then computes
#' the effect sizes as [es_from_chisq()] does
#'
#' @param chisq_pval P-value of a chi-square test with one degree of freedom
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param yates_chisq Whether the chi-square used the Yates continuity correction, one
#'   logical value or one per row. Missing values count as `FALSE`
#' @param reverse_chisq_pval If `TRUE`, the association is negative, with fewer events among
#'   the exposed than their share of the sample (see [es_from_chisq()])
#'
#' @details
#' The function converts the p-value into the chi-square it implies (Lipsey and Wilson,
#' 2001, section 3.12), then computes the effect sizes as [es_from_chisq()]
#' \deqn{chisq = qchisq(chisq\_pval, df = 1, lower.tail = FALSE)}
#'
#' With `yates_chisq = TRUE`, the chi-square is taken as Yates-corrected when the 2x2 table
#' is rebuilt. `reverse_chisq_pval = TRUE` gives the chi-square a negative sign before the
#' table is rebuilt, as `reverse_chisq` does in [es_from_chisq()].
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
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
#'  \code{natural effect size measure} \tab OR + RR + RD + NNT\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Phi or chi-square'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_chisq_pval
#'
#' @md
#'
#' @examples
#' es_from_chisq_pval(chisq_pval = 0.2, n_sample = 42, n_exp = 25, n_cases = 13)
es_from_chisq_pval <- function(chisq_pval, n_sample, n_cases, n_exp,
                               yates_chisq = FALSE,
                               reverse_chisq_pval, n_nexp, n_controls) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("chisq_pval", "n_sample", "n_cases", "n_exp", "n_nexp",
                        "n_controls"), environment(), "es_from_chisq_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # recycled here, so a length mismatch names the arguments of this route (MAIN-02)
  # (yates_chisq is recycled by es_from_chisq(), where it does not set the row count)
  .recycle_present_args(c("chisq_pval", "n_sample", "n_cases", "n_exp",
                          "reverse_chisq_pval", "n_nexp", "n_controls"),
                        environment(), "es_from_chisq_pval")
  if (missing(reverse_chisq_pval)) reverse_chisq_pval <- rep(FALSE, length(chisq_pval))
  reverse_chisq_pval <- .read_flag_argument(reverse_chisq_pval, "reverse_chisq_pval", "es_from_chisq_pval")
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(chisq_pval))
  if (missing(n_cases)) n_cases <- rep(NA_real_, length(chisq_pval))
  if (missing(n_exp)) n_exp <- rep(NA_real_, length(chisq_pval))
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, length(chisq_pval))
  if (missing(n_controls)) n_controls <- rep(NA_real_, length(chisq_pval))

  chisq_pval <- .pval_or_na(chisq_pval, se_from_ratio = FALSE)  # p <= 0 -> chisq = Inf -> NA
  chisq <- stats::qchisq(p = chisq_pval, df = 1, lower.tail = FALSE)

  es <- .es_from_chisq_core(
    chisq = chisq, n_sample = n_sample,
    yates_chisq = yates_chisq,
    n_cases = n_cases,
    n_exp = n_exp,
    reverse_chisq = reverse_chisq_pval,
    n_nexp = n_nexp, n_controls = n_controls,
    # so the phi-family fallback message names THIS entry point and this row's
    # info_used, not the function it happens to delegate through
    caller = "es_from_chisq_pval", info = "chisq_pval"
  )

  es$info_used <- "chisq_pval"
  # attr(es, "table_empty_cell") is the record es_from_chisq() made of the table it rebuilt from
  # the chi-square of this p-value (I-G1): it is kept, not computed again
  return(es)
}

# es_d <- .es_from_d(d = d, d_se = d_se, n_sample = n_sample,
#                    reverse = reverse_chisq)
# OR
# px = n_exp/n_sample
# py = n_cases/n_sample
# n_cases_exp = suppressWarnings(
#   n_sample * px * py *
#     sqrt((chisq * px * py * (1-px) * (1-py))/n_sample))
#
# n_controls_exp = n_exp - n_cases_exp
# n_cases_nexp = n_cases - n_cases_exp
# n_controls_nexp = n_sample - (n_cases_exp + n_controls_exp + n_cases_nexp)
#
# es = es_from_2x2(n_cases_exp = n_cases_exp, n_controls_exp = n_controls_exp,
#                  n_cases_nexp = n_cases_nexp, n_controls_nexp = n_controls_nexp,
#                  reverse_2x2 = reverse_chisq)
#
# col.es = which(colnames(es) %in% c("d", "d_se", "d_ci_lo", "d_ci_up",
#                                    "g", "g_se", "g_ci_lo", "g_ci_up"))
# col.esd = which(colnames(es_d) %in% c("d", "d_se", "d_ci_lo", "d_ci_up",
#                                    "g", "g_se", "g_ci_lo", "g_ci_up"))
#
# es[, col.es] <- es_d[, col.esd]
#
# #COR
# r = r_se = r_ci_lo = r_ci_up =
#   z = z_se = z_ci_lo = z_ci_up = rep(NA, length(chisq))
#
# dat_cor = data.frame(n_cases_exp = n_cases_exp, n_controls_exp = n_controls_exp,
#                      n_cases_nexp = n_cases_nexp, n_controls_nexp = n_controls_nexp,
#                      n_sample = n_sample, reverse_chisq = reverse_chisq,
#                      chisq = chisq, chisq_to_cor = chisq_to_cor)
#
# nn_miss = which(
#   (!is.na(n_cases_exp) & !is.na(n_controls_exp) & !is.na(n_cases_nexp) & !is.na(n_controls_nexp)) |
#     (!is.na(chisq) & !is.na(n_sample))
# )
#
# if (length(nn_miss) != 0) {
#   cor = t(mapply(.chi_to_cor,
#                  chisq = dat_cor$chisq[nn_miss],
#                  n_sample = dat_cor$n_sample[nn_miss],
#                  n_cases_exp = dat_cor$n_cases_exp[nn_miss],
#                  n_controls_exp = dat_cor$n_controls_exp[nn_miss],
#                  n_cases_nexp = dat_cor$n_cases_nexp[nn_miss],
#                  n_controls_nexp = dat_cor$n_controls_nexp[nn_miss],
#                  reverse_chisq = dat_cor$reverse_chisq[nn_miss],
#                  chisq_to_cor = dat_cor$chisq_to_cor[nn_miss]))
#
#   r[nn_miss] = cor[, 1]
#   r_se[nn_miss] = sqrt(cor[, 2])
#   r_ci_lo[nn_miss] = cor[, 3]
#   r_ci_up[nn_miss] = cor[, 4]
#   z[nn_miss] = cor[, 5]
#   z_se[nn_miss] = sqrt(cor[, 6])
#   z_ci_lo[nn_miss] = cor[, 7]
#   z_ci_up[nn_miss] = cor[, 8]
# }
#
# col = which(colnames(es) %in% c("r", "r_se", "r_ci_lo", "r_ci_up",
#                                 "z", "z_se", "z_ci_lo", "z_ci_up"))
# es[, col] <- cbind(r, r_se, r_ci_lo, r_ci_up,
#                   z, z_se, z_ci_lo, z_ci_up)







# es_d <- .es_from_d(d = d, d_se = d_se, n_sample = n_sample, reverse = reverse_phi)

# px = n_exp/n_sample
# py = n_cases/n_sample
# n_cases_exp = n_sample * suppressWarnings(px*py + phi*sqrt(px*py*(1-px)*(1-py)))
# n_controls_exp = n_exp - n_cases_exp
# n_cases_nexp = n_cases - n_cases_exp
# n_controls_nexp = n_sample - (n_cases_exp + n_controls_exp + n_cases_nexp)
#
# es = es_from_2x2(n_cases_exp = n_cases_exp, n_controls_exp = n_controls_exp,
#                  n_cases_nexp = n_cases_nexp, n_controls_nexp = n_controls_nexp,
#                  reverse_2x2 = reverse_phi)
# col.es = which(colnames(es) %in% c("d", "d_se", "d_ci_lo", "d_ci_up",
#                                    "g", "g_se", "g_ci_lo", "g_ci_up"))
# col.esd = which(colnames(es_d) %in% c("d", "d_se", "d_ci_lo", "d_ci_up",
#                                       "g", "g_se", "g_ci_lo", "g_ci_up"))
#
# es[, col.es] <- es_d[, col.esd]
# #COR
# r = r_se = r_ci_lo = r_ci_up =
# z = z_se = z_ci_lo = z_ci_up = rep(NA, length(phi))
#
# dat_cor = data.frame(n_cases_exp = n_cases_exp, n_controls_exp = n_controls_exp,
#                      n_cases_nexp = n_cases_nexp, n_controls_nexp = n_controls_nexp,
#                      n_sample = n_sample, reverse_phi = reverse_phi,
#                      phi = phi, phi_to_cor = phi_to_cor)
#
# nn_miss = which(
#   (!is.na(n_cases_exp) & !is.na(n_controls_exp) & !is.na(n_cases_nexp) & !is.na(n_controls_nexp)) |
#     (!is.na(phi) & !is.na(n_sample))
# )
#
# if (length(nn_miss) != 0) {
#   cor = t(mapply(.phi_to_cor,
#                  phi = dat_cor$phi[nn_miss],
#                  n_sample = dat_cor$n_sample[nn_miss],
#                  n_cases_exp = dat_cor$n_cases_exp[nn_miss],
#                  n_controls_exp = dat_cor$n_controls_exp[nn_miss],
#                  n_cases_nexp = dat_cor$n_cases_nexp[nn_miss],
#                  n_controls_nexp = dat_cor$n_controls_nexp[nn_miss],
#                  reverse_phi = dat_cor$reverse_phi[nn_miss],
#                  phi_to_cor = dat_cor$phi_to_cor[nn_miss]))
#
#   r[nn_miss] = cor[, 1]
#   r_se[nn_miss] = sqrt(cor[, 2])
#   r_ci_lo[nn_miss] = cor[, 3]
#   r_ci_up[nn_miss] = cor[, 4]
#   z[nn_miss] = cor[, 5]
#   z_se[nn_miss] = sqrt(cor[, 6])
#   z_ci_lo[nn_miss] = cor[, 7]
#   z_ci_up[nn_miss] = cor[, 8]
# }
#
# col = which(colnames(es) %in% c("r", "r_se", "r_ci_lo", "r_ci_up",
#                                 "z", "z_se", "z_ci_lo", "z_ci_up"))
# es[, col] <- cbind(r, r_se, r_ci_lo, r_ci_up,
#                    z, z_se, z_ci_lo, z_ci_up)

