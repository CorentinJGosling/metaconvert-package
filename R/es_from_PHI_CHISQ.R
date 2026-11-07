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
        length(miss), " row(s) lack n_cases / n_exp, so their 2x2 table could not be ",
        "reconstructed and R/Z are ", quantity, "; the remaining rows ",
        "have R/Z as the tetrachoric correlation derived from the reconstructed ",
        "table, which is typically 1.5-3x larger. Both are reported as ",
        "info_used = '", info, "'. Do not pool them together: supply n_cases and n_exp ",
        "for every row, or analyse the two groups separately. See ?", fn, ".")
    } else {
      paste0(
        fn, "(): n_cases / n_exp are missing, so the 2x2 table could not be ",
        "reconstructed. R and Z are ", quantity, ", not the tetrachoric ",
        "correlation returned when the table is available. phi is bounded by the ",
        "margins and is not comparable across studies with different event rates ",
        "(see ?convert_df). OR, RR and NNT need the margins and are NA. Supply ",
        "n_cases and n_exp to obtain the tetrachoric instead.")
    })

  es
}

#' Convert a phi value to several effect size measures
#'
#' @param phi phi value
#' @param n_sample total number of participants in the sample
#' @param n_cases total number of cases/events
#' @param n_exp total number of participants in the exposed group
#' @param reverse_phi a logical value indicating whether the direction of generated effect sizes should be flipped.
#'
#' @details
#' This function computes an odds ratio (OR), risk ratio (RR), risk difference (RD) and number
#' needed to treat (NNT) from the phi coefficient, the total number of participants,
#' the total number of cases and the total number of people exposed.
#' Cohen's d (D), Hedges' g (G) and the correlation coefficients (R/Z) are then derived
#' from the reconstructed 2x2 table (see \code{\link{es_from_2x2}()}); the R/Z are
#' therefore tetrachoric correlations, not the phi coefficient itself. When the table
#' cannot be reconstructed, D, G, R and Z are obtained by treating the phi coefficient
#' as a Pearson correlation (see below).
#'
#' The tetrachoric correlation of the rebuilt table requires the suggested package
#' 'mvtnorm'. Without it, R and Z are returned as `NA` with a message; the other measures
#' are unaffected.
#'
#' To estimate the OR, RR and NNT,
#' this function reconstructs a 2x2 table (using the approach proposed by Viechtbauer, 2023).
#'
#' Then, the calculations of the \code{\link{es_from_2x2}()} function are applied.
#'
#' To estimate D, G and the correlation coefficients (R/Z) when the 2x2 table cannot be
#' reconstructed (e.g., the number of cases or exposed participants is missing), the phi
#' coefficient, which is the Pearson correlation of the two binary variables, is
#' treated directly as a correlation coefficient and passed to
#' \code{\link{es_from_pearson_r}()}. This yields R and Z with their standard large-sample
#' sampling variances,
#' \deqn{r = phi, \quad r\_se = \frac{1 - r^2}{\sqrt{n\_sample - 1}}}
#' \deqn{z = atanh(r), \quad z\_se = \frac{1}{\sqrt{n\_sample - 3}}}
#' and D and G are then obtained from R exactly as in \code{\link{es_from_pearson_r}()}
#' (the R to D step assumes balanced groups). In this situation the OR, RR and NNT require
#' the 2x2 margins and are returned as NA.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @export es_from_phi
#'
#' @md
#'
#' @examples
#' es_from_phi(phi = 0.3, n_sample = 120, n_cases = 20, n_exp = 40)
es_from_phi <- function(phi, n_cases, n_exp,
                        n_sample,
                        reverse_phi) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (missing(reverse_phi)) reverse_phi <- FALSE
  reverse_phi[is.na(reverse_phi)] <- FALSE

  if (missing(n_sample)) n_sample <- rep(NA, length(phi))
  if (missing(n_exp)) n_exp <- rep(NA, length(phi))
  if (missing(n_cases)) n_cases <- rep(NA, length(phi))
  # the reverse flag is recycled with the other per-row arguments: a vector flag beside
  # a scalar phi was refused (audit 2026-11-02b, MAIN-02)
  .a <- .recycle_rows(list(phi = phi, n_sample = n_sample, n_exp = n_exp, n_cases = n_cases,
                           reverse_phi = reverse_phi),
                      .n_rows(phi, n_sample, n_exp, n_cases, reverse_phi), "es_from_phi")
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

  cont_table <- .conv_2x2_guarded(
    ri = phi_valid, ni = n_sample,
    n1i = n_exp, n2i = n_cases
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
  rebuilt <- !is.na(cont_table$ai)
  margins_missing <- is.na(n_cases) | is.na(n_exp)
  miss <- which(!rebuilt & margins_missing & !bad_margins &
                  !is.na(phi) & !is.na(n_sample) & abs(phi) < 1)
  es <- .phi_family_fallback(
    es, r_vec = phi, n_sample = n_sample, reverse = reverse_phi, miss = miss,
    fn = "es_from_phi", quantity = "the phi coefficient itself", info = "phi"
  )

  es$info_used <- "phi"

  return(es)
}

#' Convert a chi-square value to several effect size measures
#'
#' @param chisq value of the chi-squared
#' @param n_sample total number of participants in the sample
#' @param n_cases total number of cases/events
#' @param n_exp total number of participants in the exposed group
#' @param yates_chisq logical value (or vector of length \code{length(chisq)})
#'   indicating whether the chi-square has been performed using Yates' correction
#'   for continuity. When a vector is supplied, each row is back-transformed using
#'   its own setting. Missing values are treated as \code{FALSE}.
#' @param reverse_chisq logical; \code{TRUE} if the association is negative (the exposed group had fewer events than its share of the sample). A chi-square has no sign, so this is how the direction enters: the table is then rebuilt with a negative association (see Details).
#' @param .caller,.info for internal use; leave them at their defaults.
#'
#' @details
#' This function converts a chi-square value (with one degree of freedom)
#' into a phi coefficient (Lipsey and Wilson, 2001):
#' \deqn{phi = \sqrt{\frac{chisq}{n\_sample}}}
#' and then converts it to other effect size measures exactly as in
#' \code{\link{es_from_phi}()} (including the correlation-based R/Z/D/G fallback with
#' standard sampling variances when the 2x2 table cannot be reconstructed).
#'
#' If \code{yates_chisq = TRUE}, the chi-square value is read as Yates-corrected when the
#' 2x2 table is rebuilt; with a vector, this is applied row by row.
#'
#' As in [es_from_phi()], the tetrachoric correlation of the rebuilt table requires the
#' suggested package 'mvtnorm'; without it, R and Z are returned as `NA` with a message.
#'
#' A chi-square has no sign, so with the margins it
#' matches two tables: one with a positive association (more events among the exposed
#' than their share of the sample) and one with a negative association. By default the
#' positive one is rebuilt. `reverse_chisq = TRUE` gives the chi-square a negative sign
#' before the table is rebuilt (as `metafor::conv.2x2()` reads a signed `x2i`), so the
#' negative-association table is used and its effect sizes are reported as they are.
#' With balanced margins the two tables mirror each other, and this equals flipping the
#' effect sizes; with unequal margins it does not. For example, with `n_exp = 50` and
#' `n_cases = 80`, `chisq = 40.1` with `reverse_chisq = TRUE` rebuilds the table
#' (1, 49, 79, 71) and returns its OR of 0.018, whereas flipping the positive table
#' (39, 11, 41, 109) would give 0.106, the OR of a study whose 50-person arm had 78%
#' events rather than 2%. A signed phi, `phi = -sqrt(chisq / n_sample)`, entered with the
#' same margins in [es_from_phi()], gives the same table.
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                          .caller = "es_from_chisq", .info = "chisq") {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03);
  # es_from_chisq_pval() delegates here
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (missing(n_sample)) n_sample <- rep(NA, length(chisq))
  if (missing(n_exp)) n_exp <- rep(NA, length(chisq))
  if (missing(n_cases)) n_cases <- rep(NA, length(chisq))
  if (missing(reverse_chisq)) reverse_chisq <- FALSE
  # the reverse flag and yates_chisq are recycled with the other per-row arguments: a
  # vector flag beside a scalar chi-square was refused (audit 2026-11-02b, MAIN-02).
  # yates_chisq does not set the number of rows, so a mismatch names it.
  .a <- .recycle_rows(list(chisq = chisq, n_sample = n_sample, n_exp = n_exp, n_cases = n_cases,
                           reverse_chisq = reverse_chisq, yates_chisq = yates_chisq),
                      .n_rows(chisq, n_sample, n_exp, n_cases, reverse_chisq),
                      .caller)
  list2env(.a, environment())
  reverse_chisq[is.na(reverse_chisq)] <- FALSE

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
  cont_table <- .conv_2x2_guarded(
    x2i = ifelse(reverse_chisq, -chisq, chisq), ni = n_sample,
    n1i = n_exp, n2i = n_cases,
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
  margins_missing <- is.na(n_cases) | is.na(n_exp)   # see es_from_phi()
  miss <- which(!rebuilt & margins_missing & !bad_margins &
                  !is.na(r_chi) & is.finite(r_chi) & r_chi < 1 & !is.na(n_sample))
  es <- .phi_family_fallback(
    es, r_vec = r_chi, n_sample = n_sample, reverse = reverse_chisq, miss = miss,
    # Labels come from the caller: es_from_chisq_pval() delegates here, and a message
    # naming es_from_chisq()/"chisq" would send the reader to a function and an
    # info_used its row never used.
    fn = .caller, quantity = "phi = sqrt(chisq/n) itself", info = .info
  )

  es$info_used <- "chisq"

  return(es)
}

#' Convert a p-value of a chi-square to several effect size measures
#'
#' @param chisq_pval p-value of a chi-square coefficient
#' @param n_sample total number of participants in the sample
#' @param n_cases total number of cases/events
#' @param n_exp total number of participants in the exposed group
#' @param yates_chisq logical value (or vector of length \code{length(chisq_pval)})
#'   indicating whether the chi-square has been performed using Yates' correction
#'   for continuity. When a vector is supplied, each row is back-transformed using
#'   its own setting. Missing values are treated as \code{FALSE}.
#' @param reverse_chisq_pval logical; \code{TRUE} if the association is negative (the exposed group had fewer events than its share of the sample): the table is then rebuilt with a negative association (see \code{\link{es_from_chisq}}).
#'
#' @details
#' This function converts the p-value of a chi-square test with one degree of freedom
#' into the chi-square value it implies (Section 3.12 in Lipsey and Wilson, 2001):
#' \deqn{chisq = qchisq(chisq\_pval, df = 1, lower.tail = FALSE)}
#'
#' If \code{yates_chisq = TRUE}, the chi-square value is read as Yates-corrected when the
#' 2x2 table is rebuilt; with a vector, this is applied row by row.
#'
#' Then, the chisq coefficient is converted to other effect size measures (see \code{\link{es_from_chisq}}).
#' As in [es_from_phi()], the tetrachoric correlation of the rebuilt table requires the
#' suggested package 'mvtnorm'; without it, R and Z are returned as `NA` with a message.
#' As there, \code{reverse_chisq_pval = TRUE} gives the chi-square a negative sign before
#' the 2x2 table is reconstructed, so a negative association with unequal margins yields
#' its own table rather than the mirror image of the positive one.
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                               reverse_chisq_pval) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # recycled here, so a length mismatch names the arguments of this route (MAIN-02)
  # (yates_chisq is recycled by es_from_chisq(), where it does not set the row count)
  .recycle_present_args(c("chisq_pval", "n_sample", "n_cases", "n_exp",
                          "reverse_chisq_pval"),
                        environment(), "es_from_chisq_pval")
  if (missing(reverse_chisq_pval)) reverse_chisq_pval <- rep(FALSE, length(chisq_pval))
  reverse_chisq_pval[is.na(reverse_chisq_pval)] <- FALSE

  chisq_pval <- .pval_or_na(chisq_pval, se_from_ratio = FALSE)  # p <= 0 -> chisq = Inf -> NA
  chisq <- stats::qchisq(p = chisq_pval, df = 1, lower.tail = FALSE)

  es <- es_from_chisq(
    chisq = chisq, n_sample = n_sample,
    yates_chisq = yates_chisq,
    n_cases = n_cases,
    n_exp = n_exp,
    reverse_chisq = reverse_chisq_pval,
    # so the phi-family fallback message names THIS entry point and this row's
    # info_used, not the function it happens to delegate through
    .caller = "es_from_chisq_pval", .info = "chisq_pval"
  )

  es$info_used <- "chisq_pval"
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

