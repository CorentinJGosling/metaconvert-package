#' Convert a 2x2 table
#'
#' Computes the odds ratio, the risk ratio, the risk difference, the number needed to treat
#' and the tetrachoric correlation of a 2x2 table, with a Cohen's d and a Hedges' g
#' converted from the odds ratio
#'
#' @param n_cases_exp Number of cases or events in the exposed group
#' @param n_cases_nexp Number of cases or events in the non-exposed group
#' @param n_controls_exp Number of controls or participants without the event in the
#'   exposed group
#' @param n_controls_nexp Number of controls or participants without the event in the
#'   non-exposed group
#' @param table_2x2_to_cor Formula that gives a correlation from a 2x2 table. Only
#'   `"tetrachoric"` is available (see Details)
#' @param reverse_2x2 If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the odds ratio (OR), the risk ratio (RR), the risk difference (RD)
#' and the number needed to treat (NNT) of the table. The Cohen's d (D) and the Hedges' g
#' (G) are converted from the OR as in [es_from_or_se()], and the correlations (R, Z) are
#' the tetrachoric correlation of the table.
#'
#' When a cell is 0, 0.5 is added to every cell, as `metafor::escalc()` does by default.
#' The OR, RR, RD, NNT, D and G use the corrected table, and the tetrachoric correlation
#' uses the raw counts.
#'
#' ## Odds ratio and risk ratio
#' Both follow Box 6.4.a of the Cochrane Handbook
#' \deqn{logor = log(\frac{n\_cases\_exp / n\_cases\_nexp}{n\_controls\_exp / n\_controls\_nexp})}
#' \deqn{logor\_se = \sqrt{\frac{1}{n\_cases\_exp} + \frac{1}{n\_cases\_nexp} + \frac{1}{n\_controls\_exp} + \frac{1}{n\_controls\_nexp}}}
#' \deqn{logrr = log(\frac{n\_cases\_exp / n\_exp}{n\_cases\_nexp / n\_nexp})}
#' \deqn{logrr\_se = \sqrt{\frac{1}{n\_cases\_exp} - \frac{1}{n\_exp} + \frac{1}{n\_cases\_nexp} - \frac{1}{n\_nexp}}}
#'
#' ## Risk difference and NNT
#' The RD and the NNT follow Wen et al. (2005) and Altman (1998)
#' \deqn{pt = \frac{n\_cases\_exp}{n\_cases\_exp + n\_controls\_exp}}
#' \deqn{pc = \frac{n\_cases\_nexp}{n\_cases\_nexp + n\_controls\_nexp}}
#' \deqn{rd = pc - pt}
#' \deqn{rd\_se = \sqrt{\frac{pt(1-pt)}{n\_exp} + \frac{pc(1-pc)}{n\_nexp}}}
#' \deqn{nnt = \frac{1}{rd}}
#' \deqn{nnt\_se = \frac{rd\_se}{rd^2}}
#'
#' The interval of the NNT is `NA` when the interval of the RD crosses 0, because the NNT
#' interval is then made of two separate parts (Altman, 1998).
#'
#' The RD is the risk of the non-exposed group minus that of the exposed group, so a
#' protective exposure gives a positive RD. The same table gives an OR and an RR below 1,
#' because they divide the exposed group by the non-exposed one.
#'
#' `reverse_2x2` reverses every effect size of the row together (the OR, the RR, the RD and
#' the NNT).
#'
#' ## Tetrachoric correlation
#' The correlation is the tetrachoric correlation of metafor (`escalc(measure = "RTET")`),
#' computed on the raw counts. It matches metafor on every table.
#'
#' It needs the suggested package mvtnorm. Without it, R and Z are `NA` (with a message).
#'
#' On a table with a zero cell, r lies at -1 or 1 with a very large standard error, because
#' such counts cannot determine the correlation. For example,
#' `es_from_2x2(n_cases_exp = 0, n_controls_exp = 20, n_cases_nexp = 10, n_controls_nexp = 10)`
#' returns r = -1 with SE = 149.03, as metafor does.
#'
#' The Z columns and the bounds of R are then `NA`, because z = atanh(r) is infinite. Pool
#' the OR, RR or RD of such a table, not its r.
#'
#' On some such tables metafor gives no variance, and r is then `NA` too.
#'
#' A table with both off-diagonal cells at 0 gives r = 1 with a variance of exactly 0 in
#' metafor. metaConvert keeps r = 1 and sets `r_se`, the bounds of R and the Z columns to
#' `NA`, while the OR, RR and RD come from the corrected cells.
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
#'  \code{natural effect size measure} \tab OR + RR + NNT + RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Contingency (2x2) table or proportions'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @export es_from_2x2
#'
#' @references
#' Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Available from www.training.cochrane.org/handbook.
#'
#' Altman, D. G. (1998). Confidence intervals for the number needed to treat. BMJ, 317(7168), 1309-1312.
#'
#' Wen, L., Badgett, R., & Cornell, J. (2005). Number needed to treat: a descriptor for weighing therapeutic options. American Journal of Health-System Pharmacy, 62, 2031-2036.
#'
#' @examples
#' es_from_2x2(n_cases_exp = 467, n_cases_nexp = 22087, n_controls_exp = 261, n_controls_nexp = 8761)
es_from_2x2 <- function(n_cases_exp, n_cases_nexp,
                        n_controls_exp, n_controls_nexp,
                        table_2x2_to_cor = "tetrachoric", reverse_2x2) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_cases_exp", "n_cases_nexp", "n_controls_exp",
                        "n_controls_nexp"), environment(), "es_from_2x2")) {
    return(.route_empty(sys.function(), environment()))
  }
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp", "reverse_2x2"),
                        environment(), "es_from_2x2")
  if (missing(reverse_2x2)) reverse_2x2 <- rep(FALSE, length(n_cases_exp))
  reverse_2x2 <- .read_flag_argument(reverse_2x2, "reverse_2x2", "es_from_2x2")
  if (length(reverse_2x2) == 1) reverse_2x2 = c(rep(reverse_2x2, length(n_cases_exp)))
  if (length(reverse_2x2) != length(n_cases_exp)) stop("The length of the 'reverse_2x2' argument is incorrectly specified.")

  # case and spaces folded before the check (audit 2026-11-02b, C-11)
  table_2x2_to_cor <- .fold_option(table_2x2_to_cor)
  if (!all(table_2x2_to_cor %in% c("tetrachoric"))) {
    stop(paste0(
      "'",
      paste(unique(table_2x2_to_cor[!table_2x2_to_cor %in% c("tetrachoric")]),
            collapse = "', '"),
      "' not in tolerated values for the 'table_2x2_to_cor' argument. ",
      "The only possible input is 'tetrachoric'.\n",
      "  A 2x2 table is converted to a correlation by assuming both binary variables ",
      "are dichotomised continua, and estimating the correlation of those latent ",
      "variables. This is a deliberate restriction, not a temporary one (see ",
      "?convert_df). If your variables are genuinely dichotomous rather than ",
      "dichotomised, prefer a binary effect size (measure = 'logor', 'rr' or 'rd')."
    ), call. = FALSE)
  }

  # A cell count cannot be negative. The containment lives here rather than in the two
  # wrappers because es_from_2x2() is itself exported and equally exposed, and because
  # es_from_2x2_sum() (n_controls_exp = n_exp - n_cases_exp) and es_from_2x2_prop()
  # (the same after round(prop * n)) manufacture the impossible cell inside the route,
  # where no column-keyed Tier-1 check in convert_df() can see it. Guarding the parent
  # covers all three from the single audited place R/internal_guards.R calls for.
  #
  # Nothing else declines the row: the OR arm divides by the negative cell and goes
  # NaN, but the RR arm reads only the row margins -- rr = (a/n_exp)/(c/n_nexp) -- so it
  # emits a finite, correctly-signed, plausible-looking log risk ratio with a finite SE
  # and CI from a table that cannot exist, and the RD/NNT arm survives every mild
  # overshoot (41 cases of 40 -> rd = -0.525 with se 0.0749, inside B6 bound). The
  # whole table is neutralised, not just the offending cell: at least one of the four
  # is wrong and which one cannot be inferred, exactly as V7 treats an inconsistent
  # additive triple.
  # A cell that is not a finite number is as impossible as a negative one: an infinite
  # n_controls_exp gave a risk difference with its SE from 16 / Inf (audit 2026-11-07b,
  # parity sweep of F3).
  bad_cell <- (!is.na(n_cases_exp) & (n_cases_exp < 0 | !is.finite(n_cases_exp))) |
    (!is.na(n_cases_nexp) & (n_cases_nexp < 0 | !is.finite(n_cases_nexp))) |
    (!is.na(n_controls_exp) & (n_controls_exp < 0 | !is.finite(n_controls_exp))) |
    (!is.na(n_controls_nexp) & (n_controls_nexp < 0 | !is.finite(n_controls_nexp)))
  # An arm with NO participants (both cells 0, e.g. n_exp = 0 handed to
  # es_from_2x2_sum(), or a blank arm read as 0) is not a study. The +0.5 correction
  # below would turn 0/0 into 0.5/0.5 and return a NULL effect with an ordinary-looking
  # SE (logor = 0 with se 2.05, rd = 0 with se 0.51, d = 0 with se 1.13) that reached
  # summary() with no flag at all at measure = "d". metafor::escalc() applies the same
  # arithmetic on such a table, so this is an input guard rather than a formula fix:
  # a zero-size arm is as impossible as a negative one, and the row is refused.
  empty_arm <- (!is.na(n_cases_exp) & !is.na(n_controls_exp) &
                  n_cases_exp + n_controls_exp <= 0) |
    (!is.na(n_cases_nexp) & !is.na(n_controls_nexp) &
       n_cases_nexp + n_controls_nexp <= 0)
  bad_cell <- bad_cell | empty_arm
  n_cases_exp <- ifelse(bad_cell, NA_real_, n_cases_exp)
  n_cases_nexp <- ifelse(bad_cell, NA_real_, n_cases_nexp)
  n_controls_exp <- ifelse(bad_cell, NA_real_, n_controls_exp)
  n_controls_nexp <- ifelse(bad_cell, NA_real_, n_controls_nexp)

  # The tetrachoric solve below must see the RAW table, so keep a copy before the cells
  # are corrected in place. The +0.5 is a ratio-measure device: it exists because a zero
  # cell makes the odds ratio and the risk ratio undefined, and @details documents it as
  # feeding the OR, the RR and the OR-derived SMD only. metafor deliberately does NOT
  # apply it to measure = "RTET" (not even under to = "all"), because the tetrachoric is
  # not undefined on such a table -- its ML lands on the boundary r = +-1 with an enormous
  # variance, which is how the estimator says the correlation is not identified by these
  # counts. Shrinking the table first would replace that honest refusal with an interior
  # estimate carrying an ordinary-looking SE that does not account for the shrinkage: on
  # 0/20/10/10 the corrected table 0.5/20.5/10.5/10.5 gives r = -0.856 with se = 0.113
  # against the raw table's -1 with se = 149.03 -- an SE 1313x smaller, i.e. a 1.7e6x
  # inverse-variance weight, on a study whose correlation the data cannot pin down.
  raw_cases_exp     <- n_cases_exp
  raw_controls_exp  <- n_controls_exp
  raw_cases_nexp    <- n_cases_nexp
  raw_controls_nexp <- n_controls_nexp

  # 0.5 correction for or/rr
  zero <- which(n_cases_exp == 0 | n_cases_nexp == 0 | n_controls_exp == 0 | n_controls_nexp == 0)
  n_cases_exp[zero] <- n_cases_exp[zero] + 0.5
  n_cases_nexp[zero] <- n_cases_nexp[zero] + 0.5
  n_controls_exp[zero] <- n_controls_exp[zero] + 0.5
  n_controls_nexp[zero] <- n_controls_nexp[zero] + 0.5

  # rd / nnt from the CORRECTED cells, as metafor::escalc(measure = "RD") does by default
  # (add = 1/2, to = "only0"). Computing the RD on the raw counts left the empty arm with
  # a variance contribution of exactly 0 -- p(1 - p)/n at p = 0 -- so a 0/59 vs 8/48
  # table returned se = 0.0468 where metafor returns 0.0490, and the package disagreed
  # with itself, correcting the same table for OR and RR but not for RD. A table with no
  # zero cell is untouched (the correction is applied to `zero` rows only).
  n_exp_rd <- n_cases_exp + n_controls_exp
  n_nexp_rd <- n_cases_nexp + n_controls_nexp
  pc_rd <- n_cases_nexp / n_nexp_rd
  pt_rd <- n_cases_exp / n_exp_rd
  rd <- pc_rd - pt_rd
  rd_se <- suppressWarnings(sqrt(pt_rd * (1 - pt_rd) / n_exp_rd + pc_rd * (1 - pc_rd) / n_nexp_rd))

  # A risk-difference SE of exactly 0 is a zero sampling variance -- an infinite
  # inverse-variance weight, or an rma() abort. With the correction above a double-zero
  # (or double-full) table no longer reaches it, but the guard is kept: it is keyed on
  # the SE and never on rd itself -- a balanced 10/50 vs 10/50 table has rd = 0 with a
  # perfectly good SE and must survive. See R/internal_guards.R.
  degenerate_rd <- !is.na(rd_se) & rd_se <= 0
  rd_se <- .positive_or_na(rd_se)
  rd <- ifelse(degenerate_rd, NA_real_, rd)
  n_exp <- n_cases_exp + n_controls_exp
  n_nexp <- n_cases_nexp + n_controls_nexp

  or_raw <- suppressWarnings((n_cases_exp * n_controls_nexp) / (n_controls_exp * n_cases_nexp))
  or <- ifelse(reverse_2x2, 1 / or_raw, or_raw)
  se_or <- suppressWarnings(sqrt(1 / n_cases_exp + 1 / n_controls_exp + 1 / n_cases_nexp + 1 / n_controls_nexp))

  rr_raw <- suppressWarnings((n_cases_exp / n_exp) / (n_cases_nexp / n_nexp))
  rr <- ifelse(reverse_2x2, 1 / rr_raw, rr_raw)
  se_rr <- suppressWarnings(sqrt(1 / n_cases_exp - 1 / n_exp + 1 / n_cases_nexp - 1 / n_nexp))

  logOR <- suppressWarnings(log(or))
  d <- logOR * sqrt(3) / pi
  d_se <- sqrt(se_or^2 * 3 / (pi^2))

  # Hedges' J and the t critical value of the d/g intervals are properties of the
  # study's ACTUAL sample size, so they read the RAW arms: the +0.5 correction adds one
  # participant to each arm of a zero-cell table, and handing those corrected arms to
  # .es_from_d() gave J(N) and qt(.975, N) where the same table entered as an OR with
  # its true arm sizes (es_from_or_se) gets J(N - 2) -- g 2.2% apart at N = 10. The
  # corrected `n_exp`/`n_nexp` above stay with the OR/RR arithmetic they belong to.
  es <- .es_from_d(
    d = d, d_se = d_se,
    n_exp = raw_cases_exp + raw_controls_exp,
    n_nexp = raw_cases_nexp + raw_controls_nexp,
    smd_to_cor = rep("lipsey_cooper", length(d))
  )

  es$logor <- logOR
  es$logor_se <- se_or
  es$logor_ci_lo <- es$logor - qnorm(.975) * es$logor_se
  es$logor_ci_up <- es$logor + qnorm(.975) * es$logor_se

  es$logrr <- log(rr)
  es$logrr_se <- se_rr
  es$logrr_ci_lo <- es$logrr - qnorm(.975) * es$logrr_se
  es$logrr_ci_up <- es$logrr + qnorm(.975) * es$logrr_se

  # Raw cells, not the +0.5-corrected ones -- see the note beside the correction above.
  dat2x2 <- data.frame(
    n_cases_exp = raw_cases_exp, n_controls_exp = raw_controls_exp,
    n_cases_nexp = raw_cases_nexp, n_controls_nexp = raw_controls_nexp,
    n_exp = raw_cases_exp + raw_controls_exp,
    n_nexp = raw_cases_nexp + raw_controls_nexp,
    table_2x2_to_cor = table_2x2_to_cor, reverse_2x2 = reverse_2x2
  )

  nn_miss <- which(
    (dat2x2$table_2x2_to_cor == "lipsey" |
       dat2x2$table_2x2_to_cor == "tetrachoric") &
      !is.na(dat2x2$n_cases_exp) & !is.na(dat2x2$n_controls_exp) &
      !is.na(dat2x2$n_cases_nexp) & !is.na(dat2x2$n_controls_nexp)
  )

  # convert_df() sets skip_tetrachoric when the measure is neither r nor z (see there).
  # The correlation is then left NA rather than filled with the d-based one, which is
  # not the estimand this route reports.
  if (isTRUE(get0("skip_tetrachoric", envir = .mcv_notices, ifnotfound = FALSE))) {
    for (v in c("r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up")) {
      es[[v]][nn_miss] <- NA_real_
    }
    nn_miss <- integer(0)
  }

  if (length(nn_miss) != 0) {
    # no_cooper = which(dat2x2$table_2x2_to_cor != "cooper")
    #
    # es$r[no_cooper] <- es$r_se[no_cooper] <-
    #   es$r_ci_lo[no_cooper] <- es$r_ci_up[no_cooper] <-
    #   es$z[no_cooper] <- es$z_se[no_cooper] <-
    #   es$z_ci_lo[no_cooper] <- es$z_ci_up[no_cooper] <- NA

    res_tet <- suppressWarnings(.mapply_memo(.contingency_to_cor,
      n_cases_exp = dat2x2$n_cases_exp[nn_miss],
      n_controls_exp = dat2x2$n_controls_exp[nn_miss],
      n_cases_nexp = dat2x2$n_cases_nexp[nn_miss],
      n_controls_nexp = dat2x2$n_controls_nexp[nn_miss],
      table_2x2_to_cor = dat2x2$table_2x2_to_cor[nn_miss],
      reverse_2x2 = dat2x2$reverse_2x2[nn_miss]
    ))

    es$r[nn_miss] <- res_tet[, 1]
    es$r_se[nn_miss] <- suppressWarnings(sqrt(res_tet[, 2]))
    es$r_ci_lo[nn_miss] <- res_tet[, 3]
    es$r_ci_up[nn_miss] <- res_tet[, 4]

    es$z[nn_miss] <- res_tet[, 5]
    es$z_se[nn_miss] <- suppressWarnings(sqrt(res_tet[, 6]))
    es$z_ci_lo[nn_miss] <- res_tet[, 7]
    es$z_ci_up[nn_miss] <- res_tet[, 8]
  }

  es$rd <- ifelse(reverse_2x2, -rd, rd)
  es$rd_se <- rd_se
  es$rd_ci_lo <- es$rd - qnorm(.975) * rd_se
  es$rd_ci_up <- es$rd + qnorm(.975) * rd_se

  es$nnt <- ifelse(rd == 0, NA, ifelse(reverse_2x2, -1 / rd, 1 / rd))
  es$nnt_se <- ifelse(rd == 0, NA, rd_se / rd^2)
  rd_ci_lo_raw <- rd - qnorm(.975) * rd_se
  rd_ci_up_raw <- rd + qnorm(.975) * rd_se
  # Non-strict, with the rd == 0 clause folded in as on the four sibling routes: a
  # bound landing exactly on 0 is still the Altman discontinuity, and the reciprocal of
  # +0 is a literal Inf where the neighbouring input returns NA.
  crosses_zero <- (rd_ci_lo_raw <= 0 & rd_ci_up_raw >= 0) | rd == 0
  es$nnt_ci_lo <- ifelse(crosses_zero, NA,
                          ifelse(reverse_2x2, -1 / rd_ci_lo_raw, 1 / rd_ci_up_raw))
  es$nnt_ci_up <- ifelse(crosses_zero, NA,
                          ifelse(reverse_2x2, -1 / rd_ci_up_raw, 1 / rd_ci_lo_raw))

  es$info_used <- "2x2"
  return(es)
}

#' Convert the numbers of cases and the sizes of two groups
#'
#' Rebuilds the 2x2 table from the numbers of cases and the sizes of two groups, then
#' computes the effect sizes as [es_from_2x2()] does
#'
#' @param n_cases_exp Number of cases or events in the exposed group
#' @param n_cases_nexp Number of cases or events in the non-exposed group
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param table_2x2_to_cor Formula that gives a correlation from a 2x2 table. Only
#'   `"tetrachoric"` is available (see [es_from_2x2()])
#' @param reverse_2x2 If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function rebuilds the 2x2 table from the numbers of cases and the group sizes, then
#' computes the effect sizes as [es_from_2x2()]
#' \deqn{n\_controls\_exp = n\_exp - n\_cases\_exp}
#' \deqn{n\_controls\_nexp = n\_nexp - n\_cases\_nexp}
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
#'  \code{natural effect size measure} \tab OR + RR + NNT + RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Contingency (2x2) table or proportions'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#'
#' @md
#'
#' @export es_from_2x2_sum
#'
#' @examples
#' es_from_2x2_sum(n_cases_exp = 10, n_exp = 40, n_cases_nexp = 25, n_nexp = 47)
es_from_2x2_sum <- function(n_cases_exp, n_exp, n_cases_nexp, n_nexp,
                            table_2x2_to_cor = "tetrachoric", reverse_2x2) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("n_cases_exp", "n_exp", "n_cases_nexp", "n_nexp"), environment(), "es_from_2x2_sum")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("n_cases_exp", "n_exp", "n_cases_nexp", "n_nexp", "reverse_2x2"),
                        environment(), "es_from_2x2_sum")
  if (missing(reverse_2x2)) reverse_2x2 <- rep(FALSE, length(n_cases_exp))
  reverse_2x2 <- .read_flag_argument(reverse_2x2, "reverse_2x2", "es_from_2x2_sum")

  es <- es_from_2x2(
    n_cases_exp = n_cases_exp,
    n_cases_nexp = n_cases_nexp,
    n_controls_exp = n_exp - n_cases_exp,
    n_controls_nexp = n_nexp - n_cases_nexp,
    table_2x2_to_cor = table_2x2_to_cor,
    reverse_2x2 = reverse_2x2
  )

  es$info_used <- "2x2_sum"

  return(es)
}

#' Convert the proportions of events in two groups
#'
#' Rebuilds the 2x2 table from the proportions of events and the sizes of two groups, then
#' computes the effect sizes as [es_from_2x2()] does
#'
#' @param prop_cases_exp Proportion of cases or events in the exposed group, between 0 and
#'   1
#' @param prop_cases_nexp Proportion of cases or events in the non-exposed group, between 0
#'   and 1
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param table_2x2_to_cor Formula that gives a correlation from a 2x2 table. Only
#'   `"tetrachoric"` is available (see [es_from_2x2()])
#' @param reverse_prop If `TRUE`, the direction of the effect sizes is reversed
#'
#'
#' @details
#' The function rebuilds the 2x2 table from the proportions and the group sizes, then
#' computes the effect sizes as [es_from_2x2()]
#' \deqn{n\_cases\_exp = round(prop\_cases\_exp * n\_exp)}
#' \deqn{n\_cases\_nexp = round(prop\_cases\_nexp * n\_nexp)}
#'
#' The numbers of cases are rounded to whole numbers, so that the table is a real
#' contingency table. The effect sizes therefore differ a little from those of the unrounded
#' counts.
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
#'  \code{natural effect size measure} \tab OR + RR + NNT + RD\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Contingency (2x2) table or proportions'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_2x2_prop
#'
#'
#' @md
#'
#' @examples
#' es_from_2x2_prop(prop_cases_exp = 0.80, prop_cases_nexp = 0.60, n_exp = 10, n_nexp = 20)
es_from_2x2_prop <- function(prop_cases_exp, prop_cases_nexp, n_exp, n_nexp,
                             table_2x2_to_cor = "tetrachoric", reverse_prop) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("prop_cases_exp", "prop_cases_nexp", "n_exp", "n_nexp"), environment(), "es_from_2x2_prop")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("prop_cases_exp", "prop_cases_nexp", "n_exp", "n_nexp", "reverse_prop"),
                        environment(), "es_from_2x2_prop")
  if (missing(reverse_prop)) reverse_prop <- rep(FALSE, length(prop_cases_exp))
  reverse_prop <- .read_flag_argument(reverse_prop, "reverse_prop", "es_from_2x2_prop")


  # A proportion outside [0, 1] is neutralised per row, following the convention of
  # es_from_prop_single_group(): a warning rather than a silent NA or a hard stop, since
  # one bad cell must never abort a whole convert_df() run. The @param already says
  # "ranging from 0 to 1"; until now that was documented and unenforced, and the trigger
  # is the same percentage mix-up baseline_risk is already guarded for. Left unchecked,
  # round(1.2 * 100) = 120 cases out of 100 manufactures a negative control cell that
  # only es_from_2x2() own guard would see, and the row would reach the pool as
  # es_crude = 24 with no flag.
  bad_prop <- (!is.na(prop_cases_exp) & (prop_cases_exp < 0 | prop_cases_exp > 1)) |
    (!is.na(prop_cases_nexp) & (prop_cases_nexp < 0 | prop_cases_nexp > 1))
  if (any(bad_prop)) {
    warning(
      "Proportions outside [0, 1] were passed to es_from_2x2_prop() (row(s) ",
      paste(which(bad_prop), collapse = ", "),
      "). A proportion is not a percentage: these rows are set to NA.",
      call. = FALSE
    )
    prop_cases_exp <- ifelse(bad_prop, NA_real_, prop_cases_exp)
    prop_cases_nexp <- ifelse(bad_prop, NA_real_, prop_cases_nexp)
  }

  n_cases_exp <- round(prop_cases_exp * n_exp)
  n_cases_nexp <- round(prop_cases_nexp * n_nexp)
  n_controls_exp <- n_exp - n_cases_exp
  n_controls_nexp <- n_nexp - n_cases_nexp

  es <- es_from_2x2(
    n_cases_exp = n_cases_exp, n_cases_nexp = n_cases_nexp,
    n_controls_exp = n_controls_exp, n_controls_nexp = n_controls_nexp,
    table_2x2_to_cor = table_2x2_to_cor, reverse_2x2 = reverse_prop
  )

  es$info_used <- "2x2_prop"

  return(es)
}


