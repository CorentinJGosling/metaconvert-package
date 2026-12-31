#' Convert a risk ratio and its standard error
#'
#' Converts a risk ratio and its standard error into an odds ratio, a risk difference and a
#' number needed to treat
#'
#' @param rr Risk ratio
#' @param logrr Log risk ratio
#' @param logrr_se Standard error of the log risk ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param n_exp Number of participants in the exposed group. With `n_nexp` and `n_cases` or
#'   `n_controls`, it lets `rr_to_or = "metaumbrella"` solve the 2x2 table exactly, and
#'   `rr_to_or = "dipietrantonj"` needs it
#' @param n_nexp Number of participants in the non-exposed group (see `n_exp`)
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `rr_to_or = "grant"`, the risk difference and the NNT
#' @param reverse_rr If `TRUE`, the direction of the effect sizes is reversed
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio, `"metaumbrella"`
#'   (the default), `"grant"`, `"transpose"` or `"dipietrantonj"` (see Details)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#'
#' @details
#' The function converts the risk ratio (RR) and its standard error into an odds ratio (OR),
#' a risk difference (RD) and a number needed to treat (NNT).
#'
#' ## Odds ratio
#' | `rr_to_or` | Method | Needs |
#' |---|---|---|
#' | `"metaumbrella"` (the default) | Rebuilds the 2x2 table from the numbers of cases and controls (see below) | `n_cases` and `n_controls`, or `n_exp`, `n_nexp` and one of the two |
#' | `"grant"` | Inverse of the OR-to-RR formula of Zhang and Yu (1998), restated by Grant (2014) | `baseline_risk` |
#' | `"transpose"` | Takes the RR and its standard error as the OR (a good approximation for a rare outcome) | Nothing more |
#' | `"dipietrantonj"` | Rebuilds the 2x2 table with the formulas of Di Pietrantonj (2006), discussed by Veroniki et al. (2013) | `n_exp` and `n_nexp` |
#'
#' With the group sizes and `n_cases` or `n_controls`, `"metaumbrella"` solves the table
#' exactly, without the reported variance
#' \deqn{a = \frac{rr \times n\_exp \times n\_cases}{n\_nexp + rr \times n\_exp}}
#'
#' Otherwise the function searches the tables with these numbers of cases and controls that
#' reproduce the RR and its precision as printed (each value to the rounding of its own
#' decimals). The search starts from that of the metaumbrella package (Gosling et al., 2023).
#'
#' The standard error and the interval are taken as those of the Katz method. A standard
#' error computed from a confidence interval is not a printed value, so enter the interval
#' itself (`rr_ci_lo`, `rr_ci_up`).
#'
#' When no table reproduces the values, or when the tables give odds ratios more than 10%
#' apart, the OR is `NA` (with a warning that gives the reason). The OR is also `NA` when the
#' margins are too large to complete the search (with a warning).
#' An adjusted RR, or one converted from another measure, is often reproduced by no table,
#' because the search assumes a crude RR.
#'
#' Otherwise the OR is taken from the table with the standard error closest to the reported
#' one (or from the first table found, when only Fisher's test reproduces the values). Its
#' standard error is the reported one times the ratio of the Woolf to the Katz standard
#' error of the table, so it stays proportional to the reported precision.
#'
#' ### Formula of Zhang and Yu (`"grant"`)
#' Zhang and Yu (1998) and Grant (2014) give no variance. The function therefore converts the
#' bounds of the 95% CI of the RR and takes the standard error from the converted bounds (br
#' is `baseline_risk`)
#' \deqn{or = \frac{rr \times (1 - br)}{1 - rr \times br}}
#'
#' ## Risk difference and NNT
#' The risk difference and the NNT need `baseline_risk` (br)
#' \deqn{nnt = \frac{1}{br \times (1 - rr)}}
#'
#' @references
#' Di Pietrantonj C. (2006). Four-fold table cell frequencies imputation in meta analysis. Statistics in medicine, 25(13), 2299-2322. https://doi.org/10.1002/sim.2287
#'
#' Gosling, C. J., Solanes, A., Fusar-Poli, P., & Radua, J. (2023). metaumbrella: the first comprehensive suite to perform data analysis in umbrella reviews with stratification of the evidence. BMJ mental health, 26(1), e300534. https://doi.org/10.1136/bmjment-2022-300534
#'
#' Grant R. L. (2014). Converting an odds ratio to a range of plausible relative risks for better communication of research findings. BMJ (Clinical research ed.), 348, f7450. https://doi.org/10.1136/bmj.f7450
#'
#' Veroniki, A. A., Pavlides, M., Patsopoulos, N. A., & Salanti, G. (2013). Reconstructing 2x2 contingency tables from odds ratios using the Di Pietrantonj method: difficulties, constraints and impact in meta-analysis results. Research synthesis methods, 4(1), 78-94. https://doi.org/10.1002/jrsm.1061
#'
#' Zhang, J., & Yu, K. F. (1998). What's the relative risk? A method of correcting the odds ratio in cohort studies of common outcomes. JAMA, 280(19), 1690-1691. https://doi.org/10.1001/jama.280.19.1690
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
#'  \code{natural effect size measure} \tab RR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + NNT + RD\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Risk Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_rr_se
#'
#' @md
#'
#' @examples
#' # With 40 cases and 360 controls, one 2x2 table (29 of 200 against 11 of 200) reproduces
#' # this risk ratio and standard error, and the odds ratio is taken from it
#' es_from_rr_se(rr = 2.64, logrr_se = 0.34, n_cases = 40, n_controls = 360,
#'               baseline_risk = 0.055)
es_from_rr_se <- function(rr, logrr, logrr_se, baseline_risk,
                          n_exp, n_nexp, n_cases, n_controls,
                          rr_to_or = "metaumbrella",
                          reverse_rr, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rr", "logrr", "logrr_se", "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_rr_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03);
  # es_from_rr_ci() and es_from_rr_pval() delegate here
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  # Recycle every per-row argument first: a scalar rr beside a vector SE let a
  # length-1 reverse flag truncate the ifelse() results to row 1, and the later
  # data-frame assignment repeated row 1's RD/NNT/CI into row 2 (audit 2026-09-19 F7).
  .recycle_present_args(c("rr", "logrr", "logrr_se", "baseline_risk", "n_exp", "n_nexp",
                          "n_cases", "n_controls", "reverse_rr", "n_sample"),
                        environment(), "es_from_rr_se")

  if (missing(rr)) rr <- rep(NA_real_, length(logrr))
  if (missing(logrr)) logrr <- rep(NA_real_, length(rr))
  if (missing(logrr_se)) logrr_se <- rep(NA_real_, length(rr))
  # Propagated unchanged into logrr_se and the OR/NNT conversions; a non-positive
  # value becomes a negative sampling variance. See R/internal_guards.R.
  logrr_se <- .positive_or_na(logrr_se)
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(rr))
  }
  # Divided by, not merely reported: outside [0, 1) both (1 - BR) and (1 - RR*BR)
  # change sign together, so the grant conversion stays finite and positive while
  # returning a negative standard error and a transposed interval. See
  # R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on rr <= 0,
  # but the risk-difference block does not: it returns a fabricated rd with a negative
  # rd_se and a transposed CI (and rd_se exactly 0 at rr = 0).
  rr <- .ratio_or_na(rr)
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(rr))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(rr))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(rr))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(rr))
  }
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rr))
  if (missing(reverse_rr)) reverse_rr <- rep(FALSE, length(rr))
  reverse_rr <- .read_flag_argument(reverse_rr, "reverse_rr", "es_from_rr_se")
  if (length(reverse_rr) == 1) reverse_rr = c(rep(reverse_rr, length(rr)))
  if (length(reverse_rr) != length(rr)) stop("The length of the 'reverse_rr' argument is incorrectly specified.")

  # The values as printed, for the table reconstruction of rr_to_or = "metaumbrella": those
  # a calling route recorded, else this route's own risk ratio and standard error
  # (R/internal_or_rr_fit.R)
  fit_rec <- .fit_rec_take("rr", length(rr))
  if (is.null(fit_rec)) {
    fit_rec <- .fit_rec("se", est = ifelse(!is.na(rr), rr, logrr),
                        est_log = is.na(rr) & !is.na(logrr), se = logrr_se)
  }

  # The four margins by the one rule of the package (.complete_margins(), I-1 of the broad
  # audit of 59f8bb0), as on the OR routes. Three margins determine the fourth
  # (AUDIT-2026-09-07): the exact solve below needs both arms, and a missing arm beside
  # n_cases + n_controls sent an IDENTIFIED table to the enumeration (RR = 4 on n_exp = 200,
  # n_cases = 60, n_controls = 540 returned OR = 5.134 where the table (40, 160, 20, 380)
  # gives 4.75; audit 2026-09-23 #3). The total of the table is the sum of the two arms, else
  # of the two outcomes, else n_sample (QJ7; hA-04). Margins that leave a group empty are set
  # aside (audit 2026-11-07b, kC-01).
  mg <- .complete_margins(n_exp, n_nexp, n_cases, n_controls, n_sample)
  .warn_void_margins(mg$void, has_ratio = !is.na(rr) | !is.na(logrr))
  n_exp <- mg$n_exp; n_nexp <- mg$n_nexp
  n_cases <- mg$n_cases; n_controls <- mg$n_controls

  # case and spaces folded before the check (audit 2026-11-02b, C-11)
  rr_to_or <- .fold_option(rr_to_or)
  if (!all(rr_to_or %in% c("metaumbrella", "transpose",
                           "grant", "dipietrantonj"))) {
    stop(paste0("'",
                unique(rr_to_or[!rr_to_or %in% c("metaumbrella", "transpose", "grant", "dipietrantonj")]),
                "' not in tolerated values for the 'rr_to_or' argument. Possible inputs are: 'metaumbrella', 'transpose', 'grant', 'dipietrantonj'"))
  }


  rr <- ifelse(is.na(rr) & !is.na(logrr), exp(logrr), rr)
  # rr <- ifelse(reverse_rr, 1 / rr, rr)

  # RR -------
  es <- data.frame(
    logrr = ifelse(reverse_rr, -log(rr), log(rr)),
    logrr_se = logrr_se,
    logrr_ci_lo = ifelse(reverse_rr, -log(rr) - qnorm(.975) * logrr_se,
                                      log(rr) - qnorm(.975) * logrr_se),
    logrr_ci_up = ifelse(reverse_rr, -log(rr) + qnorm(.975) * logrr_se,
                                      log(rr) + qnorm(.975) * logrr_se)
  )
  rr_ci_lo <- exp(log(rr) - qnorm(.975) * logrr_se)
  rr_ci_up <- exp(log(rr) + qnorm(.975) * logrr_se)

  # OR -------
  es$logor <- es$logor_se <- es$logor_ci_lo <- es$logor_ci_up <- NA

  dat_or <- data.frame(
    rr = rr, logrr_se = logrr_se, rr_ci_lo = rr_ci_lo, rr_ci_up = rr_ci_up,
    n_cases = n_cases, n_controls = n_controls, n_exp = n_exp, n_nexp = n_nexp,
    baseline_risk = baseline_risk, rr_to_or = rr_to_or
  )

  nn_miss <- with(dat_or, which(
      (rr_to_or == "grant" & !is.na(rr) & !is.na(baseline_risk) & !is.na(rr_ci_lo) & !is.na(rr_ci_up)) |
      # the two case-margin form (enumeration), or the arm sizes with ONE case margin
      # (exact solve; the other margin follows as N - n_cases)
      (rr_to_or == "metaumbrella" & !is.na(rr) & !is.na(logrr_se) &
         ((!is.na(n_cases) & !is.na(n_controls)) |
            (!is.na(n_exp) & !is.na(n_nexp) & (!is.na(n_cases) | !is.na(n_controls))))) |
      (rr_to_or == "transpose" & !is.na(rr) & !is.na(logrr_se)) |
      (rr_to_or == "dipietrantonj" & !is.na(rr) & !is.na(rr_ci_lo) & !is.na(rr_ci_up) & !is.na(n_exp) & !is.na(n_nexp))
  ))


  # Under a measure that reads no odds ratio, convert_df() sets skip_rr_to_or: nothing is
  # converted, rebuilt or refused (.or_rr_fit_needed(), audit of 2026-11-15, I-3)
  if (length(nn_miss) != 0 && !.fit_skip("rr_to_or")) {
    # one warning per cause for the rows whose table could not be chosen
    res_or <- .fit_mapply(.rr_to_or, nn_miss,
      rr = dat_or$rr[nn_miss],
      logrr_se = dat_or$logrr_se[nn_miss],
      rr_ci_lo = dat_or$rr_ci_lo[nn_miss],
      rr_ci_up = dat_or$rr_ci_up[nn_miss],
      n_cases = dat_or$n_cases[nn_miss],
      n_controls = dat_or$n_controls[nn_miss],
      n_exp = dat_or$n_exp[nn_miss],
      n_nexp = dat_or$n_nexp[nn_miss],
      baseline_risk = dat_or$baseline_risk[nn_miss],
      rr_to_or = dat_or$rr_to_or[nn_miss],
      fit = .fit_rec_rows(fit_rec)[nn_miss]
    )
    .fit_warn(attr(res_or, "fit_hits"), "rr_to_or",
              if (is.na(fit_rec$route)) "es_from_rr_se" else fit_rec$route)
    attr(res_or, "fit_hits") <- NULL

    es$logor[nn_miss] <- ifelse(reverse_rr[nn_miss], -res_or[, 1], res_or[, 1])
    es$logor_se[nn_miss] <- res_or[, 2]
    # On reverse the point estimate is negated, so the symmetric, log-scale CI must be
    # negated and swapped: new_lo = -old_up, new_up = -old_lo. Swapping alone leaves a
    # wrong-signed, inverted interval (lo > up) that does not bracket the reversed
    # estimate.
    es$logor_ci_lo[nn_miss] <- ifelse(reverse_rr[nn_miss], -res_or[, 4], res_or[, 3])
    es$logor_ci_up[nn_miss] <- ifelse(reverse_rr[nn_miss], -res_or[, 3], res_or[, 4])
  }

  # Risk difference from RR + baseline_risk
  # The risk difference is baseline_risk - (rr * baseline_risk), so it presumes the
  # implied exposed risk rr * baseline_risk is itself a probability. When it exceeds 1
  # the pair of risks does not exist and the RD and NNT describe nothing: at rr = 2 with
  # baseline_risk = 0.9 the implied exposed risk is 1.8, and the route returns
  # rd = -0.900 and nnt = -1.111 while correctly returning the odds ratio as NA. Neither
  # value trips a flag, since B6 tests |rd| > 1 and |-0.9| is inside the bound, so the
  # impossible pair would reach the output unremarked.
  #
  # NB the OR path already declines here (Grant's transform needs rr * baseline_risk < 1
  # and returns NA outside it), so this closes the one route that did not.
  .risk_pair_ok <- is.na(rr) | is.na(baseline_risk) | (rr * baseline_risk <= 1)
  rd <- ifelse(.risk_pair_ok, baseline_risk * (1 - rr), NA_real_)

  # delta method
  rd_se <- ifelse(.risk_pair_ok, baseline_risk * rr * logrr_se, NA_real_)

  # A derived risk-difference SE of exactly 0 is a zero sampling variance -- an infinite
  # inverse-variance weight, or an rma() abort. It arises at baseline_risk = 0, where
  # rd_se = BR * rr * logrr_se collapses. Given the delta method own assumption that
  # baseline_risk is a known constant, rd = 0 IS the correct conditional point estimate
  # there; what is wrong is shipping it as a poolable row, so the row declines both.
  # The guard is keyed on the SE and never on rd itself: a genuinely null risk
  # difference has rd = 0 with a perfectly good standard error and must survive.
  # baseline_risk = 0 stays legal on the log scale (the rare-disease limit, where the
  # grant conversions become the identity). See R/internal_guards.R.
  degenerate_rd <- !is.na(rd_se) & rd_se <= 0
  rd_se <- .positive_or_na(rd_se)
  rd <- ifelse(degenerate_rd, NA_real_, rd)

  es$rd <- ifelse(reverse_rr, -rd, rd)
  es$rd_se <- rd_se
  es$rd_ci_lo <- es$rd - qnorm(.975) * rd_se
  es$rd_ci_up <- es$rd + qnorm(.975) * rd_se

  es$nnt <- ifelse(rd == 0, NA, 1 / rd)
  es$nnt <- ifelse(reverse_rr, -es$nnt, es$nnt)
  es$nnt_se <- ifelse(rd == 0, NA, rd_se / rd^2)
  rd_ci_lo_raw <- rd - qnorm(.975) * rd_se
  rd_ci_up_raw <- rd + qnorm(.975) * rd_se
  # Non-strict: a bound landing exactly on 0 is still the Altman discontinuity, and
  # the reciprocal of +0 is a literal Inf where the neighbouring input returns NA.
  crosses_zero <- (rd_ci_lo_raw <= 0 & rd_ci_up_raw >= 0) | rd == 0
  es$nnt_ci_lo <- ifelse(crosses_zero, NA,
                          ifelse(reverse_rr, -1 / rd_ci_lo_raw, 1 / rd_ci_up_raw))
  es$nnt_ci_up <- ifelse(crosses_zero, NA,
                          ifelse(reverse_rr, -1 / rd_ci_up_raw, 1 / rd_ci_lo_raw))

  es$info_used <- "rr_se"
  return(es)
}


#' Convert a risk ratio and its 95% CI
#'
#' Computes the standard error of the log risk ratio from its 95% CI, then the effect sizes
#' as [es_from_rr_se()] does
#'
#' @param rr Risk ratio
#' @param logrr Log risk ratio
#' @param rr_ci_lo Lower bound of the 95% CI of the risk ratio
#' @param rr_ci_up Upper bound of the 95% CI of the risk ratio
#' @param logrr_ci_lo Lower bound of the 95% CI of the log risk ratio
#' @param logrr_ci_up Upper bound of the 95% CI of the log risk ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together.
#'   With \code{n_controls}, or with \code{n_exp}, \code{n_nexp} and one of the two, it
#'   lets \code{rr_to_or = "metaumbrella"} (the default) rebuild the 2x2 table
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together (see \code{n_cases})
#' @param n_exp Number of participants in the exposed group. With `n_nexp` and `n_cases` or
#'   `n_controls`, it lets `rr_to_or = "metaumbrella"` solve the 2x2 table exactly, and
#'   `rr_to_or = "dipietrantonj"` needs it
#' @param n_nexp Number of participants in the non-exposed group (see `n_exp`)
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `rr_to_or = "grant"`, the risk difference and the NNT
#' @param reverse_rr If `TRUE`, the direction of the effect sizes is reversed
#' @param max_asymmetry Not used by this function. The asymmetry of the intervals is
#'   checked by \code{\link{convert_df}} (see its \code{max_asymmetry} argument)
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio, `"metaumbrella"`
#'   (the default), `"grant"`, `"transpose"` or `"dipietrantonj"` (see [es_from_rr_se()])
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function computes the standard error of the log risk ratio from its 95% CI
#' (Cochrane Handbook, section 6.3.2), then the effect sizes as [es_from_rr_se()]
#' \deqn{logrr\_se = \frac{\log(rr\_ci\_up) - \log(rr\_ci\_lo)}{2 \times qnorm(0.975)}}{logrr_se = (log(rr_ci_up) - log(rr_ci_lo)) / (2 * qnorm(0.975))}
#'
#' A lower bound of exactly 0 is taken as a small bound printed as 0.00. The standard error
#' then comes from the upper half of the interval and needs the risk ratio itself
#' \deqn{logrr\_se = \frac{\log(rr\_ci\_up) - \log(rr)}{qnorm(0.975)}}{logrr_se = (log(rr_ci_up) - log(rr)) / qnorm(0.975)}
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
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
#'  \code{natural effect size measure} \tab RR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + NNT + RD\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Risk Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_rr_ci
#'
#' @md
#'
#' @examples
#' # 29 of 200 against 11 of 200: with 40 cases and 360 controls, this risk ratio and its
#' # interval reproduce that table, and the odds ratio is taken from it
#' es_from_rr_ci(
#'   rr = 2.64, rr_ci_lo = 1.35, rr_ci_up = 5.13,
#'   n_cases = 40, n_controls = 360, baseline_risk = 0.055
#' )
es_from_rr_ci <- function(rr, rr_ci_lo, rr_ci_up, logrr, logrr_ci_lo, logrr_ci_up, baseline_risk,
                          n_exp, n_nexp, n_cases, n_controls, rr_to_or = "metaumbrella",
                          max_asymmetry = 10, reverse_rr, n_sample,
                          ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rr", "rr_ci_lo", "rr_ci_up", "logrr", "logrr_ci_lo", "logrr_ci_up", "baseline_risk", "n_exp",
                        "n_nexp", "n_cases", "n_controls", "n_sample"), environment(), "es_from_rr_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  .recycle_present_args(c("rr", "rr_ci_lo", "rr_ci_up", "logrr", "logrr_ci_lo", "logrr_ci_up",
                          "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                          "reverse_rr", "n_sample",
                          "ci_level"),
                        environment(), "es_from_rr_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  if (missing(rr)) {
    rr <- rep(NA_real_, length(logrr))
  }
  if (missing(logrr)) {
    logrr <- rep(NA_real_, length(rr))
  }
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(rr))
  }
  # Divided by, not merely reported: outside [0, 1) both (1 - BR) and (1 - RR*BR)
  # change sign together, so the grant conversion stays finite and positive while
  # returning a negative standard error and a transposed interval. See
  # R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on rr <= 0,
  # but the risk-difference block does not: it returns a fabricated rd with a negative
  # rd_se and a transposed CI (and rd_se exactly 0 at rr = 0).
  rr <- .ratio_or_na(rr)
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(rr))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(rr))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(rr))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(rr))
  }
  if (missing(rr_ci_lo)) {
    rr_ci_lo <- rep(NA_real_, length(rr))
  }
  if (missing(rr_ci_up)) {
    rr_ci_up <- rep(NA_real_, length(rr))
  }
  if (missing(logrr_ci_lo)) {
    logrr_ci_lo <- rep(NA_real_, length(rr))
  }
  if (missing(logrr_ci_up)) {
    logrr_ci_up <- rep(NA_real_, length(rr))
  }
  if (missing(reverse_rr)) {
    reverse_rr <- rep(FALSE, length(rr))
  }
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rr))
  reverse_rr <- .read_flag_argument(reverse_rr, "reverse_rr", "es_from_rr_ci")

  # the risk ratio and its interval as printed, for the table reconstruction of rr_to_or =
  # "metaumbrella" (R/internal_or_rr_fit.R)
  old_rec <- .fit_rec_set("rr", .fit_rec(
    "ci", est = ifelse(!is.na(rr), rr, logrr), est_log = is.na(rr) & !is.na(logrr),
    lo = ifelse(!is.na(rr_ci_lo), rr_ci_lo, logrr_ci_lo),
    lo_log = is.na(rr_ci_lo) & !is.na(logrr_ci_lo),
    up = ifelse(!is.na(rr_ci_up), rr_ci_up, logrr_ci_up),
    up_log = is.na(rr_ci_up) & !is.na(logrr_ci_up), p = p_ci, route = "es_from_rr_ci"))
  on.exit(.fit_rec_set("rr", old_rec), add = TRUE)

  rr <- ifelse(is.na(rr) & !is.na(logrr), exp(logrr), rr)
  # A lower bound printed as 0 is a small positive bound rounded to zero: the upper
  # half of the interval gives the standard error, as in es_from_or_ci() (audit
  # 2026-10-07).
  lo_zero <- is.na(logrr_ci_lo) & !is.na(rr_ci_lo) & rr_ci_lo == 0
  logrr_ci_lo <- ifelse(is.na(logrr_ci_lo) & !is.na(rr_ci_lo) & !lo_zero, log(rr_ci_lo), logrr_ci_lo)
  logrr_ci_up <- ifelse(is.na(logrr_ci_up) & !is.na(rr_ci_up), log(rr_ci_up), logrr_ci_up)

  logrr_se <- .ci_width(logrr_ci_lo, logrr_ci_up) / (2 * qnorm(p_ci))
  half_up <- logrr_ci_up - suppressWarnings(log(rr))
  logrr_se <- ifelse(lo_zero & !is.na(half_up) & half_up > 0, half_up / qnorm(p_ci), logrr_se)
  es <- es_from_rr_se(
    rr = rr, logrr_se = logrr_se,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    rr_to_or = rr_to_or, reverse_rr = reverse_rr
  )

  # an interval that gives no standard error (a bound missing or infinite, two equal bounds)
  # leaves no NNT, as on the RD routes (audit of 2026-11-15, H-C7-1, sisters of jC-03)
  es <- .blank_nnt(es, is.na(.positive_or_na(logrr_se)))
  es$info_used <- "rr_ci"

  return(es)
}

#' Convert a risk ratio and its p-value
#'
#' Computes the standard error of the log risk ratio from its p-value, then the effect sizes
#' as [es_from_rr_se()] does
#'
#' @param rr Risk ratio
#' @param logrr Log risk ratio
#' @param rr_pval P-value of the risk ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together.
#'   With \code{n_controls}, or with \code{n_exp}, \code{n_nexp} and one of the two, it
#'   lets \code{rr_to_or = "metaumbrella"} (the default) rebuild the 2x2 table
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together (see \code{n_cases})
#' @param n_exp Number of participants in the exposed group. With `n_nexp` and `n_cases` or
#'   `n_controls`, it lets `rr_to_or = "metaumbrella"` solve the 2x2 table exactly, and
#'   `rr_to_or = "dipietrantonj"` needs it
#' @param n_nexp Number of participants in the non-exposed group (see `n_exp`)
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `rr_to_or = "grant"`, the risk difference and the NNT
#' @param reverse_rr If `TRUE`, the direction of the effect sizes is reversed
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio, `"metaumbrella"`
#'   (the default), `"grant"`, `"transpose"` or `"dipietrantonj"` (see [es_from_rr_se()])
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls
#'
#' @details
#' The function computes the standard error of the log risk ratio from its p-value
#' (Cochrane Handbook, section 6.3.2), then the effect sizes as [es_from_rr_se()]
#' \deqn{logrr\_se = \left|\frac{\log(rr)}{qnorm(rr\_pval / 2, lower.tail = FALSE)}\right|}{logrr_se = abs(log(rr) / qnorm(rr_pval / 2, lower.tail = FALSE))}
#'
#' @references
#' Higgins, J. P., Thomas, J., Chandler, J., Cumpston, M., Li, T., Page, M. J., & Welch, V. A. (Eds.). (2019). Cochrane handbook for systematic reviews of interventions. John Wiley & Sons.
#'
#' @export es_from_rr_pval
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
#'  \code{natural effect size measure} \tab RR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + NNT + RD\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Risk Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' # 29 of 200 against 11 of 200: with 40 cases and 360 controls, this risk ratio and its
#' # p-value reproduce that table, and the odds ratio is taken from it
#' es_rr <- es_from_rr_pval(
#'   rr = 2.64, rr_pval = 0.004,
#'   n_cases = 40, n_controls = 360
#' )
#' # the risk difference and the NNT are NA here: they need baseline_risk
es_from_rr_pval <- function(rr, logrr, rr_pval, baseline_risk,
                            n_exp, n_nexp, n_cases, n_controls,
                            rr_to_or = "metaumbrella",
                            reverse_rr, n_sample) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("rr", "logrr", "rr_pval", "baseline_risk", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_rr_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # The direction is the risk ratio's, so the flag is that of the 'rr' column (maintainer, QH9 of
  # the broad audit of 59f8bb0, hF-04; reverse_rr_pval is gone): a p-value has no sign of its own.
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  .recycle_present_args(c("rr", "logrr", "rr_pval", "baseline_risk", "n_exp", "n_nexp",
                          "n_cases", "n_controls", "reverse_rr", "n_sample"),
                        environment(), "es_from_rr_pval")
  if (missing(rr)) rr <- rep(NA_real_, length(logrr))
  if (missing(logrr)) logrr <- rep(NA_real_, length(rr))
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(rr))
  }
  # Divided by, not merely reported: outside [0, 1) both (1 - BR) and (1 - RR*BR)
  # change sign together, so the grant conversion stays finite and positive while
  # returning a negative standard error and a transposed interval. See
  # R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on rr <= 0,
  # but the risk-difference block does not: it returns a fabricated rd with a negative
  # rd_se and a transposed CI (and rd_se exactly 0 at rr = 0).
  rr <- .ratio_or_na(rr)
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(rr))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(rr))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(rr))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(rr))
  }
  if (missing(reverse_rr)) reverse_rr <- rep(FALSE, length(rr))
  if (missing(n_sample)) n_sample <- rep(NA_real_, length(rr))
  reverse_rr <- .read_flag_argument(reverse_rr, "reverse_rr", "es_from_rr_pval")

  # the risk ratio and its p-value as printed, for the table reconstruction of rr_to_or =
  # "metaumbrella" (R/internal_or_rr_fit.R)
  old_rec <- .fit_rec_set("rr", .fit_rec("pval", est = ifelse(!is.na(rr), rr, logrr),
                                         est_log = is.na(rr) & !is.na(logrr), stat = rr_pval,
                                         route = "es_from_rr_pval"))
  on.exit(.fit_rec_set("rr", old_rec), add = TRUE)

  rr <- ifelse(is.na(rr) & !is.na(logrr), exp(logrr), rr)
  # Mirror es_from_or_pval: take the positive critical value and the absolute
  # magnitude, so rr == 1 (log(rr) = 0) evaluates to 0 here rather than to the 0/0 =
  # NaN a sign(log(rr)) denominator would produce. The direction of the effect is
  # carried by rr itself, so the SE only needs its magnitude.
  #
  # What this function returns at rr == 1 is NA rather than 0; the 0 above describes
  # the intermediate value. es_from_rr_se() passes it through .positive_or_na(), and a
  # zero SE is non-positive: it would be an infinite inverse-variance weight. NA is the
  # intended outcome, since rr = 1 beside a large p-value carries no information about
  # the standard error at all.
  # Measured and pinned in tests/testthat/test-unverified-routes-external.R, which
  # also checks that es_from_or_pval behaves identically, as "mirror" claims.
  rr_pval <- .pval_or_na(rr_pval)  # p <= 0 or p >= 1: no finite se, see .pval_or_na()
  z_rr <- qnorm(rr_pval / 2, lower.tail = FALSE)
  logrr_se <- abs(log(rr) / z_rr)

  es <- es_from_rr_se(
    rr = rr, logrr_se = logrr_se, n_cases = n_cases,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_controls = n_controls, n_sample = n_sample,
    rr_to_or = rr_to_or, reverse_rr = reverse_rr
  )

  es <- .blank_nnt(es, is.na(.positive_or_na(logrr_se)))
  es$info_used <- "rr_pval"

  return(es)
}
