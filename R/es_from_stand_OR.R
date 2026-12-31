# A ratio effect size (odds ratio, risk ratio) must be strictly positive: it is a ratio
# of two probabilities or of two odds, so zero and negative values do not exist. Anything
# else is neutralised to NA. NA in, NA out.
#
# This lives beside .positive_or_na() / .baseline_risk_or_na() in spirit (see
# R/internal_guards.R for the contract) and is applied at every entry point that already
# guards baseline_risk, for the same reason: the log-scale outputs self-blank (log of a
# non-positive number is NaN, so logor/d/g/r/z all disappear), but the Grant (2014) risk
# difference block is pure arithmetic in `or` and stays finite. A log OR typed into the
# adjacent `or` column -- negative for any protective effect -- therefore returns a
# fabricated risk difference with a NEGATIVE rd_se/nnt_se and a transposed interval:
#   es_from_or_se(or = -0.7, logor_se = 0.2, baseline_risk = 0.3)
#     -> rd = 0.729, rd_se = -0.122, nnt = 1.373, rd_ci_lo = 0.969 > rd_ci_up = 0.489
#   es_from_rr_se(rr = -0.5, logrr_se = 0.2, baseline_risk = 0.3)
#     -> rd = 0.45,  rd_se = -0.03
# and or = 0 is worse still, giving rd = 0.30 with rd_se exactly 0, an infinite
# inverse-variance weight. The test is `<= 0` rather than the `< 0` used by
# .positive_columns() precisely because it must catch that zero.
.ratio_or_na <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  ifelse(!is.na(x) & (!is.finite(x) | x <= 0), NA_real_, x)
}

#' Convert an odds ratio and its standard error
#'
#' Converts an odds ratio and its standard error into a risk ratio, a risk difference, a
#' number needed to treat, a Cohen's d, a Hedges' g and a correlation
#'
#' @param or Odds ratio
#' @param logor Log odds ratio
#' @param logor_se Standard error of the log odds ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two
#'   groups together
#' @param n_exp Number of participants in the exposed group (see Details for the formulas that
#'   need it)
#' @param n_nexp Number of participants in the non-exposed group (see Details for the formulas
#'   that need it)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls.
#'   With `or_to_cor = "lipsey_cooper"`, `n_sample` alone is taken as two groups of equal size
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `or_to_rr = "grant"`, the risk difference and the NNT. With
#'   `or_to_rr = "metaumbrella_exp"`, it gives the number of cases that solves the 2x2 table
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (above 0 and at most 0.5). Left blank, it is derived from the margins
#' @param reverse_or If `TRUE`, the direction of the effect sizes is reversed
#' @param or_to_rr Formula that converts the odds ratio into a risk ratio (see Details)
#' @param or_to_cor Formula that converts the odds ratio into a correlation (see Details)
#'
#' @details
#' The function converts the odds ratio into a risk ratio, a risk difference, an NNT,
#' Cohen's d, Hedges' g and a correlation with its Fisher's z
#'
#' ## Cohen's d
#'
#' Cohen's d is the log odds ratio multiplied by `sqrt(3) / pi`, and so is its standard
#' error (Cooper et al., 2019)
#' \deqn{d = \log(or) * \frac{\sqrt{3}}{\pi}}
#' \deqn{d\_se = \sqrt{\frac{logor\_se^2 * 3}{\pi^2}}}
#'
#' ## Risk ratio
#'
#' | `or_to_rr` | Inputs needed | Method |
#' |---|---|---|
#' | `"metaumbrella_cases"` (default) | `or`, `logor_se`, `n_cases`, `n_controls` | Reconstruction of the 2x2 table (see below) |
#' | `"metaumbrella_exp"` | `or`, `logor_se`, `n_exp`, `n_nexp` | Reconstruction of the 2x2 table (see below) |
#' | `"grant"` | `or`, `logor_se`, `baseline_risk` | Formula of Zhang and Yu (1998) |
#' | `"transpose"` | `or`, `logor_se` | Odds ratio taken as the risk ratio |
#' | `"dipietrantonj"` | `or`, `logor_se`, `n_exp`, `n_nexp` | Reconstruction of the 2x2 table (Di Pietrantonj, 2006) |
#'
#' ### Reconstruction of the table (`"metaumbrella_cases"`, `"metaumbrella_exp"`)
#'
#' The function searches the 2x2 tables with these margins that reproduce the odds ratio and
#' its precision as printed (each value to the rounding of its own decimals). The search
#' starts from that of the metaumbrella package (Gosling et al., 2023).
#'
#' A standard error is taken as the Woolf one. An interval can be a Woolf, exact or profile
#' likelihood interval, and a p-value can come from a Wald, Pearson, Fisher or likelihood
#' ratio test.
#'
#' A standard error computed from a confidence interval is not a printed value, so enter
#' the interval itself (`or_ci_lo`, `or_ci_up`).
#'
#' When no table reproduces the values, or when the tables give risk ratios more than 10%
#' apart, the risk ratio is `NA` (with a warning that gives the reason). An adjusted odds
#' ratio, or one
#' converted from another measure, is often reproduced by no table, because the search
#' assumes a crude odds ratio.
#'
#' The risk ratio is also `NA` when the margins are too large to complete the search (with a
#' warning).
#'
#' Otherwise the risk ratio is taken from the table with the standard error closest to the
#' reported one (or from the first table found, when only an exact interval or Fisher's test
#' reproduces the values). Its standard error is rescaled to follow the precision that the
#' study reports.
#' \deqn{logrr\_se = logrr\_se_{table} \times \frac{logor\_se_{reported}}{logor\_se_{table}}}
#'
#' The margins come in two pairs (the two group sizes, and the numbers of cases and
#' controls). When the study reports a margin of each pair (`n_cases`, `n_controls` or
#' `baseline_risk` beside `n_exp` and `n_nexp`, for example), enter both, and the function
#' solves the table exactly.
#'
#' This margin is required when the two margins entered are equal, because two tables
#' then give the same odds ratio and different risk ratios. Without it, the risk ratio is
#' `NA` and the other effect sizes are not affected.
#'
#' Randomized trials usually have arms of equal size. On such trials,
#' `"metaumbrella_exp"` needs this margin.
#'
#' In a case-control study the table gives no risk ratio, because the design fixes the
#' numbers of cases and controls. Use `"transpose"` for a rare outcome, or `"grant"` with
#' the risk of the outcome among the non-exposed in the source population.
#'
#' ### Formula of Zhang and Yu (`"grant"`)
#'
#' Zhang and Yu (1998) published the formula and Grant (2014) restated it. Neither paper
#' gives a variance.
#'
#' The function therefore applies the formula to the bounds of the 95% CI of the odds
#' ratio (br is `baseline_risk`)
#' \deqn{rr = \frac{or}{1 - br + br*or}}
#' \deqn{rr\_ci\_lo = \frac{or\_ci\_lo}{1 - br + br*or\_ci\_lo}}
#' \deqn{rr\_ci\_up = \frac{or\_ci\_up}{1 - br + br*or\_ci\_up}}
#' \deqn{logrr\_se = \frac{log(rr\_ci\_up) - log(rr\_ci\_lo)}{2 * qnorm(.975)}}
#'
#' ### Odds ratio taken as the risk ratio (`"transpose"`)
#'
#' When the baseline risk is small, the odds ratio approximates the risk ratio. The option
#' carries the odds ratio and its standard error over unchanged.
#' \deqn{rr = or}
#' \deqn{logrr\_se = logor\_se}
#'
#' ### Formulas of Di Pietrantonj (`"dipietrantonj"`)
#'
#' The option rebuilds the 2x2 table from the 95% CI of the odds ratio, with the formulas
#' of Di Pietrantonj (2006) discussed by Veroniki et al. (2013)
#'
#' ## Risk difference and NNT
#'
#' The risk difference and the NNT need `baseline_risk` (br in the formulas)
#' \deqn{treatment\_risk = \frac{or \times br}{1 - br + or \times br}}
#' \deqn{rd = br - treatment\_risk}
#' \deqn{nnt = \frac{1}{rd} = \frac{1 - br \times (1 - or)}{br \times (1 - br) \times (1 - or)}}
#'
#' ## Correlation
#'
#' | `or_to_cor` | Inputs needed | Method |
#' |---|---|---|
#' | `"bonett"` (default) | `or`, `logor_se`, `n_sample`, the 2x2 margins | Bonett and Price (2005) |
#' | `"pearson"` | `or`, `logor_se` | Pearson (1900) |
#' | `"digby"` | `or`, `logor_se` | Digby (1983) |
#' | `"lipsey_cooper"` | `or`, `logor_se`, `n_exp` and `n_nexp`, or `n_sample` alone for two equal groups | Cooper et al. (2019) |
#'
#' The `"pearson"` and `"digby"` options give a tetrachoric correlation. The `"pearson"`,
#' `"digby"` and `"bonett"` formulas assume that 1/2 was added to each cell of the 2x2
#' table, and they are slightly less accurate otherwise.
#'
#' ### Formula of Pearson (`"pearson"`)
#'
#' \deqn{c = \frac{1}{2}}
#' \deqn{r = \cos{\frac{\pi}{1+or^c}}}
#' \deqn{r\_se = logor\_se * (\pi * c * or^c) * \frac{\sin(\pi / (1+or^c))}{(1+or^c)^2}}
#' \deqn{or\_ci\_lo = exp(log(or) - qnorm(.975)*logor\_se)}
#' \deqn{or\_ci\_up = exp(log(or) + qnorm(.975)*logor\_se)}
#' \deqn{r\_ci\_lo = cos(\frac{\pi}{1 + or\_ci\_lo^c})}
#' \deqn{r\_ci\_up = cos(\frac{\pi}{1 + or\_ci\_up^c})}
#' \deqn{z = atanh(r)}
#' \deqn{z\_se = \sqrt{\frac{r\_se^2}{(1 - r^2)^2}}}
#' \deqn{z\_ci\_lo = atanh(r\_ci\_lo)}
#' \deqn{z\_ci\_up = atanh(r\_ci\_up)}
#'
#' ### Formula of Digby (`"digby"`)
#'
#' \deqn{c = \frac{3}{4}}
#' \deqn{r = \frac{or^c - 1}{or^c + 1}}
#' \deqn{r\_se = \sqrt{\frac{c^2}{4} * (1 - r^2)^2 * logor\_se^2}}
#' \deqn{z = atanh(r)}
#' \deqn{z\_se = \sqrt{\frac{r\_se^2}{(1 - r^2)^2}}}
#' \deqn{z\_ci\_lo = z - qnorm(.975)*\sqrt{\frac{c^2}{4} * logor\_se^2}}
#' \deqn{z\_ci\_up = z + qnorm(.975)*\sqrt{\frac{c^2}{4} * logor\_se^2}}
#' \deqn{r\_ci\_lo = tanh(z\_ci\_lo)}
#' \deqn{r\_ci\_up = tanh(z\_ci\_up)}
#'
#' ### Formula of Bonett and Price (`"bonett"`)
#'
#' `small_margin_prop` is the \eqn{p_{min}} of Bonett and Price (2005). Left blank, it is
#' computed from the margins, and one margin of each pair with the total of the table is
#' enough.
#'
#' A row without usable margins takes the `"digby"` correlation and Fisher's z (with a
#' message)
#' \deqn{c = \frac{1 - \frac{|\frac{n\_exp}{n\_sample} - \frac{n\_cases}{n\_sample}|}{5} - (0.5 - small\_margin\_prop)^2}{2}}
#' \deqn{r = \cos{\frac{\pi}{1+or^c}}}
#' \deqn{r\_se = logor\_se * (\pi * c * or^c) * \frac{\sin(\frac{\pi}{1+or^c})}{(1+or^c)^2}}
#' \deqn{or\_ci\_lo = exp(log(or) - qnorm(.975)*logor\_se)}
#' \deqn{or\_ci\_up = exp(log(or) + qnorm(.975)*logor\_se)}
#' \deqn{r\_ci\_lo = cos(\frac{\pi}{1 + or\_ci\_lo^c})}
#' \deqn{r\_ci\_up = cos(\frac{\pi}{1 + or\_ci\_up^c})}
#' \deqn{z = atanh(r)}
#' \deqn{z\_se = \sqrt{\frac{r\_se^2}{(1 - r^2)^2}} }
#' \deqn{z\_ci\_lo = atanh(r\_ci\_lo)}
#' \deqn{z\_ci\_up = atanh(r\_ci\_up)}
#'
#' ### Formula of Lipsey and Cooper (`"lipsey_cooper"`)
#'
#' The function converts the Cohen's d above into a correlation with the
#' `"lipsey_cooper"` formulas of [es_from_cohen_d()]
#'
#' @export es_from_or_se
#'
#' @md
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
#'  \code{natural effect size measure} \tab OR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab RR + NNT + RD\cr
#'  \code{} \tab D + G + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Odds Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Bonett, Douglas G. and Robert M. Price. (2005). Inferential Methods for the Tetrachoric Correlation Coefficient. Journal of Educational and Behavioral Statistics 30:213-25.
#'
#' Cooper, H., Hedges, L. V., & Valentine, J. C. (Eds.). (2019). The handbook of research synthesis and meta-analysis. Russell Sage Foundation.
#'
#' Di Pietrantonj C. (2006). Four-fold table cell frequencies imputation in meta analysis. Statistics in medicine, 25(13), 2299-2322. https://doi.org/10.1002/sim.2287
#'
#' Digby, Peter G. N. (1983). Approximating the Tetrachoric Correlation Coefficient. Biometrics 39:753-7.
#'
#' Gosling, C. J., Solanes, A., Fusar-Poli, P., & Radua, J. (2023). metaumbrella: the first comprehensive suite to perform data analysis in umbrella reviews with stratification of the evidence. BMJ mental health, 26(1), e300534. https://doi.org/10.1136/bmjment-2022-300534
#'
#' Grant R. L. (2014). Converting an odds ratio to a range of plausible relative risks for better communication of research findings. BMJ (Clinical research ed.), 348, f7450. https://doi.org/10.1136/bmj.f7450
#'
#' Pearson, K. (1900). Mathematical Contributions to the Theory of Evolution. VII: On the Correlation of Characters Not Quantitatively Measurable. Philosophical Transactions of the Royal Society of London, Series A, 195, 1-47. https://doi.org/10.1098/rsta.1900.0022
#'
#' Veroniki, A. A., Pavlides, M., Patsopoulos, N. A., & Salanti, G. (2013). Reconstructing 2x2 contingency tables from odds ratios using the Di Pietrantonj method: difficulties, constraints and impact in meta-analysis results. Research synthesis methods, 4(1), 78-94. https://doi.org/10.1002/jrsm.1061
#'
#' Zhang, J., & Yu, K. F. (1998). What's the relative risk? A method of correcting the odds ratio in cohort studies of common outcomes. JAMA, 280(19), 1690-1691. https://doi.org/10.1001/jama.280.19.1690
#'
#' @examples
#' # n_cases beside the two arm sizes gives the four margins of the table: the risk
#' # ratio is solved exactly and the correlation uses the default or_to_cor = "bonett"
#' es_from_or_se(or = 2.12, logor_se = 0.242, n_exp = 120, n_nexp = 44, n_cases = 60)
#'
#' # the risk difference and the NNT also need the risk in the non-exposed group
#' es_from_or_se(or = 2.12, logor_se = 0.242, n_exp = 120, n_nexp = 44, n_cases = 60,
#'               baseline_risk = 0.25)
es_from_or_se <- function(or, logor, logor_se, baseline_risk,
                          small_margin_prop,
                          n_exp, n_nexp, n_cases, n_controls, n_sample,
                          or_to_rr = "metaumbrella_cases",
                          or_to_cor = "bonett", reverse_or) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("or", "logor", "logor_se", "baseline_risk", "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                        "n_controls", "n_sample"), environment(), "es_from_or_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "logor", "logor_se", "baseline_risk", "small_margin_prop",
                          "n_exp", "n_nexp", "n_cases", "n_controls", "n_sample", "reverse_or"),
                        environment(), "es_from_or_se")
  # case and spaces folded before the checks ('Grant' stopped the route, and a whole
  # convert_df() run with it; audit 2026-11-02b, C-11)
  or_to_cor <- .fold_option(or_to_cor)
  or_to_rr <- .fold_option(or_to_rr)

  if (!all(or_to_cor %in% c("pearson", "digby", "bonett", "lipsey_cooper"))) {
    stop(paste0("'",
                unique(or_to_cor[!or_to_cor %in% c("pearson", "digby", "bonett", "lipsey_cooper")]),
                "' not in tolerated values for the 'or_to_cor' argument. Possible inputs are: 'pearson', 'digby', 'bonett', 'lipsey_cooper'"))

  } else if (!all(or_to_rr %in% c("metaumbrella_cases", "metaumbrella_exp", "transpose", "grant", "dipietrantonj"))) {
    stop(paste0("'",
                unique(or_to_rr[!or_to_rr %in% c("metaumbrella_cases", "metaumbrella_exp", "transpose", "grant", "dipietrantonj")]),
                "' not in tolerated values for the 'or_to_rr' argument. Possible inputs are: 'metaumbrella_cases', 'metaumbrella_exp', 'transpose', 'grant', 'dipietrantonj'"))
  }


  # or = dat$or; logor = dat$logor; logor_se = dat$logor_se;
  # baseline_risk = dat$baseline_risk;
  # small_margin_prop = dat$small_margin_prop;
  # n_exp = dat$n_exp; n_nexp = dat$n_nexp; n_cases = dat$n_cases; n_controls = dat$n_controls;
  # or_to_rr = "metaumbrella_cases";
  # or_to_cor = "cooper_delta";
  # reverse_or <- rep(FALSE, length(or))
  # or_to_rr = "dipietrantonj"
  if (missing(or)) {
    or <- rep(NA_real_, length(logor))
  }
  if (missing(logor)) {
    logor <- rep(NA_real_, length(or))
  }
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(or))
  }
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on or <= 0,
  # but the Grant risk-difference block does not: it returns a fabricated rd with a
  # negative rd_se and a transposed CI (and rd_se exactly 0 at or = 0).
  or <- .ratio_or_na(or)
  if (missing(small_margin_prop)) {
    small_margin_prop <- rep(NA_real_, length(or))
  }
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(or))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(or))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(or))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(or))
  }
  if (missing(reverse_or)) {
    reverse_or <- rep(FALSE, length(or))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA_real_, length(or))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_or_se", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  # (and the ratio, so that the route it calls says nothing of these rows either)
  or[arm_big] <- NA_real_; logor[arm_big] <- NA_real_
  reverse_or <- .read_flag_argument(reverse_or, "reverse_or", "es_from_or_se")
  if (length(reverse_or) == 1) reverse_or = c(rep(reverse_or, length(or)))
  if (length(reverse_or) != length(or)) stop("The length of the 'reverse_or' argument is incorrectly specified.")

  # The values as printed, for the table reconstruction of or_to_rr = "metaumbrella_*": those
  # a calling route recorded (its interval, p-value or statistic), else this route's own odds
  # ratio and standard error (R/internal_or_rr_fit.R)
  fit_rec <- .fit_rec_take("or", length(or))
  if (is.null(fit_rec)) {
    fit_rec <- .fit_rec("se", est = ifelse(!is.na(or), or, logor),
                        est_log = is.na(or) & !is.na(logor), se = logor_se)
  }

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)

  # The four margins by the one rule of the package (.complete_margins(), I-1 of the broad
  # audit of 59f8bb0): three margins give the fourth, the total of the table is the sum of
  # the two arms, else of the two outcomes, else n_sample (QJ7), and margins that leave a group
  # empty are set aside (kC-01). The or_to_rr gates below ask for a specific PAIR, so an
  # identified table must reach them complete (AUDIT-2026-09-07). n_sample is the total of
  # the table from here on: the Bonett correlation reads it beside the margins (hA-04).
  mg <- .complete_margins(n_exp, n_nexp, n_cases, n_controls, n_sample)
  .warn_void_margins(mg$void, has_ratio = !is.na(or))
  n_exp <- mg$n_exp; n_nexp <- mg$n_nexp
  n_cases <- mg$n_cases; n_controls <- mg$n_controls
  n_sample <- mg$n_sample

  # A non-positive standard error would be carried unchanged into logor_se and
  # from there into a negative sampling variance. See R/internal_guards.R.
  logor_se <- .positive_or_na(logor_se)

  logOR <- suppressWarnings(log(or))

  d <- logOR * sqrt(3) / pi
  d_se <- sqrt(logor_se^2 * 3 / (pi^2))

  # n_sample is the total of the table (.complete_margins() above): no total from an arm of
  # 0 or fewer (nA-05, the arms are above 0 here), nor from two margins of 0 (S12, mB-04 /
  # mM-03), nor from margins that leave a group empty (kC-01)
  es <- .es_from_d(
    d = d, d_se = d_se, n_exp = n_exp, n_nexp = n_nexp,
    n_sample = n_sample, reverse = reverse_or,
    smd_to_cor = rep("lipsey_cooper", length(d))
  )

  row_miss = which(is.na(d_se))
  es$d[row_miss] <- es$d_se[row_miss] <-
    es$d_ci_lo[row_miss] <- es$d_ci_up[row_miss] <-
    es$g[row_miss] <- es$g_se[row_miss] <-
    es$g_ci_lo[row_miss] <- es$g_ci_up[row_miss] <- NA
  es$r[row_miss] <- es$r_se[row_miss] <-
    es$r_ci_lo[row_miss] <- es$r_ci_up[row_miss] <-
    es$z[row_miss] <- es$z_se[row_miss] <-
    es$z_ci_lo[row_miss] <- es$z_ci_up[row_miss] <- NA


  # OR -------
  es$logor <- ifelse(reverse_or, -logOR, logOR)
  es$logor_se <- logor_se
  es$logor_ci_lo <- es$logor - es$logor_se * qnorm(.975)
  es$logor_ci_up <- es$logor + es$logor_se * qnorm(.975)
  or_ci_lo <- exp(log(or) - logor_se * qnorm(.975))
  or_ci_up <- exp(log(or) + logor_se * qnorm(.975))

  # RR -------
  es$logrr <- es$logrr_se <- es$logrr_ci_lo <- es$logrr_ci_up <- NA

  dat_rr <- data.frame(
    or = or, logor_se = logor_se, or_ci_lo = or_ci_lo, or_ci_up = or_ci_up,
    n_cases = n_cases, n_controls = n_controls, n_exp = n_exp, n_nexp = n_nexp,
    baseline_risk = baseline_risk, or_to_rr = or_to_rr
  )

  # print(paste0(or, ", ", or_ci_lo, ", ", or_ci_up, ", ",n_exp, ", ",n_nexp))
  nn_miss <- with(dat_rr, which(
      (or_to_rr == "grant" & !is.na(or) & !is.na(baseline_risk)) |
      (or_to_rr == "metaumbrella_cases" & !is.na(or) & !is.na(logor_se) &
         !is.na(n_cases) & !is.na(n_controls)) |
      (or_to_rr == "metaumbrella_exp" & !is.na(or) & !is.na(logor_se) &
         !is.na(n_exp) & !is.na(n_nexp)) |
      (or_to_rr == "transpose" & !is.na(or) & !is.na(logor_se)) |
      (or_to_rr == "dipietrantonj" & !is.na(or) & !is.na(or_ci_lo) & !is.na(or_ci_up) &
         !is.na(n_exp) & !is.na(n_nexp))
  ))


  # Under a measure that reads no risk ratio, convert_df() sets skip_or_to_rr: nothing is
  # converted, rebuilt or refused (.or_rr_fit_needed(), audit of 2026-11-15, I-3)
  if (length(nn_miss) != 0 && !.fit_skip("or_to_rr")) {
    # one warning per method and cause for the rows whose table could not be chosen
    res_rr <- .fit_mapply(.or_to_rr, nn_miss,
      or = dat_rr$or[nn_miss],
      logor_se = dat_rr$logor_se[nn_miss],
      or_ci_lo = dat_rr$or_ci_lo[nn_miss],
      or_ci_up = dat_rr$or_ci_up[nn_miss],
      n_cases = dat_rr$n_cases[nn_miss],
      n_controls = dat_rr$n_controls[nn_miss],
      n_exp = dat_rr$n_exp[nn_miss],
      n_nexp = dat_rr$n_nexp[nn_miss],
      baseline_risk = dat_rr$baseline_risk[nn_miss],
      or_to_rr = dat_rr$or_to_rr[nn_miss],
      fit = .fit_rec_rows(fit_rec)[nn_miss]
    )
    .fit_warn(attr(res_rr, "fit_hits"), "or_to_rr",
              if (is.na(fit_rec$route)) "es_from_or_se" else fit_rec$route)
    res_rr <- data.frame(res_rr)
    # Columns come out of t(mapply(...)) positionally as logrr / logrr_se /
    # logrr_ci_lo / logrr_ci_up. .mapply_col() forces each to a plain numeric
    # vector of the right length; the previous unlist()-based extraction was a
    # no-op on the numeric-matrix path (the data.frame columns are named X1..X4,
    # not logrr*) and silently recycled values on the list-matrix path.
    rr_es    <- .mapply_col(res_rr, 1)
    rr_se    <- .mapply_col(res_rr, 2)
    rr_ci_lo <- .mapply_col(res_rr, 3)
    rr_ci_up <- .mapply_col(res_rr, 4)
    es$logrr[nn_miss] <- ifelse(reverse_or[nn_miss], -rr_es, rr_es)
    es$logrr_se[nn_miss] <- rr_se
    # On reverse, negate and swap the CI bounds (new_lo = -old_up, new_up = -old_lo).
    # Swapping alone leaves a wrong-signed, inverted interval that does not bracket
    # -logrr.
    es$logrr_ci_lo[nn_miss] <- ifelse(reverse_or[nn_miss], -rr_ci_up, rr_ci_lo)
    es$logrr_ci_up[nn_miss] <- ifelse(reverse_or[nn_miss], -rr_ci_lo, rr_ci_up)
  }

  # COR -------
  # Derive small_margin_prop when the user left it blank.
  #
  # Bonett & Price (2005, p. 216) define pmin as "the smallest marginal proportion" of
  # the 2x2 table, i.e. min(p1+, p2+, p+1, p+2). Those four margins are exactly
  # n_exp, n_nexp, n_cases and n_controls over n_sample. The two margin pairs
  # (n_exp/n_nexp and n_cases/n_controls) each sum to n_sample, so n_sample plus one
  # member of each pair determines the whole table: there are four equivalent ways to
  # describe it, and all four must work.
  #
  # The back-fill below is therefore symmetric. Deriving only n_nexp from n_exp and
  # n_controls from n_cases would let a user who entered the other member of either
  # pair fall out of the gate and keep the lipsey_cooper value instead. For one table
  # (n_exp 40, n_nexp 60, n_cases 30, n_controls 70, n_sample 100, or 2.5,
  # logor_se 0.2) only n_exp + n_cases gave the bonett r = 0.326978458193; the other
  # three gave 0.243943602135 / 0.243470956833 / 0.243943602135, bit-identical to
  # or_to_cor = "lipsey_cooper" on the same inputs.
  #
  # n_exp and n_cases are then the ones .or_to_cor() consumes (its c formula names them
  # directly), so the back-filled values, not the raw arguments, go into dat_cor.
  #
  # Without this, small_margin_prop is a user-entered column with no derivation
  # anywhere, so a blank cell, which is the normal case, drops the row out of the gate
  # and leaves the lipsey_cooper r computed by .es_from_d() above in place. Since
  # convert_df() defaults to or_to_cor = "bonett", the default method would then
  # usually not run: or = 2, logor_se = 0.2, n_exp = n_nexp = 50, n_cases = 40,
  # n_controls = 60 returns r = 0.1876806337 (lipsey_cooper) where bonett gives
  # 0.2586008221. The fall-through is not even stable, because the block below NA's
  # every non-lipsey_cooper row before refilling only the gated ones: a blank-pmin row
  # returns NA rather than 0.1876806337 whenever some other row in the same data frame
  # does carry small_margin_prop, so a row's own ES would depend on another row.
  #
  # Margins are taken uncorrected, with no +0.5 per cell. That reproduces all three of
  # Bonett & Price's worked examples as printed: Ex1 f=(203,186,167,374) -> .333/.048/
  # (.237,.424); Ex2 f=(4,6,1,89) -> .831/.108/(.488,.956); Ex3 f=(143,52,41,164) ->
  # .741/.0446/(.641,.817). The paper's own prose ("computed ... after 0.5 has been
  # added to each cell frequency") would give .835 on Ex2, so its printed numbers use
  # the uncorrected margins and this convention is the faithful one.
  #
  # A user-supplied small_margin_prop always wins. The derivation is skipped unless the
  # four implied margins are strictly positive and both margin pairs sum to n_sample:
  # a degenerate or self-contradictory table has no coherent pmin (and can send c
  # negative, flipping the sign of r), so such a row keeps the old fall-through.
  # A supplied small_margin_prop outside (0, 0.5] is not a smallest marginal proportion.
  # .or_to_cor() blanks it, after this gate had let the row through, so r came back NA
  # with no message and no 'digby' fallback. It is treated as missing here instead:
  # derived from the margins when they allow it, otherwise the row falls back to
  # 'digby' with the message (audit 2026-10-07).
  small_margin_prop <- ifelse(!is.na(small_margin_prop) &
                                (small_margin_prop <= 0 | small_margin_prop > 0.5),
                              NA_real_, small_margin_prop)
  # the margins were completed by the rule above (.complete_margins()), n_sample being the
  # total of the table: no second completion here (I-1 of the broad audit of 59f8bb0)
  n_exp_marg <- n_exp
  n_cases_marg <- n_cases
  n_nexp_marg <- n_nexp
  n_controls_marg <- n_controls
  margins_ok <- !is.na(n_sample) &
    !is.na(n_exp_marg) & !is.na(n_cases_marg) &
    !is.na(n_nexp_marg) & !is.na(n_controls_marg) &
    n_exp_marg > 0 & n_nexp_marg > 0 & n_cases_marg > 0 & n_controls_marg > 0 &
    abs(n_exp_marg + n_nexp_marg - n_sample) <= 1e-8 * pmax(1, abs(n_sample)) &
    abs(n_cases_marg + n_controls_marg - n_sample) <= 1e-8 * pmax(1, abs(n_sample))
  small_margin_prop <- ifelse(
    is.na(small_margin_prop) & margins_ok,
    pmin(n_exp_marg, n_nexp_marg, n_cases_marg, n_controls_marg) / n_sample,
    small_margin_prop
  )

  # Only hand .or_to_cor() a back-filled margin when the implied table is coherent;
  # otherwise keep the raw value so an incoherent row still fails the gate below.
  dat_cor <- data.frame(
    or = or, logor_se = logor_se,
    n_cases = ifelse(margins_ok, n_cases_marg, n_cases),
    n_exp = ifelse(margins_ok, n_exp_marg, n_exp),
    n_sample = n_sample,
    small_margin_prop = small_margin_prop,
    or_to_cor = or_to_cor
  )

  nn_miss <- with(dat_cor, which(
    (or_to_cor == "bonett" & !is.na(or) & !is.na(logor_se) &
       !is.na(small_margin_prop) & !is.na(n_sample) &
      !is.na(n_exp) & !is.na(n_cases)) |
      (or_to_cor == "pearson" & !is.na(or) & !is.na(logor_se)) |
      (or_to_cor == "digby" & !is.na(or) & !is.na(logor_se))
  ))

  # A row that requested a conversion other than "lipsey_cooper" but does not carry that
  # method's inputs keeps the "lipsey_cooper" R/Z computed earlier, and the substitution
  # is reported. Blanking such a row to NA has two consequences. First, activating the
  # small_margin_prop derivation switches the blanking on for the whole call, so
  # margin-poor rows that would otherwise be estimated come back as NA and the study is
  # lost. Second, taking the decision inside the `if (length(nn_miss) != 0)` block means
  # it applies only when some other row qualified, so one and the same row returns a
  # number when called alone and NA when called beside an eligible peer.
  # Note this is read from the recycled column, not the raw argument: with a scalar
  # or_to_cor, which(or_to_cor != "lipsey_cooper") has length 1 and names only row 1.
  # Restricted to rows that actually have an odds ratio to convert: a row with no OR has
  # no correlation by any method, so it has not "fallen back" to anything.
  fallback <- setdiff(
    which(dat_cor$or_to_cor != "lipsey_cooper" &
            !is.na(dat_cor$or) & !is.na(dat_cor$logor_se)),
    nn_miss
  )
  # silent under convert_df(verbose = FALSE), which sets "quiet" (see .notify_once()). A row
  # note (.mcv_row_message(), R/internal_guards.R): the user routes call this route on the rows
  # of one type and re-signal it on the rows of the data (broad audit of 59f8bb0, hX-09: the
  # odds ratios of rows 4 and 5 were named "row(s) 1, 2"). The margins it names are those of
  # the rule of the package (.complete_margins(), I-1).
  if (length(fallback) != 0 &&
      !isTRUE(get0("quiet", envir = .mcv_notices, ifnotfound = FALSE))) {
    asked <- unique(as.character(dat_cor$or_to_cor[fallback]))
    .mcv_row_message(fallback, function(r) paste0(
      "or_to_cor = '", paste(asked, collapse = "' / '"), "': row(s) ",
      paste(r, collapse = ", "), " do not carry the inputs this conversion ",
      "requires, so their R and Z were obtained with 'digby' instead. ",
      "'bonett' needs one of ('n_exp', 'n_nexp'), one of ('n_cases', 'n_controls') and the ",
      "total of the table ('n_sample', or the two members of a pair): its coefficient reads ",
      "the margins, and 'small_margin_prop' is derived from them, so supplying it on its own ",
      "does not make the row eligible. 'digby' and 'pearson' need no margins at all."))
  }

  # Both the eligible rows and the fallback rows assign the same eight columns, so the
  # assignment is written once. On reverse, negate and swap each CI (new_lo = -old_up,
  # new_up = -old_lo). For r, tanh is odd, so negate-and-swap of the r bounds is correct
  # even for the asymmetric, z-back-transformed r interval. Swapping alone leaves
  # inverted, wrong-signed bounds.
  .assign_cor <- function(es, idx, res) {
    v <- lapply(1:8, function(j) .mapply_col(res, j))
    rv <- reverse_or[idx]
    es$r[idx]       <- ifelse(rv, -v[[1]], v[[1]])
    es$r_se[idx]    <- v[[2]]
    es$r_ci_lo[idx] <- ifelse(rv, -v[[4]], v[[3]])
    es$r_ci_up[idx] <- ifelse(rv, -v[[3]], v[[4]])
    es$z[idx]       <- ifelse(rv, -v[[5]], v[[5]])
    es$z_se[idx]    <- v[[6]]
    es$z_ci_lo[idx] <- ifelse(rv, -v[[8]], v[[7]])
    es$z_ci_up[idx] <- ifelse(rv, -v[[7]], v[[8]])
    es
  }

  if (length(nn_miss) != 0) {
    res_cor <- .mapply_memo(.or_to_cor,
      or = dat_cor$or[nn_miss],
      logor_se = dat_cor$logor_se[nn_miss],
      n_cases = dat_cor$n_cases[nn_miss],
      n_exp = dat_cor$n_exp[nn_miss],
      n_sample = dat_cor$n_sample[nn_miss],
      small_margin_prop = dat_cor$small_margin_prop[nn_miss],
      or_to_cor = dat_cor$or_to_cor[nn_miss]
    )
    es <- .assign_cor(es, nn_miss, res_cor)
  }

  # A row that cannot use the conversion it asked for still gets one, and which one is a
  # real choice rather than a leftover. Keeping the "lipsey_cooper" R/Z that
  # .es_from_d() had already computed, purely because that value happens to be sitting
  # there, is the worst of the four options. Measured against the tetrachoric
  # correlation of the underlying table over 1176 coherent 2x2 tables (OR 1.25-8,
  # N 80-1000, 49 margin splits): mean |error| 0.0950, against digby 0.0169, pearson
  # 0.0271 and bonett 0.0084. digby is closer in 1160 of the 1176 cells (98.6%) and
  # wins at every OR and every N on average; the 16 cells it loses are all at OR >= 5,
  # and it loses by little.
  #
  # digby also needs strictly less than what it replaces. Its coefficient c = 3/4 is a
  # constant, so it reads no margins at all, whereas lipsey_cooper needs the arm sizes
  # and returns NA without them. Measured on `or` + `logor_se` alone: digby 0.2542,
  # lipsey_cooper NA. So this widens what a margin-poor row can produce rather than
  # narrowing it, and rows that would otherwise come back empty carry an estimate.
  #
  # A user who explicitly asks for "lipsey_cooper" is untouched: such rows are excluded
  # from `fallback` by construction, so the rule "do not remove what the user asked for"
  # still holds.
  if (length(fallback) != 0) {
    res_fb <- .mapply_memo(.or_to_cor,
      or = dat_cor$or[fallback],
      logor_se = dat_cor$logor_se[fallback],
      n_cases = dat_cor$n_cases[fallback],
      n_exp = dat_cor$n_exp[fallback],
      n_sample = dat_cor$n_sample[fallback],
      small_margin_prop = dat_cor$small_margin_prop[fallback],
      or_to_cor = rep("digby", length(fallback))
    )
    es <- .assign_cor(es, fallback, res_fb)
  }

  # Risk difference from OR + baseline_risk (Grant 2014)
  treatment_risk <- (or * baseline_risk) / (1 - baseline_risk + or * baseline_risk)
  rd <- baseline_risk - treatment_risk

  # delta method
  drd_dor <- baseline_risk * (1 - baseline_risk) / (1 - baseline_risk + or * baseline_risk)^2
  rd_se <- abs(drd_dor) * or * logor_se

  # A derived risk-difference SE of exactly 0 is a zero sampling variance -- an infinite
  # inverse-variance weight, or an rma() abort. It arises at baseline_risk = 0, where
  # drd_dor = BR(1 - BR)/denom^2 = 0. Given the delta method own assumption that
  # baseline_risk is a known constant, rd = 0 IS the correct conditional point estimate
  # there; what is wrong is shipping it as a poolable row, so the row declines both.
  # The guard is keyed on the SE and never on rd itself: a genuinely null risk
  # difference has rd = 0 with a perfectly good standard error and must survive.
  # baseline_risk = 0 stays legal on the log scale (the rare-disease limit, where the
  # grant conversions become the identity). See R/internal_guards.R.
  degenerate_rd <- !is.na(rd_se) & rd_se <= 0
  rd_se <- .positive_or_na(rd_se)
  rd <- ifelse(degenerate_rd, NA_real_, rd)

  es$rd <- ifelse(reverse_or, -rd, rd)
  es$rd_se <- rd_se
  es$rd_ci_lo <- es$rd - qnorm(.975) * rd_se
  es$rd_ci_up <- es$rd + qnorm(.975) * rd_se

  es$nnt <- ifelse(rd == 0, NA, 1 / rd)
  es$nnt <- ifelse(reverse_or, -es$nnt, es$nnt)
  es$nnt_se <- ifelse(rd == 0, NA, rd_se / rd^2)
  rd_ci_lo_raw <- rd - qnorm(.975) * rd_se
  rd_ci_up_raw <- rd + qnorm(.975) * rd_se
  # Non-strict: a bound landing exactly on 0 is still the Altman discontinuity, and
  # the reciprocal of +0 is a literal Inf where the neighbouring input returns NA.
  crosses_zero <- (rd_ci_lo_raw <= 0 & rd_ci_up_raw >= 0) | rd == 0
  es$nnt_ci_lo <- ifelse(crosses_zero, NA,
                          ifelse(reverse_or, -1 / rd_ci_lo_raw, 1 / rd_ci_up_raw))
  es$nnt_ci_up <- ifelse(crosses_zero, NA,
                          ifelse(reverse_or, -1 / rd_ci_up_raw, 1 / rd_ci_lo_raw))

  es$info_used <- "or_se"
  es <- .blank_route_rows(es, arm_big)
  return(es)
}

#' Convert an odds ratio
#'
#' Computes the standard error of the log odds ratio from the odds ratio and the margins of
#' the 2x2 table, then the effect sizes as [es_from_or_se()] does
#'
#' @param or Odds ratio
#' @param logor Log odds ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param n_exp Number of participants in the exposed group (see [es_from_or_se()] for the
#'   formulas that need it)
#' @param n_nexp Number of participants in the non-exposed group (see [es_from_or_se()] for
#'   the formulas that need it)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls.
#'   With `or_to_cor = "lipsey_cooper"`, `n_sample` alone is taken as two groups of equal size
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `or_to_rr = "grant"`, the risk difference and the NNT, and all
#'   three also need the margins that give the standard error (see Standard error)
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (above 0 and at most 0.5). Left blank, it is derived from the margins
#' @param reverse_or If `TRUE`, the direction of the effect sizes is reversed
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio,
#'   `"metaumbrella_cases"` (the default), `"metaumbrella_exp"`, `"grant"`, `"transpose"`
#'   or `"dipietrantonj"` (see [es_from_or_se()])
#' @param or_to_cor Formula that converts an odds ratio into a correlation, `"bonett"` (the
#'   default), `"pearson"`, `"digby"` or `"lipsey_cooper"` (see [es_from_or_se()])
#'
#' @details
#' The function computes the standard error of the log odds ratio, then the risk ratio
#' (RR), the Cohen's d (D), the Hedges' g (G) and the correlations (R, Z) as
#' [es_from_or_se()].
#'
#' ## Standard error
#' When the margins give the two group sizes and the number of cases or controls, the 2x2
#' table is determined, and the standard error is the Woolf standard error of that table.
#'
#' Otherwise the function averages the variance of the log odds ratio over every 2x2 table
#' compatible with the odds ratio and the numbers of cases and controls (Gosling et al.,
#' 2023). Near-empty tables have a very large variance and count as much as plausible ones,
#' so this standard error is too wide and the study gets too little weight.
#'
#' Prefer [es_from_or_se()], [es_from_or_ci()] or [es_from_or_pval()] whenever the study
#' reports a standard error, a confidence interval or a p-value. [convert_df()] skips this
#' function on any row that reports an SE or a CI.
#'
#' ## Risk ratio
#' The risk ratio taken from a rebuilt table assumes that its margins were observed, as in a
#' cohort study, a trial or a cross-sectional sample. In a case-control study the design
#' sets the numbers of cases and controls, so only the odds ratio is estimable.
#'
#' Use `or_to_rr = "transpose"` there for a rare outcome, or `"grant"` with the risk of the
#' outcome among the non-exposed in the source population (`baseline_risk`).
#'
#' With the numbers of cases and controls alone, the table is searched from the odds ratio
#' only, because its standard error is imputed. Several tables usually reproduce it with
#' different risk ratios, so the risk ratio is often `NA` (with a warning).
#'
#' @references
#' Gosling, C. J., Solanes, A., Fusar-Poli, P., & Radua, J. (2023). metaumbrella: the first comprehensive suite to perform data analysis in umbrella reviews with stratification of the evidence. BMJ mental health, 26(1), e300534. https://doi.org/10.1136/bmjment-2022-300534
#'
#' @export es_from_or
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
#'  \code{natural effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + RR + NNT + RD\cr
#'  \code{} \tab D + G + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Odds Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' es_or_guess <- es_from_or(or = 0.5, n_cases = 210, n_controls = 220)
#' es_or <- es_from_or_se(or = 0.5, logor_se = 0.2, n_cases = 210, n_controls = 220)
#' es_or_guess$logor_se # standard error imputed from the margins, too wide (see Standard error)
#' es_or$logor_se # standard error reported by the source study (here an invented value)
#' # Several 2x2 tables of 210 cases and 220 controls reproduce these values with different
#' # risk ratios, so the risk ratio is NA in both calls and a warning says so
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so), and the risk difference and the NNT are NA without baseline_risk.
es_from_or <- function(or, logor, n_cases, n_controls, n_sample,
                       small_margin_prop, baseline_risk,
                       n_exp, n_nexp,
                       or_to_cor = "bonett", or_to_rr = "metaumbrella_cases",
                       reverse_or) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("or", "logor", "n_cases", "n_controls", "n_sample", "small_margin_prop", "baseline_risk",
                        "n_exp", "n_nexp"), environment(), "es_from_or")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "logor", "n_cases", "n_controls", "n_sample",
                          "small_margin_prop", "baseline_risk", "n_exp", "n_nexp", "reverse_or"),
                        environment(), "es_from_or")
  if (missing(or)) {
    or <- rep(NA_real_, length(logor))
  }
  if (missing(logor)) {
    logor <- rep(NA_real_, length(or))
  }
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(or))
  }
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on or <= 0,
  # but the Grant risk-difference block does not: it returns a fabricated rd with a
  # negative rd_se and a transposed CI (and rd_se exactly 0 at or = 0).
  or <- .ratio_or_na(or)
  if (missing(small_margin_prop)) {
    small_margin_prop <- rep(NA_real_, length(or))
  }
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(or))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(or))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(or))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(or))
  }
  if (missing(reverse_or)) {
    reverse_or <- rep(FALSE, length(or))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA_real_, length(or))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R):
  # the route hands its sizes to es_from_or_se(), which refuses such a row, so it is refused here,
  # under the name of this route
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_or", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  or[arm_big] <- NA_real_; logor[arm_big] <- NA_real_
  reverse_or <- .read_flag_argument(reverse_or, "reverse_or", "es_from_or")

  or_printed <- ifelse(!is.na(or), or, logor)
  or_printed_log <- is.na(or) & !is.na(logor)
  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)

  # The four margins by the one rule of the package (.complete_margins(), I-1 of the broad
  # audit of 59f8bb0, as in es_from_or_se()): the standard error imputed below reads n_cases
  # and n_controls, and a row entered with n_sample and n_cases had none where the same row
  # entered with n_controls had one (Q-C1-4); an n_sample that is not the sum of the two arms
  # completed a margin of another table (hA-04: 341 cases for 41).
  mg <- .complete_margins(n_exp, n_nexp, n_cases, n_controls, n_sample)
  .warn_void_margins(mg$void, has_ratio = !is.na(or))
  n_exp <- mg$n_exp; n_nexp <- mg$n_nexp
  n_cases <- mg$n_cases; n_controls <- mg$n_controls
  n_sample <- mg$n_sample

  # When n_exp / n_nexp are also supplied the table is exactly identified, and the
  # same call already solves it for its risk ratio (.or_to_rr -> .solve_2x2_from_or).
  # The enumeration average below is then not "the best one can do without a reported
  # uncertainty": it is 1.08x-1.61x wider than the Woolf SE of the very table the RR
  # was read from, so the same row carried two inconsistent precisions and the study
  # got 39-86% of its correct weight (AUDIT-2026-09-07). Use the solved table's exact
  # SE, and keep the enumeration for rows the margins do not identify. Any three margins
  # identify the table (audit 2026-10-07): the rule above completes the fourth.
  se_exact <- mapply(function(o, ne, nn, nc) {
    tab <- .solve_2x2_from_or(o, ne, nn, nc)
    if (is.null(tab)) return(NA_real_)
    sqrt(sum(1 / unlist(tab)))
  }, or, n_exp, n_nexp, n_cases)
  exact <- is.finite(se_exact) & se_exact > 0

  # The enumeration (.se_from_or()) runs only where the table is not solved: a solved row paid
  # it for nothing (6 s at 100 million cases), and beyond the size where .se_from_or() computes
  # no variance it warned on such a row too. Its warning is gathered into one that names the
  # rows (audit of 2026-11-15, H-C6-3).
  log_or_se <- data.frame(se = ifelse(exact, se_exact, NA_real_))
  big <- integer(0)
  big_msg <- NULL
  for (i in which(!exact)) {
    log_or_se$se[i] <- withCallingHandlers(
      .se_from_or(c(or[i], n_cases[i], n_controls[i]))$se,
      warning = function(w) {
        big <<- c(big, i)
        if (is.null(big_msg)) big_msg <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      })
  }
  if (length(big)) {
    .mcv_row_warning(big, function(r) paste0("For ", .fit_rows_txt(r), ": ",
                                             sub(" \\(here [^)]*\\)", "", big_msg)))
  }

  # the odds ratio alone was printed: the standard error above is imputed, so the table
  # reconstruction of or_to_rr = "metaumbrella_*" reads the estimate only (R/internal_or_rr_fit.R)
  old_rec <- .fit_rec_set("or", .fit_rec("or", est = or_printed, est_log = or_printed_log,
                                         route = "es_from_or"))
  on.exit(.fit_rec_set("or", old_rec), add = TRUE)

  es <- es_from_or_se(
    or = or, logor_se = log_or_se$se,
    n_cases = n_cases, n_controls = n_controls,
    small_margin_prop = small_margin_prop,
    baseline_risk = baseline_risk, n_sample=n_sample,
    n_exp = n_exp, n_nexp = n_nexp,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_or
  )

  es <- .blank_nnt(es, is.na(es$logor_se))
  es$info_used <- "or"
  es <- .blank_route_rows(es, arm_big)
  return(es)
}

#' Convert an odds ratio and its 95% CI
#'
#' Computes the standard error of the log odds ratio from its 95% CI, then the effect sizes
#' as [es_from_or_se()] does
#'
#' @param or Odds ratio
#' @param logor Log odds ratio
#' @param or_ci_lo Lower bound of the 95% CI of the odds ratio
#' @param or_ci_up Upper bound of the 95% CI of the odds ratio
#' @param logor_ci_lo Lower bound of the 95% CI of the log odds ratio
#' @param logor_ci_up Upper bound of the 95% CI of the log odds ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param n_exp Number of participants in the exposed group (see [es_from_or_se()] for the
#'   formulas that need it)
#' @param n_nexp Number of participants in the non-exposed group (see [es_from_or_se()] for
#'   the formulas that need it)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls.
#'   With `or_to_cor = "lipsey_cooper"`, `n_sample` alone is taken as two groups of equal size
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `or_to_rr = "grant"`, the risk difference and the NNT. With
#'   `or_to_rr = "metaumbrella_exp"`, it gives the number of cases that solves the 2x2 table
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (above 0 and at most 0.5). Left blank, it is derived from the margins
#' @param reverse_or If `TRUE`, the direction of the effect sizes is reversed
#' @param or_to_cor Formula that converts an odds ratio into a correlation, `"bonett"` (the
#'   default), `"pearson"`, `"digby"` or `"lipsey_cooper"` (see [es_from_or_se()])
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio,
#'   `"metaumbrella_cases"` (the default), `"metaumbrella_exp"`, `"grant"`, `"transpose"`
#'   or `"dipietrantonj"` (see [es_from_or_se()])
#' @param max_asymmetry Not used by this function. The asymmetry of the intervals is
#'   checked by \code{\link{convert_df}} (see its \code{max_asymmetry} argument)
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function computes the standard error of the log odds ratio from its 95% CI
#' (Cochrane Handbook, section 6.3.2), then the effect sizes as [es_from_or_se()]
#' \deqn{logor\_se = \frac{\log(or\_ci\_up) - \log(or\_ci\_lo)}{2 \times qnorm(0.975)}}{logor_se = (log(or_ci_up) - log(or_ci_lo)) / (2 * qnorm(0.975))}
#'
#' A lower bound of exactly 0 is taken as a small bound printed as 0.00. The standard error
#' then comes from the upper half of the interval and needs the odds ratio itself
#' \deqn{logor\_se = \frac{\log(or\_ci\_up) - \log(or)}{qnorm(0.975)}}{logor_se = (log(or_ci_up) - log(or)) / qnorm(0.975)}
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @export es_from_or_ci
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
#'  \code{natural effect size measure} \tab OR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab RR + NNT + RD\cr
#'  \code{} \tab D + G + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Odds Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @md
#'
#' @examples
#' # 30 of 100 against 15 of 100: the odds ratio and its interval of that table, with the
#' # risk of the outcome among the non-exposed (15 of 100)
#' es_or <- es_from_or_ci(
#'   or = 2.43, or_ci_lo = 1.21, or_ci_up = 4.87,
#'   n_cases = 45, n_controls = 155, baseline_risk = 0.15,
#'   or_to_rr = "grant"
#' )
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so): see the example of es_from_or_se().
es_from_or_ci <- function(or, or_ci_lo, or_ci_up, logor, logor_ci_lo, logor_ci_up,
                          baseline_risk, small_margin_prop, n_exp, n_nexp,
                          n_cases, n_controls, n_sample, max_asymmetry = 10,
                          or_to_cor = "bonett", or_to_rr = "metaumbrella_cases",
                          reverse_or,
                          ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("or", "or_ci_lo", "or_ci_up", "logor", "logor_ci_lo", "logor_ci_up", "baseline_risk",
                        "small_margin_prop", "n_exp", "n_nexp", "n_cases", "n_controls",
                        "n_sample"), environment(), "es_from_or_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "or_ci_lo", "or_ci_up", "logor", "logor_ci_lo", "logor_ci_up",
                          "baseline_risk", "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                          "n_controls", "n_sample", "reverse_or",
                          "ci_level"),
                        environment(), "es_from_or_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)
  if (missing(or)) {
    or <- rep(NA_real_, length(logor))
  }
  if (missing(logor)) {
    logor <- rep(NA_real_, length(or))
  }
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(or))
  }
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on or <= 0,
  # but the Grant risk-difference block does not: it returns a fabricated rd with a
  # negative rd_se and a transposed CI (and rd_se exactly 0 at or = 0).
  or <- .ratio_or_na(or)
  if (missing(small_margin_prop)) {
    small_margin_prop <- rep(NA_real_, length(or))
  }
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(or))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(or))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(or))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(or))
  }
  if (missing(or_ci_lo)) {
    or_ci_lo <- rep(NA_real_, length(or))
  }
  if (missing(logor_ci_lo)) {
    logor_ci_lo <- rep(NA_real_, length(or))
  }
  if (missing(or_ci_up)) {
    or_ci_up <- rep(NA_real_, length(or))
  }
  if (missing(logor_ci_up)) {
    logor_ci_up <- rep(NA_real_, length(or))
  }
  if (missing(reverse_or)) {
    reverse_or <- rep(FALSE, length(or))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA_real_, length(or))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_or_ci", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  # (and the ratio, so that the route it calls says nothing of these rows either)
  or[arm_big] <- NA_real_; logor[arm_big] <- NA_real_
  reverse_or <- .read_flag_argument(reverse_or, "reverse_or", "es_from_or_ci")

  # the odds ratio and its interval as printed, for the table reconstruction of or_to_rr =
  # "metaumbrella_*" (R/internal_or_rr_fit.R)
  old_rec <- .fit_rec_set("or", .fit_rec(
    "ci", est = ifelse(!is.na(or), or, logor), est_log = is.na(or) & !is.na(logor),
    lo = ifelse(!is.na(or_ci_lo), or_ci_lo, logor_ci_lo),
    lo_log = is.na(or_ci_lo) & !is.na(logor_ci_lo),
    up = ifelse(!is.na(or_ci_up), or_ci_up, logor_ci_up),
    up_log = is.na(or_ci_up) & !is.na(logor_ci_up), p = p_ci, route = "es_from_or_ci"))
  on.exit(.fit_rec_set("or", old_rec), add = TRUE)

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)


  # A lower bound printed as 0 (0.00 in a table) is a small positive bound rounded to
  # zero. log() cannot read it, but with the estimate the upper bound still gives the
  # half-width of the Wald interval on the log scale, so the row is not lost (it was
  # set to missing as an impossible value; audit 2026-10-07).
  lo_zero <- is.na(logor_ci_lo) & !is.na(or_ci_lo) & or_ci_lo == 0
  logor_ci_lo <- ifelse(is.na(logor_ci_lo) & !is.na(or_ci_lo) & !lo_zero, log(or_ci_lo), logor_ci_lo)
  logor_ci_up <- ifelse(is.na(logor_ci_up) & !is.na(or_ci_up), log(or_ci_up), logor_ci_up)
  logor_se <- .ci_width(logor_ci_lo, logor_ci_up) / (2 * qnorm(p_ci))
  half_up <- logor_ci_up - suppressWarnings(log(or))
  logor_se <- ifelse(lo_zero & !is.na(half_up) & half_up > 0, half_up / qnorm(p_ci), logor_se)

  es <- es_from_or_se(
    or = or, logor_se = logor_se,
    n_cases = n_cases, n_controls = n_controls,
    baseline_risk = baseline_risk, small_margin_prop = small_margin_prop,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_or
  )

  # an interval that gives no standard error (a bound missing or infinite, two equal bounds)
  # leaves no NNT, as on the RD routes (audit of 2026-11-15, H-C7-1, sisters of jC-03)
  es <- .blank_nnt(es, is.na(.positive_or_na(logor_se)))
  es$info_used <- "or_ci"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}

#' Convert an odds ratio and its p-value
#'
#' Computes the standard error of the log odds ratio from its p-value, then the effect sizes
#' as [es_from_or_se()] does
#'
#' @param or Odds ratio
#' @param logor Log odds ratio
#' @param or_pval P-value of the odds ratio
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param n_exp Number of participants in the exposed group (see [es_from_or_se()] for the
#'   formulas that need it)
#' @param n_nexp Number of participants in the non-exposed group (see [es_from_or_se()] for
#'   the formulas that need it)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls.
#'   With `or_to_cor = "lipsey_cooper"`, `n_sample` alone is taken as two groups of equal size
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `or_to_rr = "grant"`, the risk difference and the NNT. With
#'   `or_to_rr = "metaumbrella_exp"`, it gives the number of cases that solves the 2x2 table
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (above 0 and at most 0.5). Left blank, it is derived from the margins
#' @param reverse_or If `TRUE`, the direction of the effect sizes is reversed
#' @param or_to_cor Formula that converts an odds ratio into a correlation, `"bonett"` (the
#'   default), `"pearson"`, `"digby"` or `"lipsey_cooper"` (see [es_from_or_se()])
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio,
#'   `"metaumbrella_cases"` (the default), `"metaumbrella_exp"`, `"grant"`, `"transpose"`
#'   or `"dipietrantonj"` (see [es_from_or_se()])
#'
#' @details
#' The function computes the standard error of the log odds ratio from its p-value
#' (Cochrane Handbook, section 6.3.2), then the effect sizes as [es_from_or_se()]
#' \deqn{logor\_se = \left|\frac{\log(or)}{qnorm(or\_pval / 2, lower.tail = FALSE)}\right|}{logor_se = abs(log(or) / qnorm(or_pval / 2, lower.tail = FALSE))}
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
#'  \code{natural effect size measure} \tab OR\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab RR + NNT + RD\cr
#'  \code{} \tab D + G + R + Z\cr
#'  \tab \cr
#'  \code{required input data} \tab See 'Odds Ratio'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @export es_from_or_pval
#'
#' @references
#' Higgins, J. P., Thomas, J., Chandler, J., Cumpston, M., Li, T., Page, M. J., & Welch, V. A. (Eds.). (2019). Cochrane handbook for systematic reviews of interventions. John Wiley & Sons.
#'
#' @md
#'
#' @examples
#' # 30 of 100 against 15 of 100: with 45 cases and 155 controls, this odds ratio and its
#' # p-value reproduce that table, and the risk ratio is taken from it
#' es_or <- es_from_or_pval(
#'   or = 2.43, or_pval = 0.012,
#'   n_cases = 45, n_controls = 155
#' )
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so), and the risk difference and the NNT are NA without baseline_risk.
es_from_or_pval <- function(or, logor, or_pval, baseline_risk, small_margin_prop,
                            n_exp, n_nexp, n_cases, n_controls, n_sample,
                            or_to_rr = "metaumbrella_cases",
                            or_to_cor = "bonett", reverse_or) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("or", "logor", "or_pval", "baseline_risk", "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                        "n_controls", "n_sample"), environment(), "es_from_or_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # The direction is the odds ratio's, so the flag is that of the 'or' column, read by every
  # route that reads it (maintainer, QH9 of the broad audit of 59f8bb0, hF-04): a p-value has
  # no sign of its own, unlike an F, and reverse_or_pval reversed the same OR on one route only.
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "logor", "or_pval", "baseline_risk", "small_margin_prop",
                          "n_exp", "n_nexp", "n_cases", "n_controls", "n_sample",
                          "reverse_or"),
                        environment(), "es_from_or_pval")
  if (missing(or)) {
    or <- rep(NA_real_, length(logor))
  }
  if (missing(logor)) {
    logor <- rep(NA_real_, length(or))
  }
  if (missing(baseline_risk)) {
    baseline_risk <- rep(NA_real_, length(or))
  }
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on or <= 0,
  # but the Grant risk-difference block does not: it returns a fabricated rd with a
  # negative rd_se and a transposed CI (and rd_se exactly 0 at or = 0).
  or <- .ratio_or_na(or)
  if (missing(small_margin_prop)) {
    small_margin_prop <- rep(NA_real_, length(or))
  }
  if (missing(n_exp)) {
    n_exp <- rep(NA_real_, length(or))
  }
  if (missing(n_nexp)) {
    n_nexp <- rep(NA_real_, length(or))
  }
  if (missing(n_cases)) {
    n_cases <- rep(NA_real_, length(or))
  }
  if (missing(n_controls)) {
    n_controls <- rep(NA_real_, length(or))
  }
  if (missing(reverse_or)) {
    reverse_or <- rep(FALSE, length(or))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA_real_, length(or))
  }
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_or_pval", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  # (and the ratio, so that the route it calls says nothing of these rows either)
  or[arm_big] <- NA_real_; logor[arm_big] <- NA_real_
  reverse_or <- .read_flag_argument(reverse_or, "reverse_or", "es_from_or_pval")

  # the odds ratio and its p-value as printed, for the table reconstruction of or_to_rr =
  # "metaumbrella_*" (R/internal_or_rr_fit.R)
  old_rec <- .fit_rec_set("or", .fit_rec("pval", est = ifelse(!is.na(or), or, logor),
                                         est_log = is.na(or) & !is.na(logor), stat = or_pval,
                                         route = "es_from_or_pval"))
  on.exit(.fit_rec_set("or", old_rec), add = TRUE)

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)
  logOR <- suppressWarnings(log(or))

  # p <= 0 and p >= 1 cannot be inverted into a standard error (see .pval_or_na()).
  or_pval <- .pval_or_na(or_pval)
  z_or <- qnorm(or_pval / 2, lower.tail = FALSE)
  logor_se <- abs(logOR / z_or)

  es <- es_from_or_se(
    or = or, logor_se = logor_se,
    baseline_risk = baseline_risk, small_margin_prop = small_margin_prop,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    n_cases = n_cases, n_controls = n_controls,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_or
  )

  es <- .blank_nnt(es, is.na(.positive_or_na(logor_se)))
  es$info_used <- "or_pval"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}

#' Convert an odds ratio or risk ratio and its Wald t statistic
#'
#' Computes the standard error of a log odds ratio or a log risk ratio from the Wald
#' statistic of a regression, then the effect sizes as [es_from_or_se()] or
#' [es_from_rr_se()] does
#'
#' @param or Odds ratio, from a logistic regression
#' @param logor Log odds ratio
#' @param rr Risk ratio, from a log-binomial or modified Poisson regression
#' @param logrr Log risk ratio
#' @param logreg_t Wald t statistic of a logistic, log-binomial or modified Poisson
#'   regression
#' @param n_cases Number of cases (participants with the event) in the two groups together
#' @param n_controls Number of controls (participants without the event) in the two groups
#'   together
#' @param n_exp Number of participants in the exposed group (see [es_from_or_se()] for the
#'   formulas that need it)
#' @param n_nexp Number of participants in the non-exposed group (see [es_from_or_se()] for
#'   the formulas that need it)
#' @param n_sample Total number of participants. The total of the 2x2 table is the sum of the
#'   two group sizes, or else of `n_cases` and `n_controls`, or else `n_sample`
#'
#'   This total gives the missing group size and the missing number of cases or controls.
#'   With `or_to_cor = "lipsey_cooper"`, `n_sample` alone is taken as two groups of equal size
#' @param baseline_risk Proportion of cases in the non-exposed group (never derived from other
#'   columns). It is needed by `or_to_rr = "grant"`, the risk difference and the NNT. With
#'   `or_to_rr = "metaumbrella_exp"`, it gives the number of cases that solves the 2x2 table
#' @param small_margin_prop Smallest of the four proportions given by the margins of the
#'   2x2 table (above 0 and at most 0.5). Left blank, it is derived from the margins
#' @param reverse_or,reverse_rr If `TRUE`, the direction of the effect sizes is reversed
#'   (`reverse_or` for an odds ratio and `reverse_rr` for a risk ratio)
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio,
#'   `"metaumbrella_cases"` (the default), `"metaumbrella_exp"`, `"grant"`, `"transpose"`
#'   or `"dipietrantonj"` (see [es_from_or_se()])
#' @param or_to_cor Formula that converts an odds ratio into a correlation, `"bonett"` (the
#'   default), `"pearson"`, `"digby"` or `"lipsey_cooper"` (see [es_from_or_se()])
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio, `"metaumbrella"`
#'   (the default), `"grant"`, `"transpose"` or `"dipietrantonj"` (see [es_from_rr_se()])
#'
#' @details
#' The function computes the standard error of the log odds ratio, or of the log risk
#' ratio, from the Wald statistic of the regression (\eqn{\beta}{beta} is the log OR or the
#' log RR)
#' \deqn{SE(\beta) = \frac{|\beta|}{|t|}}
#'
#' An odds ratio then goes through [es_from_or_se()], and a risk ratio through
#' [es_from_rr_se()].
#'
#' A risk ratio gives no Cohen's d, Hedges' g or correlation (see [es_from_rr_se()]), so
#' these come only from an odds ratio. To obtain them from a risk ratio, convert it to an
#' odds ratio first (with the baseline risk) and enter the odds ratio.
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
#'  \code{natural effect size measure} \tab OR + RR \cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab From an OR, D + G + R + Z + RR + NNT + RD \cr
#'  \tab From an RR, OR + NNT + RD \cr
#' }
#'
#' @md
#'
#' @export es_from_logreg_t
#'
#' @examples
#' # 30 of 100 against 15 of 100: with 45 cases and 155 controls, the odds ratio of a
#' # logistic regression and its Wald statistic reproduce that table and its risk ratio
#' es_or <- es_from_logreg_t(
#'   or = 2.43, logreg_t = 2.50,
#'   n_cases = 45, n_controls = 155
#' )
#'
#' # 29 of 200 against 11 of 200: the risk ratio of a log-binomial regression with the two
#' # group sizes and the number of cases, which solve the table for its odds ratio
#' es_rr <- es_from_logreg_t(
#'   rr = 2.64, logreg_t = 2.85,
#'   n_exp = 200, n_nexp = 200, n_cases = 40
#' )
#' # In the first call, R and Z fall back on or_to_cor = "digby" without the size of one
#' # arm (a message says so). In both, the risk difference and the NNT need baseline_risk.
es_from_logreg_t <- function(or, logor, rr, logrr, logreg_t,
                         baseline_risk, small_margin_prop,
                         n_exp, n_nexp, n_cases, n_controls, n_sample,
                         or_to_rr = "metaumbrella_cases",
                         or_to_cor = "bonett",
                         rr_to_or = "metaumbrella",
                         reverse_or, reverse_rr) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("or", "logor", "rr", "logrr", "logreg_t", "baseline_risk", "small_margin_prop", "n_exp",
                        "n_nexp", "n_cases", "n_controls", "n_sample"), environment(), "es_from_logreg_t")) {
    return(.route_empty(sys.function(), environment()))
  }
  # The direction is that of the ratio the statistic belongs to: the 'or' column's flag for an
  # odds ratio and the 'rr' column's for a risk ratio, read by every route that reads the ratio
  # (maintainer, QH9 of the broad audit of 59f8bb0, hF-04; reverse_logreg_t is gone).
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  len <- .recycle_present_args(c("or", "logor", "rr", "logrr", "logreg_t", "baseline_risk",
                                 "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                                 "n_controls", "n_sample", "reverse_or", "reverse_rr"),
                               environment(), "es_from_logreg_t")

  if (missing(or)) or <- rep(NA_real_, len)
  if (missing(logor)) logor <- rep(NA_real_, len)
  if (missing(rr)) rr <- rep(NA_real_, len)
  if (missing(logrr)) logrr <- rep(NA_real_, len)
  if (missing(baseline_risk)) baseline_risk <- rep(NA_real_, len)
  # Divided by, not merely reported: outside [0, 1) the grant conversions stay finite
  # and positive while returning a negative standard error and a transposed interval.
  # See R/internal_guards.R.
  baseline_risk <- .baseline_risk_or_na(baseline_risk)
  # A ratio must be strictly positive. The log-scale outputs self-blank on or <= 0,
  # but the Grant risk-difference block does not: it returns a fabricated rd with a
  # negative rd_se and a transposed CI (and rd_se exactly 0 at or = 0).
  or <- .ratio_or_na(or)
  rr <- .ratio_or_na(rr)
  if (missing(small_margin_prop)) small_margin_prop <- rep(NA_real_, len)
  if (missing(n_exp)) n_exp <- rep(NA_real_, len)
  if (missing(n_nexp)) n_nexp <- rep(NA_real_, len)
  if (missing(n_cases)) n_cases <- rep(NA_real_, len)
  if (missing(n_controls)) n_controls <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_logreg_t", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  # (and the ratio, so that the route it calls says nothing of these rows either)
  or[arm_big] <- NA_real_; logor[arm_big] <- NA_real_
  rr[arm_big] <- NA_real_; logrr[arm_big] <- NA_real_
  if (missing(logreg_t)) logreg_t <- rep(NA_real_, len)
  if (missing(reverse_or)) reverse_or <- rep(FALSE, len)
  reverse_or <- .read_flag_argument(reverse_or, "reverse_or", "es_from_logreg_t")
  if (missing(reverse_rr)) reverse_rr <- rep(FALSE, len)
  reverse_rr <- .read_flag_argument(reverse_rr, "reverse_rr", "es_from_logreg_t")

  has_or <- !is.na(or) | !is.na(logor)
  has_rr <- !is.na(rr) | !is.na(logrr)

  # the ratio and its statistic as printed, for the table reconstructions of or_to_rr =
  # "metaumbrella_*" and rr_to_or = "metaumbrella" (R/internal_or_rr_fit.R)
  rec_or <- .fit_rec("t", est = ifelse(!is.na(or), or, logor),
                     est_log = is.na(or) & !is.na(logor), stat = logreg_t,
                     route = "es_from_logreg_t")
  rec_rr <- .fit_rec("t", est = ifelse(!is.na(rr), rr, logrr),
                     est_log = is.na(rr) & !is.na(logrr), stat = logreg_t,
                     route = "es_from_logreg_t")

  # OR -------
  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)
  logOR <- suppressWarnings(log(or))
  logor_se <- abs(logOR / logreg_t)

  old_rec <- .fit_rec_set("or", rec_or)
  on.exit(.fit_rec_set("or", old_rec), add = TRUE)
  es_or <- es_from_or_se(
    or = or, logor_se = logor_se,
    baseline_risk = baseline_risk, small_margin_prop = small_margin_prop,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    n_cases = n_cases, n_controls = n_controls,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_or
  )

  # RR -------
  rr <- ifelse(is.na(rr) & !is.na(logrr), exp(logrr), rr)
  logRR <- suppressWarnings(log(rr))
  logrr_se <- abs(logRR / logreg_t)

  old_rec_rr <- .fit_rec_set("rr", rec_rr)
  on.exit(.fit_rec_set("rr", old_rec_rr), add = TRUE)
  es_rr <- es_from_rr_se(
    rr = rr, logrr_se = logrr_se,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    rr_to_or = rr_to_or,
    reverse_rr = reverse_rr
  )

  # a statistic that gives no standard error (missing, infinite, or 0 beside a ratio other
  # than 1) leaves no NNT (audit of 2026-11-15, H-C7-1)
  es_or <- .blank_nnt(es_or, is.na(.positive_or_na(logor_se)))
  es_rr <- .blank_nnt(es_rr, is.na(.positive_or_na(logrr_se)))
  use_rr <- has_rr & !has_or
  # The ratio each row reads, recorded for the readers of the route (interface I-F2 of the third
  # correction round of the broad audit of 59f8bb0, fF-01): "or" where the row reads its OR or
  # log OR (direction from reverse_or), "rr" where it reads its RR or log RR (reverse_rr), NA
  # where it gives neither. convert_df() keeps it, aligned on the rows of the data, in
  # attr(<metaConvert>, "logreg_ratio_read"), so that the checks of summary() read the flag the
  # route read instead of copying the rule above.
  ratio_read <- ifelse(has_or, "or", ifelse(use_rr, "rr", NA_character_))

  if (!any(use_rr)) {
    es_or$info_used <- "logreg_t"
    attr(es_or, "ratio_read") <- ratio_read
    return(.blank_route_rows(es_or, arm_big))
  } else if (all(use_rr)) {
    es_rr$info_used <- "logreg_t"
    attr(es_rr, "ratio_read") <- ratio_read
    return(.blank_route_rows(es_rr, arm_big))
  }

  all_cols <- union(names(es_or), names(es_rr))
  es <- data.frame(matrix(NA_real_, nrow = len, ncol = 0))
  for (col in all_cols) {
    if (col == "info_used") next
    or_val <- if (col %in% names(es_or)) es_or[[col]] else rep(NA_real_, len)
    rr_val <- if (col %in% names(es_rr)) es_rr[[col]] else rep(NA_real_, len)
    es[[col]] <- ifelse(use_rr, rr_val, or_val)
  }
  es$info_used <- "logreg_t"
  # data.frame() drops the quantiles es_from_or_se() and es_from_rr_se() recorded for the
  # intervals of d and g (interface I-A6): each row takes those of the ratio it reads (fC-05 of
  # the verification of 2026-11-22)
  es <- .ci_crit_copy(es, es_or, which(!use_rr))
  es <- .ci_crit_copy(es, es_rr, which(use_rr))
  attr(es, "ratio_read") <- ratio_read
  es <- .blank_route_rows(es, arm_big)

  return(es)
}
