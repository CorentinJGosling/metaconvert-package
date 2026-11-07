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

#' Convert an odds ratio value and its standard error into several effect size measures
#'
#' @param or odds ratio value
#' @param logor log odds ratio value
#' @param logor_se the standard error of the log odds ratio
#' @param n_cases number of cases/events across exposed/non-exposed groups
#' @param n_controls number of controls/no-event across exposed/non-exposed groups
#' @param n_exp number of participants in the exposed group
#' @param n_nexp number of participants in the non-exposed group
#' @param n_sample total number of participants in the sample
#' @param baseline_risk proportion of cases in the non-exposed group (required by \code{or_to_rr = "grant"}, and for the risk difference and the NNT). It is never derived from other columns.
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param reverse_or a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param or_to_rr formula used to convert the OR into a risk ratio:
#'   `"metaumbrella_cases"` (default), `"metaumbrella_exp"`, `"grant"`, `"transpose"` or
#'   `"dipietrantonj"`. See Details.
#' @param or_to_cor formula used to convert the OR into a correlation: `"bonett"`
#'   (default), `"pearson"`, `"digby"` or `"lipsey_cooper"`. See Details.
#'
#' @details
#' This function converts the log odds ratio into a risk ratio (RR), Cohen's d (D), Hedges' g (G)
#' and correlation coefficients (R/Z).
#'
#' Cohen's d and its standard error are (Cooper et al., 2019):
#' \deqn{d = \log(or) * \frac{\sqrt{3}}{\pi}}
#' \deqn{d\_se = \sqrt{\frac{logor\_se^2 * 3}{\pi^2}}}
#'
#' Several formulas can be used to estimate the risk ratio and its standard error.
#'
#' A. `or_to_rr = "grant"` applies the formula of Zhang and Yu (1998), restated by
#' Grant (2014), after whom the option is named. This option needs `or` and
#' `baseline_risk`; the 95% CI of the OR is obtained internally from `or` and `logor_se`.
#' Neither paper gives a variance, so the formula is applied to the bounds of the 95% CI
#' of the OR, and the standard error is recovered from the converted bounds
#' (br = baseline_risk):
#' \deqn{rr = \frac{or}{1 - br + br*or}}
#' \deqn{rr\_ci\_lo = \frac{or\_ci\_lo}{1 - br + br*or\_ci\_lo}}
#' \deqn{rr\_ci\_up = \frac{or\_ci\_up}{1 - br + br*or\_ci\_up}}
#' \deqn{logrr\_se = \frac{log(rr\_ci\_up) - log(rr\_ci\_lo)}{2 * qnorm(.975)}}
#'
#'
#' B. `or_to_rr = "metaumbrella_cases"` (the default) and `"metaumbrella_exp"`
#' reconstruct the 2x2 table the OR came from, as in the metaumbrella package. They need
#' `or` and `logor_se`, plus the numbers of cases and controls (`"metaumbrella_cases"`)
#' or the sizes of the two groups (`"metaumbrella_exp"`). The function enumerates every
#' table compatible with the OR and these margins, and keeps the one whose standard error
#' best matches the reported one. The RR point estimate is read off that table. Its
#' standard error is the table's own `logrr_se` rescaled by the ratio of the reported to
#' the reconstructed log-OR standard error,
#' \deqn{logrr\_se = logrr\_se_{table} \times \frac{logor\_se_{reported}}{logor\_se_{table}}}
#' so that the precision reported by the study, not the precision implied by the
#' reconstructed counts, sets the weight of the converted RR. Both standard errors are the
#' usual marginal ones (Katz for the log RR, Woolf for the log OR), as in [es_from_2x2()]
#' and `metafor::escalc(measure = "RR")`. The RR confidence interval is
#' \eqn{logrr \pm qnorm(.975) \times logrr\_se}. If either standard error of the
#' reconstructed table is zero or not finite, the table's own RR, standard error and
#' interval are returned.
#'
#' When a margin from the other pair is also known (`n_cases`, `n_controls` or
#' `baseline_risk` beside `n_exp`/`n_nexp`, or `n_exp`/`n_nexp` beside
#' `n_cases`/`n_controls`), the four margins determine the table exactly: it is solved
#' from the OR, and the reported standard error is not needed to find it. Supply that
#' margin whenever the study reports it.
#'
#' That extra margin is required when the two supplied margins are equal (`n_exp == n_nexp`,
#' or `n_cases == n_controls`). Rotating the table by 180 degrees then leaves the OR and its
#' standard error unchanged but gives a different RR, so the search cannot choose between
#' the two tables. The RR is then returned as `NA`, with a warning naming the column that
#' would settle it. Equal arm sizes are the usual design of randomized trials, so
#' `"metaumbrella_exp"` on 1:1 trials needs this extra column. Only the RR is withheld: the OR, D, G, R, Z, RD and NNT do not use the reconstruction.
#'
#' The reconstructed table gives a risk ratio only when its margins were observed, as in
#' a cohort study, a trial or a cross-sectional sample. In a case-control study the
#' numbers of cases and controls are fixed by the design, the proportions of the table
#' are not risks, and only the OR is estimable: use `or_to_rr = "transpose"` for a rare
#' outcome, or `"grant"` with the risk of the outcome among the non-exposed in the source
#' population (`baseline_risk`).
#'
#' C. `or_to_rr = "transpose"` needs `or` and `logor_se`. The OR approximates the RR
#' when the baseline risk is small, so the OR and its standard error can simply be
#' carried over as the RR:
#' \deqn{rr = or}
#' \deqn{logrr\_se = logor\_se}
#'
#' D. `or_to_rr = "dipietrantonj"` rebuilds the 2x2 table with the formulas of
#' Di Pietrantonj (2006). This option needs `or`, `logor_se`, `n_exp` and `n_nexp`. The
#' 95% CI of the OR, from which the 2x2 table is rebuilt, is obtained internally from
#' `or` and `logor_se`.
#'
#' The NNT is estimated with the following formulas, which need `baseline_risk` (br):
#' \deqn{treatment\_risk = \frac{or \times br}{1 - br + or \times br}}
#' \deqn{rd = br - treatment\_risk}
#' \deqn{nnt = \frac{1}{rd} = \frac{1 - br \times (1 - or)}{br \times (1 - br) \times (1 - or)}}
#'
#' Several formulas can be used to estimate a correlation coefficient.
#' The `"pearson"`, `"digby"` and `"bonett"` formulas assume that 1/2 was added to each
#' cell of the 2x2 table before the OR and its standard error were computed. Otherwise
#' their results are slightly less accurate.
#'
#' A. First, the approach described in Pearson (1900) can be used (`or_to_cor = "pearson"`).
#' This option needs `or` and `logor_se`.
#' It converts the OR value and its standard error to a tetrachoric correlation.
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
#' B. Second, the approach described in Digby (1983) can be used (`or_to_cor = "digby"`).
#' This option needs `or` and `logor_se`.
#' It converts the OR value and its standard error to a tetrachoric correlation.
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
#' C. Third, the approach described in Bonett and Price (2005) can be used (`or_to_cor = "bonett"`).
#' This option needs `or`, `logor_se`, `n_sample` and the 2x2 margins.
#'
#' `small_margin_prop` is Bonett and Price's \eqn{p_{min}}, the smallest of the four
#' marginal proportions of the 2x2 table. If it is missing, it is computed as
#' \eqn{min(n\_exp, n\_nexp, n\_cases, n\_controls) / n\_sample}. Each pair of margins
#' sums to `n_sample`, so `n_sample` plus one margin of each pair (`n_exp` or `n_nexp`,
#' and `n_cases` or `n_controls`) is enough: the missing margins are filled in. The value
#' is not derived when the margins are not all strictly positive or do not sum to
#' `n_sample`. A value you supply takes precedence. It must be a proportion in (0, 0.5];
#' a value outside that range is treated as missing. A row that cannot use the Bonett
#' formula falls back to the
#' `"digby"` R and Z (which need no margins), with a message; this is decided row by row.
#'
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
#' D. Last, the approach described in Cooper et al. (2019) can be used (`or_to_cor = "lipsey_cooper"`).
#' This option needs `or`, `logor_se`, `n_exp` and `n_nexp`.
#' As shown above, the function first estimates a SMD from the OR. It then converts this
#' Cohen's d into a correlation with the `"lipsey_cooper"` formulas of [es_from_cohen_d()].
#'
#'
#' @export es_from_or_se
#'
#' @md
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' Bonett, D. G., & Price, R. M. (2007). Statistical inference for generalized Yule coefficients in 2* 2 contingency tables. Sociological methods & research, 35(3), 429-446.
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
  reverse_or[is.na(reverse_or)] <- FALSE
  if (length(reverse_or) == 1) reverse_or = c(rep(reverse_or, length(or)))
  if (length(reverse_or) != length(or)) stop("The length of the 'reverse_or' argument is incorrectly specified.")

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)

  # Three margins determine the fourth. The or_to_rr gates below ask for a specific
  # PAIR (n_cases + n_controls for metaumbrella_cases, n_exp + n_nexp for
  # metaumbrella_exp), so n_cases + n_exp + n_nexp -- a fully identified table --
  # returned logrr = NA under the default method (AUDIT-2026-09-07). Same back-fill
  # .or_to_cor()'s bonett branch already applies to its margins.
  n_controls <- ifelse(is.na(n_controls) & !is.na(n_cases) & !is.na(n_exp) & !is.na(n_nexp),
                       n_exp + n_nexp - n_cases, n_controls)
  n_cases <- ifelse(is.na(n_cases) & !is.na(n_controls) & !is.na(n_exp) & !is.na(n_nexp),
                    n_exp + n_nexp - n_controls, n_cases)
  n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_exp) & !is.na(n_cases) & !is.na(n_controls),
                   n_cases + n_controls - n_exp, n_nexp)
  n_exp <- ifelse(is.na(n_exp) & !is.na(n_nexp) & !is.na(n_cases) & !is.na(n_controls),
                  n_cases + n_controls - n_nexp, n_exp)

  # A non-positive standard error would be carried unchanged into logor_se and
  # from there into a negative sampling variance. See R/internal_guards.R.
  logor_se <- .positive_or_na(logor_se)

  logOR <- suppressWarnings(log(or))

  d <- logOR * sqrt(3) / pi
  d_se <- sqrt(logor_se^2 * 3 / (pi^2))

  # no total from an arm of 0 or fewer (audit 2026-11-06, nA-05; the rule of S12), nor
  # from two margins of 0 (S12's "not both 0", as .check_data() reads them; the margins
  # are >= 0 here, a negative one was set to missing above). Audit 2026-11-07, mB-04 /
  # mM-03: two empty margins gave a total of 0.
  n_sample <- ifelse(is.na(n_sample),
    ifelse(!is.na(n_cases) & !is.na(n_controls) & n_cases + n_controls > 0,
           n_cases + n_controls,
           ifelse(!is.na(n_exp) & !is.na(n_nexp) & n_exp > 0 & n_nexp > 0,
                  n_exp + n_nexp, NA_real_)),
    n_sample
  )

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


  if (length(nn_miss) != 0) {
    res_rr <- data.frame(t(mapply(.or_to_rr,
      or = dat_rr$or[nn_miss],
      logor_se = dat_rr$logor_se[nn_miss],
      or_ci_lo = dat_rr$or_ci_lo[nn_miss],
      or_ci_up = dat_rr$or_ci_up[nn_miss],
      n_cases = dat_rr$n_cases[nn_miss],
      n_controls = dat_rr$n_controls[nn_miss],
      n_exp = dat_rr$n_exp[nn_miss],
      n_nexp = dat_rr$n_nexp[nn_miss],
      baseline_risk = dat_rr$baseline_risk[nn_miss],
      or_to_rr = dat_rr$or_to_rr[nn_miss]
    )))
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
  n_exp_marg <- ifelse(is.na(n_exp), n_sample - n_nexp, n_exp)
  n_cases_marg <- ifelse(is.na(n_cases), n_sample - n_controls, n_cases)
  n_nexp_marg <- ifelse(is.na(n_nexp), n_sample - n_exp_marg, n_nexp)
  n_controls_marg <- ifelse(is.na(n_controls), n_sample - n_cases_marg, n_controls)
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
  # silent under convert_df(verbose = FALSE), which sets "quiet" (see .notify_once())
  if (length(fallback) != 0 &&
      !isTRUE(get0("quiet", envir = .mcv_notices, ifnotfound = FALSE))) {
    asked <- unique(as.character(dat_cor$or_to_cor[fallback]))
    message("or_to_cor = '", paste(asked, collapse = "' / '"), "': row(s) ",
            paste(fallback, collapse = ", "), " do not carry the inputs this conversion ",
            "requires, so their R and Z were obtained with 'digby' instead. ",
            "'bonett' needs 'n_sample' together with one of ('n_exp', 'n_nexp') and one ",
            "of ('n_cases', 'n_controls'): its coefficient reads all three margins, and ",
            "'small_margin_prop' is derived from them, so supplying it on its own does ",
            "not make the row eligible. 'digby' and 'pearson' need no margins at all.")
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
  return(es)
}

#' Convert an odds ratio value to several effect size measures
#'
#' @param or odds ratio value
#' @param logor log odds ratio value
#' @param n_cases number of cases/events
#' @param n_controls number of controls/no-event
#' @param n_exp number of participants in the exposed group
#' @param n_nexp number of participants in the non-exposed group
#' @param n_sample total number of participants in the sample
#' @param baseline_risk proportion of cases in the non-exposed group. Required by
#'   \code{or_to_rr = "grant"}, and for the risk difference and the NNT. With
#'   \code{or_to_rr = "metaumbrella_exp"}, it also lets the 2x2 table be solved exactly,
#'   which is required when \code{n_exp == n_nexp}. It is never derived from other columns.
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param reverse_or a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param or_to_rr formula used to convert the OR into a risk ratio:
#'   `"metaumbrella_cases"` (default), `"metaumbrella_exp"`, `"grant"`, `"transpose"` or
#'   `"dipietrantonj"`. See [es_from_or_se()].
#' @param or_to_cor formula used to convert the OR into a correlation: `"bonett"`
#'   (default), `"pearson"`, `"digby"` or `"lipsey_cooper"`. See [es_from_or_se()].
#'
#' @details
#' This function computes the standard error of the log odds ratio.
#' Risk ratio (RR), Cohen's d (D), Hedges' g (G) and correlation coefficients (R/Z)
#' are converted from the odds ratio value.
#'
#' To obtain the standard error of the log OR, the function enumerates every 2x2 table
#' compatible with the OR and the numbers of cases and controls, and takes the mean of their log-OR
#' variances; the returned standard error is the square root of that mean. This is an
#' approximation: ask the study authors for the standard error, or for the raw counts,
#' before relying on it (see Note).
#'
#' The remaining effect size measures are then derived as in [es_from_or_se()].
#' The risk ratio read from a reconstructed table assumes that its margins were observed
#' (a cohort study, a trial or a cross-sectional sample). For a case-control study, whose
#' numbers of cases and controls are set by the design, only the OR is estimable: use
#' `or_to_rr = "transpose"` for a rare outcome, or `"grant"` with the risk of the outcome
#' among the non-exposed in the source population (`baseline_risk`).
#'
#' @references
#' Gosling, C. J., Solanes, A., Fusar-Poli, P., & Radua, J. (2023). metaumbrella: the first comprehensive suite to perform data analysis in umbrella reviews with stratification of the evidence. BMJ mental health, 26(1), e300534. https://doi.org/10.1136/bmjment-2022-300534
#'
#' @export es_from_or
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' @note
#' When `n_exp` and `n_nexp` are supplied beside `n_cases` (or `n_controls`), the four
#' margins determine the 2x2 table, and the standard error is the Woolf SE of that table.
#' Otherwise the standard error is imputed, and it is too wide. The function averages the
#' log-OR variance over every table compatible with the OR and the case/control margins,
#' and near-empty tables, whose variance is very large, count as much as plausible ones.
#' Such a study gets too little weight in the pool.
#'
#' Prefer [es_from_or_se()], [es_from_or_ci()] or [es_from_or_pval()] whenever the source
#' reports a standard error, a confidence interval or a p-value. [convert_df()] does this
#' automatically: it skips this function for any row that reports an SE or a CI.
#'
#' @examples
#' es_or_guess <- es_from_or(or = 0.5, n_cases = 210, n_controls = 220)
#' es_or <- es_from_or_se(or = 0.5, logor_se = 0.4, n_cases = 210, n_controls = 220)
#' es_or_guess$logor_se # standard error imputed from the margins (too wide, see Note)
#' es_or$logor_se # standard error reported by the source study (here an invented value)
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so), and the risk difference and the NNT are NA without baseline_risk.
es_from_or <- function(or, logor, n_cases, n_controls, n_sample,
                       small_margin_prop, baseline_risk,
                       n_exp, n_nexp,
                       or_to_cor = "bonett", or_to_rr = "metaumbrella_cases",
                       reverse_or) {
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
  reverse_or[is.na(reverse_or)] <- FALSE

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)

  dat_or_se <- data.frame(or, n_cases, n_controls)
  log_or_se <- do.call(rbind, apply(dat_or_se, 1, .se_from_or))

  # When n_exp / n_nexp are also supplied the table is exactly identified, and the
  # same call already solves it for its risk ratio (.or_to_rr -> .solve_2x2_from_or).
  # The enumeration average above is then not "the best one can do without a reported
  # uncertainty": it is 1.08x-1.61x wider than the Woolf SE of the very table the RR
  # was read from, so the same row carried two inconsistent precisions and the study
  # got 39-86% of its correct weight (AUDIT-2026-09-07). Use the solved table's exact
  # SE, and keep the enumeration for rows the margins do not identify.
  # Any three margins identify the table, as in es_from_or_se(): with n_cases,
  # n_controls and one arm the RR was read from the solved table while the SE stayed
  # on the enumeration (0.654 instead of the Woolf 0.510; audit 2026-10-07).
  n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_exp) & !is.na(n_cases) & !is.na(n_controls),
                   n_cases + n_controls - n_exp, n_nexp)
  n_exp <- ifelse(is.na(n_exp) & !is.na(n_nexp) & !is.na(n_cases) & !is.na(n_controls),
                  n_cases + n_controls - n_nexp, n_exp)
  n_cases_use <- ifelse(!is.na(n_cases), n_cases,
                        ifelse(!is.na(n_controls) & !is.na(n_exp) & !is.na(n_nexp),
                               n_exp + n_nexp - n_controls, NA_real_))
  se_exact <- mapply(function(o, ne, nn, nc) {
    tab <- .solve_2x2_from_or(o, ne, nn, nc)
    if (is.null(tab)) return(NA_real_)
    sqrt(sum(1 / unlist(tab)))
  }, or, n_exp, n_nexp, n_cases_use)
  log_or_se$se <- ifelse(is.finite(se_exact) & se_exact > 0, se_exact, log_or_se$se)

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
  return(es)
}

#' Convert an odds ratio value and its 95% confidence interval to several effect size measures
#'
#' @param or odds ratio value
#' @param logor log odds ratio value
#' @param or_ci_lo lower bound of the 95% CI around the odds ratio value
#' @param or_ci_up upper bound of the 95% CI around the odds ratio value
#' @param logor_ci_lo lower bound of the 95% CI around the log odds ratio value
#' @param logor_ci_up upper bound of the 95% CI around the log odds ratio value
#' @param n_cases number of cases/events
#' @param n_controls number of controls/no-event
#' @param n_exp number of participants in the exposed group (needed by \code{or_to_rr = "metaumbrella_exp"} and \code{"dipietrantonj"}; it also lets \code{or_to_rr = "metaumbrella_cases"} solve the 2x2 table exactly, which is required when \code{n_cases == n_controls})
#' @param n_nexp number of participants in the non-exposed group (needed by \code{or_to_rr = "metaumbrella_exp"} and \code{"dipietrantonj"}; it also lets \code{or_to_rr = "metaumbrella_cases"} solve the 2x2 table exactly, which is required when \code{n_cases == n_controls})
#' @param n_sample total number of participants in the sample
#' @param baseline_risk proportion of cases in the non-exposed group. Required by
#'   \code{or_to_rr = "grant"}. With \code{or_to_rr = "metaumbrella_exp"}, it also lets
#'   the 2x2 table be solved exactly, which is required when \code{n_exp == n_nexp}.
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param reverse_or a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param or_to_cor formula used to convert the OR into a correlation: `"bonett"`
#'   (default), `"pearson"`, `"digby"` or `"lipsey_cooper"`. See [es_from_or_se()].
#' @param or_to_rr formula used to convert the OR into a risk ratio:
#'   `"metaumbrella_cases"` (default), `"metaumbrella_exp"`, `"grant"`, `"transpose"` or
#'   `"dipietrantonj"`. See [es_from_or_se()].
#' @param max_asymmetry not used by this function; asymmetry of the 95% CI bounds is checked by \code{\link{convert_df}} (see its \code{max_asymmetry} argument).
#'
#' @details
#' This function derives the standard error of the log odds ratio from its 95% confidence
#' interval (Cochrane Handbook, Section 6.3.2):
#' \deqn{logor\_se =\frac{\log{or\_ci\_up} - \log{or\_ci\_lo}}{2 * qnorm(.975)}}
#'
#' A lower bound of exactly 0 is read as a small positive bound rounded to zero (a table
#' printing 0.00): the standard error is then taken from the upper half of the interval,
#' \eqn{(\log(or\_ci\_up) - \log(or)) / qnorm(.975)}, which requires the odds ratio itself.
#'
#' Then, calculations of \code{\link{es_from_or_se}} are applied.
#'
#' @references
#' Higgins JPT, Li T, Deeks JJ (editors). Chapter 6: Choosing effect size measures and computing estimates of effect. In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' @export es_from_or_ci
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' es_or <- es_from_or_ci(
#'   or = 1, or_ci_lo = 0.5, or_ci_up = 2,
#'   n_cases = 42, n_controls = 38, baseline_risk = 0.08,
#'   or_to_rr = "grant"
#' )
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so): see the example of es_from_or_se().
es_from_or_ci <- function(or, or_ci_lo, or_ci_up, logor, logor_ci_lo, logor_ci_up,
                          baseline_risk, small_margin_prop, n_exp, n_nexp,
                          n_cases, n_controls, n_sample, max_asymmetry = 10,
                          or_to_cor = "bonett", or_to_rr = "metaumbrella_cases",
                          reverse_or) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "or_ci_lo", "or_ci_up", "logor", "logor_ci_lo", "logor_ci_up",
                          "baseline_risk", "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                          "n_controls", "n_sample", "reverse_or"),
                        environment(), "es_from_or_ci")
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
  reverse_or[is.na(reverse_or)] <- FALSE

  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)


  # A lower bound printed as 0 (0.00 in a table) is a small positive bound rounded to
  # zero. log() cannot read it, but with the estimate the upper bound still gives the
  # half-width of the Wald interval on the log scale, so the row is not lost (it was
  # set to missing as an impossible value; audit 2026-10-07).
  lo_zero <- is.na(logor_ci_lo) & !is.na(or_ci_lo) & or_ci_lo == 0
  logor_ci_lo <- ifelse(is.na(logor_ci_lo) & !is.na(or_ci_lo) & !lo_zero, log(or_ci_lo), logor_ci_lo)
  logor_ci_up <- ifelse(is.na(logor_ci_up) & !is.na(or_ci_up), log(or_ci_up), logor_ci_up)
  logor_se <- .ci_width(logor_ci_lo, logor_ci_up) / (2 * qnorm(.975))
  half_up <- logor_ci_up - suppressWarnings(log(or))
  logor_se <- ifelse(lo_zero & !is.na(half_up) & half_up > 0, half_up / qnorm(.975), logor_se)

  es <- es_from_or_se(
    or = or, logor_se = logor_se,
    n_cases = n_cases, n_controls = n_controls,
    baseline_risk = baseline_risk, small_margin_prop = small_margin_prop,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_or
  )

  es <- .blank_nnt(es, is.na(logor_se))
  es$info_used <- "or_ci"

  return(es)
}

#' Convert an odds ratio value and its p-value to several effect size measures
#'
#' @param or odds ratio value
#' @param logor log odds ratio value
#' @param or_pval p-value of the (log) odds ratio
#' @param n_cases number of cases/events
#' @param n_controls number of controls/no-event
#' @param n_exp number of participants in the exposed group (needed by \code{or_to_rr = "metaumbrella_exp"} and \code{"dipietrantonj"}; it also lets \code{or_to_rr = "metaumbrella_cases"} solve the 2x2 table exactly, which is required when \code{n_cases == n_controls})
#' @param n_nexp number of participants in the non-exposed group (needed by \code{or_to_rr = "metaumbrella_exp"} and \code{"dipietrantonj"}; it also lets \code{or_to_rr = "metaumbrella_cases"} solve the 2x2 table exactly, which is required when \code{n_cases == n_controls})
#' @param n_sample total number of participants in the sample
#' @param baseline_risk proportion of cases in the non-exposed group. Required by
#'   \code{or_to_rr = "grant"}. With \code{or_to_rr = "metaumbrella_exp"}, it also lets
#'   the 2x2 table be solved exactly, which is required when \code{n_exp == n_nexp}.
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param reverse_or_pval a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param or_to_cor formula used to convert the OR into a correlation: `"bonett"`
#'   (default), `"pearson"`, `"digby"` or `"lipsey_cooper"`. See [es_from_or_se()].
#' @param or_to_rr formula used to convert the OR into a risk ratio:
#'   `"metaumbrella_cases"` (default), `"metaumbrella_exp"`, `"grant"`, `"transpose"` or
#'   `"dipietrantonj"`. See [es_from_or_se()].
#'
#' @details
#' This function derives the standard error of the log odds ratio from its p-value
#' (Cochrane Handbook, Section 6.3.2):
#' \deqn{logor\_z = qnorm(or\_pval/2, lower.tail=FALSE)}
#' \deqn{logor\_se = |\frac{\log(or)}{logor\_z}|}
#'
#' Then, calculations of \code{\link{es_from_or_se}()} are applied.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' es_or <- es_from_or_pval(
#'   or = 3.51, or_pval = 0.001,
#'   n_cases = 12, n_controls = 68
#' )
#' # Without the size of one arm, R and Z fall back on or_to_cor = "digby" (a message
#' # says so), and the risk difference and the NNT are NA without baseline_risk.
es_from_or_pval <- function(or, logor, or_pval, baseline_risk, small_margin_prop,
                            n_exp, n_nexp, n_cases, n_controls, n_sample,
                            or_to_rr = "metaumbrella_cases",
                            or_to_cor = "bonett", reverse_or_pval) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # a margin below 0 is missing, a margin of 0 is data (audit 2026-11-07, mM-03)
  if (!missing(n_cases)) n_cases <- .count_or_na(n_cases)
  if (!missing(n_controls)) n_controls <- .count_or_na(n_controls)
  .recycle_present_args(c("or", "logor", "or_pval", "baseline_risk", "small_margin_prop",
                          "n_exp", "n_nexp", "n_cases", "n_controls", "n_sample",
                          "reverse_or_pval"),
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
  if (missing(reverse_or_pval)) {
    reverse_or_pval <- rep(FALSE, length(or))
  }
  if (missing(n_sample)) {
    n_sample <- rep(NA_real_, length(or))
  }
  reverse_or_pval[is.na(reverse_or_pval)] <- FALSE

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
    reverse_or = reverse_or_pval
  )

  es <- .blank_nnt(es, is.na(logor_se))
  es$info_used <- "or_pval"

  return(es)
}

#' Convert an odds ratio or risk ratio and a Wald t-statistic from a regression model into several effect size measures
#'
#' @param or odds ratio value (from logistic regression)
#' @param logor log odds ratio value
#' @param rr risk ratio value (from log-binomial or modified Poisson regression)
#' @param logrr log risk ratio value
#' @param logreg_t a t-statistic (Wald statistic) from a logistic, log-binomial, or modified Poisson regression model
#' @param n_cases number of cases/events across exposed/non-exposed groups
#' @param n_controls number of controls/no-event across exposed/non-exposed groups
#' @param n_exp number of participants in the exposed group
#' @param n_nexp number of participants in the non-exposed group
#' @param n_sample total number of participants in the sample
#' @param baseline_risk proportion of cases in the non-exposed group (required by \code{or_to_rr = "grant"}, and for the risk difference and the NNT). It is never derived from other columns.
#' @param small_margin_prop smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), in (0, 0.5]; derived from the margins when left blank
#' @param reverse_logreg_t a logical value indicating whether the direction of the generated effect sizes should be flipped.
#' @param or_to_rr formula used to convert the OR into a risk ratio:
#'   `"metaumbrella_cases"` (default), `"metaumbrella_exp"`, `"grant"`, `"transpose"` or
#'   `"dipietrantonj"`. See [es_from_or_se()].
#' @param or_to_cor formula used to convert the OR into a correlation: `"bonett"`
#'   (default), `"pearson"`, `"digby"` or `"lipsey_cooper"`. See [es_from_or_se()].
#' @param rr_to_or formula used to convert the RR into an odds ratio: `"metaumbrella"`
#'   (default), `"grant"`, `"transpose"` or `"dipietrantonj"`. See [es_from_rr_se()].
#'
#' @details
#' This function derives the standard error of the log odds ratio (or log risk ratio) from a
#' Wald t-statistic reported in a regression model.
#'
#' The standard error of the log OR (or log RR) is obtained with:
#' \deqn{t = \frac{\beta}{SE(\beta)}}
#' \deqn{SE(\beta) = \frac{|\beta|}{|t|}}
#' where \eqn{\beta} is \eqn{\log(OR)} or \eqn{\log(RR)} depending on the model.
#'
#' Then, if an OR (or logOR) is entered, calculations of \code{\link{es_from_or_se}()} are applied.
#' If a RR (or logRR) is entered, calculations of \code{\link{es_from_rr_se}()} are applied.
#'
#' D, G, R and Z are produced for OR inputs only. An RR input yields the RR, OR, NNT and
#' RD, because converting an RR to a standardized mean difference or a correlation would
#' require going through the OR and the baseline risk (see [es_from_rr_se()]). To obtain
#' them from an RR, convert it to an OR first (supplying the baseline risk) and use the
#' OR input.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab OR + RR \cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR inputs: D + G + R + Z (+ RR + NNT + RD); RR inputs: OR + NNT + RD \cr
#' }
#'
#' @references
#' Sanchez-Meca, J., Marin-Martinez, F., & Chacon-Moscoso, S. (2003). Effect-size indices for
#' dichotomized outcomes in meta-analysis. \emph{Psychological Methods}, 8(4), 448--467.
#'
#' @md
#'
#' @export es_from_logreg_t
#'
#' @examples
#' es_or <- es_from_logreg_t(
#'   or = 2.12, logreg_t = 3.21,
#'   n_cases = 50, n_controls = 150
#' )
#'
#' es_rr <- es_from_logreg_t(
#'   rr = 1.5, logreg_t = 2.8,
#'   n_exp = 100, n_nexp = 100
#' )
#' # In the first call, R and Z fall back on or_to_cor = "digby" without the size of one
#' # arm (a message says so); in both, the risk difference and the NNT need baseline_risk.
es_from_logreg_t <- function(or, logor, rr, logrr, logreg_t,
                         baseline_risk, small_margin_prop,
                         n_exp, n_nexp, n_cases, n_controls, n_sample,
                         or_to_rr = "metaumbrella_cases",
                         or_to_cor = "bonett",
                         rr_to_or = "metaumbrella",
                         reverse_logreg_t) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)

  len <- .recycle_present_args(c("or", "logor", "rr", "logrr", "logreg_t", "baseline_risk",
                                 "small_margin_prop", "n_exp", "n_nexp", "n_cases",
                                 "n_controls", "n_sample", "reverse_logreg_t"),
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
  if (missing(logreg_t)) logreg_t <- rep(NA_real_, len)
  if (missing(reverse_logreg_t)) reverse_logreg_t <- rep(FALSE, len)
  reverse_logreg_t[is.na(reverse_logreg_t)] <- FALSE

  has_or <- !is.na(or) | !is.na(logor)
  has_rr <- !is.na(rr) | !is.na(logrr)

  # OR -------
  or <- ifelse(is.na(or) & !is.na(logor), exp(logor), or)
  logOR <- suppressWarnings(log(or))
  logor_se <- abs(logOR / logreg_t)

  es_or <- es_from_or_se(
    or = or, logor_se = logor_se,
    baseline_risk = baseline_risk, small_margin_prop = small_margin_prop,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    n_cases = n_cases, n_controls = n_controls,
    or_to_cor = or_to_cor, or_to_rr = or_to_rr,
    reverse_or = reverse_logreg_t
  )

  # RR -------
  rr <- ifelse(is.na(rr) & !is.na(logrr), exp(logrr), rr)
  logRR <- suppressWarnings(log(rr))
  logrr_se <- abs(logRR / logreg_t)

  es_rr <- es_from_rr_se(
    rr = rr, logrr_se = logrr_se,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls,
    rr_to_or = rr_to_or,
    reverse_rr = reverse_logreg_t
  )

  es_or <- .blank_nnt(es_or, is.na(logreg_t))
  es_rr <- .blank_nnt(es_rr, is.na(logreg_t))
  use_rr <- has_rr & !has_or

  if (!any(use_rr)) {
    es_or$info_used <- "logreg_t"
    return(es_or)
  } else if (all(use_rr)) {
    es_rr$info_used <- "logreg_t"
    return(es_rr)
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

  return(es)
}
