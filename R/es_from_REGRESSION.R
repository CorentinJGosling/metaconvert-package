#' Convert a standardized regression coefficient
#'
#' Converts the standardized coefficient of a model with one binary predictor into an
#' unstandardized one, then computes the effect sizes as [es_from_beta_unstd()] does
#'
#' @param beta_std Standardized coefficient of a binary predictor, in a model without other
#'   covariates
#' @param sd_dv SD of the dependent variable (optional). It cancels from the Cohen's d, so
#'   any positive value gives the same result
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_beta_std If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the standardized coefficient of a model with one binary predictor
#' into an unstandardized one (Lipsey and Wilson, 2001), then computes the effect sizes as
#' [es_from_beta_unstd()]
#' \deqn{sd\_dummy = \sqrt{\frac{n_exp - (n_exp^2 / (n_exp + n_nexp))}{(n_exp + n_nexp - 1)}}}
#' \deqn{unstd\_beta = beta\_std * \frac{sd\_dv}{sd\_dummy}}
#'
#' The SD of the dependent variable cancels in the result, so `sd_dv` is not needed. In the
#' formula below, \eqn{N = n\_exp + n\_nexp}{N = n_exp + n_nexp}
#' \deqn{d = \frac{beta\_std}{sd\_dummy \sqrt{(N - 1)(1 - beta\_std^2)/(N - 2)}}}
#'
#' A coefficient outside -1 to 1 gives `NA`.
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See '(Un-)Standardized regression coefficient'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @export es_from_beta_std
#'
#' @md
#'
#' @examples
#' es_from_beta_std(beta_std = 0.35, sd_dv = 0.98, n_exp = 20, n_nexp = 22)
es_from_beta_std <- function(beta_std, sd_dv, n_exp, n_nexp,
                             smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_beta_std) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("beta_std", "sd_dv", "n_exp", "n_nexp"), environment(), "es_from_beta_std")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # Every per-row argument recycled first, the reverse flag included (audit 2026-11-02b,
  # MAIN-02: a scalar beta_std beside a vector reverse flag was refused, and a length-2
  # sd_dv over three rows was recycled with R's own warning only).
  .recycle_present_args(c("beta_std", "sd_dv", "n_exp", "n_nexp", "reverse_beta_std"),
                        environment(), "es_from_beta_std")
  if (missing(sd_dv)) sd_dv <- rep(NA_real_, length(beta_std))
  if (missing(reverse_beta_std)) reverse_beta_std <- rep(FALSE, length(beta_std))
  reverse_beta_std <- .read_flag_argument(reverse_beta_std, "reverse_beta_std", "es_from_beta_std")
  if (length(reverse_beta_std) == 1) reverse_beta_std = c(rep(reverse_beta_std, length(beta_std)))
  if (length(reverse_beta_std) != length(beta_std)) stop("The length of the 'reverse_beta_std' argument is incorrectly specified.")

  beta_std <- ifelse(reverse_beta_std, -beta_std, beta_std)
  # With one binary predictor the standardized coefficient is the point-biserial
  # correlation, inside (-1, 1); es_from_pt_bis_r() refuses the same bound.
  beta_std[!is.na(beta_std) & abs(beta_std) >= 1] <- NA_real_

  # unstd_beta = beta_std * sd_dv / sd_dummy, so a non-positive SD of the dependent
  # variable negates the coefficient while es_from_beta_unstd() reads sd_dv squared:
  # the pooled SD stays positive and d/g come back exactly sign-reversed with a
  # healthy positive d_se and a correctly ordered CI. See R/internal_guards.R.
  # A supplied sd_dv that is not positive is still refused.
  sd_dv_given <- !is.na(sd_dv)
  sd_dv <- .positive_or_na(sd_dv)
  # sd_dv cancels from d: with b = beta_std sd_dv / sd_dummy, the pooled SD is
  # sd_dv sqrt((N - 1)(1 - beta_std^2)/(N - 2)), so
  # d = beta_std / (sd_dummy sqrt((N - 1)(1 - beta_std^2)/(N - 2))) whatever sd_dv is.
  # A row without it was dropped and the guidance asked for it (audit 2026-11-02b, G-04);
  # any positive value gives the same d, 1 is used.
  sd_dv[!sd_dv_given] <- 1

  sd_dummy <- sqrt((n_exp - (n_exp^2 / (n_exp + n_nexp))) / (n_exp + n_nexp - 1))

  unstd_beta <- beta_std * (sd_dv / sd_dummy)

  es <- es_from_beta_unstd(
    beta_unstd = unstd_beta, sd_dv = sd_dv,
    n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, smd_var = smd_var
  )

  es$info_used <- "beta_std"

  return(es)
}

#' Convert an unstandardized coefficient and the SD of the outcome
#'
#' Computes a Cohen's d and a Hedges' g from the unstandardized coefficient of a binary
#' predictor and the SD of the dependent variable, then converts them into an odds ratio and
#' a correlation
#'
#' @param beta_unstd Unstandardized coefficient of a binary predictor, in a model without
#'   other covariates
#' @param sd_dv SD of the dependent variable
#' @param n_exp Number of participants in the exposed group
#' @param n_nexp Number of participants in the non-exposed group
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial correlation (see [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param reverse_beta_unstd If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes a Cohen's d (D) and a Hedges' g (G) from the unstandardized
#' coefficient of a binary predictor and the SD of the dependent variable (Lipsey and
#' Wilson, 2001). The odds ratio (OR) and the correlations (R, Z) are converted from the
#' Cohen's d as in [es_from_cohen_d()]
#' \deqn{N = n\_exp + n\_nexp}
#' \deqn{sd\_pooled = \sqrt{\frac{sd\_dv^2 * (N - 1) - unstd\_beta^2 * \frac{n\_exp * n\_nexp}{N}}{N - 2}}}
#' \deqn{cohen\_d = \frac{unstd\_beta}{sd\_pooled}}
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
#'  \code{natural effect size measure} \tab D + G\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab OR + R + Z \cr
#'  \tab \cr
#'  \code{required input data} \tab See '(Un-)Standardized regression coefficient'\cr
#'  \tab https://metaconvert.org/input.html\cr
#'  \tab \cr
#' }
#'
#' @references
#' Lipsey, M. W., & Wilson, D. B. (2001). Practical meta-analysis. Sage Publications, Inc.
#'
#' @export es_from_beta_unstd
#'
#' @md
#'
#' @examples
#' es_from_beta_unstd(beta_unstd = 0.7, sd_dv = 0.98, n_exp = 20, n_nexp = 22)
es_from_beta_unstd <- function(beta_unstd, sd_dv, n_exp, n_nexp,
                               smd_to_cor = "viechtbauer", smd_var = "borenstein", reverse_beta_unstd) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("beta_unstd", "sd_dv", "n_exp", "n_nexp"), environment(), "es_from_beta_unstd")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b, MAIN-02)
  .recycle_present_args(c("beta_unstd", "sd_dv", "n_exp", "n_nexp", "reverse_beta_unstd"),
                        environment(), "es_from_beta_unstd")
  if (missing(reverse_beta_unstd)) reverse_beta_unstd <- rep(FALSE, length(beta_unstd))
  reverse_beta_unstd <- .read_flag_argument(reverse_beta_unstd, "reverse_beta_unstd", "es_from_beta_unstd")


  # Same guard as es_from_beta_std(): sd_dv only enters squared here, so a negative
  # value is harmless, but sd_dv = 0 makes the pooled SD zero and d = 0/0 = NaN.
  sd_dv <- .positive_or_na(sd_dv)

  # Within-group variance from the ANOVA SS decomposition
  # SS_total = SS_between + SS_within, with SS_between = beta_unstd^2 * n_exp*n_nexp/N.
  # This is >= 0 for any genuine binary-predictor OLS; it goes negative only when the
  # reported sd_dv is too small to be consistent with beta_unstd (a mathematically
  # impossible input, e.g. |standardized beta| > 1, or the residual SD entered as sd_dv).
  # Such rows are set to NA rather than masked with abs(), which would fabricate a
  # plausible-looking effect size.
  # Two groups of one participant leave the within-group variance no df: dividing by
  # N - 2 = 0 gave an infinite SD and d = 0 for any coefficient, with the two-group SE
  # (broad audit of 59f8bb0, hE-02). No estimate, as for the means of two groups of one;
  # es_from_beta_std() goes through here.
  df_within <- n_exp + n_nexp - 2
  df_within <- ifelse(!is.na(df_within) & df_within > 0, df_within, NA_real_)
  within_var <- ((sd_dv^2 * (n_exp + n_nexp - 1)) -
                 (beta_unstd^2 * ((n_exp * n_nexp) / (n_exp + n_nexp)))) /
                df_within

  n_impossible <- sum(within_var < 0, na.rm = TRUE)
  if (n_impossible > 0) {
    warning(sprintf(
      "es_from_beta_unstd: %d row(s) had a reported sd_dv too small to be consistent with beta_unstd (implied within-group variance < 0). These inputs are mathematically impossible (e.g. |standardized beta| > 1); the effect sizes are set to NA for those rows.",
      n_impossible
    ), call. = FALSE)
  }

  within_var <- ifelse(within_var < 0, NA_real_, within_var)
  sd_pooled <- sqrt(within_var) # NA where the inputs were impossible

  d <- beta_unstd / sd_pooled

  es <- .es_from_d(
    d = d, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse = reverse_beta_unstd
  )

  es$info_used <- "beta_unstd"

  return(es)
}


#' Convert the t statistic of a linear regression
#'
#' Converts the t statistic of a predictor in a linear regression into a partial correlation
#' and its Fisher's z, with an approximate Cohen's d, Hedges' g and odds ratio
#'
#' @param linreg_t t statistic of the predictor in a linear regression
#' @param n_sample Total number of participants
#' @param n_covariates Number of covariates in the model, not counting the predictor of
#'   interest, 0 when missing
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param n_exp Number of participants in the exposed group (optional). With `n_nexp`, it
#'   sets the split of the independent variable when the correlation is converted into a
#'   Cohen's d (see [es_from_pearson_r()])
#' @param n_nexp Number of participants in the non-exposed group (optional, see `n_exp`)
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#' @param reverse_linreg_t If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function converts the t statistic of the predictor into a partial correlation (Rp)
#' and its Fisher's z (Zp). The partial correlation is that of Aloe and Thompson (2013,
#' eq. 2) and Gustafson (1961), on the residual degrees of freedom of the model
#' \deqn{r_p = \frac{t}{\sqrt{t^2 + df}}}
#' \deqn{df = n\_sample - n\_covariates - 2}
#'
#' Its sampling variance is the one recommended by van Aert and Goos (2023, eq. 5), and
#' the Fisher's z has the variance of a correlation corrected for the covariates
#' \deqn{var(r_p) = \frac{(1 - r_p^2)^2}{df}}
#' \deqn{var(z_p) = \frac{1}{n - n\_covariates - 3}}
#'
#' The interval of the partial correlation is the back-transformed interval of z, so it
#' stays between -1 and 1. The standard error of the partial correlation is the square
#' root of \eqn{var(r_p)} above.
#'
#' ## Conversion to a Cohen's d
#' The Cohen's d, the Hedges' g and the odds ratio are converted from the partial
#' correlation with the formulas of [es_from_pearson_r()]. Their standard errors carry the
#' variances given above, not those of a bivariate correlation of `n_sample` participants.
#'
#' A partial correlation controls for covariates, so it measures a different quantity from
#' a two-group comparison or a bivariate correlation (Aloe and Thompson, 2013).
#'
#' Do not pool the converted d, g or OR with such effect sizes. For a meta-analysis of
#' regression results, use `measure = "rp"` or `measure = "zp"` in [convert_df()].
#'
#' @export es_from_linreg_t
#'
#' @references
#' Aloe, A. M., & Thompson, C. G. (2013). The synthesis of partial effect sizes.
#' \emph{Journal of the Society for Social Work and Research}, 4(4), 390--405.
#'
#' Gustafson, R. L. (1961). Partial correlations in regression computations.
#' \emph{Journal of the American Statistical Association}, 56, 363--367.
#'
#' van Aert, R. C. M., & Goos, C. (2023). A critical reflection on computing the sampling
#' variance of the partial correlation coefficient. \emph{Research Synthesis Methods},
#' 14(3), 520--525.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Rp (partial correlation) + Zp (Fisher's z of partial r)\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR (approximate, see details)\cr
#' }
#'
#' @md
#'
#' @examples
#' es_from_linreg_t(linreg_t = 2.5, n_sample = 100, n_covariates = 2)
#'
#' # Reproduce Aloe & Thompson (2013) Table 1, Cole et al. (2004)
#' es_from_linreg_t(linreg_t = 6.19, n_sample = 232, n_covariates = 6)
es_from_linreg_t <- function(linreg_t, n_sample, n_covariates,
                             sd_iv, unit_increase_iv, unit_type = "raw_scale",
                             n_exp, n_nexp, cor_to_smd = "viechtbauer",
                             reverse_linreg_t) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("linreg_t", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv", "n_exp",
                        "n_nexp"), environment(), "es_from_linreg_t")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  # An omitted or NA count of covariates is 0, a simple regression, as convert_df() reads a blank
  # cell (with a note) and as the ANCOVA routes read n_cov_ancova (maintainer, QH7 of the broad
  # audit of 59f8bb0, hE-06: an omitted count stopped on R's error)
  if (missing(n_covariates)) n_covariates <- 0
  n_covariates[is.na(n_covariates)] <- 0
  .recycle_present_args(c("linreg_t", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv", "n_exp",
                        "n_nexp", "reverse_linreg_t"),
                        environment(), "es_from_linreg_t")

  if (missing(reverse_linreg_t)) reverse_linreg_t <- rep(FALSE, length(linreg_t))
  reverse_linreg_t <- .read_flag_argument(reverse_linreg_t, "reverse_linreg_t", "es_from_linreg_t")
  if (length(reverse_linreg_t) == 1) reverse_linreg_t <- rep(reverse_linreg_t, length(linreg_t))
  if (length(reverse_linreg_t) != length(linreg_t)) stop("The length of the 'reverse_linreg_t' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_t))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_t))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_t))
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_linreg_t", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_t))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_t))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_t))
  cor_to_smd <- .fold_option(cor_to_smd)

  if (!all(cor_to_smd %in% c("cooper", "mathur", "viechtbauer"))) {
    stop(paste0("'",
                unique(cor_to_smd[!cor_to_smd %in% c("cooper", "mathur", "viechtbauer")]),
                "' not in tolerated values for the 'cor_to_smd' argument. Possible inputs are: 'cooper', 'mathur', 'viechtbauer'"))
  }
  # sd_iv and unit_increase_iv are read by the mathur formula only (jH-08, QJ15): the rule of
  # the correlation routes (.warn_unread_mathur_inputs(), R/es_from_stand_COR.R), applied to
  # this route and, through it, to es_from_linreg_b_se(), _ci() and _pval() (C7's H-C7-2)
  .warn_unread_mathur_inputs(linreg_t, cor_to_smd, sd_iv, unit_increase_iv)

  # The total from the two arms when only they are given, as es_from_pearson_r() does:
  # df was computed from n_sample alone, so a direct call with n_exp and n_nexp gave no
  # partial correlation (audit 2026-11-02b, C-13). Never from an arm of 0 or fewer
  # (audit 2026-11-06, nA-05), see .total_from_arms().
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)

  df <- n_sample - n_covariates - 2

  # A negative covariate count would ADD degrees of freedom and move r and its SE
  # (rp = 0.188 at n_covariates = -100 against 0.278 at 0); refused as NA, with a
  # warning, on the same terms as a non-positive df below. See .q_or_na().
  neg_q <- !is.na(n_covariates) & n_covariates < 0
  # the two warnings count only the rows that carry a regression statistic: a blank count of
  # covariates reads as 0 on every row (QH7), so a study of two participants with no linreg_t
  # was said to have lost an estimate it never had (fG-04 of the verification of 2026-11-22).
  # A row whose coefficient es_from_linreg_b_ci() or es_from_linreg_b_pval() could not turn into
  # a t (a df of 0 or less, a negative count) carries a statistic too (.linreg_stat_take())
  rec_stat <- .linreg_stat_take(length(linreg_t))
  has_stat <- !is.na(linreg_t) | (if (is.null(rec_stat)) FALSE else rec_stat)
  if (any(neg_q & has_stat)) {
    warning(sprintf(
      "es_from_linreg_t: %d row(s) had a negative n_covariates; their effect sizes were set to NA.",
      sum(neg_q & has_stat)), call. = FALSE)
  }
  df[neg_q] <- NA_real_

  # A non-positive residual df makes the partial correlation undefined for that row.
  # convert_df() calls this function on the whole column, so a hard stop() would abort
  # the entire run because of one bad cell, against the package's convention that one
  # bad cell cannot abort a convert_df() run. NA the offending rows and warn instead, so
  # the valid rows still compute, as the sibling es_from_beta_unstd() does.
  n_bad <- sum(has_stat & df <= 0, na.rm = TRUE)
  if (n_bad > 0) {
    warning(sprintf(
      "es_from_linreg_t: %d row(s) had a non-positive residual df (n_sample - n_covariates - 2 <= 0); their effect sizes were set to NA.",
      n_bad), call. = FALSE)
  }
  df[!is.na(df) & df <= 0] <- NA_real_

  rp <- linreg_t / sqrt(linreg_t^2 + df)
  rp <- ifelse(reverse_linreg_t, -rp, rp)

  rp_se <- sqrt((1 - rp^2)^2 / df)

  zp <- atanh(rp)
  # target Fisher-z variance of a partial correlation controlling for
  # n_covariates variables is 1 / (n - n_covariates - 3); with the residual
  # df = n - n_covariates - 2 this is 1 / (df - 1).
  # undefined at df = 1 (one residual degree of freedom): an infinite SE was exported
  # and selected by summary() (audit 2026-10-07)
  zp_se <- ifelse(!is.na(df) & df > 1, sqrt(1 / (df - 1)), NA_real_)
  zp_ci_lo <- zp - qnorm(.975) * zp_se
  zp_ci_up <- zp + qnorm(.975) * zp_se
  # Retain the published raw-scale SE, but construct the interval on Fisher's
  # scale. The former rp +/- t*SE interval escaped [-1,1] and under-covered at
  # small residual df (about 91% null coverage at df=8 for a nominal 95% CI).
  rp_ci_lo <- tanh(zp_ci_lo)
  rp_ci_up <- tanh(zp_ci_up)

  # n_sample with one arm determines the other; n_sample alone splits 50/50
  # (.fill_arms(), the rule .es_from_d() applies to the J and CI df below).
  .arms <- .fill_arms(n_exp, n_nexp, n_sample)
  n_sample_calc <- .arms$n_sample
  n_exp <- .arms$n_exp
  n_nexp <- .arms$n_nexp

  dat_cor <- data.frame(
    r = rp, r_se = rp_se,
    sd_iv = sd_iv, n_sample = n_sample_calc,
    # the arms (supplied, or completed from n_sample) are handed to the viechtbauer
    # inversion as es_from_pearson_r() does since 2.0.1; this route had left them out,
    # so a partial r at 20/80 was inverted at 50/50 (d 6.7% low) even with both arms
    n_exp = n_exp, n_nexp = n_nexp,
    unit_increase_iv = unit_increase_iv,
    unit_type = unit_type,
    cor_to_smd = cor_to_smd
  )

  # sd_iv is not required under unit_type = "sd", where it cancels (C-09).
  nn_miss <- with(dat_cor, which(
    (cor_to_smd == "mathur" & !is.na(r) & (!is.na(sd_iv) | unit_type %in% "sd") &
      !is.na(n_sample) & !is.na(unit_increase_iv) & !is.na(unit_type)) |
      (cor_to_smd == "cooper" & !is.na(r) & !is.na(r_se)) |
      (cor_to_smd == "viechtbauer" & !is.na(r) & !is.na(r_se) & !is.na(n_sample))
  ))

  es <- data.frame(
    d = rep(NA, nrow(dat_cor)),
    d_se = rep(NA, nrow(dat_cor))
  )

  if (length(nn_miss) != 0) {
    res_d <- .cor_to_smd_vec(
      r = dat_cor$r[nn_miss],
      r_se = dat_cor$r_se[nn_miss],
      n_sample = dat_cor$n_sample[nn_miss],
      sd_iv = dat_cor$sd_iv[nn_miss],
      unit_increase_iv = dat_cor$unit_increase_iv[nn_miss],
      unit_type = dat_cor$unit_type[nn_miss],
      cor_to_smd = dat_cor$cor_to_smd[nn_miss],
      n_exp = dat_cor$n_exp[nn_miss], n_nexp = dat_cor$n_nexp[nn_miss],
      # The Fisher term of the mathur variance is the variance of the z of THIS
      # correlation, 1/(N - q - 3) for a partial r (van Aert & Goos 2023), not the
      # 1/(N - 3) of a Pearson r: the SE was 0.64x the right one at N = 20, q = 10
      # (audit 2026-11-02b, C-01). The s_x term keeps N - 1.
      var_z = zp_se[nn_miss]^2
    )

    es$d[nn_miss] <- unlist(res_d[, 1])
    es$d_se[nn_miss] <- unlist(res_d[, 2])
  }
  # A d whose conversion gave no SE (mathur at one residual df, where the variance of the
  # partial r's z is undefined): .es_from_d() would fill its two-group default, the SE of
  # another estimator (audit 2026-11-06, nB-05).
  no_var <- !is.na(es$d) & is.na(es$d_se)

  es <- .es_from_d(d = es$d, d_se = es$d_se, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample_calc)
  es <- .blank_unsupported_se(es, no_var)
  # The r and z columns .es_from_d() fills come back from the converted d (a biserial r by
  # default), not the correlation this route computes: with no covariate, r = 0.662 for a
  # correlation of 0.649, and above 1 at n = 4. The correlations of this route are rp and zp
  # (its page lists no r or z), so r and z are left missing (broad audit of 59f8bb0, hX-02).
  for (v in c("r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up")) {
    es[[v]] <- rep(NA_real_, nrow(es))
  }

  es$rp <- rp
  es$rp_se <- rp_se
  es$rp_ci_lo <- rp_ci_lo
  es$rp_ci_up <- rp_ci_up

  es$zp <- zp
  es$zp_se <- zp_se
  es$zp_ci_lo <- zp_ci_lo
  es$zp_ci_up <- zp_ci_up

  es$info_used <- "linreg_t"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}

# The rows that carry a regression statistic, recorded by es_from_linreg_b_ci() and
# es_from_linreg_b_pval() for es_from_linreg_t() (fG-04 of the verification of 2026-11-22). Those
# routes turn their coefficient and its interval or p-value into a t with the residual df, so at a
# df of 0 or less, or beside a negative count of covariates, the t they hand on is missing, and
# es_from_linreg_t() could not tell such a row from one that carries no statistic at all: its two
# warnings now count only the rows with a statistic. The pattern of the record of the printed
# values of the 2x2 reconstruction (.fit_rec_set(), R/internal_or_rr_fit.R): set by the caller,
# taken once by es_from_linreg_t() when its length is the number of rows, restored on exit.
.linreg_stat_env <- new.env(parent = emptyenv())
.linreg_stat_set <- function(stat) {
  old <- get0("stat", envir = .linreg_stat_env, inherits = FALSE)
  assign("stat", stat, envir = .linreg_stat_env)
  old
}
.linreg_stat_take <- function(n) {
  s <- get0("stat", envir = .linreg_stat_env, inherits = FALSE)
  assign("stat", NULL, envir = .linreg_stat_env)
  if (length(s) == n) s %in% TRUE else NULL
}


#' Convert an unstandardized regression coefficient and its standard error
#'
#' Computes the Wald t statistic of an unstandardized regression coefficient, then the
#' effect sizes as [es_from_linreg_t()] does
#'
#' @param linreg_b Unstandardized coefficient of the predictor in a linear regression
#' @param linreg_b_se Standard error of the coefficient
#' @param n_sample Total number of participants
#' @param n_covariates Number of covariates in the model, not counting the predictor of
#'   interest, 0 when missing
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param n_exp Number of participants in the exposed group (optional). With `n_nexp`, it
#'   sets the split of the independent variable when the correlation is converted into a
#'   Cohen's d (see [es_from_pearson_r()])
#' @param n_nexp Number of participants in the non-exposed group (optional, see `n_exp`)
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#' @param reverse_linreg_b If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function computes the Wald t statistic of the coefficient, then the effect sizes as
#' [es_from_linreg_t()] (Aloe and Thompson, 2013)
#' \deqn{t = \frac{b}{SE(b)}}{t = b / SE(b)}
#'
#' For a binary predictor without covariates, [es_from_beta_unstd()] gives the Cohen's d
#' directly.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Rp (partial correlation) + Zp (Fisher's z of partial r)\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR (approximate, see \code{\link{es_from_linreg_t}})\cr
#' }
#'
#' @references
#' Aloe, A. M., & Thompson, C. G. (2013). The synthesis of partial effect sizes.
#' \emph{Journal of the Society for Social Work and Research}, 4(4), 390--405.
#'
#' @export es_from_linreg_b_se
#'
#' @md
#'
#' @examples
#' es_from_linreg_b_se(linreg_b = 1.5, linreg_b_se = 0.6, n_sample = 100, n_covariates = 2)
es_from_linreg_b_se <- function(linreg_b, linreg_b_se, n_sample, n_covariates,
                                sd_iv, unit_increase_iv, unit_type = "raw_scale",
                                n_exp, n_nexp, cor_to_smd = "viechtbauer",
                                reverse_linreg_b) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("linreg_b", "linreg_b_se", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv", "n_exp",
                        "n_nexp"), environment(), "es_from_linreg_b_se")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  # an omitted or NA count of covariates is 0 (QH7, see es_from_linreg_t())
  if (missing(n_covariates)) n_covariates <- 0
  n_covariates[is.na(n_covariates)] <- 0
  .recycle_present_args(c("linreg_b", "linreg_b_se", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv",
                        "n_exp", "n_nexp", "reverse_linreg_b"),
                        environment(), "es_from_linreg_b_se")

  if (missing(reverse_linreg_b)) reverse_linreg_b <- rep(FALSE, length(linreg_b))
  reverse_linreg_b <- .read_flag_argument(reverse_linreg_b, "reverse_linreg_b", "es_from_linreg_b_se")
  if (length(reverse_linreg_b) == 1) reverse_linreg_b <- rep(reverse_linreg_b, length(linreg_b))
  if (length(reverse_linreg_b) != length(linreg_b)) stop("The length of the 'reverse_linreg_b' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_b))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_b))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_b))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_b))
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_linreg_b_se", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_

  # A non-positive standard error negates the t statistic and hence every effect
  # size derived from it, while linreg_b keeps its own sign and d_se stays
  # positive, so the row looks healthy. See R/internal_guards.R.
  linreg_b_se <- .positive_or_na(linreg_b_se)

  linreg_t <- linreg_b / linreg_b_se

  es <- es_from_linreg_t(
    linreg_t = linreg_t, n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_t = reverse_linreg_b
  )

  es$info_used <- "linreg_b_se"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}


#' Convert an unstandardized regression coefficient and its 95% CI
#'
#' Computes the standard error of an unstandardized regression coefficient from its 95% CI,
#' then the effect sizes as [es_from_linreg_b_se()] does
#'
#' @param linreg_b Unstandardized coefficient of the predictor in a linear regression
#' @param linreg_b_ci_lo Lower bound of the 95% CI of the coefficient
#' @param linreg_b_ci_up Upper bound of the 95% CI of the coefficient
#' @param n_sample Total number of participants
#' @param n_covariates Number of covariates in the model, not counting the predictor of
#'   interest, 0 when missing
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param n_exp Number of participants in the exposed group (optional). With `n_nexp`, it
#'   sets the split of the independent variable when the correlation is converted into a
#'   Cohen's d (see [es_from_pearson_r()])
#' @param n_nexp Number of participants in the non-exposed group (optional, see `n_exp`)
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#' @param reverse_linreg_b If `TRUE`, the direction of the effect sizes is reversed
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' The function computes the standard error of the coefficient from its 95% CI, with the t
#' distribution on \eqn{n\_sample - n\_covariates - 2} degrees of freedom. It then computes
#' the effect sizes as [es_from_linreg_b_se()] (Aloe and Thompson, 2013)
#' \deqn{SE(b) = \frac{ci\_up - ci\_lo}{2 \times qt(0.975, df)}}{SE(b) = (ci_up - ci_lo) / (2 * qt(0.975, df))}
#'
#' For a binary predictor without covariates, [es_from_beta_unstd()] gives the Cohen's d
#' directly.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Rp (partial correlation) + Zp (Fisher's z of partial r)\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR (approximate, see \code{\link{es_from_linreg_t}})\cr
#' }
#'
#' @references
#' Aloe, A. M., & Thompson, C. G. (2013). The synthesis of partial effect sizes.
#' \emph{Journal of the Society for Social Work and Research}, 4(4), 390--405.
#'
#' @export es_from_linreg_b_ci
#'
#' @md
#'
#' @examples
#' es_from_linreg_b_ci(
#'   linreg_b = 1.5, linreg_b_ci_lo = 0.3, linreg_b_ci_up = 2.7,
#'   n_sample = 100, n_covariates = 2
#' )
es_from_linreg_b_ci <- function(linreg_b, linreg_b_ci_lo, linreg_b_ci_up,
                                n_sample, n_covariates,
                                sd_iv, unit_increase_iv, unit_type = "raw_scale",
                                n_exp, n_nexp, cor_to_smd = "viechtbauer",
                                reverse_linreg_b,
                                ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up", "n_sample", "n_covariates", "sd_iv",
                        "unit_increase_iv", "n_exp", "n_nexp"), environment(), "es_from_linreg_b_ci")) {
    return(.route_empty(sys.function(), environment()))
  }
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  # an omitted or NA count of covariates is 0 (QH7, see es_from_linreg_t())
  if (missing(n_covariates)) n_covariates <- 0
  n_covariates[is.na(n_covariates)] <- 0
  .recycle_present_args(c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up", "n_sample", "n_covariates", "sd_iv",
                        "unit_increase_iv", "n_exp", "n_nexp", "reverse_linreg_b",
                        "ci_level"),
                        environment(), "es_from_linreg_b_ci")
  # the quantile of the interval entered (95% when its level is blank)
  p_ci <- .ci_p(ci_level)

  if (missing(reverse_linreg_b)) reverse_linreg_b <- rep(FALSE, length(linreg_b))
  reverse_linreg_b <- .read_flag_argument(reverse_linreg_b, "reverse_linreg_b", "es_from_linreg_b_ci")
  if (length(reverse_linreg_b) == 1) reverse_linreg_b <- rep(reverse_linreg_b, length(linreg_b))
  if (length(reverse_linreg_b) != length(linreg_b)) stop("The length of the 'reverse_linreg_b' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_b))
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_linreg_b_ci", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_b))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_b))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_b))

  # the total from the arms when only they are given (C-13, see es_from_linreg_t()), never
  # from an arm of 0 or fewer (audit 2026-11-06, nA-05)
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)
  df <- n_sample - n_covariates - 2
  df[!is.na(n_covariates) & n_covariates < 0] <- NA_real_   # see .q_or_na()
  linreg_b_se <- .ci_width(linreg_b_ci_lo, linreg_b_ci_up) / (2 * qt(p_ci, df))
  # the rows that carry the statistic, for the warnings of es_from_linreg_t() (fG-04)
  old_stat <- .linreg_stat_set(!is.na(linreg_b) & !is.na(linreg_b_ci_lo) & !is.na(linreg_b_ci_up))
  on.exit(.linreg_stat_set(old_stat), add = TRUE)

  es <- es_from_linreg_b_se(
    linreg_b = linreg_b, linreg_b_se = linreg_b_se,
    n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_b = reverse_linreg_b
  )

  es$info_used <- "linreg_b_ci"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}


#' Convert an unstandardized regression coefficient and its p-value
#'
#' Recovers the t statistic of an unstandardized regression coefficient from its p-value,
#' then computes the effect sizes as [es_from_linreg_t()] does
#'
#' @param linreg_b Unstandardized coefficient of the predictor in a linear regression
#' @param linreg_b_pval Two-sided p-value of the coefficient
#' @param n_sample Total number of participants
#' @param n_covariates Number of covariates in the model, not counting the predictor of
#'   interest, 0 when missing
#' @param sd_iv SD of the independent variable, used only by `cor_to_smd = "mathur"`. A
#'   value given under another formula is ignored (with a warning)
#' @param unit_increase_iv Increase in the independent variable that Cohen's d describes, in
#'   the unit set by `unit_type`. It is used only by `cor_to_smd = "mathur"` (see
#'   [es_from_pearson_r()]), and a value given under another formula is ignored (with a
#'   warning)
#' @param unit_type Unit of `unit_increase_iv`, `"raw_scale"` (the default, also `"value"`
#'   or `"raw_data"`) for the raw units of the independent variable or `"sd"` for its SDs.
#'   It is used only by `cor_to_smd = "mathur"`, and any other value is an error
#' @param n_exp Number of participants in the exposed group (optional). With `n_nexp`, it
#'   sets the split of the independent variable when the correlation is converted into a
#'   Cohen's d (see [es_from_pearson_r()])
#' @param n_nexp Number of participants in the non-exposed group (optional, see `n_exp`)
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#' @param reverse_linreg_b If `TRUE`, the direction of the effect sizes is reversed
#'
#' @details
#' The function recovers the t statistic from the two-sided p-value, on
#' \eqn{n\_sample - n\_covariates - 2} degrees of freedom, then computes the effect sizes as
#' [es_from_linreg_t()] (Aloe and Thompson, 2013). The p-value has no sign, so the sign of
#' the coefficient gives the direction
#' \deqn{t = qt(p / 2, df, lower.tail = FALSE) \times sign(b)}
#'
#' For a binary predictor without covariates, [es_from_beta_unstd()] gives the Cohen's d
#' directly.
#'
#' @return
#' A data frame with one row per input value. Each measure listed below has four columns
#' for the estimate, its standard error (`_se`) and the bounds of its 95% confidence
#' interval (`_ci_lo`, `_ci_up`).
#'
#' Ratio measures are on the log scale, such as `logor`. The column `info_used` says which
#' input was used.
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab Rp (partial correlation) + Zp (Fisher's z of partial r)\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab D + G + OR (approximate, see \code{\link{es_from_linreg_t}})\cr
#' }
#'
#' @references
#' Aloe, A. M., & Thompson, C. G. (2013). The synthesis of partial effect sizes.
#' \emph{Journal of the Society for Social Work and Research}, 4(4), 390--405.
#'
#' @export es_from_linreg_b_pval
#'
#' @md
#'
#' @examples
#' es_from_linreg_b_pval(
#'   linreg_b = 1.5, linreg_b_pval = 0.01,
#'   n_sample = 100, n_covariates = 2
#' )
es_from_linreg_b_pval <- function(linreg_b, linreg_b_pval,
                                  n_sample, n_covariates,
                                  sd_iv, unit_increase_iv, unit_type = "raw_scale",
                                  n_exp, n_nexp, cor_to_smd = "viechtbauer",
                                  reverse_linreg_b) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("linreg_b", "linreg_b_pval", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv", "n_exp",
                        "n_nexp"), environment(), "es_from_linreg_b_pval")) {
    return(.route_empty(sys.function(), environment()))
  }
  # The direction is the coefficient's, so the flag is that of the 'linreg_b' column, as on the
  # SE and CI routes (maintainer, QH9 of the broad audit of 59f8bb0, hF-04; reverse_linreg_b_pval
  # is gone): a p-value has no sign of its own.
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  # an omitted or NA count of covariates is 0 (QH7, see es_from_linreg_t())
  if (missing(n_covariates)) n_covariates <- 0
  n_covariates[is.na(n_covariates)] <- 0
  .recycle_present_args(c("linreg_b", "linreg_b_pval", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv",
                        "n_exp", "n_nexp", "reverse_linreg_b"),
                        environment(), "es_from_linreg_b_pval")

  if (missing(reverse_linreg_b)) reverse_linreg_b <- rep(FALSE, length(linreg_b))
  reverse_linreg_b <- .read_flag_argument(reverse_linreg_b, "reverse_linreg_b", "es_from_linreg_b_pval")
  if (length(reverse_linreg_b) == 1) reverse_linreg_b <- rep(reverse_linreg_b, length(linreg_b))
  if (length(reverse_linreg_b) != length(linreg_b)) stop("The length of the 'reverse_linreg_b' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_b))
  # a group larger than n_sample gives no estimate (tB-03, .arm_above_total(), internal_guards.R)
  arm_big <- .arm_above_total(n_exp, n_nexp, n_sample, "es_from_linreg_b_pval", names(formals(sys.function())))
  n_sample[arm_big] <- NA_real_
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_b))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_b))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_b))

  # the total from the arms when only they are given (C-13, see es_from_linreg_t()), never
  # from an arm of 0 or fewer (audit 2026-11-06, nA-05)
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)
  df <- n_sample - n_covariates - 2
  linreg_b_pval <- .pval_or_na(linreg_b_pval)  # se = |b / t|: p <= 0 or p >= 1 is degenerate
  # The upper tail directly, as every sibling p-value route does: qt(1 - p / 2, df) rounds
  # 1 - p / 2 to exactly 1 once p is below ~1e-16, so a representable p = 1e-20 became
  # t = Inf, a NaN partial r and a study silently dropped (audit 2026-09-23 #5).
  # A coefficient that is not a finite number is missing: it only signs the t, and
  # sign(Inf) = 1 gave d, g and the log OR with their SEs (audit 2026-11-07b, parity sweep).
  linreg_b <- ifelse(is.na(linreg_b) | is.finite(linreg_b), linreg_b, NA_real_)
  linreg_t <- qt(linreg_b_pval / 2, df, lower.tail = FALSE) * sign(linreg_b)
  # the rows that carry the statistic, for the warnings of es_from_linreg_t() (fG-04)
  old_stat <- .linreg_stat_set(!is.na(linreg_b) & !is.na(linreg_b_pval))
  on.exit(.linreg_stat_set(old_stat), add = TRUE)

  es <- es_from_linreg_t(
    linreg_t = linreg_t, n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_t = reverse_linreg_b
  )

  es$info_used <- "linreg_b_pval"
  es <- .blank_route_rows(es, arm_big)

  return(es)
}
