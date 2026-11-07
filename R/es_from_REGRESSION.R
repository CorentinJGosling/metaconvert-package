#' Convert a standardized regression coefficient into several effect size measures
#'
#' @param beta_std a standardized regression coefficient value (binary predictor, no other covariates in the model)
#' @param sd_dv standard deviation of the dependent variable (optional: it cancels from
#'   the Cohen's d, so any positive value gives the same result; see Details)
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param smd_var sampling-variance formula for the standardized mean difference:
#'   `"borenstein"` (default) or `"hedges_olkin"` (alias `"viechtbauer"`). The two differ
#'   by the squared small-sample correction factor J^2 (about 10% on the standard
#'   error with 10 participants, under 2% from 50),
#'   `"hedges_olkin"` giving the larger value. Only the standard error changes; the
#'   effect size is the same.
#' @param reverse_beta_std a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts a standardized linear regression coefficient
#' (coming from a model with only one binary predictor), into an
#' unstandardized linear regression coefficient.
#'
#' \deqn{sd\_dummy = \sqrt{\frac{n_exp - (n_exp^2 / (n_exp + n_nexp))}{(n_exp + n_nexp - 1)}}}
#' \deqn{unstd\_beta = beta\_std * \frac{sd\_dv}{sd\_dummy}}
#'
#' Calculations of the \code{\link{es_from_beta_unstd}} functions are then used.
#' The standard deviation of the dependent variable cancels in these calculations
#' (with \eqn{N = n\_exp + n\_nexp}):
#' \deqn{d = \frac{beta\_std}{sd\_dummy \sqrt{(N - 1)(1 - beta\_std^2)/(N - 2)}}}
#' so \code{sd_dv} is not needed. A coefficient outside (-1, 1) returns NA.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
  reverse_beta_std[is.na(reverse_beta_std)] <- FALSE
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

#' Convert an unstandardized regression coefficient and the standard deviation of the dependent variable into several effect size measures
#'
#' @param beta_unstd an unstandardized regression coefficient value (binary predictor, no other covariates in the model)
#' @param sd_dv standard deviation of the dependent variable
#' @param n_exp number of participants in the experimental/exposed group.
#' @param n_nexp number of participants in the non-experimental/non-exposed group.
#' @param smd_to_cor formula used to convert the standardized mean difference into a
#'   correlation: `"viechtbauer"` (default; biserial correlation) or `"lipsey_cooper"`
#'   (point-biserial correlation). See [es_from_cohen_d()] for the formulas and for the
#'   scale of the returned `z`.
#' @param smd_var sampling-variance formula for the standardized mean difference:
#'   `"borenstein"` (default) or `"hedges_olkin"` (alias `"viechtbauer"`). The two differ
#'   by the squared small-sample correction factor J^2 (about 10% on the standard
#'   error with 10 participants, under 2% from 50),
#'   `"hedges_olkin"` giving the larger value. Only the standard error changes; the
#'   effect size is the same.
#' @param reverse_beta_unstd a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function estimates a Cohen's d (D) and Hedges' g (G) from an unstandardized linear regression coefficient (coming from a model with only one binary predictor),
#' and the standard deviation of the dependent variable.
#' Odds ratio (OR) and correlation coefficients (R/Z) are then converted from the Cohen's d.
#'
#' Cohen's d is obtained with:
#' \deqn{N = n\_exp + n\_nexp}
#' \deqn{sd\_pooled = \sqrt{\frac{sd\_dv^2 * (N - 1) - unstd\_beta^2 * \frac{n\_exp * n\_nexp}{N}}{N - 2}}}
#' \deqn{cohen\_d = \frac{unstd\_beta}{sd\_pooled}}
#'
#' The remaining effect size measures are then derived as in [es_from_cohen_d()].
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  # every per-row argument recycled first (audit 2026-11-02b, MAIN-02)
  .recycle_present_args(c("beta_unstd", "sd_dv", "n_exp", "n_nexp", "reverse_beta_unstd"),
                        environment(), "es_from_beta_unstd")
  if (missing(reverse_beta_unstd)) reverse_beta_unstd <- rep(FALSE, length(beta_unstd))
  reverse_beta_unstd[is.na(reverse_beta_unstd)] <- FALSE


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
  within_var <- ((sd_dv^2 * (n_exp + n_nexp - 1)) -
                 (beta_unstd^2 * ((n_exp * n_nexp) / (n_exp + n_nexp)))) /
                (n_exp + n_nexp - 2)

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


#' Convert a t-statistic from a linear regression model to several effect size measures
#'
#' @param linreg_t a t-statistic from a linear regression model
#' @param n_sample the total number of participants
#' @param n_covariates the number of covariates in the model (excluding the predictor of interest).
#' @param sd_iv standard deviation of the independent variable (optional; used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (optional; used only by
#'   `cor_to_smd = "mathur"`; see [es_from_pearson_r()]).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param n_exp number of participants in the experimental/exposed group (optional)
#' @param n_nexp number of participants in the non-experimental/non-exposed group (optional)
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See
#'   [es_from_pearson_r()].
#' @param reverse_linreg_t a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function converts a t-statistic from a linear regression model into a
#' partial correlation coefficient (Rp) and its Fisher's z transformation (Zp).
#'
#' The partial correlation is obtained as (Aloe & Thompson, 2013, Eq. 2; Gustafson, 1961):
#' \deqn{r_p = \frac{t}{\sqrt{t^2 + df}}}
#' where \eqn{df = n\_sample - n\_covariates - 2} is the residual degrees of freedom
#' of the regression model (i.e. \eqn{n} minus the intercept, the focal predictor,
#' and the \code{n_covariates} covariates).
#'
#' Its sampling variance is estimated as recommended by van Aert & Goos (2023, Eq. 5):
#' \deqn{var(r_p) = \frac{(1 - r_p^2)^2}{df}}
#'
#' The Fisher's z transformation and its variance are:
#' \deqn{z_p = atanh(r_p)}
#' \deqn{var(z_p) = \frac{1}{n - n\_covariates - 3}}
#' The 95% confidence interval for the partial correlation is the back-transformed
#' Fisher-z interval, \eqn{\tanh(z_p \pm 1.96\sqrt{var(z_p)})}. It stays within
#' \code{[-1, 1]}; the sampling variance of \eqn{r_p} above is retained for meta-analysis.
#'
#' Cohen's d, Hedges' g and odds ratio are then converted from the partial correlation
#' using the calculations of the \code{\link{es_from_pearson_r}} function.
#' A partial correlation controls for covariates, so it measures a different quantity
#' from a two-group comparison or a bivariate correlation (Aloe & Thompson, 2013): do not
#' pool the converted d, g or OR with such effect sizes.
#' For meta-analyses of regression results, use \code{measure = "rp"} or
#' \code{measure = "zp"} in \code{\link{convert_df}}.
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
#' Mathur, M. B., & VanderWeele, T. J. (2020). A simple, interpretable conversion from
#' Pearson's correlation to Cohen's d for continuous exposures.
#' \emph{Epidemiology}, 31(2), e16--e18.
#'
#' van Aert, R. C. M., & Goos, C. (2023). A critical reflection on computing the sampling
#' variance of the partial correlation coefficient. \emph{Research Synthesis Methods},
#' 14(3), 520--525.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("linreg_t", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv", "n_exp",
                        "n_nexp", "reverse_linreg_t"),
                        environment(), "es_from_linreg_t")

  if (missing(reverse_linreg_t)) reverse_linreg_t <- rep(FALSE, length(linreg_t))
  reverse_linreg_t[is.na(reverse_linreg_t)] <- FALSE
  if (length(reverse_linreg_t) == 1) reverse_linreg_t <- rep(reverse_linreg_t, length(linreg_t))
  if (length(reverse_linreg_t) != length(linreg_t)) stop("The length of the 'reverse_linreg_t' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_t))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_t))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_t))
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_t))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_t))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_t))
  cor_to_smd <- .fold_option(cor_to_smd)

  if (!all(cor_to_smd %in% c("cooper", "mathur", "viechtbauer"))) {
    stop(paste0("'",
                unique(cor_to_smd[!cor_to_smd %in% c("cooper", "mathur", "viechtbauer")]),
                "' not in tolerated values for the 'cor_to_smd' argument. Possible inputs are: 'cooper', 'mathur', 'viechtbauer'"))
  }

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
  if (any(neg_q)) {
    warning(sprintf(
      "es_from_linreg_t: %d row(s) had a negative n_covariates; their effect sizes were set to NA.",
      sum(neg_q)), call. = FALSE)
    df[neg_q] <- NA_real_
  }

  # A non-positive residual df makes the partial correlation undefined for that row.
  # convert_df() calls this function on the whole column, so a hard stop() would abort
  # the entire run because of one bad cell, against the package's convention that one
  # bad cell cannot abort a convert_df() run. NA the offending rows and warn instead, so
  # the valid rows still compute, as the sibling es_from_beta_unstd() does.
  n_bad <- sum(df <= 0, na.rm = TRUE)
  if (n_bad > 0) {
    warning(sprintf(
      "es_from_linreg_t: %d row(s) had a non-positive residual df (n_sample - n_covariates - 2 <= 0); their effect sizes were set to NA.",
      n_bad), call. = FALSE)
    df[!is.na(df) & df <= 0] <- NA_real_
  }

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

  es$rp <- rp
  es$rp_se <- rp_se
  es$rp_ci_lo <- rp_ci_lo
  es$rp_ci_up <- rp_ci_up

  es$zp <- zp
  es$zp_se <- zp_se
  es$zp_ci_lo <- zp_ci_lo
  es$zp_ci_up <- zp_ci_up

  es$info_used <- "linreg_t"

  return(es)
}


#' Convert an unstandardized regression coefficient and its standard error into several effect size measures
#'
#' @param linreg_b unstandardized regression coefficient from a linear regression model
#' @param linreg_b_se standard error of the regression coefficient
#' @param n_sample the total number of participants
#' @param n_covariates the number of covariates in the model (excluding the predictor of interest).
#' @param sd_iv standard deviation of the independent variable (optional; used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (optional; used only by
#'   `cor_to_smd = "mathur"`; see [es_from_pearson_r()]).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param n_exp number of participants in the experimental/exposed group (optional)
#' @param n_nexp number of participants in the non-experimental/non-exposed group (optional)
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See
#'   [es_from_pearson_r()].
#' @param reverse_linreg_b a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function derives a t-statistic from a regression coefficient and its standard error,
#' then converts it into a partial correlation and other effect size measures.
#'
#' The Wald t-statistic is computed as:
#' \deqn{t = \frac{b}{SE(b)}}
#'
#' Once the t-statistic is obtained, all subsequent conversions follow the same formulas as
#' in \code{\link{es_from_linreg_t}}.
#'
#' For binary predictors without covariates, use \code{\link{es_from_beta_unstd}} instead,
#' which converts directly to Cohen's d.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
#' van Aert, R. C. M., & Goos, C. (2023). A critical reflection on computing the sampling
#' variance of the partial correlation coefficient. \emph{Research Synthesis Methods},
#' 14(3), 520--525.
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
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("linreg_b", "linreg_b_se", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv",
                        "n_exp", "n_nexp", "reverse_linreg_b"),
                        environment(), "es_from_linreg_b_se")

  if (missing(reverse_linreg_b)) reverse_linreg_b <- rep(FALSE, length(linreg_b))
  reverse_linreg_b[is.na(reverse_linreg_b)] <- FALSE
  if (length(reverse_linreg_b) == 1) reverse_linreg_b <- rep(reverse_linreg_b, length(linreg_b))
  if (length(reverse_linreg_b) != length(linreg_b)) stop("The length of the 'reverse_linreg_b' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_b))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_b))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_b))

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

  return(es)
}


#' Convert an unstandardized regression coefficient and its confidence interval into several effect size measures
#'
#' @param linreg_b unstandardized regression coefficient from a linear regression model
#' @param linreg_b_ci_lo lower bound of the 95% confidence interval of the regression coefficient
#' @param linreg_b_ci_up upper bound of the 95% confidence interval of the regression coefficient
#' @param n_sample the total number of participants
#' @param n_covariates the number of covariates in the model (excluding the predictor of interest).
#' @param sd_iv standard deviation of the independent variable (optional; used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (optional; used only by
#'   `cor_to_smd = "mathur"`; see [es_from_pearson_r()]).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param n_exp number of participants in the experimental/exposed group (optional)
#' @param n_nexp number of participants in the non-experimental/non-exposed group (optional)
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See
#'   [es_from_pearson_r()].
#' @param reverse_linreg_b a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function derives the standard error from the 95% confidence interval using a
#' t-distribution with \eqn{df = n\_sample - n\_covariates - 2} degrees of freedom:
#' \deqn{SE(b) = \frac{ci\_up - ci\_lo}{2 \times qt(.975, df)}}
#'
#' Then, calculations of the \code{\link{es_from_linreg_b_se}} function are applied.
#' For binary predictors without covariates, use \code{\link{es_from_beta_unstd}} instead.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                                reverse_linreg_b) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up", "n_sample", "n_covariates", "sd_iv",
                        "unit_increase_iv", "n_exp", "n_nexp", "reverse_linreg_b"),
                        environment(), "es_from_linreg_b_ci")

  if (missing(reverse_linreg_b)) reverse_linreg_b <- rep(FALSE, length(linreg_b))
  reverse_linreg_b[is.na(reverse_linreg_b)] <- FALSE
  if (length(reverse_linreg_b) == 1) reverse_linreg_b <- rep(reverse_linreg_b, length(linreg_b))
  if (length(reverse_linreg_b) != length(linreg_b)) stop("The length of the 'reverse_linreg_b' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_b))
  if (missing(sd_iv)) sd_iv <- rep(NA, length(linreg_b))
  if (missing(unit_increase_iv)) unit_increase_iv <- rep(NA, length(linreg_b))
  unit_type <- .unit_type_or_raw(unit_type, length(linreg_b))

  # the total from the arms when only they are given (C-13, see es_from_linreg_t()), never
  # from an arm of 0 or fewer (audit 2026-11-06, nA-05)
  n_sample <- .total_from_arms(n_sample, n_exp, n_nexp)
  df <- n_sample - n_covariates - 2
  df[!is.na(n_covariates) & n_covariates < 0] <- NA_real_   # see .q_or_na()
  linreg_b_se <- .ci_width(linreg_b_ci_lo, linreg_b_ci_up) / (2 * qt(.975, df))

  es <- es_from_linreg_b_se(
    linreg_b = linreg_b, linreg_b_se = linreg_b_se,
    n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_b = reverse_linreg_b
  )

  es$info_used <- "linreg_b_ci"

  return(es)
}


#' Convert an unstandardized regression coefficient and its p-value into several effect size measures
#'
#' @param linreg_b unstandardized regression coefficient from a linear regression model
#' @param linreg_b_pval two-sided p-value of the regression coefficient
#' @param n_sample the total number of participants
#' @param n_covariates the number of covariates in the model (excluding the predictor of interest).
#' @param sd_iv standard deviation of the independent variable (optional; used only by
#'   `cor_to_smd = "mathur"`).
#' @param unit_increase_iv size of the increase in the independent variable that the
#'   Cohen's d describes, in the unit set by `unit_type` (optional; used only by
#'   `cor_to_smd = "mathur"`; see [es_from_pearson_r()]).
#' @param unit_type unit of `unit_increase_iv`: `"raw_scale"` (default; raw units of the
#'   independent variable, also accepted as `"value"` or `"raw_data"`) or `"sd"`
#'   (standard deviations of the independent variable). Used only by
#'   `cor_to_smd = "mathur"`; any other value is an error.
#' @param n_exp number of participants in the experimental/exposed group (optional)
#' @param n_nexp number of participants in the non-experimental/non-exposed group (optional)
#' @param cor_to_smd formula used to convert the correlation into a standardized mean
#'   difference: `"viechtbauer"` (default), `"cooper"` or `"mathur"`. See
#'   [es_from_pearson_r()].
#' @param reverse_linreg_b_pval a logical value indicating whether the direction of the generated effect sizes should be flipped.
#'
#' @details
#' This function recovers the t-statistic from the two-sided p-value, as the upper-tail
#' quantile:
#' \deqn{t = qt(pval/2, df, lower.tail = FALSE) \times sign(b)}
#' where \eqn{df = n\_sample - n\_covariates - 2}.
#'
#' The sign of the regression coefficient gives the direction, which the two-tailed
#' p-value does not carry.
#' Then, calculations of the \code{\link{es_from_linreg_t}} function are applied.
#' For binary predictors without covariates, use \code{\link{es_from_beta_unstd}} instead.
#'
#' @return
#' A data frame with one row per input value. Each effect size measure listed below
#' comes as four columns: the estimate, its standard error (`_se`) and the bounds of its
#' 95% confidence interval (`_ci_lo`, `_ci_up`). Ratio measures are on the log scale
#' (for example `logor`, `logrr`). The column `info_used` names the input that was used.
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
                                  reverse_linreg_b_pval) {
  # a group of 0 or fewer participants is missing (Q-P2-1, audit of 2026-11-06)
  if (!missing(n_exp)) n_exp <- .size_or_na(n_exp)
  if (!missing(n_nexp)) n_nexp <- .size_or_na(n_nexp)
  if (!missing(n_sample)) n_sample <- .size_or_na(n_sample)
  # A scalar argument beside vector siblings is recycled before anything is sized
  # from it (audit 2026-10-07: rows 2..n used to take row 1's SE and CI).
  .recycle_present_args(c("linreg_b", "linreg_b_pval", "n_sample", "n_covariates", "sd_iv", "unit_increase_iv",
                        "n_exp", "n_nexp", "reverse_linreg_b_pval"),
                        environment(), "es_from_linreg_b_pval")

  if (missing(reverse_linreg_b_pval)) reverse_linreg_b_pval <- rep(FALSE, length(linreg_b))
  reverse_linreg_b_pval[is.na(reverse_linreg_b_pval)] <- FALSE
  if (length(reverse_linreg_b_pval) == 1) reverse_linreg_b_pval <- rep(reverse_linreg_b_pval, length(linreg_b))
  if (length(reverse_linreg_b_pval) != length(linreg_b)) stop("The length of the 'reverse_linreg_b_pval' argument is incorrectly specified.")

  if (missing(n_exp)) n_exp <- rep(NA, length(linreg_b))
  if (missing(n_nexp)) n_nexp <- rep(NA, length(linreg_b))
  if (missing(n_sample)) n_sample <- rep(NA, length(linreg_b))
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
  linreg_t <- qt(linreg_b_pval / 2, df, lower.tail = FALSE) * sign(linreg_b)

  es <- es_from_linreg_t(
    linreg_t = linreg_t, n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_t = reverse_linreg_b_pval
  )

  es$info_used <- "linreg_b_pval"

  return(es)
}
