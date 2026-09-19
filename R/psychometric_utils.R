#' Compute change-score reliability
#'
#' @param reliability single-occasion reliability coefficient (e.g., Cronbach's alpha or ICC)
#' @param r_pre_post pre-post correlation of observed scores
#'
#' @details
#' Computes the reliability of a change (difference) score from a single-occasion
#' reliability coefficient and the pre-post correlation of observed scores,
#' assuming equal variances AND equal reliabilities at pre and post
#' (Lord, 1963; Cronbach & Furby, 1970):
#'
#' \deqn{rel_{change} = \frac{rel - r_{12}}{1 - r_{12}}}
#'
#' This is the equal-variance/equal-reliability special case of the general
#' Lord (1963) formula; when the pre and post variances (or reliabilities)
#' differ materially, the general formula should be used instead.
#'
#' This is useful for disattenuating change-score correlations, where the
#' reliability of the change score is needed rather than the single-occasion reliability.
#'
#' A negative result (which occurs when \code{r_pre_post} exceeds
#' \code{reliability}) is population-impossible under classical test theory
#' and signals inconsistent inputs; it is returned as computed but triggers a
#' warning, since a negative value fed to \code{\link{es_disattenuate}} as a
#' reliability would produce \code{NaN} (square root of a negative number).
#'
#' @export reliability_change_score
#'
#' @references
#' Lord, F. M. (1963). Elementary models for measuring change.
#' In C. W. Harris (Ed.), Problems in measuring change. University of Wisconsin Press.
#'
#' Cronbach, L. J., & Furby, L. (1970). How we should measure "change" - or should we?
#' Psychological Bulletin, 74(1), 68-80.
#'
#' @md
#'
#' @return
#' A data.frame containing the change-score reliability (\code{rel_change}).
#'
#' @examples
#' reliability_change_score(reliability = 0.85, r_pre_post = 0.60)
reliability_change_score <- function(reliability, r_pre_post) {

  if (any(!is.na(r_pre_post) & r_pre_post >= 1, na.rm = TRUE)) {
    warning("r_pre_post >= 1 will produce Inf/NaN (division by zero in Lord formula)")
  }
  if (any(!is.na(reliability) & (reliability < 0 | reliability > 1), na.rm = TRUE)) {
    warning("reliability outside [0, 1] detected; results may be invalid")
  }
  if (any(!is.na(r_pre_post) & (r_pre_post < -1 | r_pre_post > 1), na.rm = TRUE)) {
    warning("r_pre_post outside [-1, 1] detected; results may be invalid")
  }

  rel_change <- (reliability - r_pre_post) / (1 - r_pre_post)

  # r_pre_post > reliability is population-impossible under classical test
  # theory (it would require a true-score correlation > 1); the negative
  # output is preserved but flagged, since it will produce NaN downstream if
  # used as a reliability in es_disattenuate().
  if (any(!is.na(rel_change) & rel_change < 0, na.rm = TRUE)) {
    warning("Negative change-score reliability produced (r_pre_post > reliability): inputs are inconsistent under classical test theory, and a negative value used as a reliability in es_disattenuate() will produce NaN")
  }

  result <- data.frame(
    rel_change = rel_change
  )

  return(result)
}


# Recycle one argument up to the common length `len`.
#
# A length-1 value -- or any clean divisor, recycled exactly as R itself would --
# is expanded; anything else is an error rather than a silent partial fill. The
# point is to do this BEFORE any vectorised ifelse(): ifelse() returns an object
# the length of its *test*, so a short argument used as a test silently collapses
# the result and row 1's value is then broadcast over the whole column.
.recycle_arg <- function(v, len, nm) {
  if (length(v) == len) return(v)
  if (length(v) >= 1L && len %% length(v) == 0L) return(rep_len(v, len))
  stop(paste0("The length of the '", nm, "' argument is incorrectly specified."))
}


#' Compute Standard Error of Measurement (SEM) from reliability and SD
#'
#' @param sd standard deviation of the PROM/test scores
#' @param icc reliability coefficient of the scores. Named for the test-retest
#'   ICC, but \eqn{SEM = SD \sqrt{1 - \rho}} holds for any reliability
#'   \eqn{\rho} (Cronbach's alpha, McDonald's omega); \code{reliability} is an
#'   alias of this argument.
#' @param reliability alias of \code{icc}, for callers whose coefficient is an
#'   alpha or an omega rather than an ICC. Supply one of the two, not both.
#' @param reliability_se alias of \code{icc_se}.
#' @param icc_se_scale the scale \code{icc_se} is on: \code{"raw"} (default, the
#'   coefficient scale) or \code{"bonett"}, the \eqn{\ln(1 - \rho)} scale that
#'   \code{\link{es_from_icc}}, \code{\link{es_from_cronbach_alpha}} and
#'   \code{\link{es_from_omega}} return under their default \code{*_to_es =
#'   "bonett"}. Under \code{"bonett"} the SE is converted here
#'   (\code{raw_se = bonett_se * (1 - rho)}), so those routes' \code{*_se}
#'   columns can be passed straight through.
#' @param n_sample sample size (used for the SEM sampling-variance estimation).
#'   Required in both variance regimes: it feeds \eqn{Var(SD)} in the
#'   external-\code{icc_se} delta method and the degrees of freedom of the
#'   same-sample chi-square variance, so when it is omitted the SEM standard
#'   error and CI are \code{NA}.
#' @param icc_se standard error of the ICC (optional), on the raw ICC scale.
#'   Note that \code{\link{es_from_icc}} under its default
#'   \code{icc_to_es = "bonett"} returns a column named \code{icc_se} on the
#'   \eqn{\ln(1 - ICC)} scale: that value must be converted first
#'   (\code{raw_se = bonett_se * (1 - icc)}) before being passed here (or use
#'   \code{icc_to_es = "raw"}, which returns the raw-scale SE directly).
#'   When supplied, the ICC is treated as an independent external estimate;
#'   when omitted, the ICC and SD are assumed to come from the same sample
#'   (see Details). A scale mix-up is warned about when the supplied value
#'   exceeds \eqn{1 - \rho}, or, when \code{n_sample} is known, when it exceeds
#'   \eqn{3 (1 - \rho) / \sqrt{n - 2}}: a raw-scale SE from a sample of that
#'   size cannot be larger (for alpha and for a k-measurement ICC alike,
#'   \eqn{se_{raw} \le 2 (1 - \rho) / \sqrt{n - 2}}), whereas the Bonett SE
#'   shrinks like \eqn{1/\sqrt{n}} and so, for a large sample, sits BELOW
#'   \eqn{1 - \rho} -- the only gate this function used to have, which went
#'   blind exactly on the large normative samples where the mix-up costs most
#'   (at \eqn{\rho = 0.94}, n = 1500 the Bonett SE is 0.050 against a gate of
#'   0.056, and the SEM standard error came out 17.8 times too large with no
#'   warning). The n-aware gate can misfire when the reliability comes from a
#'   sample much smaller than the one behind \code{sd} (the raw SE then scales
#'   with the smaller n); it is a warning only and the value is used as given.
#' @param n_measurements the k behind the reliability coefficient; must be >= 2;
#'   only used when \code{icc_se} is not supplied. For a test-retest or
#'   inter-rater ICC it is the number of occasions or raters, and the default 2
#'   is right. \strong{For Cronbach's alpha (or omega) it is the number of
#'   items, \code{n_items}, not 2}: \eqn{SD^2 (1 - \alpha) = k \times MSE} from the
#'   persons-by-items ANOVA (Hoyt), so the residual behind the same-sample
#'   chi-square variance carries \eqn{(n - 1)(k - 1)} degrees of freedom with
#'   \eqn{k} the item count. Left at the default on a 47-item scale, the SEM
#'   standard error is \eqn{\sqrt{46} = 6.8} times too large and the exact
#'   chi-square interval correspondingly too wide, which goes straight into the
#'   weights of a pooled SDC/MDC. The SEM itself does not depend on k.
#'
#' @details
#' Computes the standard error of measurement (SEM) from a reliability
#' coefficient and the standard deviation of scores:
#'
#' \deqn{SEM = SD \times \sqrt{1 - ICC}}
#'
#' The sampling variance of SEM is computed in one of two ways:
#'
#' 1. **When \code{icc_se} is supplied**, the ICC is treated as an external
#' estimate, independent of the within-sample SD, and the bivariate delta method
#' (with zero covariance) is used:
#' \deqn{Var(SEM) = \frac{SD^2}{4(1 - ICC)} \times Var(ICC) + (1 - ICC) \times Var(SD)}
#' with \eqn{Var(ICC) = icc\_se^2} and \eqn{Var(SD) \approx SD^2 / (2(n-1))}.
#'
#' 2. **When \code{icc_se} is not supplied**, the ICC and SD are assumed to come
#' from the same reliability sample, where they are strongly positively
#' correlated. Because \eqn{SEM = SD\sqrt{1 - ICC}} equals the within-subject
#' residual root-mean-square \eqn{\sqrt{MSE}}, and \eqn{MSE / \sigma_e^2} follows
#' a scaled chi-square with \eqn{(n-1)(k-1)} degrees of freedom, the leading-order
#' (first-order in \eqn{MSE}) sampling variance implied by that chi-square is
#' \deqn{Var(SEM) = \frac{SEM^2}{2(n-1)(k-1)}}
#' where \eqn{k} is the number of measurement occasions/raters
#' (\code{n_measurements}, default 2 for test-retest). Treating the same-sample SD
#' and ICC as independent (the delta method of case 1) would overestimate this
#' variance by roughly 2-6x, so the same-sample form is used instead.
#'
#' That expression is a leading-order form, not an exact one: the exact variance
#' of \eqn{\sqrt{MSE}} is \eqn{\sigma_e^2 (1 - c_1^2)} with
#' \eqn{c_1 = \sqrt{2/df}\,\Gamma((df+1)/2)/\Gamma(df/2)}, which the formula above
#' overstates by 7.4% (3.6% on the SE scale) at \eqn{df = 4} and by under 1.1%
#' from \eqn{df = 24}. In practice the two errors run in opposite directions,
#' because the reported SE substitutes the estimate \eqn{\widehat{SEM}} (whose
#' expectation is \eqn{c_1 \sigma_e < \sigma_e}) for \eqn{\sigma_e}: the reported
#' SE divided by the true sampling SD of the SEM is 0.974 at \eqn{df = 4}, 0.987
#' at \eqn{df = 9} and 0.995 at \eqn{df = 24}, i.e. mildly \emph{anti}-conservative,
#' by at most about 2.6%. The interval below is not affected -- it inverts the
#' chi-square directly rather than going through a variance.
#'
#' The 95% CI is likewise regime-specific. In the same-sample regime (case 2)
#' the degrees of freedom \eqn{df = (n - 1)(k - 1)} are known, so the exact
#' chi-square interval
#' \deqn{[SEM \sqrt{df / \chi^2_{0.975, df}},\; SEM \sqrt{df / \chi^2_{0.025, df}}]}
#' is returned; the symmetric Wald interval undercovers at small df (89.7%
#' instead of 95% at n = 10, k = 2). When \code{icc_se} is supplied (case 1)
#' the df behind the external estimate is unknown, so the Wald interval
#' \eqn{SEM \pm 1.96 \times SE}, truncated at 0, is kept.
#'
#' **ICC type.** The case-2 variance and chi-square interval are calibrated for a
#' *consistency* ICC(3,1), where \eqn{SD^2 (1 - ICC) = MSE} exactly and the
#' residual carries all \eqn{(n-1)(k-1)} degrees of freedom. They are
#' **anti-conservative for an absolute-agreement ICC(2,1)** -- the estimand
#' \code{\link{es_from_icc}} returns by default -- because there
#' \eqn{SD^2 (1 - ICC)} also absorbs the systematic rater/occasion variance,
#' whose sampling variability is dominated by a mean square carrying only
#' \eqn{k - 1} degrees of freedom, not \eqn{(n-1)(k-1)}. Measured (two-way
#' random-effects simulation, systematic occasion effect worth 5% of the total
#' variance): the reported SE is 0.61 times the empirical sampling SD at
#' \eqn{n = 30} and 0.37 times it at \eqn{n = 100}, with nominal-95% coverage of
#' 0.80 and 0.51. As with the V31 note \code{\link{es_from_icc}} carries, the
#' failure gets *worse* as n grows, because the reported SE shrinks like
#' \eqn{1/\sqrt{n}} while the true sampling SD does not. The closed form is still
#' computed on that path -- summary data hold no rater-variance component with
#' which to widen it -- so when the ICC is an absolute-agreement one and a
#' systematic occasion or rater effect is plausible, read the SE and CI as a
#' lower bound on the uncertainty. A consistency ICC(3,1) is unaffected
#' (measured coverage 0.949 at \eqn{n = 30}, 0.957 at \eqn{n = 100}).
#'
#' **Which regime a reliability generalisation is in.** When alpha (or omega) and
#' the SD are read from the same table of the same study -- the usual case, and the
#' design requirement of a COSMIN-style RG -- the coefficient is not an external
#' estimate and \code{icc_se} must \emph{not} be passed, even though the
#' \code{es_from_cronbach_alpha()} / \code{es_from_omega()} output makes it easy to.
#' Passing it switches to the delta-method regime, which treats SD and reliability
#' as independent and overstates the SEM standard error by 2-6x (measured +42\% on
#' a real 47-item row). Use \code{n_measurements = n_items} instead (see the
#' argument).
#'
#' Degenerate inputs: \code{n_measurements} = 1 makes the same-sample df zero,
#' so the SE and CI are returned as \code{NA} with a warning; an ICC > 1 is
#' impossible and yields \code{NA} for the SEM, its SE and CI (with a warning).
#'
#' @export compute_sem
#'
#' @references
#' Weir, J. P. (2005). Quantifying test-retest reliability using the intraclass correlation
#' coefficient and the SEM. Journal of Strength and Conditioning Research, 19(1), 231-240.
#'
#' @md
#'
#' @return
#' A data.frame with the SEM, its standard error and 95% CI.
#'
#' @examples
#' compute_sem(sd = 10, icc = 0.85, n_sample = 100)
compute_sem <- function(sd, icc, n_sample, icc_se, n_measurements = 2,
                        reliability, reliability_se, icc_se_scale = "raw") {

  # `reliability` / `reliability_se` are aliases: SEM = SD sqrt(1 - rho) does not
  # care whether rho is an ICC, an alpha or an omega, and the COLIVE reliability
  # generalisation feeds alphas here. One of the two names, never both.
  if (!missing(reliability)) {
    if (!missing(icc)) stop("supply either `icc` or its alias `reliability`, not both", call. = FALSE)
    icc <- reliability
  }
  if (missing(icc)) stop("`icc` (or its alias `reliability`) is required", call. = FALSE)
  if (!missing(reliability_se)) {
    if (!missing(icc_se)) stop("supply either `icc_se` or its alias `reliability_se`, not both", call. = FALSE)
    icc_se <- reliability_se
  }
  if (missing(icc_se)) icc_se <- NA_real_
  if (missing(n_sample)) n_sample <- NA_real_
  if (!identical(icc_se_scale, "raw") && !identical(icc_se_scale, "bonett")) {
    stop("`icc_se_scale` must be \"raw\" or \"bonett\"", call. = FALSE)
  }

  # Every argument is recycled to the common length BEFORE any of the vectorised
  # arithmetic below. A reliability review naturally passes one number beside a
  # vector: one externally reported `icc_se` from a validation study, one
  # `n_sample`, one `sd`. Without the recycling, that short argument reaches the
  # nested ifelse() chains as the *test*, which makes their result the length of
  # the test rather than the length of the data; data.frame() then broadcasts
  # ROW 1's variance and interval over every row, and a reported 95% CI need not
  # contain its own point estimate. Same defect, and the same idiom, as the
  # recycling already carried by es_from_cronbach_alpha() and es_from_icc().
  len <- max(length(sd), length(icc), length(n_sample),
             length(icc_se), length(n_measurements))
  sd <- .recycle_arg(sd, len, "sd")
  icc <- .recycle_arg(icc, len, "icc")
  n_sample <- .recycle_arg(n_sample, len, "n_sample")
  icc_se <- .recycle_arg(icc_se, len, "icc_se")
  n_measurements <- .recycle_arg(n_measurements, len, "n_measurements")
  n_measurements[is.na(n_measurements)] <- 2

  if (any(!is.na(sd) & sd < 0, na.rm = TRUE)) {
    warning("Negative SD detected; SEM will be invalid")
  }
  if (any(!is.na(icc) & (icc < 0 | icc > 1), na.rm = TRUE)) {
    warning("ICC outside [0, 1] detected; SEM is invalid (set to NA when ICC > 1)")
  }
  # A Bonett-scale SE (of ln(1 - rho)) declared as such is converted here, which
  # is the definitive answer to the scale mix-up the heuristic below can only
  # guess at: the *_to_es = "bonett" routes' *_se columns can be passed straight in.
  if (identical(icc_se_scale, "bonett")) icc_se <- icc_se * (1 - icc)

  # icc_se must be the RAW-scale SE of the reliability. Two gates, warn only, the
  # value is used exactly as supplied:
  #   (a) icc_se > 1 - rho: a raw SE cannot exceed the coefficient's distance to
  #       its ceiling. This was the only gate, and it is BLIND at large n: the
  #       Bonett SE shrinks like 1/sqrt(n) while 1 - rho does not, so for rho = 0.944
  #       it drops below the gate at n ~ 1200 and a 17.8x inflated SEM SE went
  #       through silently (Grothus-, Carlander-, Ebesutani-sized samples).
  #   (b) when n is known, icc_se > 3 (1 - rho) / sqrt(n - 2). The raw closed forms
  #       are bounded: alpha, (1 - a) sqrt(2k/((k-1)(n-2))) <= 2 (1 - a)/sqrt(n - 2)
  #       for k >= 2; ICC at k = 2, (1 - rho)(1 + rho)/sqrt(n - 1) <= the same. So
  #       3x that ceiling is not a raw SE from this sample, while the Bonett SE
  #       sqrt(2k/((k-1)(n-2))) >= sqrt(2)/sqrt(n - 2) trips it whenever
  #       rho > 0.53. Misfires only when the reliability comes from a sample much
  #       smaller than sd's (raw SE scales with the smaller n) -- said in the message.
  gate <- ifelse(!is.na(n_sample) & n_sample > 3,
                 pmin(1 - icc, 3 * (1 - icc) / sqrt(n_sample - 2)),
                 1 - icc)
  scale_suspect <- !is.na(icc_se) & !is.na(icc) & icc < 1 & icc_se > gate
  if (any(scale_suspect, na.rm = TRUE)) {
    warning("icc_se looks like a transformed-scale (Bonett, ln(1 - rho)) standard error: it exceeds 1 - rho, or 3 (1 - rho)/sqrt(n_sample - 2), the ceiling of a raw-scale SE from a sample of that size. compute_sem() needs the RAW-scale standard error. If it comes from es_from_icc() / es_from_cronbach_alpha() / es_from_omega() under the default *_to_es = 'bonett', pass icc_se_scale = 'bonett' (or convert it: raw_se = bonett_se * (1 - rho)). If the reliability was estimated on a much smaller sample than sd, a larger raw SE is legitimate and this warning can be ignored. The value is used as supplied.")
  }

  # ICC > 1 is impossible: sqrt(1 - icc) would be NaN, and no variance is
  # defensible - return NA (not NaN paired with a zero SE).
  sem <- sd * sqrt(pmax(1 - icc, 0))
  sem[!is.na(icc) & icc > 1] <- NA_real_
  k <- n_measurements

  # Same-sample df = (n - 1)(k - 1); k = 1 (or n = 1) makes it zero, so the
  # chi-square variance/CI below would divide by zero - invalidate the df and
  # warn where the same-sample regime actually needs it.
  df_sem <- (n_sample - 1) * (k - 1)
  df_sem[!is.na(df_sem) & df_sem < 1] <- NA_real_
  if (any(is.na(icc_se) & !is.na(k) & k < 2, na.rm = TRUE)) {
    warning("n_measurements must be >= 2 to estimate the same-sample SEM sampling variance; SE and CI set to NA for the affected row(s)")
  }

  # Sampling variance of SEM, in two regimes:
  #
  # (A) icc_se supplied. The ICC is an external estimate, independent of the
  #     within-sample SD, so the bivariate delta method with Cov(SD, ICC) = 0
  #     applies:
  #       Var(SEM) = (SD^2 / (4(1 - ICC))) * Var(ICC) + (1 - ICC) * Var(SD)
  #     with Var(ICC) = icc_se^2 and Var(SD) = SD^2 / (2(n - 1)).
  #
  # (B) icc_se not supplied. ICC and SD come from the same reliability sample and
  #     are strongly positively correlated, so treating them as independent, as in
  #     case A, overestimates Var(SEM) by roughly 2-6x. Since
  #     SEM = SD * sqrt(1 - ICC) = sqrt(MSE), the within-subject residual RMS, and
  #     MSE / sigma_e^2 follows a scaled chi-square with df = (n - 1)(k - 1), the
  #     leading-order sampling variance implied by that chi-square is
  #       Var(SEM) = SEM^2 / (2 (n - 1)(k - 1)),   k = n_measurements (default 2).
  #     Leading-order, not exact: the exact variance of sqrt(MSE) is
  #     sigma_e^2 (1 - c1^2), c1 = sqrt(2/df) * Gamma((df+1)/2)/Gamma(df/2). The
  #     plug-in of SEM_hat (biased low by c1) more than offsets the 7.4% variance
  #     overstatement, so the reported SE runs 0.974 of the true sampling SD at
  #     df = 4 and 0.995 at df = 24 - mildly anti-conservative, within ~2.6%.
  #     Two-way calibration: this is exact at leading order for a CONSISTENCY
  #     ICC(3,1) only. Under an absolute-agreement ICC(2,1) - es_from_icc()'s
  #     default - SD^2 (1 - ICC) also carries the systematic rater/occasion
  #     variance, whose sampling variability rides on a mean square with k - 1 df,
  #     so the SE is far too small and, like the V31 note, worsens with n
  #     (coverage 0.80 at n = 30, 0.51 at n = 100 for a 5%-of-total occasion
  #     effect). Documented in @details rather than fixed: nothing in summary
  #     data identifies the rater-variance component.
  var_sd <- sd^2 / (2 * (n_sample - 1))
  var_sem_delta <- (sd^2 / (4 * (1 - icc))) * icc_se^2 + (1 - icc) * var_sd
  var_sem_exact <- sem^2 / (2 * df_sem)

  # icc > 1: no defensible variance (NA, not the old maximally-confident 0);
  # icc == 1 exactly: the coherent degenerate case sem = 0, se = 0.
  var_sem <- ifelse(!is.na(icc) & icc > 1, NA_real_,
                    ifelse(!is.na(icc) & icc == 1, 0,
                           ifelse(!is.na(icc_se), var_sem_delta, var_sem_exact)))
  sem_se <- sqrt(var_sem)

  # CI, regime-specific:
  # - same-sample (icc_se missing): df is known, use the exact chi-square
  #   interval for sigma_e (the Wald interval undercovers at small df,
  #   89.7% at n = 10, k = 2);
  # - external icc_se: df unknown, keep the truncated Wald interval.
  same_sample <- is.na(icc_se)
  sem_ci_lo <- ifelse(same_sample,
                      sem * sqrt(df_sem / stats::qchisq(0.975, df_sem)),
                      pmax(0, sem - qnorm(0.975) * sem_se))
  sem_ci_up <- ifelse(same_sample,
                      sem * sqrt(df_sem / stats::qchisq(0.025, df_sem)),
                      sem + qnorm(0.975) * sem_se)

  result <- data.frame(
    sem = sem,
    sem_se = sem_se,
    sem_ci_lo = sem_ci_lo,
    sem_ci_up = sem_ci_up
  )

  return(result)
}


#' Compute Smallest Detectable Change (SDC) from SEM
#'
#' @param sem standard error of measurement
#' @param sem_se standard error of the SEM (optional; for propagating uncertainty)
#' @param sem_ci_lo lower bound of the SEM confidence interval (optional), as
#'   returned by \code{\link{compute_sem}}. When supplied it is rescaled rather
#'   than discarded (see Details).
#' @param sem_ci_up upper bound of the SEM confidence interval (optional), as
#'   returned by \code{\link{compute_sem}}.
#' @param level the confidence level of the SDC itself, default \code{0.95}
#'   (SDC95 / MDC95, \eqn{z = 1.96}). \code{0.90} gives the MDC90
#'   (\eqn{z = 1.645}); the MDC67 of de Vet et al. (2011), \eqn{\sqrt{2} \times
#'   SEM} with \eqn{z = 1}, is \code{level = 2 * pnorm(1) - 1} (0.6827). This
#'   level scales the SDC, its standard error and its rescaled interval; the
#'   interval on the SDC estimate itself stays at 95%.
#'
#' @details
#' Computes the smallest detectable change (SDC) from the standard error
#' of measurement:
#'
#' \deqn{SDC = z_{level} \times \sqrt{2} \times SEM}
#'
#' with \eqn{z_{0.95} = 1.96}. The SDC represents the smallest change in scores
#' that can be detected beyond measurement error with the given confidence. If
#' \code{sem_se} is provided, the uncertainty in SDC is propagated:
#'
#' \deqn{SDC\_se = z_{level} \times \sqrt{2} \times SEM\_se}
#'
#' The interval is handled the same way, and that matters. Since
#' \eqn{SDC = c \times SEM} with \eqn{c = 1.96\sqrt{2}} a known constant, the SDC
#' interval is simply \eqn{c} times the SEM interval -- a monotone rescaling,
#' which carries over whatever coverage the SEM interval had. So when
#' \code{sem_ci_lo} / \code{sem_ci_up} are supplied (pass through the whole
#' \code{\link{compute_sem}} result, as in the example) the bounds returned are
#' \eqn{c \times sem\_ci\_lo} and \eqn{c \times sem\_ci\_up}. Rebuilding a
#' symmetric Wald interval \eqn{SDC \pm 1.96 \times SDC\_se} from the standard
#' error instead would reinstate, one step downstream, exactly the undercoverage
#' \code{\link{compute_sem}} abandons the Wald form to avoid: in the same-sample
#' regime it returns an exact chi-square interval, and the Wald rebuild of it
#' covers 0.918 against a nominal 0.95 at n = 10, k = 2 (against 0.961 for the
#' rescaled interval), with bounds roughly 20% low at both ends.
#'
#' The Wald form is kept as the fallback for callers that have no SEM interval to
#' rescale -- an SDC computed from a literature SEM, say -- so the bounds are
#' \eqn{SDC \pm 1.96 \times SDC\_se}, truncated at 0, whenever the corresponding
#' SEM bound is missing.
#'
#' @export compute_sdc
#'
#' @references
#' de Vet, H. C. W., Terwee, C. B., Mokkink, L. B., & Knol, D. L. (2011).
#' Measurement in Medicine: A Practical Guide. Cambridge University Press.
#'
#' @md
#'
#' @return
#' A data.frame with the SDC, its standard error and 95% CI.
#'
#' @examples
#' sem_res <- compute_sem(sd = 10, icc = 0.85, n_sample = 100)
#' compute_sdc(sem = sem_res$sem, sem_se = sem_res$sem_se,
#'             sem_ci_lo = sem_res$sem_ci_lo, sem_ci_up = sem_res$sem_ci_up)
compute_sdc <- function(sem, sem_se, sem_ci_lo, sem_ci_up, level = 0.95) {

  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1)", call. = FALSE)
  }
  if (missing(sem_se)) sem_se <- NA_real_
  if (missing(sem_ci_lo)) sem_ci_lo <- NA_real_
  if (missing(sem_ci_up)) sem_ci_up <- NA_real_

  # Recycled up front for the same reason as in compute_sem(): the ifelse()
  # below takes the SEM bound as its test, so a short bound would collapse the
  # interval to row 1's.
  len <- max(length(sem), length(sem_se), length(sem_ci_lo), length(sem_ci_up))
  sem <- .recycle_arg(sem, len, "sem")
  sem_se <- .recycle_arg(sem_se, len, "sem_se")
  sem_ci_lo <- .recycle_arg(sem_ci_lo, len, "sem_ci_lo")
  sem_ci_up <- .recycle_arg(sem_ci_up, len, "sem_ci_up")

  # z of the SDC's own level (1.96 at the default; 1.645 for the MDC90, 1 for
  # the MDC67). The Wald fallback below is the 95% interval on the SDC ESTIMATE,
  # a different quantity, and keeps qnorm(0.975).
  multiplier <- qnorm(1 - (1 - level) / 2) * sqrt(2)

  sdc <- multiplier * sem
  sdc_se <- multiplier * sem_se

  # SDC is a known constant times SEM, so its interval is that same constant
  # times the SEM interval - a monotone rescaling that preserves the coverage of
  # whatever interval compute_sem() built (exact chi-square in the same-sample
  # regime). Rebuilding sdc +/- 1.96 * sdc_se instead would put the Wald
  # undercoverage compute_sem() removed straight back one function downstream
  # (0.918 vs 0.95 at n = 10, k = 2). The Wald form stays as the fallback for
  # callers with no SEM interval to rescale.
  sdc_ci_lo <- ifelse(!is.na(sem_ci_lo), multiplier * sem_ci_lo,
                      pmax(0, sdc - qnorm(0.975) * sdc_se))
  sdc_ci_up <- ifelse(!is.na(sem_ci_up), multiplier * sem_ci_up,
                      sdc + qnorm(0.975) * sdc_se)

  result <- data.frame(
    sdc = sdc,
    sdc_se = sdc_se,
    sdc_ci_lo = sdc_ci_lo,
    sdc_ci_up = sdc_ci_up
  )

  return(result)
}

# Map one analysis-scale value back to the coefficient (alpha / ICC) scale.
#
# Shared by reliability_backtransform() and the Tier-2 magnitude flags, which must
# compare against a threshold expressed in coefficient units. Making that comparison
# on the analysis scale is what leaves C7 and C8 dead under the Bonett default, and
# what makes C7 misfire: on that scale a strongly negative alpha maps to
# ln(1 - alpha) in (0.99, 1], which satisfies an `es > 0 && es <= 1` guard and gets
# reported as "Near-perfect alpha: 0.99".
.to_reliability_scale <- function(es, scale) {
  if (identical(scale, "bonett")) return(1 - exp(es))
  if (identical(scale, "hakstian_whalen")) return(1 - (1 - es)^3)
  es
}

#' Back-transform a pooled reliability estimate to the coefficient scale
#'
#' @param x a numeric vector of estimates on the analysis scale, OR an
#'   \code{rma}/\code{rma.mv} object returned by \code{metafor}, OR the output of
#'   \code{metafor::predict.rma()}.
#' @param ci_lo lower confidence bound(s) on the analysis scale. Ignored when
#'   \code{x} is an \code{rma} or \code{predict.rma} object.
#' @param ci_up upper confidence bound(s) on the analysis scale. Ignored when
#'   \code{x} is an \code{rma} or \code{predict.rma} object.
#' @param method the transformation that produced \code{x}, i.e. the value passed
#'   as \code{alpha_to_es} / \code{icc_to_es} in \code{\link{convert_df}}. Must be
#'   one of \code{"bonett"} (default), \code{"raw"} or \code{"hakstian_whalen"}.
#'   Only the Bonett scale swaps the confidence bounds; the Hakstian-Whalen scale is
#'   stored in metafor's increasing orientation and does not.
#'
#' @details
#' Under the default \code{"bonett"} scale, \code{\link{convert_df}} returns
#' \eqn{T = \ln(1 - \rho)}, so the coefficient is recovered with
#'
#' \deqn{\rho = 1 - \exp(T)}
#'
#' \strong{This map is monotone decreasing, so the confidence bounds swap}: the
#' upper bound on the \eqn{T} scale is the \emph{lower} bound on the reliability
#' scale. Getting that swap wrong is the single most-botched step in published
#' reliability-generalization work, and it is silent -- the interval still looks
#' like an interval. This helper performs the swap for you.
#'
#' It also exists to keep users away from \code{metafor::transf.iabt}, which is
#' \strong{not} a valid back-transformation for \code{metaConvert} output.
#' \code{transf.iabt} implements \eqn{1 - \exp(-x)} and then \emph{clamps
#' negative inputs to zero}, because \code{metafor}'s \code{measure = "ABT"}
#' stores \eqn{-\ln(1 - \rho)} where \code{metaConvert} follows Bonett (2002) and
#' stores \eqn{+\ln(1 - \rho)}. The standard errors are identical, but every sign
#' is opposite, so \code{metaConvert}'s values are always negative and
#' \code{transf.iabt} maps the whole pool to exactly 0 with no error, no warning
#' and no \code{NA}.
#'
#' A negative back-transformed reliability is returned as computed rather than
#' clamped: a negative Cronbach's alpha is unusual but mathematically possible
#' (negative average inter-item covariance), and silently flooring it at zero
#' would hide the very extraction problem worth seeing.
#'
#' Under \code{method = "raw"} the analysis scale already is the coefficient
#' scale, so values pass through unchanged and the bounds are not swapped. Both
#' methods are accepted so that the same reporting code works whichever
#' \code{alpha_to_es} / \code{icc_to_es} was used.
#'
#' @export reliability_backtransform
#'
#' @references
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating
#' coefficient alpha. Journal of Educational and Behavioral Statistics, 27(4),
#' 335-340.
#'
#' @md
#'
#' @return
#' A data.frame with the back-transformed reliability and its interval
#' (\code{reliability}, \code{reliability_ci_lo}, \code{reliability_ci_up}).
#' When \code{x} is an \code{rma} object or \code{predict.rma} output that
#' carries a prediction interval, \code{reliability_pi_lo} and
#' \code{reliability_pi_up} are added.
#'
#' @examples
#' # A per-study summary() column on the Bonett scale
#' reliability_backtransform(c(-2.12, -1.90, -1.61))
#'
#' # A pooled metafor model: CI and prediction interval, bounds swapped for you
#' \donttest{
#' es <- es_from_cronbach_alpha(
#'   cronbach_alpha = c(0.78, 0.85, 0.91, 0.88),
#'   n_sample = 200, n_items = 10
#' )
#' m <- metafor::rma(yi = es$alpha, sei = es$alpha_se, method = "REML")
#' reliability_backtransform(m)
#' }
reliability_backtransform <- function(x, ci_lo, ci_up, method = "bonett") {

  if (!method %in% c("bonett", "raw", "hakstian_whalen")) {
    stop(paste0("'", method, "' not in tolerated values for the 'method' argument. ",
                "Possible inputs are: 'bonett', 'raw', 'hakstian_whalen'"))
  }

  pi_lo <- NULL
  pi_up <- NULL

  # metafor objects carry their own bounds; taking them from the object rather
  # than from the user is the point of accepting them here, since hand-copying
  # ci.lb/ci.ub (or pi.lb/pi.ub) into the wrong slot is exactly the error this
  # function exists to prevent.
  if (inherits(x, "rma")) {
    fit <- x
    # A moderator model has no single pooled reliability: its coefficients are
    # contrasts on the transformed scale, and 1 - exp() of a contrast is not a
    # reliability of anything. Refuse explicitly and name the route that works,
    # rather than returning the reference level (fixed-effect fits, which carry
    # no prediction interval, would otherwise do exactly that, silently).
    n_coef <- if (!is.null(fit$X)) ncol(fit$X) else length(fit$beta)
    # Counting coefficients is not enough: a regression through the origin
    # (mods = ~ moderator - 1) has ONE coefficient that is a slope, and 1 - exp(slope)
    # is a number that changes with the moderator's units (0.503 vs 0.068 for the
    # same fit in tenths; audit 2026-09-19 F9). metafor records whether the model is
    # intercept-only in `int.only`; require that, and fall back to the count only
    # for objects that lack the field.
    int_only <- if (!is.null(fit$int.only)) isTRUE(fit$int.only) else isTRUE(n_coef == 1L)
    if (!int_only) {
      stop(paste0(
        "'x' is a meta-regression (", n_coef, " coefficient", if (n_coef > 1) "s" else "",
        ", not intercept-only), which has no single pooled reliability to ",
        "back-transform. Pass the fitted values instead -- ",
        "reliability_backtransform(predict(x)) -- or, for named moderator values, ",
        "predict(x, newmods = ...)."
      ))
    }
    x <- as.numeric(fit$beta[1])
    ci_lo <- as.numeric(fit$ci.lb[1])
    ci_up <- as.numeric(fit$ci.ub[1])
    pred <- try(stats::predict(fit), silent = TRUE)
    if (!inherits(pred, "try-error") && !is.null(pred$pi.lb)) {
      pi_lo <- as.numeric(pred$pi.lb)
      pi_up <- as.numeric(pred$pi.ub)
    }
  } else if (inherits(x, "list.rma") ||
             (is.list(x) && !is.null(x[["pred"]]))) {
    # A prediction table is a prediction table whether or not it has been through
    # as.data.frame() / tibble(); excluding data.frames here sent that (routine)
    # shape to as.numeric(), which FLATTENED the columns and returned one bogus
    # "reliability" per column with row 1 coincidentally correct. Read members by
    # [[ ]] so partial matching cannot pick up an unrelated `pred_type` column.
    pred <- x
    x <- as.numeric(pred[["pred"]])
    # blup() and some predict() shapes carry pi.* but no ci.*; a zero-length
    # numeric here would defeat the is.null() fallback below and abort with a
    # complaint about a `ci_lo` the caller never passed.
    ci_lo <- if (is.null(pred[["ci.lb"]])) rep(NA_real_, length(x)) else as.numeric(pred[["ci.lb"]])
    ci_up <- if (is.null(pred[["ci.ub"]])) rep(NA_real_, length(x)) else as.numeric(pred[["ci.ub"]])
    if (!is.null(pred[["pi.lb"]])) {
      pi_lo <- as.numeric(pred[["pi.lb"]])
      pi_up <- as.numeric(pred[["pi.ub"]])
    }
  }

  x <- as.numeric(x)
  if (missing(ci_lo) || is.null(ci_lo)) ci_lo <- rep(NA_real_, length(x))
  if (missing(ci_up) || is.null(ci_up)) ci_up <- rep(NA_real_, length(x))
  ci_lo <- as.numeric(ci_lo)
  ci_up <- as.numeric(ci_up)

  if (length(ci_lo) == 1) ci_lo <- rep(ci_lo, length(x))
  if (length(ci_up) == 1) ci_up <- rep(ci_up, length(x))
  if (length(ci_lo) != length(x)) stop("The length of the 'ci_lo' argument is incorrectly specified.")
  if (length(ci_up) != length(x)) stop("The length of the 'ci_up' argument is incorrectly specified.")

  # bonett: 1 - exp(t) is decreasing, so the transformed-scale upper bound is the
  # reliability-scale lower bound and the bounds swap. hakstian_whalen is stored in
  # metafor's increasing orientation, so its inverse 1 - (1 - t)^3 keeps the bounds
  # in place, identically to metafor::transf.iahw(). raw is the identity.
  if (method == "bonett") {
    bt <- function(t) 1 - exp(t)
    out_lo <- bt(ci_up)
    out_up <- bt(ci_lo)
  } else if (method == "hakstian_whalen") {
    bt <- function(t) 1 - (1 - t)^3
    out_lo <- bt(ci_lo)
    out_up <- bt(ci_up)
  } else {
    bt <- function(t) t
    out_lo <- ci_lo
    out_up <- ci_up
  }

  result <- data.frame(
    reliability = bt(x),
    reliability_ci_lo = out_lo,
    reliability_ci_up = out_up
  )

  # defensive: never recycle a prediction interval of a different length onto the
  # estimate (that mismatch is what made the moderator case abort inside
  # `$<-.data.frame` with a message naming no argument of this function).
  if (!is.null(pi_lo) && length(pi_lo) != length(x)) { pi_lo <- NULL; pi_up <- NULL }

  if (!is.null(pi_lo)) {
    # bt() must be applied on every scale (it is the identity for "raw"); only
    # the decreasing bonett map additionally swaps the two bounds.
    if (method == "bonett") {
      result$reliability_pi_lo <- bt(pi_up)
      result$reliability_pi_up <- bt(pi_lo)
    } else {
      result$reliability_pi_lo <- bt(pi_lo)
      result$reliability_pi_up <- bt(pi_up)
    }
  }

  return(result)
}
