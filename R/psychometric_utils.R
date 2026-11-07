#' Compute change-score reliability
#'
#' Computes the reliability of a change (difference) score from a single-occasion
#' reliability coefficient and the pre-post correlation of observed scores. Use it to
#' disattenuate change-score correlations, which need the reliability of the change
#' score rather than the single-occasion reliability (see
#' \code{\link{es_disattenuate}}).
#'
#' @param reliability single-occasion reliability coefficient (e.g., Cronbach's alpha or ICC)
#' @param r_pre_post pre-post correlation of observed scores
#'
#' @details
#' The formula assumes equal variances and equal reliabilities at pre and post
#' (Lord, 1963; Cronbach & Furby, 1970):
#'
#' \deqn{rel_{change} = \frac{rel - r_{12}}{1 - r_{12}}}
#'
#' This is the equal-variance, equal-reliability special case of the general
#' Lord (1963) formula. When the pre and post variances (or reliabilities)
#' differ materially, use the general formula instead.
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
#' Computes one study's SEM, \eqn{SD \sqrt{1 - \rho}}, with a standard error and a
#' 95% confidence interval, from the score SD and a reliability coefficient (ICC,
#' alpha or omega). To pool SEMs across studies, use
#' \code{convert_df(measure = "sem")} and \code{\link{sem_backtransform}} instead.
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
#'   \code{\link{es_from_omega}} return under their default
#'   \code{*_to_es = "bonett"}. Under \code{"bonett"} the standard error is converted
#'   here (\code{raw_se = bonett_se * (1 - rho)}), so the \code{*_se} columns of
#'   those functions can be passed straight through.
#' @param n_sample sample size. It is needed for the standard error and the interval
#'   of the SEM in both cases described in Details; without it they are \code{NA}.
#' @param icc_se standard error of the reliability coefficient (optional), on the
#'   coefficient scale by default. If it comes from the \code{*_se} column of
#'   \code{\link{es_from_icc}}, \code{\link{es_from_cronbach_alpha}} or
#'   \code{\link{es_from_omega}} under their default \code{*_to_es = "bonett"}, set
#'   \code{icc_se_scale = "bonett"}. Supplying it treats the coefficient as an
#'   external estimate, independent of \code{sd}; leave it out when both come from
#'   the same sample (see Details).
#' @param n_measurements k, the number of measurements behind the reliability (at
#'   least 2), used when \code{icc_se} is not supplied, and to convert an
#'   average-measures ICC (see \code{icc_type}). For a test-retest or
#'   inter-rater ICC it is the number of occasions or raters, and the default 2 is
#'   right. For alpha or omega, set it to the number of items, \code{n_items}: under
#'   the strict model the residual behind the SEM then has \eqn{(n - 1)(k - 1)}
#'   degrees of freedom, and the default 2 would give an SEM standard error
#'   \eqn{\sqrt{k - 1}} times the model's (6.8 times at 47 items). That model is
#'   optimistic for Likert items (see Details). The SEM itself does not depend on k.
#' @param icc_type for an ICC, its type, as in \code{\link{es_from_icc}}:
#'   \code{"agreement"} (the default for \code{icc}) or \code{"consistency"}. It
#'   decides how the check on \code{icc_se} described in Details reads the standard
#'   error. An average-measures type (\code{"ICC(2,k)"}, \code{"ICC(3,k)"},
#'   \code{"average measures"}) describes the mean of k measurements: the ICC is first
#'   converted to a single-measurement ICC with the inverse Spearman-Brown formula
#'   \eqn{ICC_1 = ICC_k / (k - (k - 1) ICC_k)}, with k = \code{n_measurements}, and
#'   \code{icc_se} is converted with it, as in \code{\link{es_from_sd_reliability}}.
#'   \code{sd} is then the SD of a single score, and the SEM that of a single
#'   measurement. A label that gives the number of measurements, such as
#'   \code{"ICC(2,3)"}, supplies k when \code{n_measurements} is not given. Without
#'   either, or when the label and \code{n_measurements} give two different numbers,
#'   such a row gives \code{NA}, with a warning. Leave \code{icc_type} out for an alpha
#'   or an omega passed as
#'   \code{reliability}.
#'
#' @details
#' The standard error of measurement is
#'
#' \deqn{SEM = SD \times \sqrt{1 - ICC}}
#'
#' Its sampling variance is computed in one of two ways:
#'
#' 1. When \code{icc_se} is supplied, the ICC is treated as an estimate independent of
#' the SD, and the delta method is used:
#' \deqn{Var(SEM) = \frac{SD^2}{4(1 - ICC)} \times Var(ICC) + (1 - ICC) \times Var(SD)}
#' with \eqn{Var(ICC) = icc\_se^2} and \eqn{Var(SD) \approx SD^2 / (2(n-1))}. The
#' interval is then the Wald interval \eqn{SEM \pm 1.96 \times SE}, truncated at 0.
#'
#' 2. When \code{icc_se} is not supplied, the ICC and the SD are taken to come from the
#' same sample. The SEM is then the residual root mean square of that sample, on
#' \eqn{df = (n - 1)(k - 1)} degrees of freedom with k = \code{n_measurements}:
#' \deqn{Var(SEM) = \frac{SEM^2}{2(n-1)(k-1)}}
#' and the interval is the exact chi-square interval
#' \deqn{[SEM \sqrt{df / \chi^2_{0.975, df}},\; SEM \sqrt{df / \chi^2_{0.025, df}}]}
#' Treating a same-sample SD and ICC as independent, as in case 1, would overstate the
#' variance.
#'
#' The second case is exact for a consistency ICC(3,1). For an absolute-agreement
#' ICC(2,1), the default of \code{\link{es_from_icc}}, \eqn{SD^2 (1 - ICC)} also
#' contains the systematic variance between raters or occasions, which rests on only
#' \eqn{k - 1} degrees of freedom. The standard error and the interval are then too
#' small, more so as n grows, and are best read as a lower bound on the uncertainty.
#'
#' For an alpha or an omega taken from the same table as the SD, do not pass
#' \code{icc_se}, although \code{es_from_cronbach_alpha()} and \code{es_from_omega()}
#' return one: set \code{n_measurements = n_items} instead. The strict model behind it
#' is optimistic for skewed items (see \code{\link{es_from_sem}}).
#'
#' \code{compute_sem()} warns when a supplied \code{icc_se} looks like a standard error
#' on a transformed scale: when it is above \eqn{1 - \rho}, or, for an alpha, an omega or
#' a consistency ICC with \code{n_sample} known, above \eqn{3 (1 - \rho) / \sqrt{n - 2}},
#' more than their usual standard error formulas give in a sample of that size. An
#' absolute-agreement ICC, the default \code{icc_type}, is checked against
#' \eqn{1 - \rho} only: when raters or occasions differ systematically its standard
#' error stays large however big the sample. The warning can misfire when the
#' reliability comes from a much smaller sample than \code{sd}. The value is always used
#' as given.
#'
#' With \code{n_measurements = 1} the degrees of freedom are zero, and the SE and the
#' interval are \code{NA}, with a warning. An ICC above 1 gives \code{NA} for the SEM,
#' its SE and its interval, with a warning.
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
                        reliability, reliability_se, icc_se_scale = "raw", icc_type) {

  # `reliability` / `reliability_se` are aliases: SEM = SD sqrt(1 - rho) does not
  # care whether rho is an ICC, an alpha or an omega, and the COLIVE reliability
  # generalisation feeds alphas here. One of the two names, never both.
  # Which check the scale warning applies depends on the coefficient (D-07, below): a
  # coefficient given as `icc` is an ICC, of the package's default type (agreement) unless
  # icc_type says otherwise; one given as `reliability` without icc_type is an alpha or
  # an omega.
  is_icc <- missing(reliability) || !missing(icc_type)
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
  # case and spaces folded before the check, as the other options (mM-01 of the audit of
  # 2026-11-07)
  icc_se_scale <- .fold_choice(icc_se_scale)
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
  # whether k was given: the step-down of an average-measures ICC needs the k the study
  # averaged over, not the test-retest default of 2 (nC-05, audit of 2026-11-06)
  k_stated <- !missing(n_measurements)
  len <- max(length(sd), length(icc), length(n_sample),
             length(icc_se), length(n_measurements))
  sd <- .recycle_arg(sd, len, "sd")
  icc <- .recycle_arg(icc, len, "icc")
  n_sample <- .recycle_arg(n_sample, len, "n_sample")
  icc_se <- .recycle_arg(icc_se, len, "icc_se")
  n_measurements <- .recycle_arg(n_measurements, len, "n_measurements")
  k_given <- if (k_stated) suppressWarnings(as.numeric(n_measurements)) else rep(NA_real_, len)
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
  #   (b) is not applied to an absolute-agreement ICC (V47's rule, 2.1.0 round 2): with
  #       rater or occasion variance its SE rests on a mean square with k - 1 df and
  #       barely shrinks with n, so a correct reported SE sits above the ceiling (0.0918
  #       against 0.0426 for an ICC(A,1) of 0.80 at n = 200, k = 2 with 10% occasion
  #       variance), and the advice to multiply it by 1 - rho gave an SEM SE 3.5 times too
  #       small (D-07, audit 2026-11-02). Only the bound (a) holds for it.
  if (missing(icc_type)) icc_type <- if (is_icc) "agreement" else NA_character_
  icc_type <- .recycle_arg(icc_type, len, "icc_type")
  # The k an ICC(a,b) label states fills a k that was not given (and the df with it), and a
  # label that disagrees with the k given leaves the row without an SEM, as in es_from_icc()
  # (Q-P3-1 of the audit of 2026-11-06). Read on the raw label, before it is normalised.
  k_clash <- rep(FALSE, len)
  if (is_icc) {
    lk <- .icc_k_from_label(icc_type, k_given)
    .icc_k_clash_warning(icc_type, k_given, lk$clash, what = "ICC")
    k_clash <- lk$clash
    k_given[lk$filled] <- lk$label_k[lk$filled]
    n_measurements[lk$filled] <- lk$label_k[lk$filled]
  }
  # the label warnings wait for the step-down below, so that "converted" is said only of the
  # rows that are (mC-03 of the audit of 2026-11-07)
  it <- if (is_icc) .normalise_icc_type(icc_type, warn = FALSE) else rep(NA_character_, len)
  agree <- if (is_icc) .icc_is_agreement(it) else rep(FALSE, len)
  gate <- ifelse(!agree & !is.na(n_sample) & n_sample > 3,
                 pmin(1 - icc, 3 * (1 - icc) / sqrt(n_sample - 2)),
                 1 - icc)
  scale_suspect <- !is.na(icc_se) & !is.na(icc) & icc < 1 & icc_se > gate
  if (any(scale_suspect, na.rm = TRUE)) {
    warning("icc_se looks like a transformed-scale (Bonett, ln(1 - rho)) standard error: it exceeds 1 - rho or, for an alpha, an omega or a consistency ICC, 3 (1 - rho)/sqrt(n_sample - 2), more than their raw-scale standard error formulas give at that sample size. compute_sem() needs the raw-scale standard error. If it comes from es_from_icc() / es_from_cronbach_alpha() / es_from_omega() under the default *_to_es = 'bonett', pass icc_se_scale = 'bonett' (or convert it: raw_se = bonett_se * (1 - rho), with the coefficient those functions return). If the reliability was estimated on a much smaller sample than sd, a larger raw SE is legitimate and this warning can be ignored. The value is used as supplied.")
  }

  # An average-measures ICC (ICC(2,k), ICC(3,k)) describes the mean of k measurements. It
  # is stepped down to one measurement with the inverse Spearman-Brown formula, its SE by
  # the derivative k / (k - (k - 1) rho_k)^2, as es_from_icc() and es_from_sd_reliability()
  # do, so that one SD and one ICC give one SEM whichever function is called (nC-05 of the
  # audit of 2026-11-06, Q1 = A of the maintainer: SD 10, ICC_k 0.90, k 3 gave an SEM of
  # 3.16 here and 5.00 there). The check above reads the SE on the scale it was given,
  # that of the average. Without the k the study averaged over (n_measurements not given),
  # the row gives NA rather than a step-down on a guessed k.
  avg <- is_icc & .icc_is_average(it)
  can <- rep(FALSE, len)
  if (any(avg)) {
    icc[avg & k_clash] <- NA_real_                       # named by the warning above
    can <- avg & is.finite(k_given) & k_given >= 2 & is.finite(icc) & icc <= 1
    if (any(can)) {
      kk <- k_given[can]
      rk <- icc[can]
      icc_se[can] <- icc_se[can] * kk / (kk - (kk - 1) * rk)^2
      icc[can] <- .icc_step_down(rk, kk)
    }
    no_k <- avg & !is.na(icc) & !(is.finite(k_given) & k_given >= 2)
    if (any(no_k)) {
      icc[no_k] <- NA_real_
      warning("An average-measures ICC needs n_measurements, the number of measurements it averages, to be converted to a single-measurement ICC: SEM set to NA for row(s) ",
              paste(which(no_k), collapse = ", "), ".", call. = FALSE)
    }
  }
  if (is_icc) .icc_type_warn(icc_type, converted = can)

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
  #     (coverage 0.80 at n = 30, 0.52 at n = 100 for a 5%-of-total occasion
  #     effect at an agreement ICC of 0.85; audit script 63). Documented in @details
  #     rather than fixed: nothing in summary data identifies the rater-variance
  #     component.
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
#' Computes one study's smallest detectable change, \eqn{SDC = z \sqrt{2} \times SEM},
#' with a standard error and a confidence interval. For an SDC derived from a pooled
#' SEM, use \code{\link{sem_backtransform}}.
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
#'   SEM} with \eqn{z = 1}, is any level from 0.665 to 0.685 (for example
#'   \code{0.67}), as in \code{\link{es_from_sdc}()}. This level scales the SDC, its
#'   standard error and its rescaled interval; the interval on the SDC estimate itself
#'   stays at 95%.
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
#' When \code{sem_ci_lo} and \code{sem_ci_up} are supplied (pass the whole
#' \code{\link{compute_sem}} result, as in the example), the SDC interval is the SEM
#' interval multiplied by the same constant \eqn{z_{level} \sqrt{2}}. It keeps the
#' coverage of the SEM interval, including the exact chi-square coverage of the
#' same-sample case of \code{\link{compute_sem}}. A Wald interval rebuilt from
#' \code{sdc_se} would cover less than its nominal level in small samples, as the Wald
#' interval of the SEM does, because the sampling distribution of an SEM is skewed.
#' Without an SEM interval, for example for an SDC computed from a published SEM, the
#' bounds are
#' \eqn{SDC \pm 1.96 \times SDC\_se}, truncated at 0.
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
  # a different quantity, and keeps qnorm(0.975). Read by .sdc_z(), as in
  # es_from_sdc() and sem_backtransform(): a level between 0.665 and 0.685 is the MDC67
  # with z = 1 (0.67 gave z = 0.974 here and 1 there; audit 2026-10-07).
  multiplier <- .sdc_z(level) * sqrt(2)

  sdc <- multiplier * sem
  sdc_se <- multiplier * sem_se

  # SDC is a known constant times SEM, so its interval is that same constant
  # times the SEM interval - a monotone rescaling that preserves the coverage of
  # whatever interval compute_sem() built (exact chi-square in the same-sample
  # regime). Rebuilding sdc +/- 1.96 * sdc_se instead would put the Wald
  # undercoverage compute_sem() removed straight back one function downstream
  # (about 0.90 vs 0.95 at n = 10, k = 2, as for the SEM). The Wald form stays as the fallback for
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
.to_reliability_scale <- function(es, scale, k = 2) {
  if (identical(scale, "bonett")) return(1 - exp(es))
  if (identical(scale, "hakstian_whalen")) return(1 - (1 - es)^3)
  # Fisher's normalising transformation of an ICC with k measurements (Bhat & Beretvas
  # 2026, eq. 2.9): z = ln((1 + (k - 1) rho) / (1 - rho)) / 2, inverted here
  if (identical(scale, "fisher_tf")) {
    e2 <- exp(2 * es)
    return((e2 - 1) / (e2 + k - 1))
  }
  es
}

#' Back-transform a pooled reliability estimate to the coefficient scale
#'
#' Maps pooled (or per-study) reliability estimates from the analysis scale back to
#' the coefficient scale, with their confidence and prediction intervals, and swaps
#' the bounds where the scale requires it. Use it rather than
#' \code{metafor::transf.iabt}, which returns a pooled reliability of exactly 0 on this
#' package's default scale, the transformed scale of Bonett (2002),
#' \eqn{\ln(1 - \rho)} (see Details).
#'
#' @param x a numeric vector of estimates on the analysis scale, OR an
#'   \code{rma}/\code{rma.mv} object returned by \code{metafor}, OR the output of
#'   \code{metafor::predict.rma()}. A fit with one between-study variance per level of a
#'   factor (such as \code{struct = "DIAG"}) or a location-scale model (\code{rma()} with
#'   \code{scale}) is refused, as in \code{\link{reliability_heterogeneity}}: it has no
#'   single prediction interval.
#' @param ci_lo lower confidence bound(s) on the analysis scale. Ignored when
#'   \code{x} is an \code{rma} or \code{predict.rma} object.
#' @param ci_up upper confidence bound(s) on the analysis scale. Ignored when
#'   \code{x} is an \code{rma} or \code{predict.rma} object.
#' @param method the transformation that produced \code{x}, i.e. the value passed
#'   as \code{alpha_to_es} / \code{icc_to_es} in \code{\link{convert_df}}. Must be
#'   one of \code{"bonett"} (default), \code{"raw"}, \code{"hakstian_whalen"} or, for an
#'   ICC, \code{"fisher_tf"}. Only the Bonett scale swaps the confidence bounds; the
#'   Hakstian-Whalen scale is stored in metafor's increasing orientation and does not,
#'   nor does the Fisher scale.
#' @param n_measurements the number of measurements k behind the ICCs, required by
#'   \code{method = "fisher_tf"} only: the inverse of Fisher's transformation is
#'   \eqn{\rho = (e^{2z} - 1)/(e^{2z} + k - 1)}. One number, the k shared by the pool
#'   (2 for a test-retest ICC), or one per estimate when \code{x} is numeric.
#' @param pi_type how the prediction interval of an \code{rma} fit is built, passed to
#'   \code{predict(x, pi.type = )}: \code{"riley"} (default), a t distribution with
#'   k - 2 degrees of freedom (Higgins, Thompson & Spiegelhalter 2009; Riley et al.
#'   2011); \code{"default"}, metafor's own (z under \code{test = "z"}, t with k - 1
#'   degrees of freedom under \code{test = "knha"}); or metafor's \code{"simple"} and
#'   \code{"t"}. Ignored when \code{x} is numeric or \code{predict()} output, which
#'   carries its own interval.
#'
#' @details
#' Under the default \code{"bonett"} scale, \code{\link{convert_df}} returns
#' \eqn{T = \ln(1 - \rho)}, so the coefficient is recovered with
#'
#' \deqn{\rho = 1 - \exp(T)}
#'
#' This map is decreasing, so the confidence bounds swap: the upper bound on
#' the \eqn{T} scale is the lower bound on the reliability scale. Getting the swap
#' wrong is easy and silent: the interval still looks like an interval. This function
#' does the swap for you.
#'
#' Do not use \code{metafor::transf.iabt} on \code{metaConvert} output: it is not a
#' valid back-transformation for it. \code{transf.iabt} computes
#' \eqn{1 - \exp(-x)} and then sets negative inputs to zero, because
#' \code{metafor}'s \code{measure = "ABT"} stores \eqn{-\ln(1 - \rho)}, whereas
#' \code{metaConvert} follows Bonett (2002) and stores \eqn{+\ln(1 - \rho)}. The
#' standard errors are identical but every sign is opposite. For any coefficient
#' between 0 and 1, \code{metaConvert}'s values are negative, so \code{transf.iabt}
#' maps the whole pool to exactly 0, with no error, no warning and no \code{NA}.
#'
#' A negative back-transformed reliability is returned as computed rather than
#' clamped. A negative Cronbach's alpha is unusual but mathematically possible
#' (negative average inter-item covariance), and flooring it at zero would hide the
#' extraction problem worth seeing.
#'
#' Under \code{method = "raw"} the analysis scale already is the coefficient scale,
#' so values pass through unchanged and the bounds are not swapped. All four methods
#' are accepted, so the same reporting code works whichever \code{alpha_to_es} /
#' \code{icc_to_es} was used.
#'
#' Under \code{method = "fisher_tf"} (an ICC pooled on Fisher's normalising scale,
#' \code{icc_to_es = "fisher_tf"}) the inverse is
#' \eqn{\rho = (e^{2z} - 1)/(e^{2z} + k - 1)}, increasing, so the bounds keep their
#' order, and it needs the k of the pool: the transform depends on k, so a pool on this
#' scale should hold one k. At \code{k = 2} it is \code{tanh()}. A prediction interval on
#' this scale stays within \eqn{(-1/(k - 1), 1)}, the range of a single-measurement ICC,
#' which the Bonett scale does not respect.
#'
#' For an \code{rma} fit, the prediction interval is computed with
#' \code{pi_type}, t with k - 2 degrees of freedom by default. At the 3 to 10 studies
#' of a typical reliability pool this interval is wide, often uninformative below
#' k = 5 (t_1 = 12.7, t_2 = 4.3). On the Bonett scale its lower bound can also map
#' below the range of the coefficient (an ICC below -1/(k - 1)). The values are
#' returned as computed, since a clamped bound would look informative when it is not.
#' When k is that small, report the observed range of the coefficients instead.
#'
#' @export reliability_backtransform
#'
#' @references
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating
#' coefficient alpha. Journal of Educational and Behavioral Statistics, 27(4),
#' 335-340.
#'
#' Higgins, J. P. T., Thompson, S. G., & Spiegelhalter, D. J. (2009). A re-evaluation of
#' random-effects meta-analysis. Journal of the Royal Statistical Society: Series A,
#' 172(1), 137-159.
#'
#' Riley, R. D., Higgins, J. P. T., & Deeks, J. J. (2011). Interpretation of random
#' effects meta-analyses. BMJ, 342, d549.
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
reliability_backtransform <- function(x, ci_lo, ci_up, method = "bonett",
                                      pi_type = "riley", n_measurements = NULL) {

  # case and spaces folded before the checks, as the other options (mM-01 of the audit of
  # 2026-11-07)
  method <- .fold_choice(method)
  pi_type <- .fold_choice(pi_type)
  if (!method %in% c("bonett", "raw", "hakstian_whalen", "fisher_tf")) {
    stop(paste0("'", method, "' not in tolerated values for the 'method' argument. ",
                "Possible inputs are: 'bonett', 'raw', 'hakstian_whalen', 'fisher_tf'"))
  }
  .check_pi_type(pi_type)
  if (identical(method, "fisher_tf")) .check_fisher_k(n_measurements)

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
        "back-transform. Pass the fitted values instead, ",
        "reliability_backtransform(predict(x)), or, for named moderator values, ",
        "predict(x, newmods = ...)."
      ))
    }
    # a location-scale model or one tau2 per level of a factor is refused as the
    # heterogeneity helpers refuse it (mC-02 of the audit of 2026-11-07)
    .check_rma_one_tau2(fit)
    x <- as.numeric(fit$beta[1])
    ci_lo <- as.numeric(fit$ci.lb[1])
    ci_up <- as.numeric(fit$ci.ub[1])
    pred <- try(stats::predict(fit, pi.type = pi_type), silent = TRUE)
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
  # in place, identically to metafor::transf.iahw(). fisher_tf is increasing too, and
  # its inverse needs the pool's k. raw is the identity.
  if (method == "bonett") {
    bt <- function(t) 1 - exp(t)
    out_lo <- bt(ci_up)
    out_up <- bt(ci_lo)
  } else if (method == "hakstian_whalen") {
    bt <- function(t) 1 - (1 - t)^3
    out_lo <- bt(ci_lo)
    out_up <- bt(ci_up)
  } else if (method == "fisher_tf") {
    kk <- if (length(n_measurements) == 1L) rep(n_measurements, length(x)) else n_measurements
    if (length(kk) != length(x)) {
      stop("The length of the 'n_measurements' argument must be 1 or the number of estimates.",
           call. = FALSE)
    }
    bt <- function(t) .to_reliability_scale(t, "fisher_tf", kk)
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

# Share of the true effects beyond a cut-off q on the analysis scale, from an
# intercept-only random-effects fit (audit 2026-09-27, A-14 / C-5 / D-8). Three
# readings, which disagree exactly where the audit found them to (a small pool, one
# extreme study):
#   p_true  the proportion of populations whose TRUE value is beyond q, with the true
#           values normal around mu with SD tau (Mathur & VanderWeele 2019);
#   p_new   the probability for a NEW population, which adds the uncertainty of mu:
#           t with k - 2 df under pi_type = "riley" (the prediction interval's
#           distribution), normal otherwise;
#   p_cal   the share of calibrated estimates beyond q (Wang & Lee 2019): each estimate
#           shrunk towards mu by sqrt(tau2 / (tau2 + vi)). No normality assumption, but
#           it moves in steps of 1/k. NA for an rma.mv fit (several variance components).
# `below` counts values below q (a decreasing map such as the Bonett scale, or an SDC
# below the MIC); otherwise values above.
#' @noRd
.re_prop_beyond <- function(fit, q, below, pi_type = "riley") {
  mu <- as.numeric(fit$beta[1])
  se <- as.numeric(fit$se[1])
  multi <- inherits(fit, "rma.mv")
  tau2 <- if (multi) sum(c(fit$sigma2, fit$tau2, fit$gamma2), na.rm = TRUE) else as.numeric(fit$tau2)
  if (!length(tau2) || !is.finite(tau2)) tau2 <- 0
  tau <- sqrt(tau2)
  k <- as.integer(fit$k)
  side <- function(p) if (below) p else 1 - p
  q <- as.numeric(q)
  p_true <- if (tau > 0) {
    side(stats::pnorm((q - mu) / tau))
  } else {
    ifelse(q == mu, 0.5, as.numeric(if (below) mu < q else mu > q))
  }
  df <- if (identical(tolower(pi_type), "riley")) k - 2L else Inf
  sd_new <- sqrt(tau2 + se^2)
  p_new <- if (df >= 1) side(stats::pt((q - mu) / sd_new, df)) else rep(NA_real_, length(q))
  p_cal <- rep(NA_real_, length(q))
  if (!multi && !is.null(fit$yi) && !is.null(fit$vi) && length(fit$yi) == length(fit$vi)) {
    yi <- as.numeric(fit$yi)
    vi <- as.numeric(fit$vi)
    theta <- mu + sqrt(tau2 / (tau2 + vi)) * (yi - mu)
    p_cal <- vapply(q, function(qq) mean(if (below) theta < qq else theta > qq), numeric(1))
  }
  list(p_true = p_true, p_new = p_new, p_cal = p_cal, mu = mu, tau = tau, se = se, k = k)
}

# k for the Fisher scale: one or more integers >= 2 (the number of measurements behind
# the ICCs), required because the transform and its inverse depend on it
#' @noRd
.check_fisher_k <- function(k) {
  if (is.null(k) || !is.numeric(k) || !length(k) || any(!is.finite(k)) || any(k < 2)) {
    stop("method = 'fisher_tf' needs 'n_measurements', the number of measurements behind the ICCs ",
         "(2 for a test-retest ICC): the Fisher transformation depends on it.", call. = FALSE)
  }
  invisible(TRUE)
}

# the check both heterogeneity helpers share: an intercept-only rma fit
#' @noRd
.check_int_only_rma <- function(x, what) {
  if (!inherits(x, "rma")) {
    stop("'x' must be a metafor rma() or rma.mv() fit of the ", what, " (intercept only).",
         call. = FALSE)
  }
  n_coef <- if (!is.null(x$X)) ncol(x$X) else length(x$beta)
  int_only <- if (!is.null(x$int.only)) isTRUE(x$int.only) else isTRUE(n_coef == 1L)
  if (!int_only) {
    stop("'x' is a meta-regression, which has no single distribution of true values. ",
         "Fit the subgroups separately.", call. = FALSE)
  }
  .check_rma_one_tau2(x)
  invisible(TRUE)
}

# The two refusals of a fit whose between-study variance is not one number, shared by the
# heterogeneity helpers (through .check_int_only_rma()) and the two back-transforms
# (mC-02 of the audit of 2026-11-07: sem_backtransform() stopped on an internal R error,
# "replacement has 12 rows, data has 1", and reliability_backtransform() returned the
# interval without the prediction interval and without a word).
#' @noRd
.check_rma_one_tau2 <- function(x) {
  # A structure with one between-study variance per level of its inner factor (struct =
  # "DIAG", "HCS", "UN", "HAR", ...) gives each level its own distribution of true values:
  # the tau2 (or gamma2) are alternatives, and the sum .re_prop_beyond() takes describes
  # no population (D-05, audit 2026-11-02: tau 0.421 for level taus of 0.141 and 0.397).
  # Nested sigma2 components (~ 1 | study/sample) do add up, and so does a single tau2.
  if (inherits(x, "rma.mv") && (length(x$tau2) > 1L || length(x$gamma2) > 1L)) {
    stop("'x' has one between-study variance per level of its inner factor (as with ",
         "struct = 'DIAG', 'HCS' or 'UN'), so it has no single distribution of true values. ",
         "Fit the levels separately.", call. = FALSE)
  }
  # The univariate sibling (nC-04 of the audit of 2026-11-06): a location-scale model,
  # rma(..., scale = ~ x), class "rma.ls", carries one tau2 per study, and the two helpers
  # stopped on an internal R error ("'length = 30' in coercion to 'logical(1)'") instead of
  # this refusal. scale = ~ 1 is the model of rma() without scale and is refused with the
  # advice to fit that, rather than read through a vector of equal tau2.
  if (inherits(x, "rma.ls")) {
    stop("'x' is a location-scale model (fitted with 'scale'), which gives each study its ",
         "own between-study variance, so it has no single distribution of true values. Fit ",
         "the model without 'scale' (with scale = ~ 1 it is the same model).", call. = FALSE)
  }
  invisible(TRUE)
}

#' Heterogeneity of a pooled reliability on the coefficient scale
#'
#' Reports what a reliability pool's heterogeneity means in coefficient units: the
#' spread of the true reliabilities, and the share of populations in which the
#' coefficient reaches a threshold (0.70, the COSMIN criterion for internal consistency
#' and reliability), with the pooled estimate, its confidence interval and its
#' prediction interval.
#'
#' @param x an intercept-only \code{metafor::rma()} (or \code{rma.mv()}) fit of
#'   reliability estimates from \code{\link{convert_df}} (\code{measure = "alpha"},
#'   \code{"omega"} or \code{"icc"}). The variances of nested random effects of an
#'   \code{rma.mv()} fit are added; a fit with one between-study variance per level of a
#'   factor (such as \code{struct = "DIAG"}) is refused, since each level then has its
#'   own distribution of true values, and so is a location-scale model (\code{rma()}
#'   with \code{scale}), which gives each study its own between-study variance.
#' @param threshold the coefficient value to reach, on the coefficient scale (default
#'   0.70).
#' @param method the scale the estimates are on, as passed to \code{alpha_to_es} /
#'   \code{omega_to_es} / \code{icc_to_es}: \code{"bonett"} (default),
#'   \code{"hakstian_whalen"}, \code{"raw"} or, for an ICC, \code{"fisher_tf"}.
#' @param pi_type the prediction interval, as in \code{\link{reliability_backtransform}}:
#'   \code{"riley"} (default, t with k - 2 degrees of freedom) or metafor's
#'   \code{"default"}, \code{"simple"} or \code{"t"}. \code{p_above_new} uses a t
#'   distribution with k - 2 degrees of freedom under \code{"riley"}, and the normal
#'   distribution otherwise, whatever interval metafor builds for the other choices.
#' @param n_measurements the number of measurements behind the ICCs (one number), required
#'   by \code{method = "fisher_tf"}, whose transformation depends on it (2 for a test-retest
#'   ICC).
#'
#' @details
#' Three estimates of the share at or above \code{threshold} are returned. They answer
#' different questions and can disagree:
#' \itemize{
#'   \item \code{p_above}: the proportion of populations whose true coefficient reaches
#'   the threshold, with the true values normal on the analysis scale (Mathur and
#'   VanderWeele 2019). Parametric, and sensitive to one extreme study, which inflates
#'   tau.
#'   \item \code{p_above_new}: the probability that a new population reaches it, which
#'   adds the uncertainty of the pooled mean (t with k - 2 degrees of freedom under
#'   \code{pi_type = "riley"}, normal otherwise).
#'   \item \code{p_above_calibrated}: the share of calibrated study estimates at or above
#'   it (Wang and Lee 2019; Mathur and VanderWeele 2020): each estimate is shrunk towards
#'   the pooled mean by \eqn{\sqrt{\tau^2/(\tau^2 + v_i)}}. It does not assume normality
#'   but moves in steps of 1/k, so do not interpret it below about ten studies. Its
#'   confidence interval needs a bootstrap (\code{MetaUtility::prop_stronger()}). NA for
#'   an \code{rma.mv} fit. The calibration uses the fit's own tau^2, whereas
#'   \code{MetaUtility::prop_stronger()} re-estimates it (DerSimonian-Laird by default):
#'   fit with \code{method = "DL"} to reproduce its point estimate.
#' }
#' One study far from the others widens tau under the normal model and pulls
#' \code{p_above} down, while \code{p_above_calibrated} is less affected. None of the
#' three is precise in a small pool, and \code{p_above_new} is pulled towards 0.5 by
#' the uncertainty of the pooled mean.
#'
#' \code{tau} is the between-study SD on the analysis scale. \code{tau_reliability} is
#' that SD carried to the coefficient scale by the delta method at the pooled value:
#' \eqn{(1 - \rho)\tau} on the Bonett scale, \eqn{\ln(1 - \rho)}, and
#' \eqn{(1 - \rho)(1 + (k - 1)\rho)\tau \cdot 2/k} on the Fisher scale. I-squared is
#' not returned: on the Bonett scale the within-study variance does not depend on the
#' coefficient, so I-squared tracks the sample sizes rather than the heterogeneity (see
#' the Psychometrics vignette).
#'
#' @return A one-row data.frame: \code{k}, the back-transformed \code{reliability},
#'   \code{reliability_ci_lo}, \code{reliability_ci_up}, \code{reliability_pi_lo},
#'   \code{reliability_pi_up}, \code{tau}, \code{tau_reliability}, \code{threshold},
#'   \code{p_above}, \code{p_above_new} and \code{p_above_calibrated}.
#'
#' @references
#' Mathur, M. B., & VanderWeele, T. J. (2019). New metrics for meta-analyses of
#' heterogeneous effects. Statistics in Medicine, 38(8), 1336-1342.
#'
#' Mathur, M. B., & VanderWeele, T. J. (2020). Robust metrics and sensitivity analyses
#' for meta-analyses of heterogeneous effects. Epidemiology, 31(3), 356-358.
#'
#' Wang, C.-C., & Lee, W.-C. (2019). A simple method to estimate prediction intervals
#' and predictive distributions: summarizing meta-analyses beyond means and confidence
#' intervals. Research Synthesis Methods, 10(2), 255-266.
#'
#' @export reliability_heterogeneity
#' @examples
#' \donttest{
#' es <- es_from_cronbach_alpha(cronbach_alpha = c(0.62, 0.71, 0.78, 0.85, 0.74, 0.69),
#'                              n_sample = c(150, 220, 400, 310, 180, 260), n_items = 7)
#' m <- metafor::rma(yi = es$alpha, sei = es$alpha_se, method = "REML", test = "knha")
#' reliability_heterogeneity(m, threshold = 0.70)
#' }
reliability_heterogeneity <- function(x, threshold = 0.70, method = "bonett",
                                      pi_type = "riley", n_measurements = NULL) {
  method <- .fold_choice(method)       # case and spaces, as the other options (mM-01)
  pi_type <- .fold_choice(pi_type)
  if (!method %in% c("bonett", "raw", "hakstian_whalen", "fisher_tf")) {
    stop("'method' must be 'bonett', 'raw', 'hakstian_whalen' or 'fisher_tf'.", call. = FALSE)
  }
  .check_pi_type(pi_type)
  .check_int_only_rma(x, "reliability estimates")
  if (identical(method, "fisher_tf")) {
    .check_fisher_k(n_measurements)
    if (length(n_measurements) != 1L) {
      stop("'n_measurements' must be one number for a pooled fit: the Fisher scale depends ",
           "on k, so the pool should hold one k.", call. = FALSE)
    }
  }
  if (!(is.numeric(threshold) && length(threshold) == 1L && is.finite(threshold) &&
        threshold < 1)) {
    stop("'threshold' must be a single number below 1, on the coefficient scale.", call. = FALSE)
  }
  km <- if (identical(method, "fisher_tf")) n_measurements else 2
  if (identical(method, "fisher_tf") && threshold <= -1 / (km - 1)) {
    stop("'threshold' must be above -1/(k - 1), the lower bound of an ICC on k measurements.",
         call. = FALSE)
  }
  q <- switch(method, bonett = log(1 - threshold),
              hakstian_whalen = 1 - (1 - threshold)^(1 / 3), raw = threshold,
              fisher_tf = 0.5 * log((1 + (km - 1) * threshold) / (1 - threshold)))
  pr <- .re_prop_beyond(x, q, below = identical(method, "bonett"), pi_type = pi_type)
  # d rho / d T at the pooled value: the delta map of tau onto the coefficient scale.
  # Fisher: rho = (E - 1)/(E + k - 1), E = exp(2 z), so d rho/dz = 2 k E / (E + k - 1)^2.
  e2mu <- exp(2 * pr$mu)
  deriv <- switch(method, bonett = exp(pr$mu), hakstian_whalen = 3 * (1 - pr$mu)^2, raw = 1,
                  fisher_tf = 2 * km * e2mu / (e2mu + km - 1)^2)
  bt <- if (identical(method, "fisher_tf")) {
    reliability_backtransform(x, method = method, pi_type = pi_type, n_measurements = km)
  } else {
    reliability_backtransform(x, method = method, pi_type = pi_type)
  }
  if (is.null(bt$reliability_pi_lo)) bt$reliability_pi_lo <- bt$reliability_pi_up <- NA_real_
  data.frame(k = pr$k, bt[, c("reliability", "reliability_ci_lo", "reliability_ci_up",
                              "reliability_pi_lo", "reliability_pi_up")],
             tau = pr$tau, tau_reliability = abs(deriv) * pr$tau, threshold = threshold,
             p_above = pr$p_true, p_above_new = pr$p_new, p_above_calibrated = pr$p_cal,
             row.names = NULL)
}


#' Stratified alpha of a total score from its subscales
#'
#' The internal consistency of a total score that is the sum of subscales, from the
#' subscales' alphas and standard deviations and the total score's standard deviation,
#' all on one sample (Cronbach, Schoenemann & McKie 1965):
#' \deqn{\alpha_{strat} = 1 - \frac{\sum_j SD_j^2 (1 - \alpha_j)}{SD_{total}^2}}
#' Use it to check a reported total alpha, or, marked as derived, in place of a total
#' alpha a study did not report.
#'
#' @param alpha the subscales' alphas (one per subscale, at least two).
#' @param sd the subscales' score standard deviations, in the same order.
#' @param sd_total the standard deviation of the total score (the sum of the subscales),
#'   in the same sample.
#' @param alpha_total optional: the total alpha the study reports, to compare.
#' @param mean,mean_total optional: the subscales' mean scores and the total's, for the
#'   neighbouring check that the means add up (a total is the sum of its subscales).
#'
#' @details
#' The total's variance is the sum of the
#' subscale variances plus twice the sum of their covariances, so \code{sd_total} fixes
#' the between-subscale covariances: \code{mean_between_r} is the mean correlation
#' between subscales it implies,
#' \eqn{(SD_{total}^2 - \sum_j SD_j^2) / (2 \sum_{j<l} SD_j SD_l)}. A total SD above the
#' sum of the subscale SDs would need a correlation above 1 and is impossible: the
#' function then returns \code{NA} with a warning (an SD from another sample or table, or
#' a transcription error). The subscale covariances need not be reported.
#'
#' Stratified alpha treats the subscales as the strata of
#' a multidimensional score, so on a scale whose subscales are distinct it is expected to
#' sit a little above the alpha of all the items taken together. A large
#' gap either way, or an impossible \code{sd_total}, points to the inputs rather than to
#' the scale:
#' the SD of one table beside the alphas of another, a subgroup's SD, a transcription
#' error. \code{alpha_stratified_lo} and \code{_hi} are the values it takes when every
#' input moves by half a unit in its last printed decimal, the band within which a
#' reported total alpha cannot be told apart from it. R does not keep trailing zeros, so
#' a value printed 0.90 counts as one decimal and widens the band a little.
#'
#' The result is sensitive to the SDs, and a source can print
#' two sets for one sample (two tables of one paper can give two stratified alphas for the
#' same participants).
#'
#' No standard error is returned (\code{alpha_stratified_se = NA}). Its sampling
#' variance depends on the covariances between the subscale alphas and SDs, which are
#' estimated on the same data and are not reported, and treating them as independent
#' would be wrong. To pool a stratified alpha in place of a missing total alpha, give it
#' the standard error that \code{\link{es_from_cronbach_alpha}} computes from the n and
#' the item count of the total, mark the row as derived, and check the pool without it.
#'
#' With \code{mean} and \code{mean_total}, \code{mean_gap} is the
#' reported total mean minus the sum of the subscale means, and \code{mean_gap_rel} that
#' gap over the sum. Pro-rating of missing items allows a small gap; a large one is a
#' transcription error or a total from another group, and it contaminates every
#' SD-based use of the row too (in the same review, one sample's total mean was below its
#' own anxiety subscale's).
#'
#' @return A one-row data.frame: \code{n_subscales}, \code{alpha_stratified},
#'   \code{alpha_stratified_lo}, \code{alpha_stratified_hi}, \code{alpha_stratified_se}
#'   (always \code{NA}), \code{mean_between_r}, \code{sd_total}, \code{sum_sd}; with
#'   \code{alpha_total}, also \code{alpha_total}, \code{alpha_gap}
#'   (\code{alpha_stratified - alpha_total}) and \code{alpha_total_in_band}; with the means,
#'   \code{mean_total}, \code{mean_sum}, \code{mean_gap} and \code{mean_gap_rel}.
#'
#' @references
#' Cronbach, L. J., Schoenemann, P., & McKie, D. (1965). Alpha coefficients for stratified
#' parallel tests. Educational and Psychological Measurement, 25(2), 291-312.
#'
#' @export alpha_stratified
#' @examples
#' # six subscales and the total of one sample
#' alpha_stratified(alpha = c(0.78, 0.84, 0.83, 0.86, 0.75, 0.86),
#'                  sd = c(3.1, 4.9, 3.6, 4.4, 3.3, 5.0), sd_total = 20.2,
#'                  alpha_total = 0.95)
alpha_stratified <- function(alpha, sd, sd_total, alpha_total = NULL, mean = NULL,
                             mean_total = NULL) {
  alpha <- suppressWarnings(as.numeric(alpha))
  sd <- suppressWarnings(as.numeric(sd))
  if (length(alpha) < 2L || length(alpha) != length(sd)) {
    stop("'alpha' and 'sd' must hold one value per subscale, at least two, in the same order.",
         call. = FALSE)
  }
  if (!(is.numeric(sd_total) && length(sd_total) == 1L)) {
    stop("'sd_total' must be one number, the SD of the total score.", call. = FALSE)
  }
  ok <- all(is.finite(alpha)) && all(alpha <= 1) && all(is.finite(sd)) && all(sd > 0) &&
    is.finite(sd_total) && sd_total > 0
  J <- length(alpha)
  sum_sd <- sum(sd)
  out <- data.frame(n_subscales = J, alpha_stratified = NA_real_, alpha_stratified_lo = NA_real_,
                    alpha_stratified_hi = NA_real_, alpha_stratified_se = NA_real_,
                    mean_between_r = NA_real_, sd_total = sd_total, sum_sd = sum_sd)
  if (!ok) {
    warning("alpha_stratified(): every alpha must be <= 1 and every SD positive; NA returned.",
            call. = FALSE)
  } else if (sd_total > sum_sd) {
    warning(sprintf(paste0("alpha_stratified(): 'sd_total' = %s is larger than the sum of the ",
                           "subscale SDs (%s), which would need a correlation above 1 between ",
                           "subscales: impossible, so NA is returned. Check that the total SD and ",
                           "the subscale SDs come from the same sample and table."),
                    format(sd_total), format(sum_sd)), call. = FALSE)
  } else {
    strat <- function(a, s, st) 1 - sum(s^2 * (1 - a)) / st^2
    out$alpha_stratified <- strat(alpha, sd, sd_total)
    pairs <- sum(outer(sd, sd)[upper.tri(diag(J))])
    out$mean_between_r <- (sd_total^2 - sum(sd^2)) / (2 * pairs)
    # half a unit in the last printed decimal of every input, in the direction that moves
    # the result: stratified alpha rises with the subscale alphas and the total SD and falls
    # with the subscale SDs
    h <- function(v) 0.5 * 10^(-vapply(v, .count_decimals, integer(1)))
    lo <- strat(alpha - h(alpha), sd + h(sd), sd_total - h(sd_total))
    hi <- strat(pmin(alpha + h(alpha), 1), pmax(sd - h(sd), 0), sd_total + h(sd_total))
    out$alpha_stratified_lo <- lo
    out$alpha_stratified_hi <- hi
  }
  if (!is.null(alpha_total)) {
    at <- suppressWarnings(as.numeric(alpha_total))[1]
    out$alpha_total <- at
    out$alpha_gap <- out$alpha_stratified - at
    ha <- if (is.finite(at)) 0.5 * 10^(-.count_decimals(at)) else NA_real_
    out$alpha_total_in_band <- is.finite(out$alpha_stratified) & is.finite(at) &
      at + ha >= out$alpha_stratified_lo & at - ha <= out$alpha_stratified_hi
  }
  if (!is.null(mean) || !is.null(mean_total)) {
    m <- suppressWarnings(as.numeric(mean))
    mt <- suppressWarnings(as.numeric(mean_total))[1]
    if (length(m) != J) {
      stop("'mean' must hold one mean per subscale, in the order of 'alpha' and 'sd'.",
           call. = FALSE)
    }
    out$mean_total <- mt
    out$mean_sum <- sum(m)
    out$mean_gap <- mt - sum(m)
    out$mean_gap_rel <- out$mean_gap / sum(m)
  }
  out
}


#' Caliper diagnostic: reported reliability values bunched just above a cut-off
#'
#' Counts the reported coefficients just below and just above conventional cut-offs
#' (0.70, 0.80, 0.90) and compares the share above with the share the local density of
#' the values predicts. An excess just above a cut-off is the signature of selective
#' reporting, of rounding up, or of scales revised until they pass, which is the
#' selection mechanism of a reliability generalisation (Edelsbrunner, Simonsmeier &
#' Schneider 2025), and one a funnel plot cannot see.
#'
#' @param x the reported coefficients (alpha, omega, ICC...), on the coefficient scale.
#' @param cutoffs the cut-offs to examine.
#' @param width the width w of the two caliper windows, \eqn{[c - w, c)} and
#'   \eqn{[c, c + w)}.
#' @param cluster optional: a paper or sample identifier, one per value. The bootstrap then
#'   resamples clusters, since the coefficients of one paper (its subscales, its samples)
#'   are not independent. A value with a missing identifier is treated as its own cluster.
#' @param digits the precision the values are counted at: they are rounded to it first,
#'   as printed coefficients are.
#' @param n_boot bootstrap replicates (0 skips the bootstrap).
#' @param min_count the number of values in the two caliper windows below which the
#'   result is flagged as too thin to read.
#' @param min_clusters the number of clusters below which the cluster bootstrap is flagged
#'   as unreliable.
#'
#' @details
#' Without selection, the share of values in \eqn{[c, c + w)} among those in
#' \eqn{[c - w, c + w)} is not 1/2 when the density slopes through the cut-off, as it
#' does for reliability coefficients around 0.70 (most sit above). It is read off two
#' flanking windows, \eqn{[c - 3w, c - w)} and \eqn{[c + w, c + 3w)}, whose counts
#' \eqn{n_-} and \eqn{n_+} give a locally log-linear density, hence
#' \deqn{p_0 = \frac{1}{1 + (n_- / n_+)^{1/4}}}
#' (exact for an exponential density). \code{excess} is the observed share minus
#' \eqn{p_0}.
#'
#' \code{p_value} is the one-sided exact binomial test of the share against \eqn{p_0},
#' treating the values as independent and \eqn{p_0} as known. The bootstrap
#' re-estimates both in every replicate, resampling \code{cluster}s when given:
#' \code{excess_ci_lo} / \code{excess_ci_up} are its percentile interval and
#' \code{p_boot} the share of replicates with no excess.
#'
#' The test cannot tell:
#' \itemize{
#'   \item Why values bunch above a cut-off. Selective reporting, rounding up, a
#'   manual's value copied (induction), and a population of instruments revised until they
#'   pass all produce the same count.
#'   \item Anything with few values. The test needs tens of values in the windows, so
#'   it has little power in a single-instrument review. A window with fewer than
#'   \code{min_count} values is flagged in \code{note}, with a warning, and should not
#'   be read.
#'   \item A bias in the pooled estimate. The count is about the reported values,
#'   not about the weight they get or the pooled mean.
#'   \item Anything, when the flanking windows are empty: the density slope cannot then be
#'   estimated and \eqn{p_0} is \code{NA}.
#' }
#' Values printed with two decimals are counted where they are printed; a spreadsheet
#' that stores 0.80 as 0.8 does not change the count, since 0.8 rounds to 0.80.
#'
#' @return One row per cut-off: \code{cutoff}, \code{width}, \code{n_below},
#'   \code{n_above}, \code{share_above}, \code{n_flank_below}, \code{n_flank_above},
#'   \code{p0}, \code{excess}, \code{excess_ci_lo}, \code{excess_ci_up},
#'   \code{p_value}, \code{p_boot}, \code{n_values}, \code{n_clusters} and \code{note}.
#'
#' @references
#' Edelsbrunner, P. A., Simonsmeier, B. A., & Schneider, M. (2025). The Cronbach's alpha
#' of domain-specific knowledge tests before and after learning: A meta-analysis of
#' published studies. Educational Psychology Review, 37, 4.
#'
#' Gerber, A., & Malhotra, N. (2008). Do statistical reporting standards affect what is
#' published? Publication bias in two leading political science journals. Quarterly
#' Journal of Political Science, 3(3), 313-326.
#'
#' @export reliability_caliper
#' @examples
#' set.seed(1)
#' alphas <- round(stats::rbeta(300, 16, 4), 2)
#' reliability_caliper(alphas, cutoffs = 0.70, n_boot = 200)
reliability_caliper <- function(x, cutoffs = c(0.70, 0.80, 0.90), width = 0.02,
                                cluster = NULL, digits = 2, n_boot = 2000,
                                min_count = 10, min_clusters = 10) {
  x <- suppressWarnings(as.numeric(x))
  if (!(is.numeric(width) && length(width) == 1L && is.finite(width) && width > 0)) {
    stop("'width' must be one positive number.", call. = FALSE)
  }
  if (!is.null(cluster) && length(cluster) != length(x)) {
    stop("'cluster' must hold one identifier per value of 'x'.", call. = FALSE)
  }
  keep <- is.finite(x)
  x <- round(x[keep], digits)
  cl <- if (is.null(cluster)) seq_along(x) else as.character(cluster)[keep]
  # A value without a cluster identifier is its own cluster. split() dropped it from
  # every bootstrap replicate while it was counted in the windows, and all the missing
  # identifiers were counted as one cluster (audit 2026-10-07). A blank identifier is
  # missing, as in aggregate_df() and pool_arms().
  if (!is.null(cluster)) {
    no_id <- is.na(cl) | !nzchar(trimws(cl))
    cl[no_id] <- paste0(".no_cluster_", seq_len(sum(no_id)))
  }
  n_cl <- length(unique(cl))
  eps <- 1e-9
  counts <- function(v, c0) {
    c(below = sum(v >= c0 - width - eps & v < c0 - eps),
      above = sum(v >= c0 - eps & v < c0 + width - eps),
      lo2 = sum(v >= c0 - 3 * width - eps & v < c0 - width - eps),
      hi2 = sum(v >= c0 + width - eps & v < c0 + 3 * width - eps))
  }
  stat <- function(cn) {
    tot <- cn[["below"]] + cn[["above"]]
    p0 <- if (cn[["lo2"]] > 0 && cn[["hi2"]] > 0) 1 / (1 + (cn[["lo2"]] / cn[["hi2"]])^(1 / 4)) else NA_real_
    share <- if (tot > 0) cn[["above"]] / tot else NA_real_
    c(share = share, p0 = p0, excess = share - p0)
  }
  groups <- split(seq_along(x), cl)
  rows <- lapply(cutoffs, function(c0) {
    cn <- counts(x, c0)
    st <- stat(cn)
    tot <- cn[["below"]] + cn[["above"]]
    pv <- if (tot > 0 && is.finite(st[["p0"]])) {
      stats::binom.test(cn[["above"]], tot, p = st[["p0"]], alternative = "greater")$p.value
    } else NA_real_
    ci <- c(NA_real_, NA_real_); pb <- NA_real_
    if (n_boot > 0 && tot > 0 && is.finite(st[["p0"]])) {
      eb <- vapply(seq_len(n_boot), function(b) {
        idx <- unlist(groups[sample.int(length(groups), length(groups), replace = TRUE)],
                      use.names = FALSE)
        stat(counts(x[idx], c0))[["excess"]]
      }, numeric(1))
      eb <- eb[is.finite(eb)]
      if (length(eb) >= 0.5 * n_boot) {
        ci <- unname(stats::quantile(eb, c(0.025, 0.975)))
        pb <- mean(eb <= 0)
      }
    }
    notes <- character(0)
    if (tot < min_count) notes <- c(notes, sprintf("only %d values in the caliper windows", tot))
    if (!is.finite(st[["p0"]])) notes <- c(notes, "a flanking window is empty: no density null")
    if (n_boot > 0 && n_cl < min_clusters) {
      notes <- c(notes, sprintf("%d clusters: the bootstrap interval is not reliable", n_cl))
    }
    data.frame(cutoff = c0, width = width, n_below = cn[["below"]], n_above = cn[["above"]],
               share_above = st[["share"]], n_flank_below = cn[["lo2"]],
               n_flank_above = cn[["hi2"]], p0 = st[["p0"]], excess = st[["excess"]],
               excess_ci_lo = ci[1], excess_ci_up = ci[2], p_value = pv, p_boot = pb,
               n_values = length(x), n_clusters = n_cl,
               note = if (length(notes)) paste(notes, collapse = ", ") else "",
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  thin <- out$note != ""
  if (any(thin)) {
    warning(paste0("reliability_caliper(): too little information at cut-off(s) ",
                   paste(out$cutoff[thin], collapse = ", "), " (see 'note'): do not read ",
                   "the excess there."), call. = FALSE)
  }
  out
}
