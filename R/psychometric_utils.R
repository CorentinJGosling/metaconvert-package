#' Compute the reliability of a change score
#'
#' Computes the reliability of a change score from the reliability of one occasion and the
#' pre-post correlation of the observed scores. A change-score correlation is disattenuated
#' with this reliability, not with that of one occasion (see [es_disattenuate()]).
#'
#' @param reliability Reliability of one occasion, such as Cronbach's alpha or an ICC
#' @param r_pre_post Pre-post correlation of the observed scores
#'
#' @details
#' The formula assumes equal variances and equal reliabilities at the two occasions (Lord,
#' 1963, and Cronbach and Furby, 1970)
#' \deqn{rel_{change} = \frac{rel - r_{12}}{1 - r_{12}}}{rel_change = (rel - r_12) / (1 - r_12)}
#'
#' It is a special case of the general formula of Lord (1963). When the variances or the
#' reliabilities of the two occasions differ much, use the general formula.
#'
#' A negative result, when `r_pre_post` exceeds `reliability`, is impossible under classical
#' test theory and points to inconsistent inputs. It is returned with a warning, because
#' [es_disattenuate()] would give `NaN` with it.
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
#' A data frame with the reliability of the change score (`rel_change`)
#'
#' @examples
#' reliability_change_score(reliability = 0.85, r_pre_post = 0.60)
reliability_change_score <- function(reliability, r_pre_post) {
  # an input given as text or as a factor stops the call (lot 4 of 2.0.2)
  .numeric_inputs(c("reliability", "r_pre_post"), environment(), "reliability_change_score")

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


#' Compute a standard error of measurement
#'
#' @description
#' Computes the standard error of measurement (SEM) of one study, \eqn{SD \sqrt{1 - \rho}}{SD sqrt(1 - rho)},
#' with its standard error and 95% confidence interval, from the SD of the scores and a
#' reliability coefficient (ICC, alpha or omega). To pool SEMs across studies, use
#' `convert_df(measure = "sem")` and [sem_backtransform()].
#'
#' @param sd Standard deviation of the scores
#' @param icc Reliability coefficient of the scores, treated as an ICC. The formula holds for
#'   any reliability, but give an alpha or an omega as `reliability`, because the check on
#'   `icc_se` treats a coefficient given here as an absolute-agreement ICC
#' @param reliability An alpha or an omega, in place of `icc`. Supply one of the two
#' @param reliability_se Alias of `icc_se`
#' @param icc_se_scale Scale of `icc_se`, `"raw"` (the default, the scale of the
#'   coefficient) or `"bonett"` (the \eqn{\ln(1 - \rho)}{ln(1 - rho)} scale). With `"bonett"`, the
#'   standard error that [es_from_icc()], [es_from_cronbach_alpha()] or [es_from_omega()]
#'   return under their default scale can be passed as it is
#' @param n_sample Sample size. Without it, the standard error and the interval of the SEM
#'   are `NA`
#' @param icc_se Standard error of the reliability coefficient, optional. With it, the
#'   coefficient is treated as an estimate independent of `sd`, so leave it out when both
#'   come from the same sample (see Details)
#' @param n_measurements Number k of measurements behind the reliability, at least 2. For an
#'   alpha or an omega, set it to the number of items (`n_items`), because the residual then
#'   has \eqn{(n - 1)(k - 1)} degrees of freedom
#'
#'   For a test-retest or inter-rater ICC, k is the number of occasions or raters, and the
#'   default 2 is right. The SEM itself does not depend on k, except for an average-measures
#'   ICC (see Details)
#' @param icc_type Type of an ICC, as in [es_from_icc()], `"agreement"` (the default for a
#'   coefficient given as `icc`) or `"consistency"`. It sets the limit that the check on
#'   `icc_se` applies, and an average-measures type is converted first (see Details).
#'   Leave it out for an alpha or an omega given as `reliability`
#'
#' @details
#' ## Standard error of the SEM
#' The SEM is
#' \deqn{SEM = SD \times \sqrt{1 - ICC}}{SEM = SD x sqrt(1 - ICC)}
#' and its variance is computed in one of two ways.
#'
#' When `icc_se` is supplied, the ICC is treated as independent of the SD, and the delta
#' method gives
#' \deqn{Var(SEM) = \frac{SD^2}{4(1 - ICC)} \times Var(ICC) + (1 - ICC) \times Var(SD)}{Var(SEM) = SD^2 / (4 (1 - ICC)) x Var(ICC) + (1 - ICC) x Var(SD)}
#' with \eqn{Var(ICC) = icc\_se^2}{Var(ICC) = icc_se^2} and
#' \eqn{Var(SD) \approx SD^2 / (2(n-1))}{Var(SD) = SD^2 / (2 (n - 1)) approximately}. The
#' interval is the Wald interval, truncated at 0.
#'
#' When `icc_se` is not supplied, the ICC and the SD are taken to come from the same
#' sample, and the SEM is the residual root mean square of that sample. It has
#' \eqn{df = (n - 1)(k - 1)} degrees of freedom, with k = `n_measurements`, so
#' \deqn{Var(SEM) = \frac{SEM^2}{2(n-1)(k-1)}}{Var(SEM) = SEM^2 / (2 (n - 1) (k - 1))}
#' and the interval is the exact chi-square interval
#' \deqn{[SEM \sqrt{df / \chi^2_{0.975, df}},\; SEM \sqrt{df / \chi^2_{0.025, df}}]}{[SEM sqrt(df / chi2(0.975, df)), SEM sqrt(df / chi2(0.025, df))]}
#'
#' ## Absolute-agreement ICCs
#' For a consistency ICC(3,1), the second case is exact at leading order. For an
#' absolute-agreement ICC(2,1), the default of [es_from_icc()], \eqn{SD^2 (1 - ICC)} also
#' contains the systematic variance between raters or occasions.
#'
#' That variance rests on only k - 1 degrees of freedom, so the standard error and the
#' interval are too small, more so as n grows. They are best read as a lower bound on the
#' uncertainty.
#'
#' ## Alpha and omega
#' For an alpha or an omega taken from the same table as the SD, do not pass the `icc_se`
#' that [es_from_cronbach_alpha()] and [es_from_omega()] return. Set
#' `n_measurements = n_items` instead, although the strict model behind it is optimistic
#' for skewed items (see [es_from_sem()]).
#'
#' ## Average-measures ICCs
#' An average-measures type (`"ICC(2,k)"`, `"ICC(3,k)"`, `"average measures"`) is first
#' converted to a single-measurement ICC with the inverse Spearman-Brown formula, and
#' `icc_se` with it. The SD is then that of a single score, and the SEM that of a single
#' measurement.
#'
#' A label such as `"ICC(2,3)"` gives k when `n_measurements` is missing. Without k, or
#' when the label and `n_measurements` disagree, the result is `NA` with a warning.
#'
#' ## Checks
#' A warning says when `icc_se` looks like a standard error on a transformed scale. The
#' limit is the smaller of \eqn{1 - \rho}{1 - rho} and
#' \eqn{3 (1 - \rho) / \sqrt{n - 2}}{3 (1 - rho) / sqrt(n - 2)} when `n_sample` is known and
#' the coefficient is an alpha, an omega or a consistency ICC, and \eqn{1 - \rho}{1 - rho}
#' otherwise.
#'
#' An absolute-agreement ICC is checked against \eqn{1 - \rho}{1 - rho} only, because its
#' standard error stays large in any sample when raters differ systematically. The warning
#' can misfire when the reliability comes from a much smaller sample than `sd`, and the
#' value is always used as given.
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
#' A data frame with the SEM (`sem`), its standard error (`sem_se`) and the bounds of its
#' 95% confidence interval (`sem_ci_lo`, `sem_ci_up`)
#'
#' @examples
#' compute_sem(sd = 10, icc = 0.85, n_sample = 100)
compute_sem <- function(sd, icc, n_sample, icc_se, n_measurements = 2,
                        reliability, reliability_se, icc_se_scale = "raw", icc_type) {
  # an input given as text or as a factor stops the call (lot 4 of 2.0.2)
  .numeric_inputs(c("sd", "icc", "n_sample", "icc_se", "n_measurements", "reliability",
                    "reliability_se"), environment(), "compute_sem")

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
  # a size given as text or as a factor stops, naming the argument (jH-03 of the audit of
  # 2026-11-15, as in es_from_cronbach_alpha())
  if (!is.numeric(n_sample) && !is.logical(n_sample)) .size_or_na(n_sample)
  if (!is.numeric(n_measurements) && !is.logical(n_measurements)) .size_or_na(n_measurements)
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
  # icc == 1 exactly: the coherent degenerate case sem = 0, se = 0 in the same-sample regime
  # (a residual mean square of 0). With an external icc_se the delta variance has the factor
  # 1 / (1 - ICC), which has no finite value at 1 (an SE of 50 at 0.999999 for SD 10 and
  # icc_se 0.01): NA, not an SEM known exactly from a reliability given with an SE (hG-11 of
  # the broad audit of 59f8bb0).
  var_sem <- ifelse(!is.na(icc) & icc > 1, NA_real_,
                    ifelse(!is.na(icc) & icc == 1, ifelse(is.na(icc_se), 0, NA_real_),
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


#' Compute a smallest detectable change
#'
#' Computes the smallest detectable change (SDC) of one study, with a standard error and a
#' confidence interval. For an SDC derived from a pooled SEM, use [sem_backtransform()].
#'
#' @param sem Standard error of measurement
#' @param sem_se Standard error of the SEM (optional), to propagate its uncertainty
#' @param sem_ci_lo,sem_ci_up Bounds of the confidence interval of the SEM (optional), as
#'   returned by [compute_sem()]. When they are given, the interval of the SDC is this
#'   interval rescaled (see Details)
#' @param level Confidence level of the SDC, 0.95 by default (SDC95 or MDC95, z = 1.96).
#'   `0.90` gives the MDC90 (z = 1.645), and any level from 0.665 to 0.685 gives the MDC67
#'   of de Vet et al. (2011), \eqn{\sqrt{2} \times SEM}{sqrt(2) x SEM} with z = 1
#'
#'   The level scales the SDC, its standard error and the bounds of its interval, and the
#'   interval stays a 95% confidence interval. A level below 0.5 is an error
#'
#' @details
#' The SDC is the smallest change in scores that can be detected beyond measurement error at
#' the given confidence. With `sem_se`, its uncertainty is propagated
#' \deqn{SDC = z_{level} \sqrt{2} \times SEM \qquad SDC\_se = z_{level} \sqrt{2} \times SEM\_se}{SDC = z_level sqrt(2) x SEM,   SDC_se = z_level sqrt(2) x SEM_se}
#'
#' With `sem_ci_lo` and `sem_ci_up`, the interval of the SDC is that of the SEM multiplied
#' by the same constant, so it keeps the coverage of the SEM interval. Pass the whole result
#' of [compute_sem()], as in the example.
#'
#' A Wald interval rebuilt from `sdc_se` would cover less than its level in small samples,
#' because the sampling distribution of an SEM is skewed. Without an SEM interval, for
#' example for an SDC computed from a published SEM, the bounds are
#' \eqn{SDC \pm 1.96 \times SDC\_se}{SDC +/- 1.96 x SDC_se}, truncated at 0.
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
#' A data frame with the SDC (`sdc`), its standard error (`sdc_se`) and the bounds of its
#' 95% confidence interval (`sdc_ci_lo`, `sdc_ci_up`)
#'
#' @examples
#' sem_res <- compute_sem(sd = 10, icc = 0.85, n_sample = 100)
#' compute_sdc(sem = sem_res$sem, sem_se = sem_res$sem_se,
#'             sem_ci_lo = sem_res$sem_ci_lo, sem_ci_up = sem_res$sem_ci_up)
compute_sdc <- function(sem, sem_se, sem_ci_lo, sem_ci_up, level = 0.95) {
  # an input given as text or as a factor stops the call (lot 4 of 2.0.2)
  .numeric_inputs(c("sem", "sem_se", "sem_ci_lo", "sem_ci_up"), environment(), "compute_sdc")

  # a level below 0.5 is a critical value typed in place of the level, as .sdc_z() reads it
  # (maintainer, QH11 of the broad audit of 59f8bb0, hG-07)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level < 0.5 || level >= 1) {
    stop("`level` must be a single number of at least 0.5 and below 1", call. = FALSE)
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

#' Back-transform a pooled reliability coefficient
#'
#' @description
#' Maps reliability estimates, pooled or per study, from the analysis scale back to the
#' scale of the coefficient, with their confidence and prediction intervals. The bounds
#' are swapped where the scale requires it.
#'
#' Use it rather than `metafor::transf.iabt`. On the default scale of this package,
#' `transf.iabt` returns a pooled reliability of exactly 0 (see Details).
#'
#' @param x Estimates on the analysis scale, as a numeric vector, an `rma` or `rma.mv`
#'   object of metafor, or the output of `metafor::predict.rma()`. A fit with one
#'   between-study variance per level of a factor, such as `struct = "DIAG"`, or a
#'   location-scale model is refused, because it has no single prediction interval
#' @param ci_lo Lower confidence bounds on the analysis scale, ignored for an `rma` or
#'   `predict.rma` object
#' @param ci_up Upper confidence bounds on the analysis scale, ignored for an `rma` or
#'   `predict.rma` object
#' @param method Transformation that produced `x`, the value of `alpha_to_es`,
#'   `omega_to_es` or `icc_to_es` in [convert_df()]. One of `"bonett"` (the default),
#'   `"raw"`, `"hakstian_whalen"` or, for an ICC, `"fisher_tf"`
#' @param n_measurements Number k of measurements behind the ICCs, needed by
#'   `method = "fisher_tf"` only. One number for the pool (2 for a test-retest ICC), or
#'   one per estimate when `x` is numeric
#' @param pi_type How the prediction interval of a fit is built, passed to
#'   `predict(x, pi.type = )`. `"riley"` (the default) uses a t distribution, with k - 2
#'   degrees of freedom for an `rma` fit of k studies (Higgins, Thompson & Spiegelhalter,
#'   2009, and Riley et al., 2011)
#'
#'   `"default"` gives the interval of metafor, and its `"simple"` and `"t"` types are
#'   accepted too. The argument has no effect when `x` is numeric or the output of
#'   `predict()`
#'
#' @details
#' ## The Bonett scale
#' Under the default `"bonett"` scale, [convert_df()] returns
#' \eqn{T = \ln(1 - \rho)}{T = ln(1 - rho)}, so the coefficient is recovered with
#' \deqn{\rho = 1 - \exp(T)}{rho = 1 - exp(T)}
#'
#' This map is decreasing, so the upper bound on the T scale is the lower bound of the
#' reliability. This function swaps the bounds. A missed swap goes unnoticed, because the
#' interval still looks like an interval.
#'
#' ## Why not transf.iabt
#' `metafor::transf.iabt` computes \eqn{1 - \exp(-x)}{1 - exp(-x)} and sets negative inputs
#' to 0, because the `measure = "ABT"` of metafor stores \eqn{-\ln(1 - \rho)}{-ln(1 - rho)}.
#' This package follows Bonett (2002) and stores \eqn{+\ln(1 - \rho)}{+ln(1 - rho)}, with
#' the same standard errors and every sign opposite.
#'
#' For any coefficient between 0 and 1, the values of this package are negative, so
#' `transf.iabt` maps the whole pool to exactly 0 (with no error and no warning)
#'
#' ## Other scales
#' Under `"raw"` the analysis scale is already the scale of the coefficient, so the values
#' pass through and the bounds keep their order. The Hakstian-Whalen scale is stored in the
#' increasing orientation of metafor, so its bounds keep their order too.
#'
#' Under `"fisher_tf"`, for an ICC pooled on the Fisher scale, the inverse is
#' \eqn{\rho = (e^{2z} - 1)/(e^{2z} + k - 1)}{rho = (exp(2z) - 1)/(exp(2z) + k - 1)}. It is increasing, it needs the one k of the
#' pool, and at k = 2 it is `tanh()`.
#'
#' On this scale a prediction interval never falls below \eqn{-1/(k - 1)}. On the Bonett
#' scale it can, although no single-measurement ICC lies below that value.
#'
#' ## Negative values and small pools
#' A negative reliability is returned as computed, because a floor at 0 would hide an
#' extraction problem. A negative Cronbach's alpha is unusual but possible (with a negative
#' average covariance between items).
#'
#' For an `rma` fit, the prediction interval follows `pi_type`, a t distribution with
#' k - 2 degrees of freedom by default. With the 3 to 10 studies of a typical reliability
#' pool it is wide, and often uninformative below 5 studies (\eqn{t_1 = 12.7, t_2 = 4.3}{t_1 = 12.7, t_2 = 4.3}).
#'
#' Under `"riley"` metafor gives the t distribution the number of estimates minus 1 and
#' minus 1 per variance component, so k - 2 for an `rma` fit. An `rma.mv` fit with two
#' nested variances therefore has the number of estimates minus 3, and after `robust()` it
#' has the degrees of freedom of the robust test minus 1 per variance component.
#'
#' On the Bonett scale its lower bound can also fall below the range of the coefficient,
#' and it is returned as computed. With so few studies, report the observed range of the
#' coefficients instead.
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
#' A data frame with the reliability and its confidence interval (`reliability`,
#' `reliability_ci_lo`, `reliability_ci_up`). With an `rma` object or the output of
#' `predict.rma()` that has a prediction interval, `reliability_pi_lo` and
#' `reliability_pi_up` are added.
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
  # 2026-11-07), and NULL or two values refused on one line that names the argument (hX-04 of
  # the broad audit of 59f8bb0: an internal error of R)
  method <- .validate_choice_argument(method, "method",
                                      c("bonett", "raw", "hakstian_whalen", "fisher_tf"))
  pi_type <- .fold_choice(pi_type)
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
#   p_new   the probability for a NEW population, which adds the uncertainty of mu, under
#           the distribution of the prediction interval the same row returns: its SD
#           (pi.se) and its df (pi.ddf, normal when metafor gives none) are read from
#           predict(fit, pi.type = pi_type). k - 2 was right for an rma fit only: an rma.mv
#           fit takes one df off per variance component, and robust() starts from its own
#           df (jH-01 of the audit of 2026-11-15: 18 df beside an interval on 1.89, so a
#           threshold at the lower bound of the 95% interval gave 0.9999, not 0.975);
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
  pred <- try(stats::predict(fit, pi.type = pi_type), silent = TRUE)
  p_new <- rep(NA_real_, length(q))
  if (!inherits(pred, "try-error") && length(pred$pi.se) == 1L && is.finite(pred$pi.se) &&
      pred$pi.se > 0) {
    df <- if (is.null(pred$pi.ddf)) Inf else as.numeric(pred$pi.ddf)[1]
    z <- (q - mu) / as.numeric(pred$pi.se)
    if (!is.finite(df)) {
      p_new <- side(stats::pnorm(z))
    } else if (df > 0) {
      p_new <- side(stats::pt(z, df))
    }
  }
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

#' Describe the heterogeneity of a pooled reliability
#'
#' Reports what the heterogeneity of a reliability pool means in coefficient units. It gives
#' the spread of the true reliabilities and the share of populations in which the
#' coefficient reaches a threshold, with the pooled estimate and its confidence and
#' prediction intervals.
#'
#' @param x Intercept-only `metafor::rma()` or `rma.mv()` fit of reliability estimates from
#'   [convert_df()] (`measure = "alpha"`, `"omega"` or `"icc"`). The variances of nested
#'   random effects of an `rma.mv()` fit are added into one between-study variance
#' @param threshold Value to reach, on the scale of the coefficient (default 0.70, the
#'   COSMIN criterion for internal consistency and reliability)
#' @param method Scale of the estimates, as passed to `alpha_to_es`, `omega_to_es` or
#'   `icc_to_es`. `"bonett"` (the default), `"hakstian_whalen"`, `"raw"` or, for an ICC,
#'   `"fisher_tf"`
#' @param pi_type Prediction interval, as in [reliability_backtransform()]. `"riley"` (the
#'   default) uses a t distribution, with k - 2 degrees of freedom for an `rma` fit, and
#'   `"default"`, `"simple"` or `"t"` are those of metafor
#' @param n_measurements Number of measurements behind the ICCs, one number for the pool (2
#'   for a test-retest ICC). It is needed by `method = "fisher_tf"`, because the
#'   transformation depends on it
#'
#' @details
#' ## Three shares above the threshold
#' The three shares answer different questions and can disagree
#'
#' | Column | Share | Notes |
#' |---|---|---|
#' | `p_above` | Populations in which the true coefficient reaches the threshold | True values normal on the analysis scale (Mathur and VanderWeele, 2019). One extreme study inflates tau and lowers this share |
#' | `p_above_new` | Probability that a new population reaches it, with the uncertainty of the pooled mean | The distribution of the prediction interval returned on the same row (see `pi_type`) |
#' | `p_above_calibrated` | Calibrated study estimates at or above the threshold | No normality assumed, but steps of 1/k, so not to be read below about ten studies (Wang and Lee, 2019, and Mathur and VanderWeele, 2020) |
#'
#' The calibrated estimates are shrunk towards the pooled mean by
#' \eqn{\sqrt{\tau^2/(\tau^2 + v_i)}}{sqrt(tau^2 / (tau^2 + v_i))}, with the tau^2 of the fit. `MetaUtility::prop_stronger()`
#' re-estimates tau^2 (DerSimonian-Laird by default), so fit with `method = "DL"` to
#' reproduce its point estimate.
#'
#' `p_above_calibrated` is `NA` for an `rma.mv()` fit, and its confidence interval needs a
#' bootstrap (`MetaUtility::prop_stronger()`).
#'
#' None of the three is precise in a small pool, and `p_above_new` is pulled towards 0.5 by
#' the uncertainty of the pooled mean.
#'
#' ## Between-study SD
#' `tau` is the between-study SD on the analysis scale. `tau_reliability` carries it to the
#' coefficient scale by the delta method at the pooled value.
#'
#' | Scale | `tau_reliability` |
#' |---|---|
#' | `"bonett"` | \eqn{(1 - \rho)\tau}{(1 - rho) tau} |
#' | `"hakstian_whalen"` | \eqn{3(1 - T)^2\tau}{3 (1 - T)^2 tau}, with T the pooled value on that scale |
#' | `"raw"` | \eqn{\tau}{tau} |
#' | `"fisher_tf"` | \eqn{(1 - \rho)(1 + (k - 1)\rho)\tau \times 2/k}{(1 - rho) (1 + (k - 1) rho) tau x 2/k} |
#'
#' I-squared is not returned. On the Bonett scale the within-study variance does not depend
#' on the coefficient, so I-squared tracks the sample sizes rather than the heterogeneity
#' (see the Psychometrics vignette).
#'
#' ## Models refused
#' An `rma.mv()` fit with one between-study variance per level of a factor, such as
#' `struct = "DIAG"`, is refused, because each level then has its own distribution of true
#' values. So is a location-scale model (`rma()` with `scale`), because it gives each study
#' its own between-study variance.
#'
#' @return A data frame of one row with `k`, the back-transformed `reliability`,
#'   `reliability_ci_lo`, `reliability_ci_up`, `reliability_pi_lo`, `reliability_pi_up`,
#'   `tau`, `tau_reliability`, `threshold`, `p_above`, `p_above_new` and
#'   `p_above_calibrated`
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
#' @md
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
  # case and spaces folded (mM-01), NULL or two values refused on one line (hX-04)
  method <- .validate_choice_argument(method, "method",
                                      c("bonett", "raw", "hakstian_whalen", "fisher_tf"))
  pi_type <- .fold_choice(pi_type)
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


#' Compute the stratified alpha of a total score from its subscales
#'
#' Computes the internal consistency of a total score that is the sum of subscales, from the
#' alphas and SDs of the subscales and the SD of the total, all on one sample (Cronbach,
#' Schoenemann and McKie, 1965). Use it to check a reported total alpha, or in place of a
#' total alpha that a study did not report (marked as derived)
#' \deqn{\alpha_{strat} = 1 - \frac{\sum_j SD_j^2 (1 - \alpha_j)}{SD_{total}^2}}{alpha_strat = 1 - sum_j(SD_j^2 (1 - alpha_j)) / SD_total^2}
#'
#' @param alpha Alphas of the subscales, one per subscale and at least two
#' @param sd SDs of the subscale scores, in the same order
#' @param sd_total SD of the total score, the sum of the subscales, in the same sample
#' @param alpha_total Total alpha reported by the study, to compare (optional)
#' @param mean,mean_total Mean scores of the subscales and of the total (optional), to check
#'   that the means add up
#'
#' @details
#' ## Correlation between subscales
#' The variance of the total is the sum of the subscale variances plus twice the sum of their
#' covariances, so `sd_total` fixes these covariances. `mean_between_r` is the mean
#' correlation between subscales that it implies
#' \deqn{\frac{SD_{total}^2 - \sum_j SD_j^2}{2 \sum_{j<l} SD_j SD_l}}{(SD_total^2 - sum_j(SD_j^2)) / (2 sum_(j<l)(SD_j SD_l))}
#'
#' A total SD above the sum of the subscale SDs would need a correlation above 1, and the
#' function then returns `NA` with a warning. Such an SD usually comes from another sample
#' or table, or from a typing error.
#'
#' ## Reading the result
#' Stratified alpha treats the subscales as the strata of a multidimensional score. On a
#' scale with distinct subscales it is expected to sit a little above the alpha of all the
#' items together.
#'
#' A large gap either way, or an impossible `sd_total`, usually comes from an error in the
#' inputs. Typical causes are the SD of one table beside the alphas of another, the SD of a
#' subgroup, or a typing error.
#'
#' `alpha_stratified_lo` and `alpha_stratified_hi` are the values when every input moves by
#' half a unit of its last printed decimal. A reported total alpha inside this band cannot
#' be told apart from the stratified one.
#'
#' A value with a trailing zero, such as 0.90 or 3.0, counts one decimal less, so its band
#' is wider
#'
#' ## No standard error
#' `alpha_stratified_se` is always `NA`, because the sampling variance depends on the
#' covariances between the alphas and SDs of the subscales. These are estimated on the same
#' data and not reported, and treating them as independent would be wrong.
#'
#' To pool a stratified alpha in place of a missing total alpha, give it the standard error
#' that [es_from_cronbach_alpha()] computes from the n and the item count of the total. Mark
#' the row as derived, and check the pool without it.
#'
#' ## Means
#' With `mean` and `mean_total`, `mean_gap` is the reported total mean minus the sum of the
#' subscale means, and `mean_gap_rel` that gap over the sum.
#'
#' Pro-rating missing items allows a small gap. A large gap comes from a typing error or from
#' a total of another group, so the SDs of the row are suspect too.
#'
#' @return A data frame of one row with `n_subscales`, `alpha_stratified`,
#'   `alpha_stratified_lo`, `alpha_stratified_hi`, `alpha_stratified_se` (always `NA`),
#'   `mean_between_r`, `sd_total` and `sum_sd`. With `alpha_total` it adds `alpha_total`,
#'   `alpha_gap` (`alpha_stratified - alpha_total`) and `alpha_total_in_band`, and with the
#'   means `mean_total`, `mean_sum`, `mean_gap` and `mean_gap_rel`
#'
#' @references
#' Cronbach, L. J., Schoenemann, P., & McKie, D. (1965). Alpha coefficients for stratified
#' parallel tests. Educational and Psychological Measurement, 25(2), 291-312.
#'
#' @md
#' @export alpha_stratified
#' @examples
#' # six subscales and the total of one sample
#' alpha_stratified(alpha = c(0.78, 0.84, 0.83, 0.86, 0.75, 0.86),
#'                  sd = c(3.1, 4.9, 3.6, 4.4, 3.3, 5.0), sd_total = 20.2,
#'                  alpha_total = 0.95)
alpha_stratified <- function(alpha, sd, sd_total, alpha_total = NULL, mean = NULL,
                             mean_total = NULL) {
  # an input given as text or as a factor stops the call (lot 4 of 2.0.2)
  .numeric_inputs(c("alpha", "sd", "sd_total", "alpha_total", "mean",
                    "mean_total"), environment(), "alpha_stratified")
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
    # with the subscale SDs. An SD stored as a whole number is an SD printed without
    # decimals, so it moves by 0.5 (.print_pad()): .count_decimals() reads it as printed to
    # one decimal, a move of 0.05, and the band of SDs printed 3, 5, 4... was five times too
    # narrow (hG-04 of the broad audit of 59f8bb0, the rule of nD-01). The alphas keep
    # .count_decimals(): a coefficient stored as 0 or 1 is not printed without decimals.
    h <- function(v) 0.5 * 10^(-vapply(v, .count_decimals, integer(1)))
    lo <- strat(alpha - h(alpha), sd + .print_pad(sd), sd_total - .print_pad(sd_total))
    hi <- strat(pmin(alpha + h(alpha), 1), pmax(sd - .print_pad(sd), 0),
                sd_total + .print_pad(sd_total))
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


#' Check whether reported reliabilities bunch just above a cut-off
#'
#' Counts the reported coefficients just below and just above conventional cut-offs (0.70,
#' 0.80, 0.90). It extends the caliper test of Gerber and Malhotra (2008).
#'
#' The share above is compared with the share that the local density of the values
#' predicts, not with one half
#'
#' An excess just above a cut-off is the signature of selective reporting, of rounding up,
#' or of scales revised until they pass. A funnel plot cannot see this selection in a
#' reliability generalization (Edelsbrunner, Simonsmeier and Schneider, 2025).
#'
#' @param x Reported coefficients (alpha, omega, ICC...), on the scale of the coefficient
#' @param cutoffs Cut-offs to examine
#' @param width Width w of the two caliper windows, \eqn{[c - w, c)} and \eqn{[c, c + w)}
#' @param cluster Identifier of the paper or sample of each value (optional). The bootstrap
#'   then resamples clusters, because the coefficients of one paper are not independent. A
#'   value with a missing identifier is its own cluster
#' @param digits Precision at which the values are counted. They are rounded to it first, as
#'   printed coefficients are
#' @param n_boot Number of bootstrap replicates, 0 to skip the bootstrap
#' @param min_count Number of values in the two caliper windows below which the result is
#'   flagged as too thin to read
#' @param min_clusters Number of clusters below which the cluster bootstrap is flagged as
#'   unreliable
#'
#' @details
#' ## Expected share
#' Without selection, the share of values in \eqn{[c, c + w)} among those in
#' \eqn{[c - w, c + w)} is not 1/2 when the density slopes through the cut-off (as it does
#' around 0.70, where most reliabilities lie above the cut-off). This share is estimated from
#' two flanking windows, \eqn{[c - 3w, c - w)} and \eqn{[c + w, c + 3w)}.
#'
#' Their counts \eqn{n_-} and \eqn{n_+} give a locally log-linear density, and the formula
#' is exact for an exponential density. `excess` is the observed share minus \eqn{p_0}
#' \deqn{p_0 = \frac{1}{1 + (n_- / n_+)^{1/4}}}{p_0 = 1 / (1 + (n_- / n_+)^(1/4))}
#'
#' ## Tests
#' `p_value` is the one-sided exact binomial test of the share against \eqn{p_0}, with the
#' values taken as independent and \eqn{p_0} as known. The bootstrap re-estimates both in
#' every replicate, resampling the clusters when `cluster` is given.
#'
#' `excess_ci_lo` and `excess_ci_up` are its percentile interval, and `p_boot` the share of
#' replicates with no excess.
#'
#' ## What the test cannot tell
#' | Limit | Why |
#' |---|---|
#' | Why values bunch above a cut-off | Selective reporting, rounding up, a value copied from a manual and instruments revised until they pass all give the same count |
#' | Anything with few values | The test needs tens of values in the windows, so it has little power in a review of one instrument. Fewer than `min_count` values in the two windows together are flagged in `note` and in a warning |
#' | A bias of the pooled estimate | The count is about the reported values, not their weights or the pooled mean |
#' | Anything when a flanking window is empty | The slope of the density cannot be estimated, and \eqn{p_0} is `NA` |
#'
#' @return One row per cut-off, with `cutoff`, `width`, `n_below`, `n_above`,
#'   `share_above`, `n_flank_below`, `n_flank_above`, `p0`, `excess`, `excess_ci_lo`,
#'   `excess_ci_up`, `p_value`, `p_boot`, `n_values`, `n_clusters` and `note`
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
#' @md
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
