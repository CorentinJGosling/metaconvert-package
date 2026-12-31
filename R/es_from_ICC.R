#' Convert an intraclass correlation coefficient
#'
#' @description
#' Puts an ICC on the analysis scale chosen by `icc_to_es`. The default Bonett scale is
#' \eqn{\ln(1 - ICC)}{ln(1 - ICC)} (Bonett, 2002).
#'
#' The standard error comes from the reported standard error, then from the reported
#' interval, then from a formula in the sample size n and the number of measurements k.
#' For an absolute-agreement ICC (the default), this formula gives a standard error that is
#' too small when raters or occasions differ systematically (see Details).
#'
#' @param icc Intraclass correlation coefficient
#' @param n_sample Number of subjects
#' @param n_measurements Number of measurements or raters, k
#' @param icc_type Type of the ICC, `"agreement"` (the default) for an absolute-agreement
#'   ICC such as ICC(2,1), or `"consistency"` for a consistency ICC such as ICC(3,1).
#'   Labels from papers and software are recognized too, and an average-measures ICC is
#'   converted to a single-measurement ICC (see Details)
#' @param icc_se Standard error of the ICC, on the ICC scale. It takes precedence over the
#'   interval and the formula
#' @param icc_ci_lo,icc_ci_up Bounds of the 95% confidence interval of the ICC, on the ICC
#'   scale
#' @param icc_to_es Analysis scale, `"bonett"` (the default), `"raw"` or `"fisher_tf"`
#'   (see Details)
#' @param agreement_se What to do with the standard error that the formula gives an
#'   absolute-agreement ICC. `"compute"` (the default) returns it, and `"drop"` returns
#'   `NA` so that the row is not pooled. The estimate and a reported standard error are
#'   kept either way, and [convert_df()] offers the same choice as `icc_agreement_se`
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' ## Analysis scales
#' Three analysis scales are available through `icc_to_es`. The default, `"bonett"`,
#' analyses \eqn{T = \ln(1 - ICC)}{T = ln(1 - ICC)}, with the standard error of Bonett
#' (2002) and of Donner and Eliasziw (1987)
#' \deqn{T\_se = \sqrt{\frac{2 (1 + (k-1) ICC)^2}{k (k - 1)(n - 1)}}}{T_se = sqrt(2 (1 + (k - 1) ICC)^2 / (k (k - 1) (n - 1)))}
#'
#' `"raw"` analyses the ICC itself, with \eqn{1 - ICC} times that standard error.
#' `"fisher_tf"` analyses the Fisher transformation of an ICC with k measurements per
#' subject (Bhat & Beretvas, 2026)
#' \deqn{Z_F = \frac{1}{2} \ln\frac{1 + (k - 1) ICC}{1 - ICC}}{Z_F = ln((1 + (k - 1) ICC) / (1 - ICC)) / 2}
#' \deqn{Z\_se = \sqrt{\frac{1}{2}\left(\frac{1}{n - 1} + \frac{1}{n (k - 1)}\right)}}{Z_se = sqrt((1/(n - 1) + 1/(n (k - 1)))/2)}
#'
#' At k = 2 this transformation is \eqn{atanh(ICC)}, the one that version 1.0 of the
#' COSMIN user manual suggests for pooling ICCs (Mokkink et al., 2018). Its variance does
#' not depend on the ICC, and Bhat and Beretvas found it the most accurate weight for
#' pooling ICCs.
#'
#' For a consistency ICC, \eqn{Z_F} is half the logarithm of the ANOVA F ratio. Its exact
#' variance, \eqn{(\psi'((n - 1)/2) + \psi'((n - 1)(k - 1)/2))/4}{(psi'((n - 1)/2) + psi'((n - 1)(k - 1)/2))/4}
#' with \eqn{\psi'}{psi'} the trigamma function, then replaces the formula above.
#'
#' The Fisher estimate needs `n_measurements`. All the ICCs of a pool on this scale should
#' share one k, because [reliability_backtransform()] and [reliability_heterogeneity()] map
#' the pool back with one k.
#'
#' Only this scale keeps the back-transformed interval of a small pool above
#' \eqn{-1/(k - 1)}.
#'
#' ## Standard error
#' The standard error comes from `icc_se`, then from the confidence interval, then from
#' the formula. A study that reports "ICC 0.94, 95% CI 0.86 to 0.98" can therefore be
#' pooled without its sample size.
#'
#' The interval is transformed bound by bound, so an asymmetric interval keeps its shape.
#' A row with neither a standard error nor an interval, and without both `n_sample` and
#' `n_measurements`, keeps its estimate with `icc_se = NA`, and `summary()` does not pool
#' it.
#'
#' ## Absolute-agreement ICCs
#' The formula is exact at leading order for a consistency ICC(3,1). For an
#' absolute-agreement ICC(2,1), it assumes that raters or occasions do not differ
#' systematically.
#'
#' When they do, the estimator depends on a mean square between raters with only k - 1
#' degrees of freedom, and the standard error is too small. Coverage degrades as n grows,
#' because the computed standard error falls like \eqn{1/\sqrt{n}}{1/sqrt(n)} while the true sampling
#' error barely shrinks.
#'
#' Summary data do not report the rater variance, so no scale corrects this. Supply the
#' standard error or the interval of the study when it reports one.
#'
#' Otherwise `agreement_se = "drop"` excludes the row from the pool, for example in a
#' sensitivity analysis. The default `"compute"` is right when the raters are
#' exchangeable.
#'
#' ## Labels of `icc_type`
#' Case and punctuation are ignored, and a label may combine several terms. The model
#' (one-way, two-way random or two-way mixed) and the definition (absolute agreement or
#' consistency) are separate choices (McGraw & Wong, 1996), so a label is classified by its
#' definition.
#'
#' | Label | Treated as |
#' |---|---|
#' | `"ICC(2,1)"`, `"absolute agreement"`, `"two-way mixed, absolute agreement, single rater"` | Absolute agreement |
#' | `"ICC(3,1)"`, `"consistency"` | Consistency |
#' | A one-way model | Absolute agreement (its only definition) |
#' | A two-way model without its definition | Absolute agreement (the default), flagged |
#' | `"Two-Way Random, Average Measures"` | Absolute agreement of average measures |
#' | `"Two-Way Mixed, Average Measures"` | Consistency of average measures (the definition most often used with this model, Shrout & Fleiss, 1979) |
#' | A one-way and a two-way model in one label | Not recognized, flagged and treated as the default |
#' | `"average"`, `"ICC(2,k)"`, `"ICC(3,k)"`, `"ICC(k)"`, `"multiple raters"` (Koo & Li, 2016) | Average measures |
#' | `"ICC(2,3)"`, `"ICC 2,3"`, `"average of 3 raters"` | Average of 3 measurements, so k = 3 |
#'
#' ## Average-measures ICCs
#' An average-measures ICC describes the mean of k measurements. It is converted to a
#' single-measurement ICC with the inverse Spearman-Brown formula
#' \deqn{ICC_1 = \frac{ICC_k}{k - (k - 1) ICC_k}}{ICC_1 = ICC_k / (k - (k - 1) ICC_k)}
#'
#' The k of this formula is `n_measurements`, or the number in a label such as
#' `"ICC(2,3)"`. By definition this number counts the ratings averaged (Shrout & Fleiss,
#' 1979).
#'
#' Without k, or when the label and `n_measurements` give two numbers, the row is set to
#' `NA` with a warning. Entered as a single-measurement ICC, an ICC(2,k) would overstate
#' the reliability by up to ln(k) on the Bonett scale, while its standard error barely
#' changes.
#'
#' Before the conversion an average-measures estimate or limit can be below -1, and after
#' it a single-measurement ICC below the lowest value its k allows is set to `NA`. That
#' value is \eqn{-1/(k - 1)} for a consistency ICC.
#'
#' For an agreement ICC it is slightly lower when `n_sample` is given, and -1 without it
#'
#' ## Scale of the output
#' Under the default `icc_to_es = "bonett"`, the returned `icc` and `icc_se` are on the
#' \eqn{\ln(1 - ICC)}{ln(1 - ICC)} scale. The example below returns `icc = -1.609` for an
#' ICC of 0.80.
#'
#' To pass this `icc_se` to [compute_sem()], set `icc_se_scale = "bonett"` there and give
#' it the single-measurement ICC returned here, \eqn{1 - \exp(icc)}{1 - exp(icc)}. For an
#' average-measures ICC this differs from the value entered, because the returned ICC and
#' its standard error are those of a single measurement.
#'
#' @export es_from_icc
#'
#' @references
#' Bhat, B. H., & Beretvas, S. N. (2026). Meta-analytic pooling of intraclass correlation
#' coefficient estimates. Research Synthesis Methods, 17(5), 850-883.
#' doi:10.1017/rsm.2026.10077
#'
#' Bonett, D. G. (2002). Sample size requirements for estimating intraclass correlations
#' with desired precision. Statistics in Medicine, 21(9), 1331-1335.
#'
#' Donner, A., & Eliasziw, M. (1987). Sample size requirements for reliability studies.
#' Statistics in Medicine, 6(4), 441-448.
#'
#' Koo, T. K., & Li, M. Y. (2016). A guideline of selecting and reporting intraclass
#' correlation coefficients for reliability research. Journal of Chiropractic Medicine,
#' 15(2), 155-163.
#'
#' McGraw, K. O., & Wong, S. P. (1996). Forming inferences about some intraclass
#' correlation coefficients. Psychological Methods, 1(1), 30-46.
#'
#' Mokkink, L. B., Prinsen, C. A. C., Patrick, D. L., Alonso, J., Bouter, L. M., de Vet,
#' H. C. W., & Terwee, C. B. (2018). COSMIN methodology for systematic reviews of
#' Patient-Reported Outcome Measures (PROMs): user manual, version 1.0. Available from
#' www.cosmin.nl.
#'
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: uses in assessing rater
#' reliability. Psychological Bulletin, 86(2), 420-428.
#'
#' @md
#'
#' @return
#' A data frame with the ICC on the `icc_to_es` scale, its standard error and confidence
#' interval, and the inputs used
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab icc, returned as ln(1 - icc) under the default \code{icc_to_es = "bonett"}, as its Fisher z under \code{"fisher_tf"}\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab icc + (icc_se, or icc_ci_lo and icc_ci_up, or n_sample and n_measurements), and n_measurements under icc_to_es = "fisher_tf"\cr
#'  \tab \cr
#' }
#'
#' The column `icc_se_source` gives the source of the standard error (`"reported_se"`,
#' `"reported_ci"` or `"closed_form"`), and it is `NA` when there is none. A reported
#' interval is returned at its own bounds on the analysis scale (in reverse order on the
#' Bonett scale).
#'
#' @examples
#' es_from_icc(
#'   icc = 0.80, n_sample = 50, n_measurements = 2, icc_type = "agreement"
#' )
es_from_icc <- function(icc, n_sample, n_measurements, icc_type = "agreement",
                        icc_se, icc_ci_lo, icc_ci_up,
                        icc_to_es = "bonett",
                        agreement_se = "compute",
                        ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("icc", "n_sample", "n_measurements", "icc_se", "icc_ci_lo",
                        "icc_ci_up"), environment(), "es_from_icc")) {
    return(.route_empty(sys.function(), environment()))
  }

  # case and spaces folded, as convert_df() folds its options (Q5 of the audit of 2026-11-06),
  # and a vector or NULL refused on one line that names the option (hX-04 of the broad audit
  # of 59f8bb0: two values stopped on an internal error of R)
  agreement_se <- .validate_choice_argument(agreement_se, "agreement_se", c("compute", "drop"))
  icc_to_es <- .validate_choice_argument(icc_to_es, "icc_to_es", c("bonett", "raw", "fisher_tf"))

  len <- length(icc)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_measurements)) n_measurements <- rep(NA_real_, len)
  if (missing(icc_type)) icc_type <- rep("agreement", len)
  if (missing(icc_se)) icc_se <- rep(NA_real_, len)
  if (missing(icc_ci_lo)) icc_ci_lo <- rep(NA_real_, len)
  if (missing(icc_ci_up)) icc_ci_up <- rep(NA_real_, len)
  icc_type[is.na(icc_type)] <- "agreement"
  # a size given as text or as a factor stops, naming the argument, where it stopped on R's
  # own error (jH-03 of the audit of 2026-11-15, as in es_from_cronbach_alpha())
  if (!is.numeric(n_sample) && !is.logical(n_sample)) .size_or_na(n_sample)
  if (!is.numeric(n_measurements) && !is.logical(n_measurements)) .size_or_na(n_measurements)

  # See the note in es_from_cronbach_alpha(): `icc_type` was already recycled
  # here, but the numeric arguments were not, so a scalar `n_sample` or
  # `n_measurements` beside a vector of ICCs returned an NA standard error for
  # every row after the first while leaving the point estimates intact.
  rec <- function(v, nm) {
    if (length(v) == 1) return(rep(v, len))
    if (length(v) != len) {
      stop(paste0("The length of the '", nm, "' argument is incorrectly specified."))
    }
    v
  }
  n_sample       <- rec(n_sample, "n_sample")
  n_measurements <- rec(n_measurements, "n_measurements")
  icc_type       <- rec(icc_type, "icc_type")
  icc_se         <- rec(icc_se, "icc_se")
  icc_ci_lo      <- rec(icc_ci_lo, "icc_ci_lo")
  icc_ci_up      <- rec(icc_ci_up, "icc_ci_up")
  ci_level       <- rec(ci_level, "ci_level")
  p_ci <- .ci_p(ci_level)

  # A non-positive dispersion cannot be a standard error; a transposed interval is
  # the same interval (R/internal_guards.R), as for omega.
  icc_se <- .positive_or_na(icc_se)
  ci_lo  <- .ci_lower(icc_ci_lo, icc_ci_up)
  ci_up  <- .ci_upper(icc_ci_lo, icc_ci_up)

  # The k an ICC(a,b) label states (b, the number of ratings averaged) fills a blank
  # n_measurements, and a label that disagrees with n_measurements leaves the row without
  # an estimate (Q-P3-1 of the audit of 2026-11-06). Read on the raw label: convert_df()
  # does the same before it stores the column normalised, so its calls see no number here.
  lk <- .icc_k_from_label(icc_type, n_measurements)
  n_measurements[lk$filled] <- lk$label_k[lk$filled]
  k_clash <- lk$clash
  .icc_k_clash_warning(icc_type, n_measurements, k_clash)

  # the label warnings wait for can_step below, so that "converted" is said only of the rows
  # that are (mC-03 of the audit of 2026-11-07)
  icc_type_raw <- icc_type
  icc_type <- .normalise_icc_type(icc_type, warn = FALSE)
  avg <- .icc_is_average(icc_type)
  # Validate in the REPORTED units. An average-measures ANOVA ICC = 1 - MSE/MSR
  # and its F-derived limits can be arbitrarily negative. The [-1, 1] lower bound
  # belongs to single-measurement inputs, not to the value before Spearman-Brown.
  # Bounds above 1 remain refused, including the transform's far branch/pole.
  lower_bound <- ifelse(avg, -Inf, -1)
  ci_lo[!is.finite(ci_lo) | ci_lo < lower_bound | ci_lo > 1] <- NA_real_
  ci_up[!is.finite(ci_up) | ci_up < lower_bound | ci_up > 1] <- NA_real_

  # An average-measures ICC describes the mean of k measurements, so it is a
  # different estimand from the single-measurement ICC every other row in the pool
  # carries. Step it down with Spearman-Brown where k is known; where it is not,
  # leave the value alone and let the n_measurements guard below set the row to NA,
  # since a step-down cannot be guessed and pooling the un-stepped value is the error
  # this exists to stop. .validate_input_data() raises [INFO] on the stepped rows and
  # [INVALID] on the ones dropped for want of k.
  can_step <- avg & is.finite(icc) & is.finite(n_measurements) &
    n_measurements >= 2 & icc <= 1 & !k_clash
  .icc_type_warn(icc_type_raw, converted = can_step)
  .icc_no_k_warning(avg & is.finite(icc) & icc <= 1 & !k_clash &
                      !(is.finite(n_measurements) & n_measurements >= 2))
  if (any(can_step)) {
    k_s   <- n_measurements[can_step]
    rho_k <- icc[can_step]
    # The REPORTED uncertainty is on the average-measures scale too, so it has to
    # travel with the point estimate or the row ends up with an ICC(1) estimate
    # carrying an ICC(k) interval. Spearman-Brown is monotone increasing
    # (f'(x) = k / (k - (k-1)x)^2 > 0), so the CI bounds map straight through and
    # keep their order; a reported SE maps by that same derivative.
    icc_se[can_step] <- icc_se[can_step] * k_s / (k_s - (k_s - 1) * rho_k)^2
    ci_lo[can_step]  <- .icc_step_down(ci_lo[can_step], k_s)
    ci_up[can_step]  <- .icc_step_down(ci_up[can_step], k_s)
    icc[can_step]    <- .icc_step_down(rho_k, k_s)
  }
  # Report the estimand actually computed. A row that could not be stepped down is
  # NA'd below, so no un-stepped average value ever reaches the output.
  icc_type[avg] <- sub("_average$", "", icc_type[avg])
  if (any(avg & !can_step)) icc[avg & !can_step] <- NA_real_

  # The single-measurement ICC has a k-dependent lower bound, the one Tier-1's V41 reads
  # inside convert_df(): -1/(k - 1) for a consistency ICC, -1/(k - 1 - k/n) for an
  # absolute-agreement one when n is known (no bound beyond -1 otherwise). A direct call
  # never sees V41, and below the bound the closed-form SE carries (1 + (k - 1) rho),
  # which shrinks: icc = -0.8 at k = 3 took 18.8 times the weight of an ICC of 0.8
  # (2026-11-02). A stepped-down average-measures value always lies above the bound.
  k_fl <- suppressWarnings(as.numeric(n_measurements))
  n_fl <- suppressWarnings(as.numeric(n_sample))
  agr_fl <- !grepl("consistency", icc_type, fixed = TRUE)
  floor_icc <- ifelse(agr_fl,
                      ifelse(is.finite(n_fl) & (k_fl - 1 - k_fl / n_fl) > 0,
                             -1 / (k_fl - 1 - k_fl / n_fl), -1),
                      -1 / (k_fl - 1))
  below_floor <- is.finite(icc) & is.finite(k_fl) & k_fl >= 2 & is.finite(floor_icc) &
    icc < floor_icc
  if (any(below_floor)) icc[below_floor] <- NA_real_

  # icc_to_es was checked, folded, at the top

  # Forward transform and the delta map that carries a RAW-scale reported SE onto it.
  # Fisher's normalising transformation depends on k (Bhat & Beretvas 2026, eq. 2.9),
  # so both take the row's k: kv is only read under "fisher_tf".
  fisher <- identical(icc_to_es, "fisher_tf")
  kv <- suppressWarnings(as.numeric(n_measurements))
  fwd <- function(r, k = NULL) {
    if (identical(icc_to_es, "bonett")) return(log(1 - r))
    if (fisher) return(0.5 * log((1 + (k - 1) * r) / (1 - r)))
    r
  }
  se_map <- function(r, s, k = NULL) {
    if (identical(icc_to_es, "bonett")) return(s / (1 - r))
    if (fisher) return(s * k / (2 * (1 + (k - 1) * r) * (1 - r)))
    s
  }

  # These are single-measurement values after any step-down. |icc| > 1 is refused,
  # and icc = 1 has
  # no Bonett transform (log(0)) and a degenerate raw SE, so direct calls degrade to
  # NA instead of emitting Inf or NaN. n_sample and n_measurements are not part of
  # this test: they gate only the computed standard error (route 3 below), not the
  # point estimate, so a study reporting "ICC 0.94 (95% CI 0.86-0.98)" with no sample
  # size is usable rather than dropped whole.
  valid_es <- !is.na(icc) & icc >= -1 & icc < 1
  # On the Fisher scale k is part of the transform, and the ICC has to lie above
  # -1/(k - 1), where 1 + (k - 1) ICC vanishes: without a usable k the row has no
  # estimate on this scale (V46 names it), which is not the case on the other two.
  if (fisher) {
    valid_es <- valid_es & is.finite(kv) & kv >= 2 & icc > -1 / (kv - 1)
  }

  n <- length(icc)
  icc_es    <- rep(NA_real_, n)
  icc_es_se <- rep(NA_real_, n)
  icc_es[valid_es] <- fwd(icc[valid_es], kv[valid_es])

  # --- standard error, in order of preference -------------------------------
  # Mirrors es_from_omega(). The ordering is deliberate: for an agreement-type
  # ICC the computed (n, k) SE is a one-way approximation whose coverage runs
  # 0.825 at n = 20 down to 0.142 at n = 1000 (see the @details), so wherever the
  # study reported its own uncertainty that is the better source. For a
  # consistency ICC the computed SE is exact at leading order and route 3 is
  # reached whenever nothing was reported.

  # 1. reported SE, interpreted on the RAW ICC scale and delta-mapped
  from_se <- which(valid_es & !is.na(icc_se))
  if (length(from_se)) icc_es_se[from_se] <- se_map(icc[from_se], icc_se[from_se], kv[from_se])

  # 2. otherwise the reported CI, transformed at the BOUNDS so an asymmetric
  #    (e.g. bootstrap) interval maps correctly rather than being symmetrised
  #    first. A bound of exactly 1 has no log(1 - .) and is excluded on the
  #    Bonett scale only.
  ci_usable <- if (identical(icc_to_es, "raw")) {
    rep(TRUE, n)
  } else if (fisher) {
    ci_lo > -1 / (kv - 1) & ci_up < 1
  } else {
    ci_lo < 1 & ci_up < 1
  }
  # An interval of zero width gives no standard error, and must leave the place to the
  # closed form rather than take it, as a zero reported SE does, as es_from_sem() and
  # V63 inside convert_df() do (D-01, audit 2026-11-02).
  ci_usable <- ci_usable & is.finite(ci_lo) & is.finite(ci_up) & ci_up > ci_lo & !is.na(p_ci)
  ci_usable[is.na(ci_usable)] <- FALSE
  # ... and the interval has to contain its own point estimate. When it does not, one
  # of the three reported numbers is a transcription error and which one cannot be
  # inferred, so the contradiction must not be allowed to set the row's weight: refuse
  # the CI-derived SE and fall through to the closed form. Tier-1's V3 reports the same
  # condition, but only inside convert_df() and only by wide column name, so it never
  # reaches a direct call of this exported calculator (metaumbrella among them). Strict,
  # with no rounding allowance: the guard chooses between two SE sources rather than
  # destroying data, and where a study's own interval contradicts its own point estimate
  # the closed form is the better source. Both sides have already been stepped down for
  # an average-measures row, and Spearman-Brown is monotone for inputs <= 1, so containment
  # is tested on the scale actually returned.
  contains <- !is.na(icc) & !is.na(ci_lo) & !is.na(ci_up) & icc >= ci_lo & icc <= ci_up
  from_ci <- which(valid_es & is.na(icc_es_se) &
                     !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains)
  if (length(from_ci)) {
    icc_es_se[from_ci] <-
      abs(fwd(ci_up[from_ci], kv[from_ci]) - fwd(ci_lo[from_ci], kv[from_ci])) / (2 * qnorm(p_ci[from_ci]))
  }

  # 3. otherwise the closed-form (n, k) SE.
    # Bonett (2002) variance-stabilised SE of ln(1 - ICC) for a single-measure ICC.
    # For the two-way consistency ICC(3,1), deriving Var(ln(1 - ICC)) directly from
    # F0 = MSR / MSE (df = n - 1 and (n - 1)(k - 1)) gives
    # [(1 + (k - 1) * rho) / k]^2 * 2k / ((k - 1)(n - 1)), which reduces to the
    # expression below, and is confirmed by simulation for the consistency case. Note
    # that it is not independent of rho. For the two-way absolute-agreement ICC(2,1)
    # the same expression is only a one-way approximation that assumes negligible
    # between-rater variance; with sigma^2_rater > 0 the ICC(2,1) estimator depends
    # on MSC, which has k - 1 df, and this SE is anti-conservative (see the roxygen
    # details and the V31 informational flag). The exact ICC(2,1) variance needs the
    # rater-variance component, which summary data do not carry.
  from_nk <- which(valid_es & is.na(icc_es_se) &
                     !is.na(n_sample) & n_sample > 1 &
                     !is.na(n_measurements) & n_measurements >= 2)
  if (length(from_nk)) {
    rho <- icc[from_nk]
    ns  <- n_sample[from_nk]
    k   <- n_measurements[from_nk]
    bonett_transformed_se <- sqrt(
      2 * (1 + (k - 1) * rho)^2 / (k * (k - 1) * (ns - 1))
    )
    icc_es_se[from_nk] <- if (identical(icc_to_es, "bonett")) {
      bonett_transformed_se
    } else if (fisher) {
      # Bhat & Beretvas eq. 2.10 with j = n subjects and N = nk measurements:
      # v = (1/(j - 1) + 1/(N - j)) / 2, free of the ICC, a large-sample variance. For a
      # consistency ICC(3,1), (1 + (k - 1) ICC)/(1 - ICC) is MSR/MSE exactly, so
      # Z_F = ln(F)/2 with F/F0 ~ F(n - 1, (n - 1)(k - 1)), and its exact variance is
      # (trigamma((n - 1)/2) + trigamma((n - 1)(k - 1)/2))/4 (Var(ln X) for an F
      # variate). The large-sample form was 8% too small at n = 10, k = 2 (D-08, audit
      # 2026-11-02; decided by the maintainer, Q5). The agreement ICC keeps eq. 2.10:
      # its estimator is not a function of MSR/MSE alone. A stepped-down ICC(3,k) is
      # the same F ratio, and its type is "consistency" here.
      v_f <- 0.5 * (1 / (ns - 1) + 1 / (ns * (k - 1)))
      cons <- icc_type[from_nk] %in% "consistency"
      v_f[cons] <- (trigamma((ns[cons] - 1) / 2) +
                      trigamma((ns[cons] - 1) * (k[cons] - 1) / 2)) / 4
      sqrt(v_f)
    } else {
      (1 - rho) * bonett_transformed_se
    }
  }
  # Under agreement_se = "drop", an absolute-agreement row keeps the SE it was given
  # (routes 1 and 2) but not the one route 3 computed for it. That one is the one-way
  # approximation whose measured coverage is 0.825 at n = 20, 0.654 at n = 50, 0.295 at
  # n = 200 and 0.142 at n = 1000 with rater variance half the non-subject budget
  # (0.929 / 0.898 / 0.780 / 0.419 at a fifth; study 10a), degrading as studies get bigger
  # because ICC(2,1) inherits MSC's k - 1 df while the reported SE shrinks like 1/sqrt(n).
  # The row keeps its point estimate and is dropped from the pool by summary() rather
  # than entering it with up to 47x too much weight.
  #
  # icc_type has already had any "_average" suffix stripped, so a stepped-down
  # ICC(2,k) is covered here too, being computed with the same approximation.
  #
  # The default is "compute", here and in convert_df(). es_from_icc() is an exported
  # calculator, and tests_save/checked/test-icc.R pins the shared proxy SE as a
  # documented convention ("this test pins the documented proxy behaviour, it does
  # not certify the agreement variance"), so refusing to compute inside the route
  # would overturn that pin and change every direct caller, including metaumbrella.
  # Declining to pool an untrustworthy variance is an analysis decision, which is why
  # the switch is exposed on convert_df() as icc_agreement_se. A blank icc_type resolves
  # to agreement, so a "drop" default would unpool every ICC row without its own SE or
  # CI, whatever its true type.
  if (identical(agreement_se, "drop") && length(from_nk)) {
    drop_i <- from_nk[.icc_is_agreement(icc_type[from_nk])]
    if (length(drop_i)) icc_es_se[drop_i] <- NA_real_
  }

  # Name the SE's provenance. info_used stays "icc" (it is the route name the
  # hierarchy selects on); this column says which of the three regimes set the
  # weight, which the output otherwise did not reveal.
  icc_se_source <- rep(NA_character_, n)
  icc_se_source[from_nk] <- "closed_form"
  icc_se_source[from_ci] <- "reported_ci"
  icc_se_source[from_se] <- "reported_se"
  icc_es_se <- .positive_or_na(icc_es_se)
  icc_se_source[is.na(icc_es_se)] <- NA_character_

  # The interval: a REPORTED interval is handed back at its own bounds, mapped
  # through the forward transform (which is decreasing on the Bonett scale, so the
  # bounds swap). It used to be collapsed to one SE and rebuilt symmetrically
  # about the estimate, so "0.85 (0.74-0.92)" came back as 0.76-0.94: an interval
  # the study never reported, and its asymmetry -- the one thing a bootstrap or
  # F-based ICC interval carries that the SE does not -- thrown away. The width
  # is unchanged (the SE is still read from it), so summary()'s A6 does not fire.
  # Where a reported SE sits beside a reported CI, the SE is the weight and the CI
  # is still handed back: if they disagree that is the study's disagreement, and
  # A6 reports it. Without a usable reported interval the Wald form is built as
  # before.
  icc_ci_lo <- icc_es - qnorm(0.975) * icc_es_se
  icc_ci_up <- icc_es + qnorm(0.975) * icc_es_se
  hand_back <- valid_es & !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains &
    p_ci %in% .975 &
    !is.na(icc_es_se)
  if (any(hand_back)) {
    lo_t <- fwd(ci_lo[hand_back], kv[hand_back]); up_t <- fwd(ci_up[hand_back], kv[hand_back])
    icc_ci_lo[hand_back] <- pmin(lo_t, up_t)
    icc_ci_up[hand_back] <- pmax(lo_t, up_t)
  }

  result <- data.frame(
    icc = icc_es,
    icc_se = icc_es_se,
    icc_ci_lo = icc_ci_lo,
    icc_ci_up = icc_ci_up,
    n_sample = n_sample,
    n_measurements = n_measurements,
    icc_type = icc_type,
    icc_se_source = icc_se_source,
    info_used = "icc"
  )

  return(result)
}


# Normalise icc_type to one of 'agreement' / 'consistency'.
#
# One definition, called from three places: es_from_icc() (the route), convert_df()
# (which normalises the stored column before validation) and the V31 check in
# internal_flags.R. If any of them used bare string equality on the raw cell instead,
# the rows that get the anti-conservative agreement SE would largely not be the rows
# warned about it: of the ten spellings that resolve to 'agreement', only the two
# already spelled exactly 'agreement' would match. Two places independently deciding
# what 'agreement' means is how such a check rots.
#
# The key keeps digits ([^a-z0-9], not [^a-z]). Stripping them makes the 'icc21' and
# 'icc31' map entries unreachable: every ICC(2,1) / ICC(3,1) / icc21 spelling
# collapses to the key 'icc', misses the map, and falls through to the 'agreement'
# default, so a consistency ICC entered as 'ICC(3,1)' is relabelled as agreement with
# a warning calling it unrecognised. The shared SE is unaffected, being one formula
# for both types, so the cost is a wrong estimand label and a spurious V31 on
# consistency rows rather than a wrong number.
#
# Idempotent, like .normalise_omega_type(): convert_df() normalises the column and
# es_from_icc() normalises again, so every output must also be a valid input.
#
# Average-measures levels are a separate axis, not aliases. icc_type carries two
# independent facts: the model (absolute agreement versus consistency) and the unit
# (a single measurement versus the mean of k). Without the second, 'average',
# 'ICC(2,k)' and 'icc2k' would be unrecognised, warn, and fall back to 'agreement',
# so an average-measures value would be computed as if it were single-measures. The
# SE ratio stays near 1 (1.05-1.39x), so nothing downstream looks wrong, while the
# point estimate is off by up to 1.9 log units:
#
#   k    ICC_avg   true ICC_1   es (wrong)   es (right)   error
#   2    0.90      0.8182       -2.3026      -1.7047      -0.598
#   5    0.90      0.6429       -2.3026      -1.0296      -1.273
#   10   0.95      0.6552       -2.9957      -1.0647      -1.931
#
# The four *_average levels are resolved by es_from_icc(), which steps them down
# with Spearman-Brown and reports the single-measures level it actually computed.
# The spellings .normalise_icc_type() resolves, keyed on the cell lower-cased with
# everything but [a-z0-9] removed. Hoisted out of the function so that
# .icc_type_unrecognised() -- which convert_df() uses to flag a label that resolves
# only through the 'agreement' fallback -- reads the same table.
.icc_type_map <- c(
    agreement = 'agreement', absoluteagreement = 'agreement',
    icc21 = 'agreement', absolute = 'agreement',
    agree = 'agreement', icc2 = 'agreement',
    consistency = 'consistency', icc31 = 'consistency',
    consistent = 'consistency', icc3 = 'consistency',
    # average-measures. A bare 'average' does not say which definition, so it takes the
    # package default (agreement), exactly as a bare NA does. 'ICC(k)' is not one of these:
    # it is McGraw & Wong's one-way average-measures ICC, read with the codes below (mC-06,
    # and kC-05 of the audit of 2026-11-07b: beside a two-way model it is a contradiction).
    average = 'agreement_average', averagemeasures = 'agreement_average',
    averagemeasure = 'agreement_average', avg = 'agreement_average',
    mean = 'agreement_average', icc2k = 'agreement_average',
    agreementaverage = 'agreement_average',
    absoluteagreementaverage = 'agreement_average',
    icc3k = 'consistency_average', consistencyaverage = 'consistency_average',
    # psych::ICC()'s six row labels. The one-way forms (ICC1 / ICC1k, "raters
    # absolute") are the case where the shared one-way SE is exact rather than an
    # approximation; they take the agreement model, as the package default does.
    singleratersabsolute = 'agreement', singlerandomraters = 'agreement',
    singlefixedraters = 'consistency',
    averageratersabsolute = 'agreement_average',
    averagerandomraters = 'agreement_average',
    averagefixedraters = 'consistency_average',
    # Shrout-Fleiss / McGraw-Wong codes: ICC(1), ICC(1,1), ICC(1,k), ICC1, ICC1k,
    # ICC(A,1), ICC(C,1), ICC(A,k), ICC(C,k), and McGraw & Wong's one-way average-measures
    # ICC(k), the twin of their ICC(1) (mC-06 of the audit of 2026-11-07: the comment above
    # announced it and the key was missing, so an ICC(k) was pooled un-stepped)
    icc1 = 'agreement', icc11 = 'agreement', icc1k = 'agreement_average',
    icck = 'agreement_average',
    icca1 = 'agreement', iccc1 = 'consistency',
    iccak = 'agreement_average', iccck = 'consistency_average',
    # The one-way model charges rater differences to error, as absolute agreement does
    # (psych's ICC1 above), and has no consistency form (McGraw & Wong 1996, case 1;
    # Koo & Li 2016, table 3), so its name fixes the definition. The two-way model names
    # do not: see .icc_type_twoway below.
    oneway = 'agreement', onewayrandom = 'agreement', onewayrandomeffects = 'agreement'
)

# Names of a two-way model. The model (two-way random, two-way mixed) and the definition
# (absolute agreement, consistency) are two separate axes: both definitions exist, with
# the same formulas, under both models (McGraw & Wong 1996, cases 2A/3A and 2/3; Koo & Li
# 2016, table 3, which recommends a two-way mixed, absolute-agreement ICC for test-retest
# designs). These names used to be read as Shrout & Fleiss's convention (random ->
# agreement, mixed -> consistency), so 'Two-Way Mixed, Absolute Agreement' was refused as a
# contradiction and an average-measures ICC so labelled was not stepped down (D-02 of the
# audit of 2026-11-02, 6 of 6 SPSS labels and 4 of Koo & Li's 10 forms unread). A model
# name now carries no definition: beside a part that names one, that part decides, and a
# label naming a two-way model and no definition is left unread (the default applies and
# V49 names the cell), since either definition can be computed under either model. The
# Shrout & Fleiss codes ICC(2,1) / ICC(3,1) keep their documented reading.
.icc_type_twoway <- c("twoway", "twowayrandom", "twowayrandomeffect", "twowayrandomeffects",
                      "twowayrandommodel", "twowayrandomeffectsmodel",
                      "twowaymixed", "twowaymixedeffect", "twowaymixedeffects",
                      "twowaymixedmodel", "twowaymixedeffectsmodel")

# The model axis, between the one-way model and the two-way ones (QF = A of the audit of
# 2026-11-07b, kC-05). The one-way codes and names fix the definition (agreement, see the map),
# while a two-way model name carries none (D-02), so the two never contradicted each other on the
# definition axis and a cell naming both models was read as the one-way code's agreement in
# silence: 'ICC(k), two-way mixed' gave agreement_average where 'two-way mixed, average' is read as
# consistency under Q1 and flagged. .icc_type_parse() leaves a cell naming both models unread (V49),
# as it does a cell naming two definitions. Keys naming the one-way model: McGraw & Wong's ICC(1) /
# ICC(k), Shrout & Fleiss's ICC(1,1) / ICC(1,k) (and ICC(1,b), keyed icc1k), psych::ICC()'s one-way
# rows, the one-way names. Keys naming a two-way model: the names above, the Shrout & Fleiss codes of
# cases 2 and 3, McGraw & Wong's ICC(A,.) / ICC(C,.) (cases 2, 2A, 3, 3A) and psych's two-way rows.
.icc_type_oneway <- c("icc1", "icc11", "icc1k", "icck", "singleratersabsolute",
                      "averageratersabsolute", "oneway", "onewayrandom", "onewayrandomeffects")
.icc_type_twoway_codes <- c("icc2", "icc21", "icc2k", "icc3", "icc31", "icc3k", "icca1", "iccc1",
                            "iccak", "iccck", "singlerandomraters", "singlefixedraters",
                            "averagerandomraters", "averagefixedraters")

# Cells that say the type was not reported take the package default, like a blank
# cell, and raise no V49: the extractor recorded a fact (the paper does not say), not
# an unreadable label. COLIVE's dropdown writes 'non precise' (audit 2026-09-27: V49
# fired on 18 of its 36 ICCs for this cell alone). The list, .label_blank_keys, is
# shared with the other label normalisers since lot 3 (R/internal_labels.R); it is read
# at call time, so the order in which the two files are sourced does not matter.

# Parts of a compound label that state only the unit (one measurement or the mean of
# k), not the model. A bare 'average' still resolves on its own through the map
# (default model), but inside 'consistency - average measures' it must not bring the
# default model with it and contradict the part that names the model.
# Koo & Li (2016) write the unit 'single rater/measurement' and 'multiple
# raters/measurements', which the split on '/' leaves as 'single rater' + 'measurement'
# and 'multiple raters' + 'measurements' (D-03 of the audit of 2026-11-02: none of their
# ten forms was read). 'mean of the raters' or 'average of 3 raters' is read by
# .icc_type_unit_re below.
.icc_type_unit_only <- c(average = "average", averagemeasures = "average",
                         averagemeasure = "average", averagemeasurement = "average",
                         averagemeasurements = "average", avg = "average", mean = "average",
                         multiple = "average", multipleraters = "average",
                         multiplerater = "average", multiplemeasurements = "average",
                         multiplemeasurement = "average", multiplemeasures = "average",
                         multipleratings = "average", multipleratersmeasurements = "average",
                         single = "single", singlemeasure = "single",
                         singlemeasures = "single", singlerater = "single",
                         singleraters = "single", singlemeasurement = "single",
                         singlemeasurements = "single", singlerating = "single",
                         singleratermeasurement = "single")
# The words that name what an ICC is computed over (raters, judges, measurements, occasions):
# read by the unit pattern below and by .icc_code_canon(), which leaves a code followed by one
# of them unrewritten.
.icc_rater_words <- paste0("raters?|judges?|observers?|measurements?|measures?|ratings?|",
                           "occasions?|trials?|scores?")
.icc_type_unit_re <- paste0("^(average|mean|avg)of(the)?([0-9]+|k)?(", .icc_rater_words, ")$")
# A code whose second term is followed by a word of .icc_rater_words before any closing
# parenthesis: 'ICC 2, 3 raters', 'ICC(2, 3 raters)', 'ICC(2; 3 raters)', 'ICC 2 (3 raters)',
# 'ICC(2) 3 raters', 'ICC 2 3 raters', 'ICC 2: 3 raters', 'ICC_2_3_raters', 'ICC 3 (2
# measurements)'. Its number can be the count of raters of a single-measures ICC(2) as well as
# the b of ICC(2,3), so the cell is unread (V49) and the ICC is not stepped down (QE = B of the
# audit of 2026-11-07b, kC-04, which rewrote only the comma spelling without parentheses; jC-02
# and QJ25 of the audit of 2026-11-15 for the others, read as ICC(2,k) with k = 3 and stepped
# down 0.90 -> 0.75 in silence). One rule for every spelling: .icc_type_parse() leaves such a
# cell unread before any reading. A code whose parentheses close after its second term
# ('ICC(2,3)', 'ICC(2,3) raters') is the code, as Shrout and Fleiss write it, and is read, and
# so is a code written as one token ('ICC2k raters', the label psych::ICC() prints).
.icc_rater_code_re <- paste0("(?i)(?<![a-z0-9])icc[^a-z0-9]*[123ac][^a-z0-9]+([0-9]+|k)",
                             "(?![a-z0-9])[^a-z0-9)]*(", .icc_rater_words, ")(?![a-z0-9])")
# The unit a part of a compound label names, NA when it names none.
.icc_type_unit_of <- function(p) {
  u <- unname(.icc_type_unit_only[p])
  u[is.na(u) & grepl(.icc_type_unit_re, p)] <- "average"
  u
}
# Map keys that name a single measurement explicitly, as opposed to naming the model
# only ('agreement'), so that 'ICC(2,1) - average measures' is a contradiction.
.icc_type_explicit_single <- c("icc21", "icc31", "icc11", "icc1", "icca1", "iccc1",
                               "icc2", "icc3", "singleratersabsolute",
                               "singlerandomraters", "singlefixedraters")
# Parts that carry no information ('ICC - agreement').
.icc_type_neutral <- c("icc", "iccs", "intraclasscorrelation",
                       "intraclasscorrelationcoefficient", "model", "type",
                       "measurement", "measurements", "rater", "raters")

# Accents are folded before the non-alphanumerics go, so an accented French 'non
# precise' keys as 'nonprecise' rather than losing its accented letters. The accented
# letters are built from their code points so that this file stays ASCII.
.icc_accented <- intToUtf8(c(0xe0, 0xe2, 0xe4, 0xe1, 0xe9, 0xe8, 0xea, 0xeb, 0xed, 0xee,
                             0xef, 0xf3, 0xf4, 0xf6, 0xfa, 0xf9, 0xfb, 0xfc, 0xe7, 0xf1))
.icc_type_key <- function(raw) {
  s <- tolower(trimws(as.character(raw)))
  s <- chartr(.icc_accented, "aaaaeeeeiiiooouuuucn", s)
  gsub('[^a-z0-9]', '', s)
}

# Where a compound label splits: ' - ' (or an en dash), '/', ';', '|', and a comma
# outside parentheses.
.icc_type_split <- paste0("\\s+-\\s+|\\s+", intToUtf8(0x2013), "\\s+|/|;|\\||,(?![^(]*\\))")

# A Shrout-Fleiss or McGraw-Wong code written without its parentheses or with a semicolon
# ('ICC2,3', 'ICC 2,3', 'ICC(2;3)', 'ICC 3,1 consistency') is rewritten 'ICC(2,3)' before the
# cell is split, so that the comma or semicolon between its two terms does not cut the code
# in two (mC-05 of the audit of 2026-11-07: 'ICC2,3' was split into 'ICC2', a
# single-measurement code, and '3', unread, while 'ICC(2,3)' and 'ICC 2 3' were read as
# ICC(2,k) with k = 3). Only the punctuation changes, so the key of the cell is the same.
# A code whose second term is followed by a word naming raters, judges, measurements or
# occasions ('ICC 2, 3 raters', 'ICC(2, 3 raters)') is left unread by .icc_type_parse() before
# this rewriting is read (.icc_rater_code_re, QE = B and QJ25), so the rewriting needs no
# exception of its own.
.icc_code_canon <- function(raw) {
  s <- as.character(raw)
  # with its parentheses ('ICC(2;3)')
  s <- gsub(paste0("(?i)(?<![a-z0-9])icc\\s*\\(\\s*([123ac])\\s*[,;]\\s*([0-9]+|k)\\s*\\)?",
                   "(?![a-z0-9])"), "ICC(\\1,\\2)", s, perl = TRUE)
  # without them ('ICC2,3', 'ICC 2;3')
  gsub("(?i)(?<![a-z0-9])icc\\s*([123ac])\\s*[,;]\\s*([0-9]+|k)\\s*\\)?(?![a-z0-9])",
       "ICC(\\1,\\2)", s, perl = TRUE)
}

# TRUE for a cell that says the type was not reported (see .label_blank_keys), and for
# a cell of punctuation only ('?', '-'), which says the same (E-15, audit 2026-11-02):
# convert_df() then stores it as a blank, as it does 'not reported'.
.icc_type_is_blank <- function(x) {
  raw <- as.character(x)
  key <- .icc_type_key(raw)
  !is.na(raw) & (key %in% .label_blank_keys | (nzchar(trimws(raw)) & !nzchar(key)))
}

# TRUE for a key that one of the tables reads: a definition or a code (the map), a
# two-way model, a unit, or a part that carries no information.
.icc_type_known_key <- function(p) {
  p %in% names(.icc_type_map) || p %in% .icc_type_twoway || !is.na(.icc_type_unit_of(p)) ||
    p %in% c(.icc_type_neutral, .label_blank_keys)
}

# A Shrout-Fleiss or McGraw-Wong code with a numeric k, ICC(a,b) with b > 1, read from its
# three words ('icc', a, b): the mean of b ratings, so the average-measures form of a
# ('ICC(2,3)' is ICC(2,k), 'ICC(C,3)' is ICC(C,k)). Three words exactly, so 'ICC(2,1) 3
# raters' is not read as ICC(2,13). NA for anything else. b is the number of ratings the
# ICC averages (Shrout & Fleiss 1979 write ICC(2,4) for the mean of their four judges), so
# it is the k of the step-down: .icc_type_parse() returns it, and it fills a blank
# n_measurements or, beside a different one, leaves the row without an estimate (the
# maintainer's decision on Q-P3-1 of the audit of 2026-11-06, 2026-11-07).
.icc_type_code_k <- function(w) {
  if (length(w) != 3L || w[1] != "icc" || !w[2] %in% c("1", "2", "3", "a", "c") ||
      !grepl("^[0-9]+$", w[3]) || as.numeric(w[3]) < 2) return(NA_character_)
  paste0("icc", w[2], "k")
}

# The number of measurements a key of the unit table states ('averageof3raters' -> "3"),
# "" when it states none ('averagemeasures', 'averageofkraters') or a number below 2.
.icc_type_key_num <- function(p) {
  num <- ifelse(grepl(.icc_type_unit_re, p), sub(.icc_type_unit_re, "\\3", p), "")
  bad <- !grepl("^[0-9]+$", num)
  bad[!bad] <- as.numeric(num[!bad]) < 2
  num[bad] <- ""
  num
}

# The number a part of a label (or a group of its words) states, kept only when the text
# writes it as a whole number standing alone: one run of digits, equal to the number the key
# gives. The key drops the punctuation, so 'average of 2-3 raters' keys as
# 'averageof23raters' and read k = 23 (25 for 'mean of 2.5 raters', 1015 for 'average of
# 10-15 raters'), which filled a blank n_measurements or clashed with the one entered (mC-01
# of the audit of 2026-11-07). A range or a decimal states no k: the label still reads as
# average measures, and n_measurements gives k.
.icc_type_num_alone <- function(num, text) {
  runs <- regmatches(text, gregexpr("[0-9]+", text))[[1]]
  if (length(num) == 1L && !is.na(num) && nzchar(num) && length(runs) == 1L &&
      identical(runs, num)) num else ""
}

# Read a part of a label word by word (C-02 of the audit of 2026-11-06). A label whose words
# were separated by spaces only ('consistency ICC', 'ICC(3,k) consistency', 'two-way mixed
# consistency single measures') was unread although the tables hold every word, while 'ICC
# - consistency' was read: the punctuation decided. The words (.label_words(), digits kept)
# are cut, from left to right, into groups of at most six words that a table holds ('two
# way mixed' is one model, 'average measures' one unit, 'ICC(3,k)' one code), the longest
# group first, going back to a shorter one when the rest of the words cannot be read
# ('absolute agreement average' is a key, but 'absolute agreement' + 'average measures'
# reads the whole of 'absolute agreement average measures'). Every word has to be read: a
# word the tables do not hold ('mixed' alone, 'retest') leaves the cell unread, as before.
# Returns the keys of the groups, NULL when the words cannot all be read (or are more than
# twenty, which no label is). Each key is named by the number of measurements its group
# states ('ICC(2,3)' -> "3", 'average of 4 raters' -> "4"), "" when it states none.
.icc_type_words <- function(part) {
  w <- .label_words(part, digits = TRUE)[[1]]
  n <- length(w)
  if (!n || n > 20L) return(NULL)
  dead <- rep(FALSE, n + 1L)              # positions from which the rest cannot be read
  seg <- function(i) {
    if (i > n) return(character(0))
    if (dead[i]) return(NULL)
    for (j in seq.int(min(n, i + 5L), i)) {
      g <- paste(w[i:j], collapse = "")
      known <- .icc_type_known_key(g)
      hit <- if (known) g else .icc_type_code_k(w[i:j])
      if (!is.na(hit)) {
        rest <- seg(j + 1L)
        if (!is.null(rest)) {
          num <- if (known) {
            .icc_type_num_alone(.icc_type_key_num(g), paste(w[i:j], collapse = " "))
          } else w[j]
          return(c(stats::setNames(hit, num), rest))
        }
      }
    }
    dead[i] <<- TRUE
    NULL
  }
  seg(1L)
}

# Parse icc_type cells: `out`, the map's level (NA where the label cannot be read), and
# `model_only`, TRUE where the cell names a two-way model and no definition, read or not.
#
# The whole cell is tried first. Otherwise a compound label is split into its parts
# (on ' - ', '/', ';', '|' and on commas outside parentheses, so 'ICC(2, 1)' stays
# whole) and every part is read on its own, word by word when the part is not a key of
# its own (.icc_type_words): the model from the parts that name one, the unit from the
# parts that name one. The label resolves when every part is known and neither axis
# contradicts itself, so 'agreement - ICC(2,1)' is agreement, 'consistency - ICC(C,k)'
# consistency_average and 'Two-Way Mixed Effects, Consistency, Average Measures'
# consistency_average, while 'agreement - ICC(3,1)' (or 'agreement ICC(3,1)') names two
# models and stays unread (V49). Before this, COLIVE's own dropdown labels ('agreement -
# ICC(2,1)', 'consistency - ICC(3,1)') were unreadable because the key glued them into
# one word (audit 2026-09-27: V49 on 36 of 36 ICCs). Since the audit of 2026-11-02 (D-02,
# D-03), a two-way model name names no definition, so 'Two-Way Mixed, Absolute Agreement,
# Average Measures' is agreement_average; Koo & Li's unit words are read.
#
# A two-way model named with the average unit and no definition ('Two-Way Random, Average
# Measures', the SPSS label without its type) is read, so that the ICC is stepped down:
# Spearman-Brown is the same under both definitions (C-01 of the audit of 2026-11-06, Q4 of
# the maintainer; the rule of S6 had thrown the unit away with the definition). The
# definition taken is agreement_average, the default, for a two-way random model, and
# consistency_average for a two-way mixed one (Q1 of the audit of 2026-11-07, mC-04). The
# cell keeps model_only = TRUE, which V49 and the route warning read to say that the
# definition is missing. A two-way model alone, or with the single unit, stays unread (the
# default applies and V49 names it), so that 'two-way mixed' is never read as agreement in
# silence. A code without its parentheses ('ICC 2,3') is rewritten 'ICC(2,3)' before the
# split (mC-05).
#
# `k` is the number of measurements a resolved average-measures label states, the b of
# ICC(a,b) or the 3 of 'average of 3 raters' (NA when it states none, or states a range or a
# decimal, 'average of 2-3 raters', mC-01), and `k_conflict`
# names the numbers of a label that states two different ones ("3 and 4"), NA otherwise.
.icc_type_parse <- function(x) {
  raw <- as.character(x)
  key <- .icc_type_key(raw)
  out <- unname(.icc_type_map[key])
  model_only <- rep(FALSE, length(raw))
  k <- rep(NA_real_, length(raw))
  k_conflict <- rep(NA_character_, length(raw))
  skip <- c(.icc_type_neutral, .label_blank_keys)
  todo <- which(is.na(out) & !is.na(raw) & nzchar(key) & !key %in% .label_blank_keys)
  # a code followed by a number and a word naming raters or measurements is unread, in
  # every spelling (QE = B, QJ25; see .icc_rater_code_re)
  todo <- setdiff(todo, which(grepl(.icc_rater_code_re, raw, perl = TRUE)))
  # a code without its parentheses ('ICC 2,3') is rewritten before the split (mC-05)
  rawp <- .icc_code_canon(raw)
  for (j in todo) {
    parts <- strsplit(rawp[j], .icc_type_split, perl = TRUE)[[1]]
    pk <- .icc_type_key(parts)
    keys <- character(0)
    known <- TRUE
    for (i in seq_along(pk)) {
      if (!nzchar(pk[i]) || pk[i] %in% skip) next
      if (.icc_type_known_key(pk[i])) {
        keys <- c(keys, stats::setNames(
          pk[i], .icc_type_num_alone(.icc_type_key_num(pk[i]), parts[i])))
        next
      }
      w <- .icc_type_words(parts[i])
      if (is.null(w)) {
        known <- FALSE
        break
      }
      keys <- c(keys, w)
    }
    keys <- keys[!keys %in% skip]
    if (!known || !length(keys)) next
    # `model` collects the definition (agreement / consistency) each part names; a
    # two-way model name names none (.icc_type_twoway)
    model <- character(0)
    unit <- character(0)
    twoway <- FALSE
    mixed <- FALSE          # a two-way mixed model is named ...
    not_mixed <- FALSE      # ... and a two-way random one (or a bare 'two-way')
    # the model axis (kC-05): a cell naming the one-way model and a two-way one is unread
    if (any(keys %in% .icc_type_oneway) &&
        any(keys %in% c(.icc_type_twoway, .icc_type_twoway_codes))) next
    for (p in keys) {
      u <- .icc_type_unit_of(p)
      if (!is.na(u)) {
        unit <- c(unit, u)
      } else if (p %in% .icc_type_twoway) {
        twoway <- TRUE
        if (startsWith(p, "twowaymixed")) mixed <- TRUE else not_mixed <- TRUE
      } else {
        v <- .icc_type_map[[p]]
        model <- c(model, sub("_average$", "", v))
        if (grepl("_average$", v)) unit <- c(unit, "average")
        else if (p %in% .icc_type_explicit_single) unit <- c(unit, "single")
      }
    }
    if (length(unique(model)) > 1L || length(unique(unit)) > 1L) next
    if (twoway && !length(model)) {
      # a two-way model and no definition: either definition is computed under it
      model_only[j] <- TRUE
      if (!"average" %in% unit) next
      # With average measures the cell is read, so that it is stepped down. The definition
      # most often computed under a two-way mixed model is consistency (Shrout & Fleiss's
      # ICC(3,k); SPSS's MODEL(MIXED) defaults to TYPE(CONSISTENCY)), the reason Q-P3-2 left
      # 'two-way mixed, single measures' unread: such a cell is consistency_average (Q1 of
      # the audit of 2026-11-07, mC-04), which the Fisher-scale variance, V31, V43 and
      # icc_agreement_se = "drop" read. A two-way random (or bare two-way) model takes the
      # default definition, agreement; a cell naming both models keeps the default too.
      if (mixed && !not_mixed) model <- "consistency"
    }
    m <- if (length(model)) model[1] else "agreement"
    out[j] <- if ("average" %in% unit) paste0(m, "_average") else m
    nums <- names(keys)
    nums <- unique(if (is.null(nums)) character(0) else nums[!is.na(nums) & nzchar(nums)])
    if ("average" %in% unit && length(nums) == 1L) k[j] <- as.numeric(nums)
    if ("average" %in% unit && length(nums) > 1L) k_conflict[j] <- paste(nums, collapse = " and ")
  }
  list(out = out, model_only = model_only, k = k, k_conflict = k_conflict)
}

# The k a label states, set against n_measurements (Q-P3-1 of the audit of 2026-11-06,
# decided by the maintainer on 2026-11-07). The b of ICC(a,b) is by definition the number
# of ratings averaged (Shrout & Fleiss 1979; McGraw & Wong 1996 write ICC(A,k) / ICC(C,k)),
# so it is the k of the Spearman-Brown step-down and of the design: it fills a blank
# n_measurements (`filled`). Beside a different n_measurements, or in a label that states two
# numbers, the two entries contradict each other on the very number the step-down uses
# (an ICC_k of 0.90 is 0.75 at k = 3 and 0.82 at k = 2) and nothing says which is wrong:
# `clash`, and the row gives no estimate (the rule of V7 and of S1). Called on the raw
# label, before it is normalised (normalising loses the number).
# @return list: k (n_measurements filled from the label), label_k, filled, clash,
#   label_txt (the number or numbers the label states, for a message)
.icc_k_from_label <- function(icc_type, n_measurements) {
  pr <- .icc_type_parse(icc_type)
  kk <- suppressWarnings(as.numeric(n_measurements))
  if (length(kk) == 1L && length(pr$k) > 1L) kk <- rep(kk, length(pr$k))
  fill <- is.finite(pr$k) & is.na(kk)
  clash <- (is.finite(pr$k) & !is.na(kk) & kk != pr$k) | !is.na(pr$k_conflict)
  kk[fill] <- pr$k[fill]
  list(k = kk, label_k = pr$k, filled = fill, clash = clash,
       label_txt = ifelse(!is.na(pr$k_conflict), pr$k_conflict, as.character(pr$k)))
}

# One warning for the direct calls whose icc_type label and n_measurements disagree.
.icc_k_clash_warning <- function(icc_type, n_measurements, clash, what = "ICC") {
  if (!any(clash)) return(invisible(NULL))
  i <- which(clash)
  kk <- if (length(n_measurements) == 1L) rep(n_measurements, length(clash)) else n_measurements
  desc <- paste0("'", as.character(icc_type)[i], "' with n_measurements = ",
                 ifelse(is.na(kk[i]), "blank", as.character(kk[i])))
  warning(paste0(
    "The number of measurements an average-measures icc_type label names disagrees with ",
    "n_measurements, or the label names two (row(s) ", paste(i, collapse = ", "), ": ",
    paste(unique(desc), collapse = "; "), "). Which one is right cannot be told, so the ",
    what, " is not converted to a single measurement and is set to NA. Correct the label ",
    "or n_measurements."), call. = FALSE)
}

# Resolve icc_type cells to the map's levels, NA where the label cannot be read.
.icc_type_resolve <- function(x) {
  .icc_type_parse(x)$out
}

# TRUE where a non-blank icc_type cell matches none of the known spellings.
# convert_df() normalises with warn = FALSE (the route's own warning would fire once
# per route call), and used to relabel such a cell as single-measures agreement in
# silence: an ICC(2,k) entered as psych's 'Average_random_raters' was pooled
# un-stepped, and a consistency ICC under an unknown label collected the agreement-only
# V31 note while V43 never saw the mix (AUDIT-2026-09-07). A cell saying the type was
# not reported is not unrecognised: it is a blank.
.icc_type_unrecognised <- function(x) {
  raw <- as.character(x)
  key <- .icc_type_key(raw)
  !is.na(raw) & nzchar(key) & !key %in% .label_blank_keys & is.na(.icc_type_resolve(raw))
}

# TRUE where a cell names a two-way model (and possibly a unit) without the definition,
# e.g. 'two-way mixed' or 'Two-Way Random, Average Measures' (D-02, audit 2026-11-02),
# whether the cell is unread ('two-way mixed') or read through its average unit
# ('Two-Way Random, Average Measures' is agreement_average since C-01 of the audit of
# 2026-11-06). For a message that names the missing definition (V49, the route warning).
.icc_type_model_only <- function(x) {
  .icc_type_parse(x)$model_only
}

.normalise_icc_type <- function(x, warn = TRUE, converted = NULL) {
  raw <- as.character(x)
  pr <- .icc_type_parse(raw)
  if (isTRUE(warn)) .icc_type_warn(raw, pr, converted)
  out <- pr$out
  out[is.na(out)] <- 'agreement'
  out
}

# The two warnings of a direct call on icc_type cells: an unreadable label, and a label that
# names a two-way model and average measures but not the definition, read with the
# definition taken. `converted`, when given, says per row whether the route stepped the ICC
# down: the warning says "converted" only of those rows (mC-03 of the audit of 2026-11-07:
# it said so of rows the route set to NA for want of k, or for a k that disagrees with the
# label, which their own warnings name). convert_df() normalises with warn = FALSE: V49 says
# it there.
.icc_type_warn <- function(raw, pr = .icc_type_parse(raw), converted = NULL) {
  raw <- as.character(raw)
  key <- .icc_type_key(raw)
  out <- pr$out
  bad <- which(is.na(out) & !is.na(raw) & nzchar(key) & !key %in% .label_blank_keys)
  if (length(bad)) {
    warning(paste0(
      "Unrecognised icc_type value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'agreement'. Recognised values are 'agreement' and ",
      "'consistency' (case-insensitive; 'ICC(2,1)' / 'ICC(3,1)' / 'absolute ",
      "agreement' are also accepted), plus the average-measures forms 'average' / ",
      "'ICC(2,k)' / 'ICC(3,k)', and compound labels whose parts agree, such as ",
      "'agreement - ICC(2,1)' or 'two-way mixed effects, consistency, single rater'. ",
      "A two-way model name alone ('two-way random', 'two-way mixed') does not say ",
      "which definition was used: add 'absolute agreement' or 'consistency'."), call. = FALSE)
  }
  # A two-way model named with the average unit and no definition is read so that it is
  # stepped down (C-01 of the audit of 2026-11-06), as consistency under a two-way mixed
  # model and as the default, agreement, otherwise (Q1 of the audit of 2026-11-07), and the
  # missing definition is still said. One warning per definition taken and per fate.
  mo <- which(!is.na(out) & pr$model_only)
  if (!length(mo)) return(invisible(NULL))
  conv <- if (is.null(converted)) rep(NA, length(raw)) else as.logical(converted)
  if (length(conv) == 1L) conv <- rep(conv, length(raw))
  for (d in c("consistency_average", "agreement_average")) {
    for (cv in c(TRUE, FALSE, NA)) {
      i <- mo[out[mo] == d & (if (is.na(cv)) is.na(conv[mo]) else conv[mo] %in% cv)]
      if (!length(i)) next
      warning(paste0(
        "icc_type value(s) '", paste(unique(raw[i]), collapse = "', '"),
        if (d == "consistency_average") paste0(
          "' name the two-way mixed model and average measures but not the definition: read ",
          "as a consistency ICC of average measures, the definition usually computed under a ",
          "two-way mixed model") else paste0(
          "' name the two-way model and average measures but not the definition: read as an ",
          "absolute-agreement ICC of average measures, the default definition"),
        if (isTRUE(cv)) ", and converted to a single-measurement ICC" else "",
        ". Add 'absolute agreement' or 'consistency' to the label."), call. = FALSE)
    }
  }
  invisible(NULL)
}

# TRUE when the route runs inside convert_df(). There, Tier 1 names an average-measures ICC
# that has no k (an [INVALID] scoped to the measures that read the ICC), and every route runs
# whatever the measure analysed, so a route warning would also reach runs that do not
# analyse ICCs. convert_df() sets the flag on entry and restores it on exit (as it does for
# the tetrachoric switch), so do.call() and metaConvert:: calls are covered. The flag lives in an
# environment of this file, not in .mcv_notices: the provenance of the simulation studies follows
# every name a function reads, and .mcv_notices would tie the ICC studies to the conversion formulas.
.icc_notices <- new.env(parent = emptyenv())
.icc_inside_convert_df <- function() {
  isTRUE(get0("in_convert_df", envir = .icc_notices, ifnotfound = FALSE))
}

# The warning of a direct call on average-measures rows that have no usable k, so the route
# returns NA for them (mC-03 of the audit of 2026-11-07: es_from_icc() and
# es_from_sd_reliability() said nothing else, while compute_sem() warned). `arg` is the
# argument that carries k in the function called, `what` what is set to NA.
.icc_no_k_warning <- function(no_k, arg = "n_measurements", what = "ICC") {
  if (!any(no_k) || .icc_inside_convert_df()) return(invisible(NULL))
  warning(paste0(
    "An average-measures ICC needs ", arg, " (2 or more), the number of measurements it ",
    "averages, to be converted to a single-measurement ICC: ", what, " set to NA for row(s) ",
    paste(which(no_k), collapse = ", "), "."), call. = FALSE)
}


# TRUE for the absolute-agreement family, single- or average-measures. V31 keys on
# this: after a Spearman-Brown step-down an ICC(2,k) row is computed with the SAME
# one-way agreement SE approximation, so it needs the same note.
.icc_is_agreement <- function(type) {
  type %in% c('agreement', 'agreement_average')
}


# TRUE for the average-measures forms, i.e. the value describes the mean of k
# measurements rather than one.
.icc_is_average <- function(type) {
  type %in% c('agreement_average', 'consistency_average')
}


# Spearman-Brown, inverted: recover the single-measurement ICC from an
# average-of-k ICC.  ICC_k = k*ICC_1 / (1 + (k-1)*ICC_1)  =>
.icc_step_down <- function(rho_k, k) {
  # The map is a Mobius transform with a pole at rho_k = k/(k-1), where the denominator
  # vanishes and the value is genuinely undefined.
  #
  # What is refused is not the pole alone, and not the whole far branch either, but an
  # OUTPUT that is not an ICC: the result is a single-measurement correlation, so it has
  # to land in [-1, 1]. That test never bites on an in-range argument -- the denominator
  # is >= 1 for any rho_k <= 1 and k >= 2, so |rho_1| <= |rho_k| <= 1 -- and it leaves the
  # legitimate far branch alone, where the transform is still its own exact inverse
  # (k = 10, rho_1 = -0.2 gives rho_k = 2.5 and back, pinned in
  # tests/testthat/test-reliability-generalization.R). What it does catch is the case the
  # CI-bound guard in es_from_icc() exists for: an impossible bound just past the pole
  # (1.20 at k = 10) maps to -1.5, a sign-flipped value that would otherwise go on to set
  # the row's standard error. The two layers agree rather than duplicate -- the route
  # refuses the bound by column, this refuses the arithmetic by range, and a direct
  # caller of the helper gets the same protection.
  denom <- k - (k - 1) * rho_k
  out <- rho_k / denom
  out[!is.na(out) & (!is.finite(out) | abs(out) > 1)] <- NA_real_
  out
}
