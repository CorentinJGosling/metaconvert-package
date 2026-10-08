#' Convert an intraclass correlation coefficient (ICC) into an effect size measure
#'
#' Puts an ICC on the analysis scale chosen by \code{icc_to_es}. The default is the
#' transformed scale of Bonett (2002), \eqn{\ln(1 - ICC)}, called the Bonett scale
#' below. The standard error is taken, in this order, from the reported standard
#' error, the reported confidence interval, or a formula in the sample size n and
#' the number of measurements k (the \eqn{(n, k)} formula). For an
#' absolute-agreement ICC, the default \code{icc_type}, that formula gives a standard
#' error that is too small when raters or occasions differ systematically, and more
#' so as n grows. No transformation corrects it. Supply the study's own standard
#' error or interval when it reports one (see Details).
#'
#' @param icc intraclass correlation coefficient value
#' @param n_sample total sample size (number of subjects)
#' @param n_measurements number of measurements or raters
#' @param icc_type ICC type: \code{"agreement"} (default) for ICC(2,1), two-way random
#'   effects, absolute agreement; \code{"consistency"} for ICC(3,1), two-way mixed
#'   effects, consistency. Matching ignores case and punctuation, so
#'   \code{"ICC(2,1)"}, \code{"absolute agreement"} and \code{"two-way random"} are
#'   read as the first, and \code{"ICC(3,1)"} and \code{"two-way mixed"} as the second.
#'   Average-measures types (\code{"average"}, \code{"ICC(2,k)"}, \code{"ICC(3,k)"})
#'   are also accepted, and are converted to a single-measurement ICC (see Details).
#' @param icc_se standard error of the ICC, on the natural (raw ICC) scale. Optional.
#'   When supplied, it takes precedence over the \eqn{(n, k)} formula.
#' @param icc_ci_lo lower bound of the 95% confidence interval of the ICC (natural scale)
#' @param icc_ci_up upper bound of the 95% confidence interval of the ICC (natural scale)
#' @param icc_to_es method used to compute the effect size from ICC: \code{"bonett"}
#'   (default), \code{"raw"} or \code{"fisher_tf"} (Fisher's normalising transformation,
#'   see Details).
#' @param agreement_se what to do with the standard error computed from n and k for
#'   an absolute-agreement ICC. \code{"compute"} (default) returns it. \code{"drop"}
#'   returns \code{NA} instead, so that the row is left out of the pool, for example in
#'   a sensitivity analysis. The effect size, and any standard error that the study
#'   reported, are kept. See Details for why this standard error is too small.
#'   \code{\link{convert_df}} offers the same choice as \code{icc_agreement_se}.
#'   Consistency ICCs are unaffected.
#'
#' @details
#' 1. When \code{icc_to_es = "bonett"} (default), the Bonett (2002) transformation
#' is applied:
#' \deqn{T(ICC) = \ln(1 - ICC)}
#' with the leading-order sampling variance of the one-way random model, which is
#' also that of the two-way consistency model (Bonett, 2002; Donner & Eliasziw, 1987):
#' \deqn{T\_se = \sqrt{\frac{2 (1 + (k-1) ICC)^2}{k (k - 1)(n - 1)}}}
#'
#' 2. When \code{icc_to_es = "raw"}, the raw ICC is used and its standard error
#' is obtained by the delta method (\eqn{(1 - ICC)} times the transformed-scale SE).
#'
#' 3. When \code{icc_to_es = "fisher_tf"}, Fisher's normalising transformation of an ICC
#' with k measurements per subject is used (Bhat & Beretvas 2026, eq. 2.9-2.10, with the
#' subjects as the clusters, \eqn{j = n}, and the k measurements as the cluster members,
#' \eqn{N = nk}):
#' \deqn{Z_F = \frac{1}{2} \ln\frac{1 + (k - 1) ICC}{1 - ICC}}
#' \deqn{Z\_se = \sqrt{\frac{1}{2}\left(\frac{1}{n - 1} + \frac{1}{n (k - 1)}\right)}}{Z_se = sqrt((1/(n - 1) + 1/(n (k - 1)))/2)}
#' At \eqn{k = 2}, the test-retest case, \eqn{Z_F = atanh(ICC)}, the z of the COSMIN
#' manual, with the variance \eqn{\frac{1}{2}(1/(n - 1) + 1/n)} in place of
#' \eqn{1/(n - 3)}. The variance does not depend on the ICC (a variance-stabilising
#' transformation), and Bhat and Beretvas found it the most accurate weight for pooling
#' ICCs. It needs \code{n_measurements} for the point estimate as well as for the
#' standard error: a row without it has no effect size on this scale, and
#' \code{summary(flags = TRUE)} names it
#' (\code{[INFO] 'icc' has no effect size under icc_to_es = fisher_tf}). The transform
#' depends on k, so a pool on this scale should hold one k (k = 2 throughout in a
#' test-retest review);
#' \code{\link{reliability_backtransform}} and \code{\link{reliability_heterogeneity}}
#' take that k to map a pooled value back.
#'
#' \strong{Scope of the Fisher transformation.} Bhat and Beretvas derive and evaluate
#' it for the one-way ICC of clustered data. Carried over to test-retest data, it holds
#' for a consistency ICC: in simulations (n = 20 to 1000, k = 2 or 3, ICC 0.2 to 0.8),
#' the 95% interval of a consistency ICC covered 0.932 to 0.965 on the Fisher scale
#' and 0.914 to 0.961 on the Bonett scale. On real test-retest pools, the choice
#' between the two scales moved no pooled ICC by more than 0.002. Only the Fisher
#' scale keeps a back-transformed interval above \eqn{-1/(k - 1)}: in one pool of two
#' studies, the Knapp-Hartung interval started at -16.4 on the Bonett scale and at
#' -0.89 on the Fisher scale. Neither scale corrects an absolute-agreement ICC (see
#' below).
#'
#' \strong{Where the standard error comes from.} Three sources, in this order
#' (the same order as in \code{\link{es_from_omega}}):
#' \enumerate{
#'   \item \code{icc_se}, read on the natural scale and mapped onto the analysis scale
#'     by the delta method;
#'   \item otherwise \code{icc_ci_lo} / \code{icc_ci_up}, transformed at the bounds, so
#'     that an asymmetric (e.g. bootstrap) interval maps correctly;
#'   \item otherwise the \eqn{(n, k)} formula above.
#' }
#' The order matters because of the coverage problem described below: for an
#' agreement ICC the computed standard error is a one-way approximation, so an
#' uncertainty reported by the study is the better source. The ICC literature reports
#' intervals routinely (\emph{"ICC 0.94, 95% CI 0.86 to 0.98"}), and such a row is
#' usable without a sample size: \code{n_sample} and \code{n_measurements} are needed
#' only for the third source, not for the point estimate. A row with none of the three
#' keeps its effect size and gets \code{icc_se = NA}, so it stays visible and
#' countable, but \code{summary()} leaves it out of the pool.
#'
#' \strong{Scope of the standard-error formula.} For a consistency ICC(3,1)
#' (\code{icc_type = "consistency"}) the formula is exact at leading order: deriving it
#' from \eqn{F_0 = MSR/MSE}, with \eqn{n-1} and \eqn{(n-1)(k-1)} degrees of freedom,
#' gives the same expression, which depends on the ICC. For an absolute-agreement
#' ICC(2,1) (\code{icc_type = "agreement"}, the default) it is a one-way approximation
#' that assumes negligible between-rater variance. When raters or occasions differ
#' systematically (\eqn{\sigma^2_{rater} > 0}), the ICC(2,1) estimator depends on the
#' between-rater mean square, which has only \eqn{k - 1} degrees of freedom. Its
#' sampling variance then does not shrink at the \eqn{1/n} rate that the formula
#' assumes, and the standard error and interval are too small. In simulations with
#' ICC(2,1) = 0.80, k = 2, a rater variance half of the non-subject variance, the
#' Shrout-Fleiss estimator and 1000 replications per cell:
#'
#' | n | empirical SD (ln(1 - ICC) scale) | 95% coverage | weight inflated |
#' |-----:|-------------:|-------------:|----------------:|
#' | 20 | 0.573 | 0.825 | 1.9x |
#' | 50 | 0.459 | 0.654 | 3.2x |
#' | 200 | 0.421 | 0.295 | 10.7x |
#' | 1000 | 0.393 | 0.142 | 46.8x |
#'
#' Coverage degrades as n grows, because the empirical SD barely shrinks (0.573 to
#' 0.393) while the reported standard error falls like \eqn{1/\sqrt{n}}. With a rater
#' (occasion) share of a fifth of the non-subject variance, about what test-retest data
#' show, coverage is 0.929 / 0.898 / 0.780 / 0.419 at n = 20 / 50 / 200 / 1000 (weight
#' inflated 1.1x / 1.4x / 2.6x / 10.4x). Without rater variance, coverage is nominal
#' (0.939 / 0.953 / 0.944 / 0.959).
#'
#' The exact ICC(2,1) variance needs the rater-variance component, which summary data
#' do not report, so an agreement row can enter a pool with about 47 times too much
#' weight at n = 1000. No scale and no \eqn{(n, k)} variance corrects this: the Bonett,
#' Fisher (\code{icc_to_es = "fisher_tf"}) and COSMIN z variances lose coverage alike
#' on agreement data, because none of them carries the sampling of a variance component
#' with \eqn{k - 1} degrees of freedom. What you can do:
#' \itemize{
#'   \item supply the study's own \code{icc_se} or confidence interval, which takes
#'     precedence over the formula;
#'   \item otherwise, set \code{agreement_se = "drop"} (\code{icc_agreement_se = "drop"}
#'     in \code{\link{convert_df}}), for example in a sensitivity analysis. The computed
#'     standard error becomes \code{NA}, so \code{summary()} leaves the row out of the
#'     pool instead of over-weighting it. A standard error that the study reported is
#'     kept either way.
#' }
#' \code{summary(flags = TRUE)} adds an \code{[INFO] ICC agreement-type SE} note to every
#' agreement row. If the raters are known to be exchangeable, the approximation is
#' accurate and the default \code{"compute"} is right. Consistency ICCs are unaffected.
#'
#' \strong{Average-measures ICCs.} An ICC(2,k) or ICC(3,k) describes the mean of
#' \code{n_measurements} measurements rather than one, so it is a different quantity.
#' It is converted to a single-measurement ICC with the inverse Spearman-Brown formula
#' \deqn{ICC_1 = \frac{ICC_k}{k - (k - 1) ICC_k}}
#' so that it is on the same scale as the rest of the pool, and
#' \code{summary(flags = TRUE)} records both values in an \code{[INFO]} note. Without
#' \code{n_measurements}
#' the conversion cannot be done: the row is set to \code{NA} with an \code{[INVALID]}
#' flag. Entering an ICC(2,k) as if it were an ICC(2,1) would overstate the
#' reliability by up to 1.9 log units (k = 10, ICC = 0.95) with an almost unchanged
#' standard error, so nothing downstream would reveal the error. Average-measures ANOVA
#' estimates and their confidence limits can be below -1 (ICC(3,k) is
#' \eqn{1 - MSE/MSR}, which has no finite lower bound). Finite values at or below 1 are
#' therefore validated on the average-measures scale before the conversion, while
#' single-measurement inputs keep the \eqn{[-1, 1]} bounds.
#'
#' \strong{Scale note.} Under the default \code{icc_to_es = "bonett"} the returned
#' \code{icc} and \code{icc_se} are on the \eqn{\ln(1 - ICC)} scale: the example below
#' returns \code{icc = -1.609} for an input ICC of 0.80. To pass this \code{icc_se} to
#' \code{\link{compute_sem}}, set \code{icc_se_scale = "bonett"} there, or multiply it
#' by \eqn{1 - ICC} yourself, using the ICC you supplied rather than the returned
#' \code{icc} column. With \code{icc_to_es = "raw"} both are returned on the raw scale.
#'
#' @export es_from_icc
#'
#' @references
#' Bhat, B. H., & Beretvas, S. N. (2026). Meta-analytic pooling of intraclass correlation
#' coefficient estimates. Research Synthesis Methods, advance online publication.
#' doi:10.1017/rsm.2026.10077
#'
#' Bonett, D. G. (2002). Sample size requirements for estimating intraclass correlations
#' with desired precision. Statistics in Medicine, 21(9), 1331-1335.
#'
#' Donner, A., & Eliasziw, M. (1987). Sample size requirements for reliability studies.
#' Statistics in Medicine, 6(4), 441-448.
#'
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: uses in assessing rater
#' reliability. Psychological Bulletin, 86(2), 420-428.
#'
#' @md
#'
#' @return
#' A data.frame with the ICC on the \code{icc_to_es} scale, its standard error and
#' confidence interval, and the inputs used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab icc, returned as ln(1 - icc) under the default \code{icc_to_es = "bonett"}, as its Fisher z under \code{"fisher_tf"}\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab icc + (icc_se, or icc_ci_lo and icc_ci_up, or n_sample and n_measurements); n_measurements is also needed under icc_to_es = "fisher_tf"\cr
#'  \tab \cr
#' }
#'
#' The \code{icc_se_source} column says where the standard error came from:
#' \code{"reported_se"}, \code{"reported_ci"}, \code{"closed_form"}, or \code{NA} when
#' none could be obtained. A reported confidence interval is returned at its own
#' bounds, mapped onto the analysis scale (on the Bonett scale the bounds swap, since
#' \eqn{\ln(1 - \cdot)} is decreasing). It is not rebuilt symmetrically around the
#' estimate from the standard error read off its width.
#'
#' @examples
#' es_from_icc(
#'   icc = 0.80, n_sample = 50, n_measurements = 2, icc_type = "agreement"
#' )
es_from_icc <- function(icc, n_sample, n_measurements, icc_type = "agreement",
                        icc_se, icc_ci_lo, icc_ci_up,
                        icc_to_es = "bonett",
                        agreement_se = "compute") {

  if (!agreement_se %in% c("compute", "drop")) {
    stop(paste0("'", agreement_se, "' not in tolerated values for the 'agreement_se' ",
                "argument. Possible inputs are: 'compute', 'drop'"))
  }

  len <- length(icc)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_measurements)) n_measurements <- rep(NA_real_, len)
  if (missing(icc_type)) icc_type <- rep("agreement", len)
  if (missing(icc_se)) icc_se <- rep(NA_real_, len)
  if (missing(icc_ci_lo)) icc_ci_lo <- rep(NA_real_, len)
  if (missing(icc_ci_up)) icc_ci_up <- rep(NA_real_, len)
  icc_type[is.na(icc_type)] <- "agreement"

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

  # A non-positive dispersion cannot be a standard error; a transposed interval is
  # the same interval (R/internal_guards.R), as for omega.
  icc_se <- .positive_or_na(icc_se)
  ci_lo  <- .ci_lower(icc_ci_lo, icc_ci_up)
  ci_up  <- .ci_upper(icc_ci_lo, icc_ci_up)

  icc_type <- .normalise_icc_type(icc_type)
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
    n_measurements >= 2 & icc <= 1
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

  if (!icc_to_es %in% c("bonett", "raw", "fisher_tf")) {
    stop(paste0("'", icc_to_es, "' not in tolerated values for the 'icc_to_es' argument. ",
                "Possible inputs are: 'bonett', 'raw', 'fisher_tf'"))
  }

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
      abs(fwd(ci_up[from_ci], kv[from_ci]) - fwd(ci_lo[from_ci], kv[from_ci])) / (2 * qnorm(0.975))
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
      # v = (1/(j - 1) + 1/(N - j)) / 2, free of the ICC
      sqrt(0.5 * (1 / (ns - 1) + 1 / (ns * (k - 1))))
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
    icc21 = 'agreement', twowayrandom = 'agreement', absolute = 'agreement',
    agree = 'agreement', icc2 = 'agreement',
    consistency = 'consistency', icc31 = 'consistency',
    twowaymixed = 'consistency', consistent = 'consistency', icc3 = 'consistency',
    # average-measures. A bare 'average' / 'ICC(k)' does not say which model, so it
    # takes the package default (agreement), exactly as a bare NA does.
    average = 'agreement_average', averagemeasures = 'agreement_average',
    averagemeasure = 'agreement_average', avg = 'agreement_average',
    mean = 'agreement_average', icc2k = 'agreement_average',
    agreementaverage = 'agreement_average',
    absoluteagreementaverage = 'agreement_average',
    twowayrandomaverage = 'agreement_average',
    icc3k = 'consistency_average', consistencyaverage = 'consistency_average',
    twowaymixedaverage = 'consistency_average',
    # psych::ICC()'s six row labels. The one-way forms (ICC1 / ICC1k, "raters
    # absolute") are the case where the shared one-way SE is exact rather than an
    # approximation; they take the agreement model, as the package default does.
    singleratersabsolute = 'agreement', singlerandomraters = 'agreement',
    singlefixedraters = 'consistency',
    averageratersabsolute = 'agreement_average',
    averagerandomraters = 'agreement_average',
    averagefixedraters = 'consistency_average',
    # Shrout-Fleiss / McGraw-Wong codes: ICC(1), ICC(1,1), ICC(1,k), ICC1, ICC1k,
    # ICC(A,1), ICC(C,1), ICC(A,k), ICC(C,k)
    icc1 = 'agreement', icc11 = 'agreement', icc1k = 'agreement_average',
    icca1 = 'agreement', iccc1 = 'consistency',
    iccak = 'agreement_average', iccck = 'consistency_average',
    # model names as SPSS and extraction sheets spell them. The one-way model charges
    # rater differences to error, as absolute agreement does (psych's ICC1 above).
    oneway = 'agreement', onewayrandom = 'agreement', onewayrandomeffects = 'agreement',
    twowayrandomeffects = 'agreement', twowaymixedeffects = 'consistency'
)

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
.icc_type_unit_only <- c(average = "average", averagemeasures = "average",
                         averagemeasure = "average", avg = "average", mean = "average",
                         single = "single", singlemeasure = "single",
                         singlemeasures = "single", singlerater = "single",
                         singleraters = "single")
# Map keys that name a single measurement explicitly, as opposed to naming the model
# only ('agreement'), so that 'ICC(2,1) - average measures' is a contradiction.
.icc_type_explicit_single <- c("icc21", "icc31", "icc11", "icc1", "icca1", "iccc1",
                               "icc2", "icc3", "singleratersabsolute",
                               "singlerandomraters", "singlefixedraters")
# Parts that carry no information ('ICC - agreement').
.icc_type_neutral <- c("icc", "iccs", "intraclasscorrelation",
                       "intraclasscorrelationcoefficient", "model", "type")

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

# TRUE for a cell that says the type was not reported (see .label_blank_keys).
.icc_type_is_blank <- function(x) {
  raw <- as.character(x)
  !is.na(raw) & .icc_type_key(raw) %in% .label_blank_keys
}

# Resolve icc_type cells to the map's levels, NA where the label cannot be read.
#
# The whole cell is tried first. Otherwise a compound label is split into its parts
# (on ' - ', '/', ';', '|' and on commas outside parentheses, so 'ICC(2, 1)' stays
# whole) and every part is read on its own: the model from the parts that name one,
# the unit from the parts that name one. The label resolves when every part is known
# and neither axis contradicts itself, so 'agreement - ICC(2,1)' is agreement,
# 'consistency - ICC(C,k)' consistency_average and 'Two-Way Mixed Effects,
# Consistency, Average Measures' consistency_average, while 'agreement - ICC(3,1)'
# names two models and stays unread (V49). Before this, COLIVE's own dropdown labels
# ('agreement - ICC(2,1)', 'consistency - ICC(3,1)') were unreadable because the key
# glued them into one word (audit 2026-09-27: V49 on 36 of 36 ICCs).
.icc_type_resolve <- function(x) {
  raw <- as.character(x)
  key <- .icc_type_key(raw)
  out <- unname(.icc_type_map[key])
  todo <- which(is.na(out) & !is.na(raw) & nzchar(key) & !key %in% .label_blank_keys)
  for (j in todo) {
    parts <- strsplit(raw[j], .icc_type_split, perl = TRUE)[[1]]
    pk <- .icc_type_key(parts)
    pk <- pk[nzchar(pk) & !pk %in% c(.icc_type_neutral, .label_blank_keys)]
    if (!length(pk)) next
    model <- character(0)
    unit <- character(0)
    known <- TRUE
    for (p in pk) {
      if (p %in% names(.icc_type_unit_only)) {
        unit <- c(unit, .icc_type_unit_only[[p]])
      } else if (p %in% names(.icc_type_map)) {
        v <- .icc_type_map[[p]]
        model <- c(model, sub("_average$", "", v))
        if (grepl("_average$", v)) unit <- c(unit, "average")
        else if (p %in% .icc_type_explicit_single) unit <- c(unit, "single")
      } else {
        known <- FALSE
        break
      }
    }
    if (!known || length(unique(model)) > 1L || length(unique(unit)) > 1L) next
    m <- if (length(model)) model[1] else "agreement"
    out[j] <- if ("average" %in% unit) paste0(m, "_average") else m
  }
  out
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

.normalise_icc_type <- function(x, warn = TRUE) {
  raw <- as.character(x)
  key <- .icc_type_key(raw)
  out <- .icc_type_resolve(raw)
  bad <- which(is.na(out) & !is.na(raw) & nzchar(key) & !key %in% .label_blank_keys)
  if (length(bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised icc_type value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'agreement'. Recognised values are 'agreement' and ",
      "'consistency' (case-insensitive; 'ICC(2,1)' / 'ICC(3,1)' / 'absolute ",
      "agreement' / 'two-way random' / 'two-way mixed' are also accepted), plus ",
      "the average-measures forms 'average' / 'ICC(2,k)' / 'ICC(3,k)', and compound ",
      "labels such as 'agreement - ICC(2,1)' whose parts agree."))
  }
  out[is.na(out)] <- 'agreement'
  out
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
